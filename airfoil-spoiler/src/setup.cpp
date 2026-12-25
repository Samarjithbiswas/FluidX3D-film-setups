// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in November 2026. It is not the original software. Change: my own setup, an airfoil with an opening spoiler.
// Licence: see LICENSE.md.
#include "setup.hpp"

// NACA 0012 with a deploying spoiler, 3D span-periodic slice.
// Required in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD, MOVING_BOUNDARIES; GRAPHICS off.
// Case as the reference post (vvflow): Re 40,000 on the chord, angle of attack 0, spoiler length 0.1 c, spoiler tip 0.2 c
// ahead of the trailing edge (hinge at 0.7 c on the upper surface). Lattice: x = span (periodic), y = free stream, z = up.
//
// The spoiler is a 3-cell thick plate, 1.5 cells clear of the surface when closed (so its cells never overlap the airfoil's),
// flagged TYPE_S|TYPE_X so FluidX3D re-voxelization only ever clears its own cells. FluidX3D clears a moving solid's old cells
// only when their stored wall velocity equals the new one, so the spoiler opens at a CONSTANT angular speed: at the start of the
// opening the closed plate is re-tagged with that speed, and at the end it is re-tagged with a ~0 velocity (it then stands).
// Outputs (out_dir): forces.csv (CL, CD, CM about c/4, spoiler angle), per snapshot a Q+speed byte file (as the setup in crm-fine-grid)
// and a mid-span slice of the spanwise vorticity (float32) plus the flags of that slice, frame.txt with the grid.

static double seconds_since(const std::chrono::steady_clock::time_point& t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }
static void write_header(std::ofstream& out, const string& text) { char h[256] = {0}; snprintf(h, sizeof(h), "%s\n", text.c_str()); out.write(h, 256); }
struct V2 { float x, y; };
static V2 operator+(const V2 a, const V2 b) { return { a.x+b.x, a.y+b.y }; }
static V2 operator-(const V2 a, const V2 b) { return { a.x-b.x, a.y-b.y }; }
static V2 operator*(const float s, const V2 a) { return { s*a.x, s*a.y }; }
static V2 unit(const V2 a) { const float l = sqrt(a.x*a.x+a.y*a.y); return { a.x/l, a.y/l }; }
static float naca(const float x) { return x<=0.0f||x>=1.0f ? 0.0f : 0.6f*(0.2969f*sqrt(x)-0.1260f*x-0.3516f*x*x+0.2843f*x*x*x-0.1036f*x*x*x*x); }

static Mesh* box_mesh(const float3 c[8]) { // 8 corners: 0-3 bottom ring, 4-7 top ring (same order)
	const int f[12][3] = { {0,1,2},{0,2,3},{4,6,5},{4,7,6},{0,4,5},{0,5,1},{1,5,6},{1,6,2},{2,6,7},{2,7,3},{3,7,4},{3,4,0} };
	Mesh* m = new Mesh(12u, float3(0.0f));
	for(uint i=0u; i<12u; i++) { m->p0[i] = c[f[i][0]]; m->p1[i] = c[f[i][1]]; m->p2[i] = c[f[i][2]]; }
	m->find_bounds();
	return m;
}

static void write_snapshot(LBM& lbm, const string& dir, const uint k, const float q_level, const float lbm_u, const float theta) {
	lbm.u.read_from_device();
	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N(), sxy = (ulong)Nx*(ulong)Ny;
	const float* ux = lbm.lbm_domain[0]->u.data(); const float* uy = ux+N; const float* uz = ux+2ull*N;
	lbm.flags.read_from_device();
	const uchar* fl = lbm.lbm_domain[0]->flags.data();
	vector<uchar> q8(N), s8(N);
	parallel_for(Nz, [&](uint z) {
		for(uint y=0u; y<Ny; y++) for(uint x=0u; x<Nx; x++) {
			const ulong n = (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx;
			const float sp = sqrt(ux[n]*ux[n]+uy[n]*uy[n]+uz[n]*uz[n]);
			s8[n] = (uchar)clamp((int)lrintf(sp/lbm_u*0.5f*255.0f), 0, 255);
			if(y==0u||z==0u||y==Ny-1u||z==Nz-1u||(fl[n]&TYPE_S)) { q8[n] = 64u; continue; }
			const ulong xp = x==Nx-1u ? n+1ull-(ulong)Nx : n+1ull, xm = x==0u ? n+(ulong)Nx-1ull : n-1ull; // periodic span
			const ulong yp=n+(ulong)Nx, ym=n-(ulong)Nx, zp=n+sxy, zm=n-sxy;
			const float dxx=ux[xp]-ux[xm], dxy=ux[yp]-ux[ym], dxz=ux[zp]-ux[zm];
			const float dyx=uy[xp]-uy[xm], dyy=uy[yp]-uy[ym], dyz=uy[zp]-uy[zm];
			const float dzx=uz[xp]-uz[xm], dzy=uz[yp]-uz[ym], dzz=uz[zp]-uz[zm];
			const float om2 = sq(dxy-dyx)+sq(dxz-dzx)+sq(dyz-dzy);
			const float s2 = 2.0f*(sq(dxx)+sq(dyy)+sq(dzz))+sq(dxy+dyx)+sq(dxz+dzx)+sq(dyz+dzy);
			q8[n] = (uchar)clamp((int)lrintf((0.25f*(om2-s2)/q_level+1.0f)*63.75f), 0, 255);
		}
	});
	char name[64];
	snprintf(name, sizeof(name), "qs/qs_%04u.bin", k);
	create_folder(dir+name);
	std::ofstream out(dir+name+string(".part"), std::ios::out|std::ios::binary);
	write_header(out, "AFQS1 "+to_string(Nx)+" "+to_string(Ny)+" "+to_string(Nz)+" "+to_string(lbm.get_t())+" "+to_string(q_level, 9u)+" 2.0 "+to_string(theta, 4u));
	out.write((const char*)q8.data(), (std::streamsize)N); out.write((const char*)s8.data(), (std::streamsize)N);
	out.close(); std::rename((dir+name+string(".part")).c_str(), (dir+name).c_str());
	// mid-span slice: spanwise vorticity omega_x = duz/dy - duy/dz (central differences, lattice units per step), and flags
	const uint x = Nx/2u;
	vector<float> w((ulong)Ny*Nz, 0.0f); vector<uchar> f2((ulong)Ny*Nz);
	for(uint z=1u; z+1u<Nz; z++) for(uint y=1u; y+1u<Ny; y++) {
		const ulong n = (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx;
		w[(ulong)y+(ulong)z*Ny] = (fl[n]&TYPE_S) ? 0.0f : 0.5f*((uz[n+(ulong)Nx]-uz[n-(ulong)Nx])-(uy[n+sxy]-uy[n-sxy]));
		f2[(ulong)y+(ulong)z*Ny] = fl[n];
	}
	snprintf(name, sizeof(name), "slice/w_%04u.bin", k);
	create_folder(dir+name);
	std::ofstream sl(dir+name, std::ios::out|std::ios::binary);
	write_header(sl, "AFW1 "+to_string(Ny)+" "+to_string(Nz)+" "+to_string(lbm.get_t())+" "+to_string(theta, 4u));
	sl.write((const char*)w.data(), (std::streamsize)(w.size()*sizeof(float))); sl.write((const char*)f2.data(), (std::streamsize)f2.size());
	sl.close();
}

void main_setup() { // required in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD, MOVING_BOUNDARIES
	const auto t_start = std::chrono::steady_clock::now();
	float chord = 352.0f, re = 40000.0f, span_c = 0.25f, up_c = 1.25f, down_c = 2.75f, height_c = 1.75f;
	float settle_ct = 4.0f, open_ct = 1.0f, hold_ct = 6.0f, theta_max_deg = 45.0f;
	float snap_n = 200.0f, snap_from_ct = 3.5f, q_level = 1E-5f, force_every = 20.0f, max_seconds = 0.0f;
	float no_spoiler = 0.0f; // 1 = control run, clean airfoil with no spoiler at all
	float noise = 0.0f; // initial random velocity, fraction of the free stream, to break the spanwise symmetry (run1 stayed exactly 2D without it)
	string out_dir = get_exe_path()+"out/";
	{
#pragma warning(suppress: 4996)
		const char* env = getenv("AF_CASE");
		const string path = env!=nullptr&&string(env)!="" ? string(env) : get_exe_path()+"af_case.txt";
		std::ifstream cs(path, std::ios::in);
		if(!cs.good()) { print_info("FAIL: cannot read case file "+path); return; }
		const string cfg((std::istreambuf_iterator<char>(cs)), std::istreambuf_iterator<char>());
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			if(kv[0]=="chord") chord = to_float(kv[1]);
			if(kv[0]=="re") re = to_float(kv[1]);
			if(kv[0]=="span_c") span_c = to_float(kv[1]);
			if(kv[0]=="up_c") up_c = to_float(kv[1]);
			if(kv[0]=="down_c") down_c = to_float(kv[1]);
			if(kv[0]=="height_c") height_c = to_float(kv[1]);
			if(kv[0]=="settle_ct") settle_ct = to_float(kv[1]);
			if(kv[0]=="open_ct") open_ct = to_float(kv[1]);
			if(kv[0]=="hold_ct") hold_ct = to_float(kv[1]);
			if(kv[0]=="theta_max_deg") theta_max_deg = to_float(kv[1]);
			if(kv[0]=="snap_n") snap_n = to_float(kv[1]);
			if(kv[0]=="snap_from_ct") snap_from_ct = to_float(kv[1]);
			if(kv[0]=="q_level") q_level = to_float(kv[1]);
			if(kv[0]=="force_every") force_every = to_float(kv[1]);
			if(kv[0]=="max_seconds") max_seconds = to_float(kv[1]);
			if(kv[0]=="noise") noise = to_float(kv[1]);
			if(kv[0]=="no_spoiler") no_spoiler = to_float(kv[1]);
			if(kv[0]=="out_dir") out_dir = kv[1];
		}
	}
	if(out_dir.back()!='/') out_dir += "/";
	const float C = chord, lbm_u = 0.075f;
	const uint3 lbm_N = uint3(to_uint(span_c*C), to_uint((up_c+down_c)*C), to_uint(height_c*C));
	const float lbm_nu = lbm_u*C/re;
	const float y_le = up_c*C, z_c = 0.5f*(float)lbm_N.z;
	const ulong T_ct = to_ulong(C/lbm_u); // steps per convective time c/U
	print_info("grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z)+" = "+to_string((double)lbm_N.x*lbm_N.y*lbm_N.z/1E6, 2u)+" M cells, chord "+to_string(C, 0u)+" cells, Re "+to_string(re, 0u)
	           +", tau "+to_string(3.0f*lbm_nu+0.5f, 6u)+", one c/U = "+to_string(T_ct)+" steps");

	LBM lbm(lbm_N, lbm_nu);
	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N();
	// spoiler: hinge on the upper surface at 0.7 c, closed along the surface chord line from 0.7 c to 0.8 c, 1.5 cells clear of it
	const float L = 0.1f*C, thick = 3.0f, clear = 1.5f;
	const V2 h0 = V2{y_le+0.7f*C, z_c+C*naca(0.7f)}, h1 = V2{y_le+0.8f*C, z_c+C*naca(0.8f)};
	const V2 d0 = unit(h1-h0), nrm = V2{-d0.y, d0.x}; // nrm points up and slightly forward
	const V2 hinge = h0+clear*nrm;
	const float3 hinge3 = float3(0.5f*(float)Nx, hinge.x, hinge.y);
	auto spoiler_at = [&](const float th) { // th radians, nose-up rotation of the plate about the hinge (span axis)
		const float c = cos(th), s = sin(th);
		const V2 d = V2{c*d0.x-s*d0.y, s*d0.x+c*d0.y}, m = V2{-d.y, d.x};
		const V2 q[4] = { hinge, hinge+L*d, hinge+L*d+thick*m, hinge+thick*m };
		float3 cr[8];
		for(int i=0; i<4; i++) { cr[i] = float3(-2.0f, q[i].x, q[i].y); cr[i+4] = float3((float)Nx+2.0f, q[i].x, q[i].y); }
		return box_mesh(cr);
	};
	const uchar FS = (uchar)(TYPE_S|TYPE_X);
	Mesh* sp = spoiler_at(0.0f);
	if(no_spoiler==0.0f) lbm.voxelize_mesh_on_device(sp, FS);
	// airfoil on the host, from the analytic NACA 0012 thickness (closed trailing edge), cell centres
	ulong solid = 0ull;
	parallel_for(lbm.get_N(), [&](ulong n) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		const float xc = ((float)y-y_le)/C, h = C*naca(xc);
		if(lbm.flags[n]==FS) return; // the spoiler, voxelized on the device just before
		if(xc>0.0f&&xc<1.0f&&fabs((float)z-z_c)<h) { lbm.flags[n] = TYPE_S; return; }
		lbm.u.y[n] = lbm_u;
		if(y==0u||y==Ny-1u||z==0u||z==Nz-1u) { lbm.flags[n] = TYPE_E; return; } // x faces stay periodic (span)
		if(noise>0.0f) { uint seed = (uint)n*2654435761u+12345u; lbm.u.x[n] = random_symmetric(seed, noise*lbm_u); lbm.u.y[n] += random_symmetric(seed, noise*lbm_u); lbm.u.z[n] = random_symmetric(seed, noise*lbm_u); }
	});
	for(ulong n=0ull; n<N; n++) if(lbm.flags[n]==TYPE_S) solid++;
	ulong sp_cells = 0ull;
	for(ulong n=0ull; n<N; n++) if(lbm.flags[n]==FS) sp_cells++;
	print_info("airfoil cells "+to_string(solid)+", spoiler cells "+to_string(sp_cells)+" (expected about "+to_string((ulong)(L*thick*(float)Nx))+")");
	if(solid==0ull||(sp_cells==0ull&&no_spoiler==0.0f)) { print_info("FAIL: empty geometry"); return; }
	{
		create_folder(out_dir+"frame.txt");
		std::ofstream f(out_dir+"frame.txt", std::ios::out);
		f << "Nx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\nchord " << C << "\ny_le " << y_le << "\nz_c " << z_c << "\nlbm_u " << lbm_u << "\nlbm_nu " << lbm_nu
		  << "\nre " << re << "\nsteps_per_ct " << T_ct << "\nhinge_y " << hinge.x << "\nhinge_z " << hinge.y << "\nspoiler_len " << L << "\nspoiler_thick " << thick
		  << "\ntheta_max_deg " << theta_max_deg << "\nsettle_ct " << settle_ct << "\nopen_ct " << open_ct << "\nhold_ct " << hold_ct << "\nq_level " << q_level << "\n";
	}
	const ulong T_open0 = to_ulong(settle_ct*(float)T_ct), T_open1 = T_open0+to_ulong(open_ct*(float)T_ct), T = T_open1+to_ulong(hold_ct*(float)T_ct);
	const float omega = radians(theta_max_deg)/(float)(T_open1-T_open0); // rad per step, constant
	const ulong T_snap0 = to_ulong(snap_from_ct*(float)T_ct), dT_snap = max(1ull, (T-T_snap0)/(ulong)fmax(1.0f, snap_n));
	const ulong dT_f = max(1ull, to_ulong(force_every));
	const float qa = 0.5f*lbm_u*lbm_u*C*(float)Nx; // rho = 1
	print_info("open from step "+to_string(T_open0)+" to "+to_string(T_open1)+" (theta 0 to "+to_string(theta_max_deg, 1u)+" deg), run to "+to_string(T)+", "+to_string(to_uint(snap_n))+" snapshots every "+to_string(dT_snap)+" steps from "+to_string(T_snap0)
	           +"; setup "+to_string(seconds_since(t_start), 1u)+" s");
	std::ofstream fc(out_dir+"forces.csv", std::ios::out);
	fc << "step,ct,theta_deg,CL,CD,CM,CL_sp,CD_sp\n"; // CL, CD, CM: airfoil cells only (TYPE_S); _sp: the spoiler (TYPE_S|TYPE_X)
	lbm.run(0u, T);
	const auto t_loop = std::chrono::steady_clock::now();
	double t_io = 0.0;
	uint k_snap = 0u; ulong next_snap = T_snap0;
	float theta = 0.0f;
	bool opening = false, opened = false;
	while(lbm.get_t()<T) {
		const ulong now = lbm.get_t();
		if(!opened&&no_spoiler!=0.0f&&now>=T_open0) opened = true;
		if(!opened&&now>=T_open0) { // re-voxelize the moving plate every step while it opens (constant angular speed)
			if(!opening) { delete sp; sp = spoiler_at(0.0f); lbm.voxelize_mesh_on_device(sp, FS, hinge3, float3(0.0f), float3(omega, 0.0f, 0.0f)); opening = true; }
			theta = omega*(float)(min(now, T_open1)-T_open0);
			delete sp; sp = spoiler_at(theta);
			lbm.voxelize_mesh_on_device(sp, FS, hinge3, float3(0.0f), float3(omega, 0.0f, 0.0f));
			if(now>=T_open1) { lbm.voxelize_mesh_on_device(sp, FS, hinge3, float3(1E-12f, 0.0f, 0.0f), float3(0.0f)); opened = true; print_info("spoiler open at step "+to_string(now)); }
		}
		if(now%dT_f==0ull) {
			const float3 F = lbm.object_force(TYPE_S);
			const float3 M = lbm.object_torque(float3(0.5f*(float)Nx, y_le+0.25f*C, z_c), TYPE_S);
			const float CL = F.z/qa, CD = F.y/qa, CM = -M.x/(qa*C); // nose-up positive
			const float3 Fs = lbm.object_force(FS);
			fc << now << "," << (float)now/(float)T_ct << "," << degrees(theta) << "," << CL << "," << CD << "," << CM << "," << Fs.z/qa << "," << Fs.y/qa << "\n";
			if(!(CL==CL)||fabs(CL)>50.0f) { fc.close(); print_info("FAIL: force diverged at step "+to_string(now)); return; }
		}
		if(now>=next_snap&&k_snap<to_uint(snap_n)) {
			const auto t0 = std::chrono::steady_clock::now();
			write_snapshot(lbm, out_dir, k_snap++, q_level, lbm_u, degrees(theta));
			next_snap += dT_snap; t_io += seconds_since(t0);
		}
		if(max_seconds>0.0f&&seconds_since(t_loop)>max_seconds) { fc.close(); print_info("FAIL: wall-clock limit at step "+to_string(now)); return; }
		ulong next = min(T, (now/dT_f+1ull)*dT_f);
		if(!opened&&now<T_open0) next = min(next, T_open0);
		if(!opened&&now>=T_open0) next = now+1ull;
		if(k_snap<to_uint(snap_n)) next = min(next, max(next_snap, now+1ull));
		lbm.run(next-now, T);
	}
	fc.close();
	const double wall = seconds_since(t_loop);
	print_info("TIMING "+to_string(wall, 1u)+" s, snapshots "+to_string(t_io, 1u)+" s, "+to_string(k_snap)+" snapshots, "+to_string((double)N*(double)T/fmax(wall-t_io, 1.0)/1E6, 0u)+" MLUPs");
	std::ofstream done(out_dir+"SOLVER_DONE", std::ios::out); done << k_snap << "\n"; done.close();
	print_info("done");
}
