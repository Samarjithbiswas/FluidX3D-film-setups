// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in November 2026. It is not the original software. Change: my own setup, a wing-tip vortex, as in a NASA wind-tunnel test.
// Licence: see LICENSE.md.
#include "setup.hpp"

// Wing-tip vortex behind a NACA 0012 wing, compared with Chow, Zilliac and Bradshaw, NASA TM 110418 (1997), measured in the
// NASA Ames 32 in x 48 in tunnel.
// Required in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD, MOVING_BOUNDARIES; GRAPHICS off.
// Lattice: x = tunnel axis (free stream), y = across the 48 in width (root wall at y = 0), z = up (32 in height).
//
// Wing: NACA 0012, chord c cells, semi-span semi_c c from the root wall surface: a constant-chord part to (semi_c-tip_c) c and
// a rounded tip, the section's half thickness revolved about the chord line ("half-body of revolution"), which ends tip_c c
// further out (tip_c = 0.06 = the section's maximum half thickness). Pitched nose-up by alpha about the quarter chord, which
// sits at x_qc and at mid-height of the test section. Voxelised analytically at the cell centres with a minimum half
// thickness of hmin cells so the thin trailing edge stays closed.
// Tunnel: the cell planes y = 0, y = Ny-1, z = 0, z = Nz-1 are no-penetration walls moving with the free stream (TYPE_S,
// u = U), so no tunnel boundary layer grows; wall surfaces half a cell inside, so the fluid section is (Ny-2) x (Nz-2) cells.
// The moving root wall also holds u = U, w = 0 next to the wing root; the measurements are at the tip. Inlet x = 0 and outlet
// x = Nx-1 are equilibrium boundaries at the free stream.
// Wing cells are flagged TYPE_S|TYPE_X so that object_force sums the wing alone; the wing's first cell row at y = 1 touches the
// moving root wall and is left out of the sum (TYPE_S|TYPE_Y).
//
// Outputs (out_dir): frame.txt (all parameters and geometry), forces.csv (CL, CD, CY on the planform area S),
// planes/mean_XX.bin (time-averaged u_x, u_y, u_z, rho float32 in the y-z planes at the stations, x/c from the trailing edge
// along the tunnel axis, linearly interpolated between the two neighbouring cell planes; then a uint8 mask, 1 where either
// source cell is solid), planes/half_XX.bin (the same over the first half of the averaging window), crop_mean.bin (u_x, u_y,
// u_z, rho float32 time-averaged over the same window in the crop box round the tip vortex: x from crop_x_c c from the
// trailing edge (negative = ahead of it) to the outlet, y from crop_y_c c off the root wall surface to the far wall, all z; x fastest;
// then a uint8 mask, 1 = solid; the box in lattice indices is in the header and in frame.txt), SOLVER_DONE.

static double seconds_since(const std::chrono::steady_clock::time_point& t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }
static void write_header(std::ofstream& out, const string& text) { char h[256] = {0}; snprintf(h, sizeof(h), "%s\n", text.c_str()); out.write(h, 256); }
static float naca(const float x) { return x<=0.0f||x>=1.0f ? 0.0f : 0.6f*(0.2969f*sqrt(x)-0.1260f*x-0.3516f*x*x+0.2843f*x*x*x-0.1015f*x*x*x*x); }

void main_setup() { // required in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD, MOVING_BOUNDARIES
	const auto t_start = std::chrono::steady_clock::now();
	float chord = 256.0f, semi_c = 0.75f, tip_c = 0.06f, alpha_deg = 10.0f, hmin = 0.75f;
	float lx = 1024.0f, ly = 258.0f, lz = 173.0f, x_qc = 380.0f, re = 100000.0f, lbm_u = 0.075f;
	float settle_ct = 6.0f, avg_ct = 6.0f, force_every = 20.0f, avg_every = 100.0f, max_seconds = 0.0f, crop_x_c = -0.3f, crop_y_c = 0.55f;
	string out_dir = get_exe_path()+"out/";
	{
#pragma warning(suppress: 4996)
		const char* env = getenv("CHOW_CASE");
		const string path = env!=nullptr&&string(env)!="" ? string(env) : get_exe_path()+"chow_case.txt";
		std::ifstream cs(path, std::ios::in);
		if(!cs.good()) { print_info("FAIL: cannot read case file "+path); return; }
		const string cfg((std::istreambuf_iterator<char>(cs)), std::istreambuf_iterator<char>());
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			const string& k = kv[0];
			if(k=="out_dir") { out_dir = kv[1]; continue; }
			const float v = to_float(kv[1]);
			if(k=="chord") chord = v; if(k=="semi_c") semi_c = v; if(k=="tip_c") tip_c = v; if(k=="alpha_deg") alpha_deg = v; if(k=="hmin") hmin = v;
			if(k=="lx") lx = v; if(k=="ly") ly = v; if(k=="lz") lz = v; if(k=="x_qc") x_qc = v; if(k=="re") re = v; if(k=="lbm_u") lbm_u = v;
			if(k=="settle_ct") settle_ct = v; if(k=="avg_ct") avg_ct = v; if(k=="force_every") force_every = v; if(k=="avg_every") avg_every = v;
			if(k=="max_seconds") max_seconds = v; if(k=="crop_x_c") crop_x_c = v; if(k=="crop_y_c") crop_y_c = v;
		}
	}
	if(out_dir.back()!='/') out_dir += "/";
	const uint3 lbm_N = uint3(to_uint(lx), to_uint(ly), to_uint(lz));
	const float c = chord, s = semi_c*c, s0 = (semi_c-tip_c)*c; // s0: end of the constant-chord part, from the root wall surface
	const float al = radians(alpha_deg), ca = cos(al), sa = sin(al);
	const float lbm_nu = lbm_u*c/re;
	const ulong T_ct = to_ulong(c/lbm_u); // steps per convective time (chord / U)
	const float y_w = 0.5f, x_r = x_qc, z_r = 0.5f*((float)lbm_N.z-1.0f); // root wall surface; pitch centre at mid-height of the fluid section
	double S_tip = 0.0; for(uint i=0u; i<100000u; i++) S_tip += (double)naca(((float)i+0.5f)/100000.0f)/100000.0;
	const float S = c*s0+c*c*(float)S_tip; // planform area: constant-chord part plus the rounded tip (its plan outline is the half thickness)
	print_info("grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z)+" = "+to_string((double)lbm_N.x*lbm_N.y*lbm_N.z/1E6, 2u)+" M cells, chord "+to_string(c, 1u)
	           +", semi-span "+to_string(s, 1u)+", alpha "+to_string(alpha_deg, 3u)+" deg, Re "+to_string(re, 0u)+", tau "+to_string(3.0f*lbm_nu+0.5f, 6u)+", one c/U = "+to_string(T_ct)+" steps");

	LBM lbm(lbm_N, lbm_nu);
	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N();
	const uchar FW = (uchar)(TYPE_S|TYPE_X);
	auto inside = [&](const float xw, const float yw, const float zw) { // world (lattice) point -> inside the wing?
		const float dx = xw-x_r, dz = zw-z_r;
		const float xb = dx*ca-dz*sa, zb = dx*sa+dz*ca, yb = yw-y_w; // body frame: undo the nose-up pitch
		const float xi = (xb+0.25f*c)/c;
		if(xi<=0.0f||xi>=1.0f||yb>s) return false;
		const float h = fmax(c*naca(xi), hmin);
		return yb<=s0 ? fabs(zb)<h : sq(yb-s0)+sq(zb)<sq(h);
	};
	parallel_for(N, [&](ulong n) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		if(y==0u||y==Ny-1u||z==0u||z==Nz-1u) { lbm.u.x[n] = lbm_u; lbm.flags[n] = TYPE_S; return; } // tunnel walls moving with the free stream
		if(inside((float)x, (float)y, (float)z)) { lbm.flags[n] = y==1u ? (uchar)(TYPE_S|TYPE_Y) : FW; return; }
		lbm.u.x[n] = lbm_u;
		if(x==0u||x==Nx-1u) lbm.flags[n] = TYPE_E;
	});
	ulong solid = 0ull, solid_tip = 0ull;
	for(ulong n=0ull; n<N; n++) if(lbm.flags[n]==FW) { solid++; uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z); if((float)y-y_w>s0) solid_tip++; }
	const float te_x = x_r+0.75f*c*ca, te_z = z_r-0.75f*c*sa, le_x = x_r-0.25f*c*ca, le_z = z_r+0.25f*c*sa, tip_y = y_w+s;
	print_info("wing cells "+to_string(solid)+" (rounded tip: "+to_string(solid_tip)+"), leading edge x "+to_string(le_x, 1u)+", trailing edge x "+to_string(te_x, 1u)+" z "+to_string(te_z, 1u)
	           +", "+to_string(((float)Nx-1.5f-te_x)/c, 3u)+" c of tunnel behind it");
	if(solid==0ull||solid_tip==0ull) { print_info("FAIL: empty geometry"); return; }
	// mean planes at the measured stations (x/c from the trailing edge along the tunnel axis) and one over the wing
	const float st_c[6] = { -0.2f, 0.005f, 0.125f, 0.246f, 0.452f, 0.678f };
	vector<uint> px; vector<float> pw, pxc, pxx;
	for(int i=0; i<6; i++) {
		const float xx = te_x+st_c[i]*c;
		if(xx<1.0f||xx>(float)Nx-3.0f) continue;
		px.push_back((uint)xx); pw.push_back(xx-floor(xx)); pxc.push_back(st_c[i]); pxx.push_back(xx);
	}
	const uint P = (uint)px.size();
	const ulong sp = (ulong)Ny*Nz;
	auto idx = [&](const uint x, const uint y, const uint z) { return (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx; };
	vector<uchar> mask((ulong)P*sp);
	for(uint i=0u; i<P; i++) for(uint z=0u; z<Nz; z++) for(uint y=0u; y<Ny; y++) mask[(ulong)i*sp+(ulong)y+(ulong)z*Ny] = (lbm.flags[idx(px[i], y, z)]&TYPE_S)||(lbm.flags[idx(px[i]+1u, y, z)]&TYPE_S) ? 1u : 0u;
	vector<double> acc((ulong)P*4ull*sp, 0.0); uint n_acc = 0u;
	// crop box round the tip vortex; float accumulators (rho as rho-1) keep the host copy at 16 bytes per cropped cell
	const uint cx0 = (uint)clamp((int)floor(te_x+crop_x_c*c), 1, (int)Nx-2), cy0 = (uint)clamp((int)floor(y_w+crop_y_c*c), 1, (int)Ny-2);
	const uint CX = Nx-cx0, CY = Ny-cy0, CZ = Nz;
	const ulong CN = (ulong)CX*CY*CZ;
	vector<float> cacc(4ull*CN, 0.0f);
	vector<uchar> cmask(CN);
	parallel_for(CZ, [&](uint z) { for(uint y=0u; y<CY; y++) for(uint x=0u; x<CX; x++) cmask[(ulong)x+((ulong)y+(ulong)z*CY)*CX] = lbm.flags[idx(x+cx0, y+cy0, z)]&TYPE_S ? 1u : 0u; });
	{
		create_folder(out_dir+"frame.txt");
		std::ofstream f(out_dir+"frame.txt", std::ios::out);
		f << "Nx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\nchord " << c << "\nsemi_c " << semi_c << "\ntip_c " << tip_c << "\nalpha_deg " << alpha_deg << "\nhmin " << hmin
		  << "\nS_planform " << S << "\nx_qc " << x_qc << "\nx_r " << x_r << "\nz_r " << z_r << "\ny_root_wall " << y_w << "\ny_far_wall " << (float)Ny-1.5f << "\nz_floor " << 0.5f << "\nz_ceiling " << (float)Nz-1.5f
		  << "\ntip_y " << tip_y << "\ntip_constant_chord_end_y " << y_w+s0 << "\nle_x " << le_x << "\nle_z " << le_z << "\nte_x " << te_x << "\nte_z " << te_z
		  << "\nlbm_u " << lbm_u << "\nlbm_nu " << lbm_nu << "\ntau " << 3.0f*lbm_nu+0.5f << "\nre " << re << "\nsteps_per_ct " << T_ct << "\nsettle_ct " << settle_ct << "\navg_ct " << avg_ct
		  << "\navg_every " << avg_every << "\nforce_every " << force_every << "\nsolid_cells " << solid << "\nsolid_cells_tip " << solid_tip << "\nrho_ref 1";
		f << "\nstations_c"; for(uint i=0u; i<P; i++) f << " " << pxc[i];
		f << "\nplanes_x"; for(uint i=0u; i<P; i++) f << " " << pxx[i];
		f << "\ncrop_x_c " << crop_x_c << "\ncrop_y_c " << crop_y_c << "\ncrop_x0 " << cx0 << "\ncrop_y0 " << cy0 << "\ncrop_z0 0\ncrop_nx " << CX << "\ncrop_ny " << CY << "\ncrop_nz " << CZ;
		f << "\n";
	}
	const ulong T_avg0 = to_ulong(settle_ct*(float)T_ct), T = T_avg0+to_ulong(avg_ct*(float)T_ct), T_half = (T_avg0+T)/2ull;
	const ulong dT_f = max(1ull, to_ulong(force_every)), dT_a = max(1ull, to_ulong(avg_every));
	const float qa = 0.5f*lbm_u*lbm_u*S; // rho = 1
	print_info("average from step "+to_string(T_avg0)+" to "+to_string(T)+" every "+to_string(dT_a)+" steps, "+to_string(P)+" planes; setup "+to_string(seconds_since(t_start), 1u)+" s");
	std::ofstream fc(out_dir+"forces.csv", std::ios::out);
	fc << "step,ct,CL,CD,CY\n";
	auto write_planes = [&](const string& prefix) {
		for(uint i=0u; i<P; i++) {
			vector<float> m(4ull*sp);
			for(ulong j=0ull; j<4ull*sp; j++) m[j] = (float)(acc[(ulong)i*4ull*sp+j]/(double)max(1u, n_acc));
			char name[64]; snprintf(name, sizeof(name), "planes/%s_%02u.bin", prefix.c_str(), i);
			create_folder(out_dir+name);
			std::ofstream pl(out_dir+name, std::ios::out|std::ios::binary);
			write_header(pl, "CHPL1 "+to_string(Ny)+" "+to_string(Nz)+" "+to_string(pxx[i], 4u)+" "+to_string(pxc[i], 4u)+" "+to_string(n_acc)+" ux uy uz rho float32 y fastest, then solid uint8");
			pl.write((const char*)m.data(), (std::streamsize)(m.size()*sizeof(float)));
			pl.write((const char*)(mask.data()+(ulong)i*sp), (std::streamsize)sp); pl.close();
		}
	};
	lbm.run(0u, T);
	const auto t_loop = std::chrono::steady_clock::now();
	double t_io = 0.0; bool half_done = false;
	while(true) {
		const ulong now = lbm.get_t();
		if(now%dT_f==0ull) {
			const float3 F = lbm.object_force(FW);
			const float CL = F.z/qa, CD = F.x/qa, CY = F.y/qa;
			fc << now << "," << (float)now/(float)T_ct << "," << CL << "," << CD << "," << CY << "\n";
			if(!(CL==CL)||fabs(CL)>50.0f) { fc.close(); print_info("FAIL: force diverged at step "+to_string(now)); return; }
		}
		if(!half_done&&now>=T_half&&n_acc>0u) { write_planes("half"); half_done = true; }
		if(now>=T_avg0&&(now-T_avg0)%dT_a==0ull) {
			const auto t0 = std::chrono::steady_clock::now();
			lbm.u.read_from_device();
			lbm.rho.read_from_device();
			const float* ux = lbm.lbm_domain[0]->u.data(); const float* uy = ux+N; const float* uz = ux+2ull*N;
			const float* rh = lbm.lbm_domain[0]->rho.data();
			parallel_for(P, [&](uint i) {
				double* a = acc.data()+(ulong)i*4ull*sp;
				const double w1 = (double)pw[i], w0 = 1.0-w1;
				for(uint z=0u; z<Nz; z++) for(uint y=0u; y<Ny; y++) {
					const ulong n0 = idx(px[i], y, z), n1 = idx(px[i]+1u, y, z), m = (ulong)y+(ulong)z*Ny;
					a[m] += w0*ux[n0]+w1*ux[n1]; a[sp+m] += w0*uy[n0]+w1*uy[n1]; a[2ull*sp+m] += w0*uz[n0]+w1*uz[n1]; a[3ull*sp+m] += w0*rh[n0]+w1*rh[n1];
				}
			});
			parallel_for(CZ, [&](uint z) {
				for(uint y=0u; y<CY; y++) for(uint x=0u; x<CX; x++) {
					const ulong n = idx(x+cx0, y+cy0, z), m = (ulong)x+((ulong)y+(ulong)z*CY)*CX;
					cacc[m] += ux[n]; cacc[CN+m] += uy[n]; cacc[2ull*CN+m] += uz[n]; cacc[3ull*CN+m] += rh[n]-1.0f;
				}
			});
			n_acc++;
			t_io += seconds_since(t0);
		}
		if(now>=T) break;
		if(max_seconds>0.0f&&seconds_since(t_loop)>max_seconds) { fc.close(); print_info("FAIL: wall-clock limit at step "+to_string(now)); return; }
		ulong next = min(T, (now/dT_f+1ull)*dT_f);
		next = min(next, now<T_avg0 ? T_avg0 : T_avg0+((now-T_avg0)/dT_a+1ull)*dT_a);
		lbm.run(next-now, T);
	}
	fc.close();
	write_planes("mean");
	{
		const float inv = 1.0f/(float)max(1u, n_acc);
		parallel_for(CZ, [&](uint z) {
			for(ulong m=(ulong)z*CX*CY; m<(ulong)(z+1u)*CX*CY; m++) { cacc[m] *= inv; cacc[CN+m] *= inv; cacc[2ull*CN+m] *= inv; cacc[3ull*CN+m] = cacc[3ull*CN+m]*inv+1.0f; }
		});
		std::ofstream co(out_dir+"crop_mean.bin.part", std::ios::out|std::ios::binary);
		write_header(co, "CHCR1 "+to_string(CX)+" "+to_string(CY)+" "+to_string(CZ)+" "+to_string(cx0)+" "+to_string(cy0)+" 0 "+to_string(n_acc)+" ux uy uz rho float32 x fastest, then solid uint8");
		co.write((const char*)cacc.data(), (std::streamsize)(cacc.size()*sizeof(float)));
		co.write((const char*)cmask.data(), (std::streamsize)CN); co.close();
		std::rename((out_dir+"crop_mean.bin.part").c_str(), (out_dir+"crop_mean.bin").c_str());
	}
	const double wall = seconds_since(t_loop);
	print_info("TIMING "+to_string(wall, 1u)+" s, io "+to_string(t_io, 1u)+" s, "+to_string(n_acc)+" averaged fields, "+to_string((double)N*(double)T/fmax(wall-t_io, 1.0)/1E6, 0u)+" MLUPs");
	std::ofstream done(out_dir+"SOLVER_DONE", std::ios::out); done << T << " " << n_acc << " " << wall << "\n"; done.close();
	print_info("done");
}
