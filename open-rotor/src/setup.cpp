// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in November 2026. It is not the original software. Change: my own setup, a counter-rotating open rotor.
// Licence: see LICENSE.md.
#include "setup.hpp"
#define TYPE_BO_HOST ((uchar)(TYPE_S|TYPE_E))

// Open rotor noise: a GENERIC counter-rotating open rotor (12 front, 10 rear blades) on a pusher nacelle in a
// uniform stream, with a flat plate above standing in for a nearby wing or fuselage.
// Required in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, MOVING_BOUNDARIES, SUBGRID,
// AN_SPONGE via an_extra_defines; GRAPHICS and FORCE_FIELD off.
//
// Lattice: x = shaft axis, free stream +x (the aircraft flies -x); y spanwise; z up, the plate above the rotor.
// The lattice Boltzmann method is weakly compressible, so the tip speed is REDUCED (Mach about 0.25, case file): the run
// shows how the waves are made and where they go, not real noise levels.
//
// Moving geometry: each row is re-voxelised on the GPU every vox_every steps at its exact angle omega*t (rotated from the
// pristine mesh, so no rounding builds up), with the wall velocity omega x r. FluidX3D only frees a cell a moving solid
// leaves when its stored wall velocity matches the new one, so omega is constant from step 0 (impulsive start, the
// start-up pulse leaves through the sponges during the settle time). The rows carry different flag bits (front
// TYPE_S|TYPE_X, rear TYPE_S|TYPE_Y) so neither row can clear the other's cells; the nacelle and the plate are plain
// static TYPE_S. Blade roots start on the nacelle surface (r >= r_hub), the nacelle fills r < r_hub, so the rows never
// voxelise nacelle cells. The hub surface under the blades is held still (a small simplification).
//
// Outputs (out_dir): frame.txt (every parameter), monitor.txt, probes.bin (rho - 1 at the probe points every probe_every
// steps), slices/s_NNNN.bin (plane y = axis and plane z = axis: rho - 1, |grad rho|, solid mask), optional q/q_NNNN.bin
// (signed sqrt Q byte + speed byte in a box round the rotors), ORN_DONE or ORN_UNSTABLE.

// TYPE_MS (fluid next to a moving solid) is TYPE_S|TYPE_E, so a solid is tested on both boundary bits
static inline bool is_solid(const uchar f) { return (f&TYPE_BO_HOST)==TYPE_S; }
static double seconds_since(const std::chrono::steady_clock::time_point& t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }
static void write_header(std::ofstream& out, const string& text) { char h[256] = {0}; snprintf(h, sizeof(h), "%s\n", text.c_str()); out.write(h, 256); }

struct OrnCase {
	string out_dir = "orn_out/", stl_front = "", stl_rear = "", nacelle = "";
	uint Nx = 64u, Ny = 64u, Nz = 64u;
	float nu = 2E-4f, U = 0.0577f, omega1 = 0.0f, omega2 = 0.0f, cy = 32.0f, cz = 32.0f;
	float plate_x0 = 0.0f, plate_x1 = 0.0f, plate_z0 = 0.0f, plate_z1 = 0.0f;
	uint sponge_w = 0u; float sponge_s = 0.25f;
	ulong steps_settle = 0ull, steps_record = 0ull;
	uint vox_every = 1u, probe_every = 12u, mon_every = 1000u, snap_every = 0u, q_every = 0u;
	ulong q_from = 0ull, q_to = 0ull;
	uint roi[6] = { 0u, 0u, 0u, 0u, 0u, 0u };
	float q_ref = 1E-4f, speed_ref = 0.2f, umax_abort = 0.40f, max_seconds = 0.0f;
	vector<float3> probes;
};

static OrnCase read_case() {
	OrnCase c;
#pragma warning(suppress: 4996)
	const char* env = getenv("ORN_CASE");
	const string path = env!=nullptr&&string(env)!="" ? string(env) : get_exe_path()+"orn_case.txt";
	std::ifstream f(path, std::ios::in);
	if(!f.good()) { println("ORN_FAIL: cannot read case file "+path); exit(4); }
	const string cfg((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
		const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
		if(kv.size()!=2u) continue;
		const string& k = kv[0]; const string& v = kv[1];
		if(k=="out_dir") c.out_dir = v; if(k=="stl_front") c.stl_front = v; if(k=="stl_rear") c.stl_rear = v; if(k=="nacelle") c.nacelle = v;
		if(k=="Nx") c.Nx = to_uint(v); if(k=="Ny") c.Ny = to_uint(v); if(k=="Nz") c.Nz = to_uint(v);
		if(k=="nu") c.nu = to_float(v); if(k=="U") c.U = to_float(v); if(k=="omega1") c.omega1 = to_float(v); if(k=="omega2") c.omega2 = to_float(v);
		if(k=="cy") c.cy = to_float(v); if(k=="cz") c.cz = to_float(v);
		if(k=="plate_x0") c.plate_x0 = to_float(v); if(k=="plate_x1") c.plate_x1 = to_float(v);
		if(k=="plate_z0") c.plate_z0 = to_float(v); if(k=="plate_z1") c.plate_z1 = to_float(v);
		if(k=="sponge_w") c.sponge_w = to_uint(v); if(k=="sponge_s") c.sponge_s = to_float(v);
		if(k=="steps_settle") c.steps_settle = to_ulong(v); if(k=="steps_record") c.steps_record = to_ulong(v);
		if(k=="vox_every") c.vox_every = max(1u, to_uint(v)); if(k=="probe_every") c.probe_every = to_uint(v);
		if(k=="mon_every") c.mon_every = to_uint(v); if(k=="snap_every") c.snap_every = to_uint(v);
		if(k=="q_every") c.q_every = to_uint(v); if(k=="q_from") c.q_from = to_ulong(v); if(k=="q_to") c.q_to = to_ulong(v);
		if(k=="q_ref") c.q_ref = to_float(v); if(k=="speed_ref") c.speed_ref = to_float(v);
		if(k=="umax_abort") c.umax_abort = to_float(v); if(k=="max_seconds") c.max_seconds = to_float(v);
		if(k=="roi") { const vector<string> r = split_regex(v, "\\s*\\|\\s*"); if(r.size()==6u) for(int i=0; i<6; i++) c.roi[i] = to_uint(r[i]); }
		if(k=="probe") { const vector<string> r = split_regex(v, "\\s*\\|\\s*"); if(r.size()==3u) c.probes.push_back(float3(to_float(r[0]), to_float(r[1]), to_float(r[2]))); }
	}
	if(c.out_dir.back()!='/'&&c.out_dir.back()!='\\') c.out_dir += "/";
	return c;
}

// nacelle radius r(x) from the profile table (x r per line, x increasing); 0 outside the table
static vector<float> prof_x, prof_r;
static bool read_profile(const string& path) {
	std::ifstream f(path, std::ios::in);
	if(!f.good()) return false;
	float x, r;
	while(f >> x >> r) { prof_x.push_back(x); prof_r.push_back(r); }
	return prof_x.size()>=2u;
}
static float nacelle_r(const float x) {
	if(x<prof_x.front()||x>prof_x.back()) return 0.0f;
	uint i = 0u; while(i+2u<(uint)prof_x.size()&&prof_x[i+1u]<x) i++;
	const float u = (x-prof_x[i])/fmax(prof_x[i+1u]-prof_x[i], 1E-6f);
	return prof_r[i]+u*(prof_r[i+1u]-prof_r[i]);
}

struct Row { Mesh* pristine = nullptr; Mesh* work = nullptr; float omega = 0.0f; uchar flag = 0u; };
static void place_row(Row& r, const float3& c, const float theta) { // rotate the pristine mesh about the x axis through c by theta
	const float cs = cos(theta), sn = sin(theta);
	for(uint i=0u; i<r.pristine->triangle_number; i++) {
		const float3* src[3] = { &r.pristine->p0[i], &r.pristine->p1[i], &r.pristine->p2[i] };
		float3* dst[3] = { &r.work->p0[i], &r.work->p1[i], &r.work->p2[i] };
		for(int k=0; k<3; k++) {
			const float y = src[k]->y-c.y, z = src[k]->z-c.z;
			*dst[k] = float3(src[k]->x, c.y+cs*y-sn*z, c.z+sn*y+cs*z);
		}
	}
	r.work->find_bounds();
}
static Mesh* copy_mesh(const Mesh* m) {
	Mesh* o = new Mesh(m->triangle_number, m->center);
	for(uint i=0u; i<m->triangle_number; i++) { o->p0[i] = m->p0[i]; o->p1[i] = m->p1[i]; o->p2[i] = m->p2[i]; }
	o->find_bounds();
	return o;
}

void main_setup() { // required in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, MOVING_BOUNDARIES, SUBGRID; GRAPHICS off
	const auto t_start = std::chrono::steady_clock::now();
	OrnCase c = read_case();
	create_folder(c.out_dir+"frame.txt");
	if(!read_profile(c.nacelle)) { println("ORN_FAIL: cannot read nacelle profile "+c.nacelle); exit(4); }
	const ulong cells = (ulong)c.Nx*(ulong)c.Ny*(ulong)c.Nz;
	if(cells*38ull/1048576ull>2030ull) { println("ORN_FAIL: "+to_string(cells)+" cells need more than 2030 MB in one buffer"); exit(7); }
	if(c.sponge_w>0u) { // sponge defines go into the OpenCL source before the LBM object compiles its kernels
		an_extra_defines = "\n	#define AN_SPONGE"
			"\n	#define def_sp_w "+to_string((float)c.sponge_w, 1u)+"f"
			"\n	#define def_sp_s "+to_string(c.sponge_s, 5u)+"f"
			"\n	#define def_sp_mask 63u"
			"\n	#define def_sp_ux "+to_string(c.U, 6u)+"f"
			"\n	#define def_sp_uy 0.0f"
			"\n	#define def_sp_uz 0.0f";
	}
	LBM lbm(c.Nx, c.Ny, c.Nz, c.nu);
	const uint Nx = lbm.get_Nx(), Ny = lbm.get_Ny(), Nz = lbm.get_Nz(); const ulong N = lbm.get_N();
	const float3 axis_c = float3(0.0f, c.cy, c.cz);

	// ---------------------------------------------------------------- the two rows, voxelised on the device first
	Row rows[2];
	const string stl[2] = { c.stl_front, c.stl_rear };
	const float om[2] = { c.omega1, c.omega2 };
	const uchar fl[2] = { (uchar)(TYPE_S|TYPE_X), (uchar)(TYPE_S|TYPE_Y) };
	for(int k=0; k<2; k++) {
		rows[k].pristine = read_stl(stl[k]); // lattice coordinates, no rescale
		rows[k].work = copy_mesh(rows[k].pristine);
		rows[k].omega = om[k]; rows[k].flag = fl[k];
		place_row(rows[k], axis_c, 0.0f);
		lbm.voxelize_mesh_on_device(rows[k].work, rows[k].flag, axis_c, float3(0.0f), float3(rows[k].omega, 0.0f, 0.0f));
	}
	// ---------------------------------------------------------------- the rest on the host
	ulong n_row[2] = { 0ull, 0ull }, n_nac = 0ull, n_plate = 0ull;
	for(ulong n=0ull; n<N; n++) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		const uchar f = lbm.flags[n];
		if(f==fl[0]) { n_row[0]++; continue; }
		if(f==fl[1]) { n_row[1]++; continue; }
		lbm.flags[n] = 0u; lbm.rho[n] = 1.0f; lbm.u.x[n] = c.U; lbm.u.y[n] = 0.0f; lbm.u.z[n] = 0.0f;
		const float dy = (float)y-c.cy, dz = (float)z-c.cz;
		if(sqrt(dy*dy+dz*dz)<nacelle_r((float)x)) { lbm.flags[n] = TYPE_S; lbm.u.x[n] = 0.0f; n_nac++; continue; }
		if((float)x>=c.plate_x0&&(float)x<=c.plate_x1&&(float)z>=c.plate_z0&&(float)z<c.plate_z1) { lbm.flags[n] = TYPE_S; lbm.u.x[n] = 0.0f; n_plate++; continue; }
		if(x==0u||x==Nx-1u||y==0u||y==Ny-1u||z==0u||z==Nz-1u) lbm.flags[n] = TYPE_E;
	}
	const float tip1 = fabs(c.omega1)*(rows[0].pristine->pmax.z-c.cz), tip2 = fabs(c.omega2)*(rows[1].pristine->pmax.z-c.cz);
	const ulong T_rev = to_ulong(2.0f*pif/fabs(c.omega1));
	const ulong T = c.steps_settle+c.steps_record;
	println("ORN_INFO grid "+to_string(Nx)+"x"+to_string(Ny)+"x"+to_string(Nz)+" = "+to_string((double)N/1E6, 2u)+" M cells ("+to_string(N*38ull/1048576ull)+" MB per DDF buffer), front cells "+to_string(n_row[0])
	        +", rear cells "+to_string(n_row[1])+", nacelle "+to_string(n_nac)+", plate "+to_string(n_plate)+"; tip speed "+to_string(tip1, 4u)+" / "+to_string(tip2, 4u)+" (Mach "+to_string(tip1*sqrt(3.0f), 3u)+" / "+to_string(tip2*sqrt(3.0f), 3u)
	        +"), stream "+to_string(c.U, 4u)+" (Mach "+to_string(c.U*sqrt(3.0f), 3u)+"), one revolution "+to_string(T_rev)+" steps, run "+to_string(T)+" steps; setup "+to_string(seconds_since(t_start), 1u)+" s");
	if(n_row[0]==0ull||n_row[1]==0ull||n_nac==0ull) { println("ORN_FAIL: empty geometry"); exit(5); }
	{
		std::ofstream fr(c.out_dir+"frame.txt", std::ios::out);
		fr << "Nx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\nnu " << c.nu << "\nU " << c.U << "\nomega1 " << c.omega1 << "\nomega2 " << c.omega2 << "\ncy " << c.cy << "\ncz " << c.cz
		   << "\ntip1 " << tip1 << "\ntip2 " << tip2 << "\nsteps_per_rev " << T_rev << "\nsteps_settle " << c.steps_settle << "\nsteps_record " << c.steps_record
		   << "\nvox_every " << c.vox_every << "\nprobe_every " << c.probe_every << "\nsnap_every " << c.snap_every << "\nq_every " << c.q_every << "\nq_from " << c.q_from << "\nq_to " << c.q_to
		   << "\nq_ref " << c.q_ref << "\nspeed_ref " << c.speed_ref << "\nroi " << c.roi[0] << " " << c.roi[1] << " " << c.roi[2] << " " << c.roi[3] << " " << c.roi[4] << " " << c.roi[5]
		   << "\nplate " << c.plate_x0 << " " << c.plate_x1 << " " << c.plate_z0 << " " << c.plate_z1 << "\nsponge_w " << c.sponge_w << "\nsponge_s " << c.sponge_s
		   << "\nfront_cells0 " << n_row[0] << "\nrear_cells0 " << n_row[1] << "\nnacelle_cells " << n_nac << "\nplate_cells " << n_plate << "\nprobes " << c.probes.size() << "\n";
		for(const float3& p : c.probes) fr << "probe " << p.x << " " << p.y << " " << p.z << "\n";
#ifdef FP16C
		fr << "storage FP16C\n";
#else
		fr << "storage FP32\n";
#endif
	}

	// ---------------------------------------------------------------- outputs
	std::ofstream mon(c.out_dir+"monitor.txt", std::ios::out);
	std::ofstream pr(c.out_dir+"probes.bin", std::ios::out|std::ios::binary);
	write_header(pr, "ORPR1 "+to_string((uint)c.probes.size())+" "+to_string(c.probe_every)+" float32: t then rho-1 at each probe");
	vector<ulong> probe_n;
	for(const float3& p : c.probes) probe_n.push_back((ulong)clamp((int)lrintf(p.x), 0, (int)Nx-1)+((ulong)clamp((int)lrintf(p.y), 0, (int)Ny-1)+(ulong)clamp((int)lrintf(p.z), 0, (int)Nz-1)*(ulong)Ny)*(ulong)Nx);
	const uint ys = (uint)lrintf(c.cy), zs = (uint)lrintf(c.cz);
	auto idx = [&](const uint x, const uint y, const uint z) { return (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx; };
	auto theta_of = [&](const int k, const ulong t) { return rows[k].omega*(float)t; };

	auto write_slice = [&](const uint k) {
		lbm.rho.read_from_device(); // updates the fields first
		lbm.flags.read_from_device();
		const ulong t = lbm.get_t();
		char name[64]; snprintf(name, sizeof(name), "slices/s_%04u.bin", k);
		create_folder(c.out_dir+name);
		std::ofstream o(c.out_dir+name+string(".part"), std::ios::out|std::ios::binary);
		write_header(o, "ORSL1 "+to_string(Nx)+" "+to_string(Ny)+" "+to_string(Nz)+" "+to_string(t)+" "+to_string(theta_of(0, t), 6u)+" "+to_string(theta_of(1, t), 6u)+" xz@y="+to_string(ys)+" xy@z="+to_string(zs));
		for(int plane=0; plane<2; plane++) { // 0: x-z plane through the axis (y = ys), 1: x-y plane through the axis (z = zs)
			const uint NB = plane==0 ? Nz : Ny;
			vector<float> rp((ulong)Nx*NB, 0.0f), gm((ulong)Nx*NB, 0.0f); vector<uchar> sm((ulong)Nx*NB, 0u);
			parallel_for(NB, [&](uint b) {
				for(uint x=0u; x<Nx; x++) {
					const uint y = plane==0 ? ys : b, z = plane==0 ? b : zs;
					const ulong n = idx(x, y, z), m = (ulong)x+(ulong)b*Nx;
					const uchar f = lbm.flags[n];
					sm[m] = is_solid(f) ? (f&TYPE_X ? 2u : f&TYPE_Y ? 3u : 1u) : 0u;
					rp[m] = is_solid(f) ? 0.0f : lbm.rho[n]-1.0f;
					if(is_solid(f)||x==0u||y==0u||z==0u||x==Nx-1u||y==Ny-1u||z==Nz-1u) continue;
					auto rv = [&](const ulong a, const ulong b2) { // central difference, one-sided next to a solid
						const bool sa = is_solid(lbm.flags[a]), sb = is_solid(lbm.flags[b2]);
						if(sa&&sb) return 0.0f;
						if(sa) return lbm.rho[b2]-lbm.rho[n];
						if(sb) return lbm.rho[n]-lbm.rho[a];
						return 0.5f*(lbm.rho[b2]-lbm.rho[a]);
					};
					const float gx = rv(idx(x-1u, y, z), idx(x+1u, y, z)), gy = rv(idx(x, y-1u, z), idx(x, y+1u, z)), gz = rv(idx(x, y, z-1u), idx(x, y, z+1u));
					gm[m] = sqrt(gx*gx+gy*gy+gz*gz);
				}
			});
			o.write((const char*)rp.data(), (std::streamsize)(rp.size()*sizeof(float)));
			o.write((const char*)gm.data(), (std::streamsize)(gm.size()*sizeof(float)));
			o.write((const char*)sm.data(), (std::streamsize)sm.size());
		}
		o.close(); std::rename((c.out_dir+name+string(".part")).c_str(), (c.out_dir+name).c_str());
	};
	auto write_q = [&](const uint k) {
		lbm.u.read_from_device();
		lbm.flags.read_from_device();
		const uint x0 = c.roi[0], x1 = min(c.roi[1], Nx-1u), y0 = max(c.roi[2], 1u), y1 = min(c.roi[3], Ny-1u), z0 = max(c.roi[4], 1u), z1 = min(c.roi[5], Nz-1u);
		const uint nx = x1-max(x0, 1u), ny = y1-y0, nz = z1-z0; const uint xa = max(x0, 1u);
		const ulong M = (ulong)nx*ny*nz;
		vector<uchar> q8(M), s8(M);
		const float* ux = lbm.lbm_domain[0]->u.data(); const float* uy = ux+N; const float* uz = ux+2ull*N;
		parallel_for(nz, [&](uint kz) {
			const uint z = z0+kz;
			for(uint y=y0; y<y1; y++) for(uint x=xa; x<x1; x++) {
				const ulong n = idx(x, y, z), m = (ulong)(x-xa)+((ulong)(y-y0)+(ulong)kz*ny)*nx;
				if(is_solid(lbm.flags[n])) { q8[m] = 0u; s8[m] = 0u; continue; }
				s8[m] = (uchar)clamp((int)lrintf(sqrt(ux[n]*ux[n]+uy[n]*uy[n]+uz[n]*uz[n])/c.speed_ref*255.0f), 0, 255);
				const ulong xp=idx(x+1u,y,z), xm=idx(x-1u,y,z), yp=idx(x,y+1u,z), ym=idx(x,y-1u,z), zp=idx(x,y,z+1u), zm=idx(x,y,z-1u);
				const float dxx=0.5f*(ux[xp]-ux[xm]), dxy=0.5f*(ux[yp]-ux[ym]), dxz=0.5f*(ux[zp]-ux[zm]);
				const float dyx=0.5f*(uy[xp]-uy[xm]), dyy=0.5f*(uy[yp]-uy[ym]), dyz=0.5f*(uy[zp]-uy[zm]);
				const float dzx=0.5f*(uz[xp]-uz[xm]), dzy=0.5f*(uz[yp]-uz[ym]), dzz=0.5f*(uz[zp]-uz[zm]);
				const float om2 = sq(dzy-dyz)+sq(dxz-dzx)+sq(dyx-dxy);
				const float ss = sq(dxx)+sq(dyy)+sq(dzz)+0.5f*(sq(dxy+dyx)+sq(dxz+dzx)+sq(dyz+dzy));
				const float Q = 0.25f*om2-0.5f*ss;
				const float qn = sqrt(fabs(Q)/c.q_ref);
				q8[m] = (uchar)clamp((int)lrintf(128.0f+127.0f*(Q>=0.0f ? qn : -qn)), 1, 255);
			}
		});
		const ulong t = lbm.get_t();
		char name[64]; snprintf(name, sizeof(name), "q/q_%04u.bin", k);
		create_folder(c.out_dir+name);
		std::ofstream o(c.out_dir+name+string(".part"), std::ios::out|std::ios::binary);
		write_header(o, "ORQS1 "+to_string(nx)+" "+to_string(ny)+" "+to_string(nz)+" "+to_string(xa)+" "+to_string(y0)+" "+to_string(z0)+" "+to_string(t)+" "+to_string(theta_of(0, t), 6u)+" "+to_string(theta_of(1, t), 6u)
		             +" "+to_string(c.q_ref, 9u)+" "+to_string(c.speed_ref, 6u)+" sqrtQ");
		o.write((const char*)q8.data(), (std::streamsize)M); o.write((const char*)s8.data(), (std::streamsize)M);
		o.close(); std::rename((c.out_dir+name+string(".part")).c_str(), (c.out_dir+name).c_str());
	};
	auto monitor = [&](bool& bad) {
		lbm.u.read_from_device(); lbm.rho.read_from_device(); lbm.flags.read_from_device();
		float umax = 0.0f, rmin = 1E9f, rmax = -1E9f; ulong nnan = 0ull, nx = 0ull, ny = 0ull;
		for(ulong n=0ull; n<N; n++) {
			const uchar f = lbm.flags[n];
			if(f==fl[0]) { nx++; continue; }
			if(f==fl[1]) { ny++; continue; }
			if(is_solid(f)||(f&TYPE_BO_HOST)==TYPE_E) continue;
			const float ux = lbm.u.x[n], uy = lbm.u.y[n], uz = lbm.u.z[n], r = lbm.rho[n];
			if(!(ux==ux&&uy==uy&&uz==uz&&r==r)) { nnan++; continue; }
			umax = fmax(umax, sqrt(ux*ux+uy*uy+uz*uz)); rmin = fmin(rmin, r); rmax = fmax(rmax, r);
		}
		const string s = "ORN_MON t "+to_string(lbm.get_t())+" umax "+to_string(umax, 5u)+" rho "+to_string(rmin, 5u)+" "+to_string(rmax, 5u)+" nan "+to_string(nnan)+" front_cells "+to_string(nx)+" rear_cells "+to_string(ny);
		println(s); mon << s << "\n"; mon.flush();
		if(nnan>0ull||umax>c.umax_abort) bad = true;
	};

	// ---------------------------------------------------------------- time loop
	lbm.run(0u, T);
	const auto t_loop = std::chrono::steady_clock::now();
	double t_vox = 0.0, t_out = 0.0;
	uint k_snap = 0u, k_q = 0u; ulong n_probe = 0ull;
	bool bad = false;
	vector<float> prec(1u+c.probes.size());
	while(lbm.get_t()<T&&!bad) {
		const ulong t = lbm.get_t();
		const auto to = std::chrono::steady_clock::now();
		if(c.mon_every>0u&&t%c.mon_every==0ull&&t>0ull) monitor(bad);
		if(c.probe_every>0u&&t>=c.steps_settle&&(t-c.steps_settle)%c.probe_every==0ull&&!c.probes.empty()) {
			lbm.update_fields();
			prec[0] = (float)t;
			for(uint i=0u; i<(uint)probe_n.size(); i++) {
				lbm.lbm_domain[0]->rho.read_from_device(probe_n[i], 1ull);
				prec[1u+i] = lbm.lbm_domain[0]->rho[probe_n[i]]-1.0f;
			}
			pr.write((const char*)prec.data(), (std::streamsize)(prec.size()*sizeof(float)));
			n_probe++;
		}
		if(c.snap_every>0u&&t>=c.steps_settle&&(t-c.steps_settle)%c.snap_every==0ull) write_slice(k_snap++);
		if(c.q_every>0u&&t>=c.q_from&&t<=c.q_to&&(t-c.q_from)%c.q_every==0ull) write_q(k_q++);
		t_out += seconds_since(to);
		if(bad) break;
		if(t%c.vox_every==0ull) {
			const auto tv = std::chrono::steady_clock::now();
			for(int k=0; k<2; k++) {
				place_row(rows[k], axis_c, theta_of(k, t));
				lbm.voxelize_mesh_on_device(rows[k].work, rows[k].flag, axis_c, float3(0.0f), float3(rows[k].omega, 0.0f, 0.0f));
			}
			t_vox += seconds_since(tv);
		}
		lbm.run(1u, T);
		if(c.max_seconds>0.0f&&seconds_since(t_loop)>c.max_seconds) { println("ORN_FAIL: wall-clock limit at step "+to_string(lbm.get_t())); bad = true; }
	}
	if(!bad) monitor(bad);
	pr.close();
	const double wall = seconds_since(t_loop);
	const ulong steps_done = lbm.get_t();
	const string tim = "ORN_TIMING "+to_string(wall, 1u)+" s total, revoxelising "+to_string(t_vox, 1u)+" s, output "+to_string(t_out, 1u)+" s, "+to_string(steps_done)+" steps, "+to_string(k_snap)+" slices, "+to_string(k_q)+" Q volumes, "
	                   +to_string(n_probe)+" probe records, "+to_string((double)N*(double)steps_done/fmax(wall-t_out, 1E-3)/1E6, 0u)+" MLUPs net (with revoxelising)";
	println(tim); mon << tim << "\n"; mon.close();
	{ std::ofstream fr(c.out_dir+"frame.txt", std::ios::out|std::ios::app); fr << "steps_done " << steps_done << "\nwall_s " << wall << "\nvox_s " << t_vox << "\nout_s " << t_out << "\nslices " << k_snap << "\nq_volumes " << k_q << "\nprobe_records " << n_probe << "\n"; }
	if(bad) { std::ofstream(c.out_dir+"ORN_UNSTABLE") << steps_done << "\n"; println("ORN_UNSTABLE"); }
	else { std::ofstream(c.out_dir+"ORN_DONE") << steps_done << "\n"; println("ORN_DONE"); }
	for(int k=0; k<2; k++) { delete rows[k].pristine; delete rows[k].work; }
}
