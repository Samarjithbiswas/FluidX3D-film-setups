// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in December 2026. It is not the original software. Change: my own setup, air behind a landing gear, in blocks with restart files.
// Licence: see LICENSE.md.
#include "setup.hpp"

// Airframe noise of landing gear and wing: device chosen by name (AN_REQUIRE_DEVICE), AN_SPONGE absorbing layer, GRAPHICS off.
// Required extensions in defines.hpp: EQUILIBRIUM_BOUNDARIES, SUBGRID; FP16C or FP32 storage (two executables).
//
// Everything comes from the case file named by the environment variable AN_CASE (key = value lines). Lattice frame:
// x is the free-stream direction, y is up, z is span (or lateral), so a z = const plane is contiguous in memory and
// can be read on its own. Modes:
//   bench   empty periodic box, report MLUPs
//   pulse   acoustic pulse (plane or sphere) in a uniform stream, to measure what the sponge reflects
//   run     bodies from STL parts (already in lattice cells) and/or a z-extruded cylinder; settle, then record a rho
//           plane every rec_every steps, u in a region-of-interest box on the display frames, and a stability monitor
// Outputs go to out_dir: info.txt (grid, units, timing), plane.f32 (rho-1 per recorded frame, float32, plane-major),
// roi/u_####.bin (int16 u*1e5, 3 components), monitor.txt, and AN_DONE / AN_UNSTABLE markers.

// Restart file = rho and u of every cell (float32), written at the end of a block and every state_every steps; the restart starts from the local
// equilibrium of that field, so only the small non-equilibrium part is lost (checked in cases/t_a against t_b). Two files are kept in turn.
static void st_write(const string& p, LBM& lbm, const ulong now, const ulong extra) {
	lbm.rho.read_from_device(); lbm.u.read_from_device();
	const ulong N = lbm.get_N(); std::ofstream o(p+".part", std::ios::out|std::ios::binary); ulong h[4] = { 0x36455441545334ull, now, N, extra }; o.write((const char*)h, sizeof(h));
	vector<float> b(1u<<20); for(int k=0; k<4; k++) for(ulong i=0ull; i<N; i+=b.size()) { const ulong m = min((ulong)b.size(), N-i); for(ulong j=0ull; j<m; j++) b[j] = k==0 ? lbm.rho[i+j] : k==1 ? lbm.u.x[i+j] : k==2 ? lbm.u.y[i+j] : lbm.u.z[i+j]; o.write((const char*)b.data(), (std::streamsize)(m*sizeof(float))); }
	const bool ok = o.good(); o.close(); if(ok) { std::remove(p.c_str()); std::rename((p+".part").c_str(), p.c_str()); println("STATE "+p+" step "+to_string(now)); } else println("FAIL: state not written");
}
static bool st_head(const string& p, const ulong N, ulong& now, ulong& extra) { std::ifstream f(p, std::ios::in|std::ios::binary); ulong h[4] = {0}; f.read((char*)h, sizeof(h)); if(!f.good()||h[0]!=0x36455441545334ull||h[2]!=N) return false; now = h[1]; extra = h[3]; return true; }
static void st_read(const string& p, LBM& lbm) {
	const ulong N = lbm.get_N(); std::ifstream f(p, std::ios::in|std::ios::binary); f.seekg(32); vector<float> b(1u<<20);
	for(int k=0; k<4; k++) for(ulong i=0ull; i<N; i+=b.size()) { const ulong m = min((ulong)b.size(), N-i); f.read((char*)b.data(), (std::streamsize)(m*sizeof(float))); for(ulong j=0ull; j<m; j++) { if(k==0) lbm.rho[i+j] = b[j]; else if(k==1) lbm.u.x[i+j] = b[j]; else if(k==2) lbm.u.y[i+j] = b[j]; else lbm.u.z[i+j] = b[j]; } }
	if(!f.good()) { println("FAIL: restart file too short"); exit(6); }
}
static string st_latest(const string& dir, const ulong N, ulong& now, ulong& extra) { string best = ""; now = 0ull; for(int k=0; k<2; k++) { const string p = dir+"state_"+to_string((uint)k)+".bin"; ulong t = 0ull, e = 0ull; if(st_head(p, N, t, e)&&t>now) { now = t; extra = e; best = p; } } return best; }
static void vel_write(const string& path, LBM& lbm, const uint* r, const ulong now) { // int16, u*1e5, three components, x fastest; the caller has read u from the device
	const uint Nx = lbm.get_Nx(), Ny = lbm.get_Ny(); const ulong M = (ulong)(r[1]-r[0])*(ulong)(r[3]-r[2])*(ulong)(r[5]-r[4]); vector<short> b(3ull*M); const ulong wx = r[1]-r[0], wy = r[3]-r[2];
	parallel_for(r[5]-r[4], [&](uint kz) { for(uint y=r[2]; y<r[3]; y++) for(uint x=r[0]; x<r[1]; x++) { const ulong n = (ulong)x+((ulong)y+(ulong)(kz+r[4])*(ulong)Ny)*(ulong)Nx, m = (ulong)(x-r[0])+((ulong)(y-r[2])+(ulong)kz*wy)*wx;
		b[m] = (short)clamp((int)lrintf(lbm.u.x[n]*1E5f), -32767, 32767); b[M+m] = (short)clamp((int)lrintf(lbm.u.y[n]*1E5f), -32767, 32767); b[2ull*M+m] = (short)clamp((int)lrintf(lbm.u.z[n]*1E5f), -32767, 32767); } });
	create_folder(path); std::ofstream o(path+".part", std::ios::out|std::ios::binary); char h[128] = {0}; snprintf(h, sizeof(h), "VEL1 %u %u %u %u %u %u %llu\n", r[0], r[1], r[2], r[3], r[4], r[5], (unsigned long long)now); o.write(h, 128); o.write((const char*)b.data(), (std::streamsize)(3ull*M*sizeof(short))); o.close(); std::remove(path.c_str()); std::rename((path+".part").c_str(), path.c_str());
}

static double seconds_since(const std::chrono::steady_clock::time_point& t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }

struct AnCase {
	string mode = "run", out_dir = "an_out/";
	uint Nx = 64u, Ny = 64u, Nz = 64u;
	float lbm_u = 0.1f, nu = 0.0004f/3.0f;
	ulong steps = 1000ull, settle = 0ull;
	uint sponge_w = 0u, sponge_mask = 0u, eq_mask = 63u; float sponge_s = 0.25f;
	string pulse_kind = "sphere"; float pulse_amp = 0.001f, pulse_sigma = 4.0f, px = -1.0f, py = -1.0f, pz = -1.0f;
	uint rec_every = 4u, rec_frames = 0u, plane_z = 0u, disp0 = 0u, disp1 = 0u, mon_every = 500u;
	uint roi[6] = { 0u, 0u, 0u, 0u, 0u, 0u };
	float cyl_x = -1.0f, cyl_y = -1.0f, cyl_r = 0.0f;
	float umax_abort = 0.45f;
	string mask2d = ""; uint Dz = 1u, vel_every = 24u, vel_steps = 0u, state_every = 6000u; float block_seconds = 780.0f;
	float kick = 0.0f;
	int solid_zmin = -1, solid_zmax = 1<<30, solid_ymax = 1<<30; // solid outside these planes is cleared: bodies end in flat caps clear of the sponge
	vector<string> part_file; vector<int> part_group;
};

static AnCase read_case() {
	AnCase c;
#pragma warning(suppress: 4996)
	const char* path = getenv("AN_CASE");
	if(path==nullptr) { println("AN_FAIL: AN_CASE not set"); exit(4); }
	std::ifstream f(path, std::ios::in);
	if(!f.is_open()) { println("AN_FAIL: cannot open "+string(path)); exit(4); }
	const string cfg((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
		const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
		if(kv.size()!=2u) continue;
		const string& k = kv[0]; const string& v = kv[1];
		if(k=="mode") c.mode = v; if(k=="out_dir") c.out_dir = v;
		if(k=="Nx") c.Nx = to_uint(v); if(k=="Ny") c.Ny = to_uint(v); if(k=="Nz") c.Nz = to_uint(v);
		if(k=="lbm_u") c.lbm_u = to_float(v); if(k=="nu") c.nu = to_float(v);
		if(k=="steps") c.steps = to_ulong(v); if(k=="settle") c.settle = to_ulong(v);
		if(k=="sponge_w") c.sponge_w = to_uint(v); if(k=="sponge_s") c.sponge_s = to_float(v);
		if(k=="sponge_mask") c.sponge_mask = to_uint(v); if(k=="eq_mask") c.eq_mask = to_uint(v);
		if(k=="pulse_kind") c.pulse_kind = v; if(k=="pulse_amp") c.pulse_amp = to_float(v); if(k=="pulse_sigma") c.pulse_sigma = to_float(v);
		if(k=="px") c.px = to_float(v); if(k=="py") c.py = to_float(v); if(k=="pz") c.pz = to_float(v);
		if(k=="rec_every") c.rec_every = to_uint(v); if(k=="rec_frames") c.rec_frames = to_uint(v); if(k=="plane_z") c.plane_z = to_uint(v);
		if(k=="disp0") c.disp0 = to_uint(v); if(k=="disp1") c.disp1 = to_uint(v); if(k=="mon_every") c.mon_every = to_uint(v);
		if(k=="umax_abort") c.umax_abort = to_float(v);
		if(k=="mask2d") c.mask2d = v; if(k=="Dz") c.Dz = to_uint(v); if(k=="vel_every") c.vel_every = to_uint(v); if(k=="vel_steps") c.vel_steps = to_uint(v); if(k=="state_every") c.state_every = to_uint(v); if(k=="block_seconds") c.block_seconds = to_float(v);
		if(k=="kick") c.kick = to_float(v);
		if(k=="solid_zmin") c.solid_zmin = to_int(v); if(k=="solid_zmax") c.solid_zmax = to_int(v); if(k=="solid_ymax") c.solid_ymax = to_int(v);
		if(k=="cyl_x") c.cyl_x = to_float(v); if(k=="cyl_y") c.cyl_y = to_float(v); if(k=="cyl_r") c.cyl_r = to_float(v);
		if(k=="roi") { const vector<string> r = split_regex(v, "\\s*\\|\\s*"); if(r.size()==6u) for(int i=0; i<6; i++) c.roi[i] = to_uint(r[i]); }
		if(k=="part") { const vector<string> p = split_regex(v, "\\s*\\|\\s*"); if(p.size()==2u) { c.part_file.push_back(p[0]); c.part_group.push_back(to_int(p[1])); } }
	}
	if(c.out_dir.back()!='/'&&c.out_dir.back()!='\\') c.out_dir += "/";
	return c;
}

static void monitor(LBM& lbm, std::ofstream& mon, bool& bad, const float umax_abort) {
	lbm.u.read_from_device(); lbm.rho.read_from_device();
	float umax = 0.0f, rmin = 1E9f, rmax = -1E9f; ulong nnan = 0ull;
	for(ulong n=0ull; n<lbm.get_N(); n++) {
		if(lbm.flags[n]&(TYPE_S|TYPE_E)) continue;
		const float ux = lbm.u.x[n], uy = lbm.u.y[n], uz = lbm.u.z[n], r = lbm.rho[n];
		if(!(ux==ux&&uy==uy&&uz==uz&&r==r)) { nnan++; continue; }
		umax = fmax(umax, sqrt(ux*ux+uy*uy+uz*uz)); rmin = fmin(rmin, r); rmax = fmax(rmax, r);
	}
	const string s = "AN_MON t "+to_string(lbm.get_t())+" umax "+to_string(umax, 5u)+" rho "+to_string(rmin, 5u)+" "+to_string(rmax, 5u)+" nan "+to_string(nnan);
	println(s); mon << s << "\n"; mon.flush();
	if(nnan>0ull||umax>umax_abort) bad = true;
}

void main_setup() {
	const auto t0 = std::chrono::steady_clock::now();
	AnCase c = read_case();
	create_folder(c.out_dir+"x.txt");
	// sponge defines go into the OpenCL source before the LBM object compiles its kernels
	if(c.sponge_w>0u) {
		an_extra_defines = "\n	#define AN_SPONGE"
			"\n	#define def_sp_w "+to_string((float)c.sponge_w, 1u)+"f"
			"\n	#define def_sp_s "+to_string(c.sponge_s, 5u)+"f"
			"\n	#define def_sp_mask "+to_string(c.sponge_mask)+"u"
			"\n	#define def_sp_ux "+to_string(c.lbm_u, 6u)+"f"
			"\n	#define def_sp_uy 0.0f"
			"\n	#define def_sp_uz 0.0f";
	}
	if(c.sponge_w>0u) an_extra_defines += "\n	#define def_gNz "+to_string(c.Nz)+"u";
	LBM lbm(c.Nx, c.Ny, c.Nz, 1u, 1u, c.Dz, c.nu);
	const uint Nx = lbm.get_Nx(), Ny = lbm.get_Ny(), Nz = lbm.get_Nz(); const ulong N = lbm.get_N();
	std::ofstream info(c.out_dir+"info.txt", std::ios::out);
	info << "mode " << c.mode << "\nNx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\nlbm_u " << c.lbm_u << "\nnu " << c.nu << "\ntau " << 3.0f*c.nu+0.5f
	     << "\nsponge_w " << c.sponge_w << "\nsponge_s " << c.sponge_s << "\nsponge_mask " << c.sponge_mask << "\neq_mask " << c.eq_mask
	     << "\nrec_every " << c.rec_every << "\nplane_z " << c.plane_z << "\n";
#ifdef FP16C
	info << "storage FP16C\n";
#else
	info << "storage FP32\n";
#endif

	// ------------------------------------------------------------------ geometry and initial state
	const uchar groups_flag[4] = { TYPE_S, (uchar)(TYPE_S|TYPE_X), (uchar)(TYPE_S|TYPE_Y), (uchar)(TYPE_S|TYPE_X|TYPE_Y) };
	if(c.mode=="run") {
		const int order[4] = { 3, 0, 1, 2 }; // as in the setup in crm-film-shots: parts of different groups union instead of erasing each other
		for(int k=0; k<4; k++) for(uint i=0u; i<(uint)c.part_file.size(); i++) if(clamp(c.part_group[i], 0, 3)==order[k]) {
			Mesh* m = read_stl(c.part_file[i], 1.0f, float3x3(1.0f), float3(0.0f));
			lbm.voxelize_mesh_on_device(m, groups_flag[order[k]]);
			delete m;
		}
	}
	vector<uchar> m2;
	if(c.mask2d!="") { // z-extruded 2-D body: uint8 Nx*Ny, x fastest, 1 = solid
		std::ifstream mf(c.mask2d, std::ios::in|std::ios::binary);
		m2.resize((ulong)Nx*(ulong)Ny);
		mf.read((char*)m2.data(), (std::streamsize)m2.size());
		if(!mf) { println("AN_FAIL: mask2d missing or too short: "+c.mask2d); exit(4); }
	}
	ulong solid = 0ull;
	const float cx = c.px>=0.0f ? c.px : 0.5f*(float)(Nx-1u), cy = c.py>=0.0f ? c.py : 0.5f*(float)(Ny-1u), cz = c.pz>=0.0f ? c.pz : 0.5f*(float)(Nz-1u);
	for(ulong n=0ull; n<N; n++) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		if(lbm.flags[n]&TYPE_S) lbm.flags[n] = TYPE_S;
		if((lbm.flags[n]&TYPE_S)&&((int)z<c.solid_zmin||(int)z>c.solid_zmax||(int)y>c.solid_ymax)) lbm.flags[n] = 0u;
		if(c.cyl_r>0.0f&&sq((float)x-c.cyl_x)+sq((float)y-c.cyl_y)<=sq(c.cyl_r)) lbm.flags[n] = TYPE_S;
		if(!m2.empty()&&m2[(ulong)x+(ulong)y*(ulong)Nx]) lbm.flags[n] = TYPE_S;
		if(lbm.flags[n]&TYPE_S) { solid++; continue; }
		lbm.u.x[n] = c.lbm_u;
		if(c.kick!=0.0f&&c.cyl_r>0.0f&&(float)x>c.cyl_x+c.cyl_r&&(float)x<c.cyl_x+6.0f*c.cyl_r&&(float)y>c.cyl_y&&(float)y<c.cyl_y+2.0f*c.cyl_r) lbm.u.y[n] = c.kick*c.lbm_u; // identical start-up kick, so every storage mode sheds from the same state
		if(c.mode=="pulse") {
			const float d2 = c.pulse_kind=="plane" ? sq((float)x-cx) : sq((float)x-cx)+sq((float)y-cy)+sq((float)z-cz);
			lbm.rho[n] = 1.0f+c.pulse_amp*exp(-0.5f*d2/sq(c.pulse_sigma));
		}
		const bool face = ((c.eq_mask&1u)&&x==0u)||((c.eq_mask&2u)&&x==Nx-1u)||((c.eq_mask&4u)&&y==0u)||((c.eq_mask&8u)&&y==Ny-1u)||((c.eq_mask&16u)&&z==0u)||((c.eq_mask&32u)&&z==Nz-1u);
		if(face&&c.mode!="bench") { lbm.flags[n] = TYPE_E; lbm.rho[n] = 1.0f; }
	}
	if(c.mode=="run") { // fluid sealed inside a body (not connected to the box boundary) becomes solid: it cannot take part in the flow
		vector<uchar> seen(N, 0u);
		vector<ulong> stack;
		for(ulong n=0ull; n<N; n++) {
			uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
			if((x==0u||x==Nx-1u||y==0u||y==Ny-1u||z==0u||z==Nz-1u)&&!(lbm.flags[n]&TYPE_S)) { seen[n] = 1u; stack.push_back(n); }
		}
		while(!stack.empty()) {
			const ulong n = stack.back(); stack.pop_back();
			uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
			const int dx[6] = { 1, -1, 0, 0, 0, 0 }, dy[6] = { 0, 0, 1, -1, 0, 0 }, dz[6] = { 0, 0, 0, 0, 1, -1 };
			for(int i=0; i<6; i++) {
				const uint xi = (uint)(((int)x+dx[i]+(int)Nx)%(int)Nx), yi = (uint)(((int)y+dy[i]+(int)Ny)%(int)Ny), zi = (uint)(((int)z+dz[i]+(int)Nz)%(int)Nz);
				const ulong m = (ulong)xi+((ulong)yi+(ulong)zi*(ulong)Ny)*(ulong)Nx;
				if(!seen[m]&&!(lbm.flags[m]&TYPE_S)) { seen[m] = 1u; stack.push_back(m); }
			}
		}
		ulong sealed = 0ull;
		for(ulong n=0ull; n<N; n++) if(!seen[n]&&!(lbm.flags[n]&TYPE_S)) { lbm.flags[n] = TYPE_S; lbm.u.x[n] = 0.0f; lbm.u.y[n] = 0.0f; lbm.u.z[n] = 0.0f; lbm.rho[n] = 1.0f; sealed++; solid++; }
		info << "sealed_fluid_cells_made_solid " << sealed << "\n";
		println("AN_INFO sealed fluid cells made solid: "+to_string(sealed));
	}
	info << "solid_cells " << solid << "\n"; info.flush();
	{ // the flags of the recorded plane, for checking the geometry and drawing outlines
		const uint zp = min(c.plane_z, Nz-1u);
		vector<uchar> fp((ulong)Nx*(ulong)Ny);
		for(uint y=0u; y<Ny; y++) for(uint x=0u; x<Nx; x++) fp[(ulong)x+(ulong)y*(ulong)Nx] = lbm.flags[(ulong)x+((ulong)y+(ulong)zp*(ulong)Ny)*(ulong)Nx];
		std::ofstream ff(c.out_dir+"flags_plane.u8", std::ios::out|std::ios::binary);
		ff.write((const char*)fp.data(), (std::streamsize)fp.size());
	}
	println("AN_INFO grid "+to_string(Nx)+"x"+to_string(Ny)+"x"+to_string(Nz)+" solid "+to_string(solid)+" setup "+to_string(seconds_since(t0), 1u)+" s");

	// ------------------------------------------------------------------ bench
	if(c.mode=="bench") {
		lbm.run(200u); // warm-up and kernel compile
		const auto tb = std::chrono::steady_clock::now();
		lbm.run(c.steps);
		const double dt = seconds_since(tb);
		const double mlups = (double)N*(double)c.steps/dt/1E6;
		println("AN_BENCH MLUPs "+to_string(mlups, 1u));
		info << "bench_steps " << c.steps << "\nbench_s " << dt << "\nMLUPs " << mlups << "\n"; info.close();
		std::ofstream(c.out_dir+"AN_DONE") << "done\n";
		return;
	}

	// ------------------------------------------------------------------ pulse and run: settle, then record
	if(c.vel_steps>0u) { // smoke run: settle, then velocity of the ROI box every vel_every steps, in blocks with restart files
		ulong tb = 0ull, ex = 0ull; const string rs = st_latest(c.out_dir, N, tb, ex); if(rs!="") { st_read(rs, lbm); println("RESTART "+rs+" step "+to_string(tb)); }
		std::ofstream mo(c.out_dir+"monitor.txt", std::ios::app); bool bd = false; const ulong T = c.settle+c.vel_steps; uint ks = rs==c.out_dir+"state_0.bin" ? 1u : 0u; lbm.run(0u);
		while(true) {
			const ulong now = tb+lbm.get_t(); const bool first = tb>0ull&&now==tb; const bool vel = !first&&now>=c.settle&&(now-c.settle)%c.vel_every==0ull;
			if(vel) { lbm.u.read_from_device(); char vn[64]; snprintf(vn, sizeof(vn), "vel/u_%06llu.bin", (unsigned long long)now); vel_write(c.out_dir+vn, lbm, c.roi, now); }
			if(!first&&now>0ull&&now%c.mon_every==0ull) { monitor(lbm, mo, bd, c.umax_abort); if(bd) { std::ofstream(c.out_dir+"AN_UNSTABLE") << now << "\n"; println("AN_UNSTABLE"); return; } }
			if(now>=T) break;
			const bool stop = seconds_since(t0)>c.block_seconds;
			if(!first&&now>0ull&&(stop||now%c.state_every==0ull)) { st_write(c.out_dir+"state_"+to_string(ks)+".bin", lbm, now, 0ull); ks = 1u-ks; }
			if(stop) { std::ofstream(c.out_dir+"BLOCK_END") << now << "\n"; println("BLOCK_END step "+to_string(now)); return; }
			ulong nx = min(T, min((now/c.mon_every+1ull)*c.mon_every, (now/c.state_every+1ull)*c.state_every));
			nx = min(nx, now<c.settle ? c.settle : c.settle+((now-c.settle)/c.vel_every+1ull)*c.vel_every); nx = min(nx, now+250ull);
			lbm.run(nx-now);
		}
		std::ofstream(c.out_dir+"SOLVER_DONE") << T << "\n"; println("SOLVER_DONE"); return;
	}
	std::ofstream mon(c.out_dir+"monitor.txt", std::ios::out);
	std::ofstream plane(c.out_dir+"plane.f32", std::ios::out|std::ios::binary);
	const uint pz = min(c.plane_z, Nz-1u);
	const ulong off = (ulong)pz*(ulong)Nx*(ulong)Ny, len = (ulong)Nx*(ulong)Ny;
	vector<float> pbuf(len);
	bool bad = false;
	lbm.run(0u);
	const auto tl = std::chrono::steady_clock::now();
	double t_out = 0.0;
	while(lbm.get_t()<c.settle&&!bad) {
		const ulong k = min((ulong)c.mon_every, c.settle-lbm.get_t());
		lbm.run(k);
		monitor(lbm, mon, bad, c.umax_abort);
	}
	const double t_settle = seconds_since(tl);
	uint roi_written = 0u;
	for(uint f=0u; f<c.rec_frames&&!bad; f++) {
		const auto to = std::chrono::steady_clock::now();
		lbm.update_fields();
		lbm.lbm_domain[0]->rho.read_from_device(off, len);
		for(ulong i=0ull; i<len; i++) pbuf[i] = lbm.lbm_domain[0]->rho[off+i]-1.0f;
		plane.write((const char*)pbuf.data(), (std::streamsize)(len*sizeof(float)));
		if(c.roi[1]>c.roi[0]&&f>=c.disp0&&f<c.disp1) {
			lbm.u.read_from_device();
			const uint x0=c.roi[0], x1=min(c.roi[1], Nx), y0=c.roi[2], y1=min(c.roi[3], Ny), z0=c.roi[4], z1=min(c.roi[5], Nz);
			const ulong M = (ulong)(x1-x0)*(ulong)(y1-y0)*(ulong)(z1-z0);
			vector<short> b(3ull*M);
			ulong m = 0ull;
			for(uint z=z0; z<z1; z++) for(uint y=y0; y<y1; y++) for(uint x=x0; x<x1; x++, m++) {
				const ulong n = (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx;
				b[m] = (short)clamp((int)lrintf(lbm.u.x[n]*1E5f), -32767, 32767);
				b[M+m] = (short)clamp((int)lrintf(lbm.u.y[n]*1E5f), -32767, 32767);
				b[2ull*M+m] = (short)clamp((int)lrintf(lbm.u.z[n]*1E5f), -32767, 32767);
			}
			char name[64]; snprintf(name, sizeof(name), "roi/u_%04u.bin", f);
			create_folder(c.out_dir+name);
			std::ofstream o(c.out_dir+name, std::ios::out|std::ios::binary);
			char h[128] = {0}; snprintf(h, sizeof(h), "ANROI1 %u %u %u %u %u %u %llu\n", x0, x1, y0, y1, z0, z1, (unsigned long long)lbm.get_t());
			o.write(h, 128); o.write((const char*)b.data(), (std::streamsize)(3ull*M*sizeof(short))); o.close();
			roi_written++;
		}
		t_out += seconds_since(to);
		lbm.run(c.rec_every);
		if(c.mon_every>0u&&(lbm.get_t()%c.mon_every)<c.rec_every) monitor(lbm, mon, bad, c.umax_abort);
	}
	plane.close();
	const double t_total = seconds_since(tl);
	const ulong steps_done = lbm.get_t();
	info << "steps " << steps_done << "\nrec_frames_written " << (bad ? 0u : c.rec_frames) << "\nroi_written " << roi_written
	     << "\nsettle_s " << t_settle << "\ntotal_s " << t_total << "\noutput_s " << t_out
	     << "\nMLUPs_net " << (double)N*(double)steps_done/fmax(t_total-t_out, 1E-3)/1E6 << "\n";
	info.close();
	if(bad) { std::ofstream(c.out_dir+"AN_UNSTABLE") << "unstable\n"; println("AN_UNSTABLE"); }
	else { std::ofstream(c.out_dir+"AN_DONE") << "done\n"; println("AN_DONE"); }
}
