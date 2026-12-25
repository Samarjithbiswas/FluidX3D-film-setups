// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in October 2026. It is not the original software. Change: my own setup, flow around a car, with pressure probes on its surface.
// Licence: see LICENSE.md.
#include "setup.hpp"

// Flow around a car or an aircraft in a virtual wind tunnel. The body comes as a 3-D mask file, which is not part of this
// repository. Needs the device choice by name (AN_REQUIRE_DEVICE), the AN_SPONGE absorbing layer, GRAPHICS off, and
// MOVING_BOUNDARIES + FORCE_FIELD on. Storage FP16C or FP32.
// Same as the setup in car-and-aircraft-tunnel, with one addition: surface probes (probe_* keys, see Outputs).
//
// Everything comes from the case file named by the environment variable AN_CASE (key = value lines). Lattice frame:
// x is the free-stream direction (the car's nose points to -x), y is up (the ground is the y = 0 cell layer), z is
// lateral. Modes:
//   bench   empty periodic box, report MLUPs
//   run     body from a 3-D uint8 mask (0 fluid, 1 body, 2..9 wheel k-2) and/or a test sphere; ground none, static,
//           moving (solid cells with u = lbm_u, the road under a car driving at lbm_u) or belt (moving for x < belt_x1,
//           fixed under and behind the car: the production setting); each wheel turns about
//           its own axis (+z) at omega so its contact patch moves with the road. Settle, then an averaging window
//           that logs the forces, accumulates the mean field in the region of interest and records u snapshots.
// Outputs in out_dir:
//   info.txt      grid, units, timing          forces.txt   t, force on body, wheels, ground (lattice units), torque
//   monitor.txt   umax, rho range, NaN count   roi/u_####.bin   int16 u*1e5 (3 components), ANROI1 header
//   mean_roi.f32  mean ux, uy, uz, rho-1 over the window (float32, 4 blocks of the ROI, x fastest)
//   flags_roi.u8  the cell flags in the ROI    CAR_DONE / CAR_UNSTABLE markers
//   probes.f32    rho-1 at the probe cells (probe_file: uint64 cell indices n, all inside the z slab probe_z0..probe_z1),
//                 one float32 row per record, every probe_every steps from the end of settle, probe_frames rows; the
//                 fields are updated on the device and only the slab is read back (z-planes are contiguous in memory)

static double seconds_since(const std::chrono::steady_clock::time_point& t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }

struct Wheel { uint id = 0u; float cx = 0.0f, cy = 0.0f, cz = 0.0f, omega = 0.0f; };

struct CarCase {
	string mode = "run", out_dir = "car_out/";
	uint Nx = 64u, Ny = 64u, Nz = 64u;
	float lbm_u = 0.1155f, nu = 0.005f/3.0f;
	ulong steps = 1000ull, settle = 0ull, avg = 0ull;
	uint sponge_w = 0u, sponge_mask = 0u, eq_mask = 59u; float sponge_s = 0.25f;
	string ground = "moving", mask3d = "";
	uint belt_x1 = 0u; // ground "belt": the road moves at lbm_u for x < belt_x1 (it removes the incoming boundary layer) and is fixed from there on
	uint force_every = 50u, avg_every = 50u, rec_every = 16u, rec_frames = 0u, mon_every = 2000u;
	uint roi[6] = { 0u, 0u, 0u, 0u, 0u, 0u };
	float sph_x = -1.0f, sph_y = -1.0f, sph_z = -1.0f, sph_r = 0.0f;
	float tq_x = 0.0f, tq_y = 0.0f, tq_z = 0.0f; // torque reference point (mid-wheelbase on the ground)
	float umax_abort = 0.45f;
	vector<Wheel> wheels;
	string probe_file = ""; uint probe_z0 = 0u, probe_z1 = 0u, probe_every = 0u, probe_frames = 0u;
};

static CarCase read_case() {
	CarCase c;
#pragma warning(suppress: 4996)
	const char* path = getenv("AN_CASE");
	if(path==nullptr) { println("CAR_FAIL: AN_CASE not set"); exit(4); }
	std::ifstream f(path, std::ios::in);
	if(!f.is_open()) { println("CAR_FAIL: cannot open "+string(path)); exit(4); }
	const string cfg((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
		const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
		if(kv.size()!=2u) continue;
		const string& k = kv[0]; const string& v = kv[1];
		if(k=="mode") c.mode = v; if(k=="out_dir") c.out_dir = v;
		if(k=="Nx") c.Nx = to_uint(v); if(k=="Ny") c.Ny = to_uint(v); if(k=="Nz") c.Nz = to_uint(v);
		if(k=="lbm_u") c.lbm_u = to_float(v); if(k=="nu") c.nu = to_float(v);
		if(k=="steps") c.steps = to_ulong(v); if(k=="settle") c.settle = to_ulong(v); if(k=="avg") c.avg = to_ulong(v);
		if(k=="sponge_w") c.sponge_w = to_uint(v); if(k=="sponge_s") c.sponge_s = to_float(v);
		if(k=="sponge_mask") c.sponge_mask = to_uint(v); if(k=="eq_mask") c.eq_mask = to_uint(v);
		if(k=="ground") c.ground = v; if(k=="mask3d") c.mask3d = v; if(k=="belt_x1") c.belt_x1 = to_uint(v);
		if(k=="force_every") c.force_every = to_uint(v); if(k=="avg_every") c.avg_every = to_uint(v);
		if(k=="rec_every") c.rec_every = to_uint(v); if(k=="rec_frames") c.rec_frames = to_uint(v); if(k=="mon_every") c.mon_every = to_uint(v);
		if(k=="umax_abort") c.umax_abort = to_float(v);
		if(k=="probe_file") c.probe_file = v; if(k=="probe_z0") c.probe_z0 = to_uint(v); if(k=="probe_z1") c.probe_z1 = to_uint(v);
		if(k=="probe_every") c.probe_every = to_uint(v); if(k=="probe_frames") c.probe_frames = to_uint(v);
		if(k=="roi") { const vector<string> r = split_regex(v, "\\s*\\|\\s*"); if(r.size()==6u) for(int i=0; i<6; i++) c.roi[i] = to_uint(r[i]); }
		if(k=="sphere") { const vector<string> r = split_regex(v, "\\s*\\|\\s*"); if(r.size()==4u) { c.sph_x = to_float(r[0]); c.sph_y = to_float(r[1]); c.sph_z = to_float(r[2]); c.sph_r = to_float(r[3]); } }
		if(k=="torque_ref") { const vector<string> r = split_regex(v, "\\s*\\|\\s*"); if(r.size()==3u) { c.tq_x = to_float(r[0]); c.tq_y = to_float(r[1]); c.tq_z = to_float(r[2]); } }
		if(k=="wheel") { const vector<string> r = split_regex(v, "\\s*\\|\\s*"); if(r.size()==5u) { Wheel w; w.id = to_uint(r[0]); w.cx = to_float(r[1]); w.cy = to_float(r[2]); w.cz = to_float(r[3]); w.omega = to_float(r[4]); c.wheels.push_back(w); } }
	}
	if(c.out_dir.back()!='/'&&c.out_dir.back()!='\\') c.out_dir += "/";
	return c;
}

static void monitor(LBM& lbm, std::ofstream& mon, bool& bad, const float umax_abort) {
	lbm.u.read_from_device(); lbm.rho.read_from_device();
	float umax = 0.0f, rmin = 1E9f, rmax = -1E9f; ulong nnan = 0ull, nu = 0ull, nlo = 0ull, nhi = 0ull, nfirst = 0ull;
	for(ulong n=0ull; n<lbm.get_N(); n++) {
		if(lbm.flags[n]&(TYPE_S|TYPE_E)) continue;
		const float ux = lbm.u.x[n], uy = lbm.u.y[n], uz = lbm.u.z[n], r = lbm.rho[n];
		if(!(ux==ux&&uy==uy&&uz==uz&&r==r)) { if(nnan==0ull) nfirst = n; nnan++; continue; }
		const float um = sqrt(ux*ux+uy*uy+uz*uz);
		if(um>umax) { umax = um; nu = n; }
		if(r<rmin) { rmin = r; nlo = n; }
		if(r>rmax) { rmax = r; nhi = n; }
	}
	auto at = [&](const ulong n) { uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z); return "("+to_string(x)+","+to_string(y)+","+to_string(z)+")"; };
	const string s = "CAR_MON t "+to_string(lbm.get_t())+" umax "+to_string(umax, 5u)+" at "+at(nu)+" rho "+to_string(rmin, 5u)+" at "+at(nlo)+" "+to_string(rmax, 5u)+" at "+at(nhi)+" nan "+to_string(nnan)+(nnan>0ull ? " first "+at(nfirst) : "");
	println(s); mon << s << "\n"; mon.flush();
	if(nnan>0ull||umax>umax_abort) bad = true;
}

static const uchar F_BODY = (uchar)(TYPE_S|TYPE_X), F_WHEEL = (uchar)(TYPE_S|TYPE_Y), F_GROUND = (uchar)TYPE_S;

static void log_forces(LBM& lbm, std::ofstream& ff, const CarCase& c) {
	const float3 fb = lbm.object_force(F_BODY), fw = lbm.object_force(F_WHEEL), fg = lbm.object_force(F_GROUND);
	const float3 tb = lbm.object_torque(float3(c.tq_x, c.tq_y, c.tq_z), F_BODY), tw = lbm.object_torque(float3(c.tq_x, c.tq_y, c.tq_z), F_WHEEL);
	ff << lbm.get_t() << " " << fb.x << " " << fb.y << " " << fb.z << " " << fw.x << " " << fw.y << " " << fw.z << " " << fg.x << " " << fg.y << " " << fg.z
	   << " " << tb.x << " " << tb.y << " " << tb.z << " " << tw.x << " " << tw.y << " " << tw.z << "\n";
}

void main_setup() {
	const auto t0 = std::chrono::steady_clock::now();
	CarCase c = read_case();
	create_folder(c.out_dir+"x.txt");
	if(c.sponge_w>0u) { // sponge defines go into the OpenCL source before the LBM object compiles its kernels
		an_extra_defines = "\n	#define AN_SPONGE"
			"\n	#define def_sp_w "+to_string((float)c.sponge_w, 1u)+"f"
			"\n	#define def_sp_s "+to_string(c.sponge_s, 5u)+"f"
			"\n	#define def_sp_mask "+to_string(c.sponge_mask)+"u"
			"\n	#define def_sp_ux "+to_string(c.lbm_u, 6u)+"f"
			"\n	#define def_sp_uy 0.0f"
			"\n	#define def_sp_uz 0.0f";
	}
	LBM lbm(c.Nx, c.Ny, c.Nz, c.nu);
	const uint Nx = lbm.get_Nx(), Ny = lbm.get_Ny(), Nz = lbm.get_Nz(); const ulong N = lbm.get_N();
	std::ofstream info(c.out_dir+"info.txt", std::ios::out);
	info << "mode " << c.mode << "\nNx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\nlbm_u " << c.lbm_u << "\nnu " << c.nu << "\ntau " << 3.0f*c.nu+0.5f
	     << "\nsponge_w " << c.sponge_w << "\nsponge_s " << c.sponge_s << "\nsponge_mask " << c.sponge_mask << "\neq_mask " << c.eq_mask
	     << "\nground " << c.ground << "\nwheels " << c.wheels.size() << "\n";
#ifdef FP16C
	info << "storage FP16C\n";
#else
	info << "storage FP32\n";
#endif

	// ------------------------------------------------------------------ geometry and initial state
	vector<uchar> m3;
	if(c.mask3d!="") {
		std::ifstream mf(c.mask3d, std::ios::in|std::ios::binary);
		m3.resize(N);
		mf.read((char*)m3.data(), (std::streamsize)m3.size());
		if(!mf) { println("CAR_FAIL: mask3d missing or too short: "+c.mask3d); exit(4); }
	}
	ulong n_body = 0ull, n_wheel = 0ull, n_ground = 0ull;
	for(ulong n=0ull; n<N; n++) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		lbm.flags[n] = 0u;
		lbm.u.x[n] = c.lbm_u; lbm.u.y[n] = 0.0f; lbm.u.z[n] = 0.0f; lbm.rho[n] = 1.0f;
		const bool face = ((c.eq_mask&1u)&&x==0u)||((c.eq_mask&2u)&&x==Nx-1u)||((c.eq_mask&4u)&&y==0u)||((c.eq_mask&8u)&&y==Ny-1u)||((c.eq_mask&16u)&&z==0u)||((c.eq_mask&32u)&&z==Nz-1u);
		if(face&&c.mode!="bench") lbm.flags[n] = TYPE_E;
		const uchar m = m3.empty() ? 0u : m3[n];
		if(c.sph_r>0.0f&&sq((float)x-c.sph_x)+sq((float)y-c.sph_y)+sq((float)z-c.sph_z)<=sq(c.sph_r)) { lbm.flags[n] = F_BODY; lbm.u.x[n] = 0.0f; n_body++; continue; }
		if(m==1u) { lbm.flags[n] = F_BODY; lbm.u.x[n] = 0.0f; n_body++; continue; }
		if(m>=2u) {
			lbm.flags[n] = F_WHEEL; lbm.u.x[n] = 0.0f; n_wheel++;
			for(const Wheel& w : c.wheels) if(w.id==(uint)m-2u) { // u = omega z x (r - c): the contact patch moves at +lbm_u with the road
				lbm.u.x[n] = -w.omega*((float)y-w.cy);
				lbm.u.y[n] =  w.omega*((float)x-w.cx);
			}
			continue;
		}
		if(y==0u&&c.ground!="none") { lbm.flags[n] = F_GROUND; lbm.u.x[n] = (c.ground=="moving"||(c.ground=="belt"&&x<c.belt_x1)) ? c.lbm_u : 0.0f; n_ground++; }
	}
	info << "body_cells " << n_body << "\nwheel_cells " << n_wheel << "\nground_cells " << n_ground << "\n"; info.flush();
	vector<ulong> probes;
	if(c.probe_file!=""&&c.probe_every>0u&&c.probe_frames>0u) {
		std::ifstream pf(c.probe_file, std::ios::in|std::ios::binary|std::ios::ate);
		const ulong bytes = pf ? (ulong)pf.tellg() : 0ull;
		probes.resize(bytes/sizeof(ulong)); pf.seekg(0);
		pf.read((char*)probes.data(), (std::streamsize)(probes.size()*sizeof(ulong)));
		const ulong lo = (ulong)c.probe_z0*(ulong)Nx*(ulong)Ny, hi = (ulong)min(c.probe_z1, Nz)*(ulong)Nx*(ulong)Ny;
		ulong bad_probe = 0ull;
		for(const ulong n : probes) if(n<lo||n>=hi||(m3.size()==N&&m3[n]!=0u)) bad_probe++;
		if(probes.empty()||bad_probe>0ull) { println("CAR_FAIL: probe_file empty, or "+to_string(bad_probe)+" probes outside the slab or inside a solid"); exit(4); }
		info << "probes " << probes.size() << "\nprobe_every " << c.probe_every << "\nprobe_frames " << c.probe_frames << "\nprobe_slab_z " << c.probe_z0 << " " << c.probe_z1 << "\n"; info.flush();
	}
	println("CAR_INFO grid "+to_string(Nx)+"x"+to_string(Ny)+"x"+to_string(Nz)+" body "+to_string(n_body)+" wheels "+to_string(n_wheel)+" setup "+to_string(seconds_since(t0), 1u)+" s");

	// ------------------------------------------------------------------ bench
	if(c.mode=="bench") {
		lbm.run(200u);
		const auto tb = std::chrono::steady_clock::now();
		lbm.run(c.steps);
		const double dt = seconds_since(tb);
		const double mlups = (double)N*(double)c.steps/dt/1E6;
		println("CAR_BENCH MLUPs "+to_string(mlups, 1u));
		info << "bench_steps " << c.steps << "\nbench_s " << dt << "\nMLUPs " << mlups << "\n"; info.close();
		std::ofstream(c.out_dir+"CAR_DONE") << "done\n";
		return;
	}

	// ------------------------------------------------------------------ run: settle, then the averaging window
	const uint x0 = c.roi[0], x1 = min(c.roi[1], Nx), y0 = c.roi[2], y1 = min(c.roi[3], Ny), z0 = c.roi[4], z1 = min(c.roi[5], Nz);
	const bool has_roi = x1>x0&&y1>y0&&z1>z0;
	const ulong M = has_roi ? (ulong)(x1-x0)*(ulong)(y1-y0)*(ulong)(z1-z0) : 0ull;
	if(has_roi) {
		vector<uchar> fr(M); ulong m = 0ull;
		for(uint z=z0; z<z1; z++) for(uint y=y0; y<y1; y++) for(uint x=x0; x<x1; x++, m++) fr[m] = lbm.flags[(ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx];
		std::ofstream o(c.out_dir+"flags_roi.u8", std::ios::out|std::ios::binary); o.write((const char*)fr.data(), (std::streamsize)M);
	}
	std::ofstream mon(c.out_dir+"monitor.txt", std::ios::out);
	std::ofstream ff(c.out_dir+"forces.txt", std::ios::out);
	ff << "# t Fbody_xyz Fwheels_xyz Fground_xyz Tbody_xyz Twheels_xyz (lattice units; torque about torque_ref)\n";
	bool bad = false;
	lbm.run(0u);
	const auto tl = std::chrono::steady_clock::now();
	double t_out = 0.0;
	const ulong t_end = c.settle+c.avg;
	vector<double> acc(has_roi ? 4ull*M : 0ull, 0.0); uint n_acc = 0u, rec = 0u;
	std::ofstream pout; vector<float> prow(probes.size()); uint n_probe = 0u;
	if(!probes.empty()) pout.open(c.out_dir+"probes.f32", std::ios::out|std::ios::binary);
	while(lbm.get_t()<t_end&&!bad) {
		const ulong t = lbm.get_t();
		const auto to = std::chrono::steady_clock::now();
		if(c.force_every>0u&&t%c.force_every==0ull) log_forces(lbm, ff, c);
		if(c.mon_every>0u&&t%c.mon_every==0ull&&t>0ull) monitor(lbm, mon, bad, c.umax_abort);
		if(has_roi&&t>=c.settle) {
			const ulong tw = t-c.settle;
			const bool do_avg = c.avg_every>0u&&tw%c.avg_every==0ull;
			const bool do_rec = rec<c.rec_frames&&tw%c.rec_every==0ull;
			if(do_avg||do_rec) {
				lbm.u.read_from_device();
				if(do_avg) lbm.rho.read_from_device();
				ulong m = 0ull;
				vector<short> b(do_rec ? 3ull*M : 0ull);
				for(uint z=z0; z<z1; z++) for(uint y=y0; y<y1; y++) for(uint x=x0; x<x1; x++, m++) {
					const ulong n = (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx;
					if(do_avg) { acc[m] += lbm.u.x[n]; acc[M+m] += lbm.u.y[n]; acc[2ull*M+m] += lbm.u.z[n]; acc[3ull*M+m] += lbm.rho[n]-1.0f; }
					if(do_rec) {
						b[m] = (short)clamp((int)lrintf(lbm.u.x[n]*1E5f), -32767, 32767);
						b[M+m] = (short)clamp((int)lrintf(lbm.u.y[n]*1E5f), -32767, 32767);
						b[2ull*M+m] = (short)clamp((int)lrintf(lbm.u.z[n]*1E5f), -32767, 32767);
					}
				}
				if(do_avg) n_acc++;
				if(do_rec) {
					char name[64]; snprintf(name, sizeof(name), "roi/u_%04u.bin", rec);
					create_folder(c.out_dir+name);
					std::ofstream o(c.out_dir+name, std::ios::out|std::ios::binary);
					char h[128] = {0}; snprintf(h, sizeof(h), "ANROI1 %u %u %u %u %u %u %llu\n", x0, x1, y0, y1, z0, z1, (unsigned long long)t);
					o.write(h, 128); o.write((const char*)b.data(), (std::streamsize)(3ull*M*sizeof(short))); o.close();
					rec++;
				}
			}
		}
		if(!probes.empty()&&t>=c.settle&&n_probe<c.probe_frames&&(t-c.settle)%c.probe_every==0ull) {
			LBM_Domain* d0 = lbm.lbm_domain[0];
			d0->enqueue_update_fields();
			const ulong off = (ulong)c.probe_z0*(ulong)Nx*(ulong)Ny, len = (ulong)(min(c.probe_z1, Nz)-c.probe_z0)*(ulong)Nx*(ulong)Ny;
			d0->rho.read_from_device(off, len);
			for(ulong i=0ull; i<probes.size(); i++) prow[i] = d0->rho[probes[i]]-1.0f;
			pout.write((const char*)prow.data(), (std::streamsize)(prow.size()*sizeof(float)));
			n_probe++;
		}
		t_out += seconds_since(to);
		ulong k = t_end-t; // run to the next event
		if(c.force_every>0u) k = min(k, (ulong)c.force_every-t%c.force_every);
		if(c.mon_every>0u) k = min(k, (ulong)c.mon_every-t%c.mon_every);
		if(has_roi&&t<c.settle) k = min(k, c.settle-t);
		if(has_roi&&t>=c.settle) {
			const ulong tw = t-c.settle;
			if(c.avg_every>0u) k = min(k, (ulong)c.avg_every-tw%c.avg_every);
			if(rec<c.rec_frames) k = min(k, (ulong)c.rec_every-tw%c.rec_every);
		}
		if(!probes.empty()&&t<c.settle) k = min(k, c.settle-t);
		if(!probes.empty()&&t>=c.settle&&n_probe<c.probe_frames) k = min(k, (ulong)c.probe_every-(t-c.settle)%c.probe_every);
		lbm.run(max(k, 1ull));
	}
	if(!bad&&c.force_every>0u) log_forces(lbm, ff, c);
	ff.close();
	if(has_roi&&n_acc>0u&&!bad) {
		vector<float> mo(4ull*M);
		for(ulong i=0ull; i<4ull*M; i++) mo[i] = (float)(acc[i]/(double)n_acc);
		std::ofstream o(c.out_dir+"mean_roi.f32", std::ios::out|std::ios::binary); o.write((const char*)mo.data(), (std::streamsize)(4ull*M*sizeof(float)));
	}
	const double t_total = seconds_since(tl);
	const ulong steps_done = lbm.get_t();
	if(pout.is_open()) pout.close();
	info << "probe_frames_written " << n_probe << "\n";
	info << "roi " << x0 << " " << x1 << " " << y0 << " " << y1 << " " << z0 << " " << z1 << "\nmean_samples " << n_acc << "\nrec_frames_written " << rec
	     << "\nsteps " << steps_done << "\ntotal_s " << t_total << "\noutput_s " << t_out
	     << "\nMLUPs_net " << (double)N*(double)steps_done/fmax(t_total-t_out, 1E-3)/1E6 << "\n";
	info.close();
	if(bad) { std::ofstream(c.out_dir+"CAR_UNSTABLE") << "unstable\n"; println("CAR_UNSTABLE"); }
	else { std::ofstream(c.out_dir+"CAR_DONE") << "done\n"; println("CAR_DONE"); }
}
