// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in October 2026. It is not the original software. Change: my own setup, the NASA CRM-HL aircraft on a fine grid.
// Licence: see LICENSE.md.
#include "setup.hpp"

// NASA CRM-HL research aircraft, fine grid for 3D pictures (streamlines, surface pressure, smoke).
// Required extensions in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD; GRAPHICS off (nothing is rendered
// by the solver).
//
// Physics as the runs in crm-first-pictures and crm-film-shots: D3Q19 FP16C Smagorinsky,
// Re 1e5 on the body length, 70 m/s, lbm_u 0.075, the same box proportions (1 : 1.5 : 1/3 of the body length) and placement,
// the same part-by-part voxelization in four groups. What is new:
//   - the grid is set directly by nx (the cells across the box), not by a VRAM budget;
//   - no solver frames; instead, per snapshot, the Q-criterion and the speed as one byte each (computed here on the host
//     from u, with the solver's own Q stencil), so 72 snapshots of a 66 M cell run are 9.5 GB instead of 38 GB;
//   - the time-mean u and rho over the recording window, accumulated here, written once at the end (float32);
//   - a few full instantaneous u fields (int16) for streamline and particle work;
//   - force coefficients from FluidX3D's momentum exchange on the solid cells (FORCE_FIELD), every force_every steps.
// Everything comes from the file named by CRM_HQ_CASE (or hq_case.txt next to the executable).

static Mesh* merge(const vector<Mesh*>& parts) {
	uint n = 0u;
	for(const Mesh* p : parts) n += p->triangle_number;
	Mesh* m = new Mesh(n, float3(0.0f));
	uint k = 0u;
	for(const Mesh* p : parts) for(uint i=0u; i<p->triangle_number; i++, k++) { m->p0[k] = p->p0[i]; m->p1[k] = p->p1[i]; m->p2[k] = p->p2[i]; }
	m->find_bounds();
	return m;
}

static double seconds_since(const std::chrono::steady_clock::time_point& t0) {
	return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
}

static void write_header(std::ofstream& out, const string& text) {
	char header[256] = {0};
	snprintf(header, sizeof(header), "%s\n", text.c_str());
	out.write(header, 256);
}

// One byte of Q and one of speed per cell. Q byte = clamp(round((Q/q_level+1)*63.75), 0, 255): Q = q_level is byte 127.5,
// Q = 0 is 63.75, -q_level and below clamp to 0, 3 q_level and above to 255, so the isosurface Q = q_level is the byte
// isosurface 127.5 with 1/64 of q_level resolution around it. Speed byte = clamp(round(|u|/lbm_u/2*255)): 0 to 2 U_inf.
// Q uses FluidX3D's stencil (kernel.cpp calculate_Q_cached): central differences without the 1/2, Q = 0.25(|omega|^2-|s|^2).
// Solid cells and the outermost layer get Q byte 64 (Q = 0), as the post-processing of the earlier film runs did.
static void write_qs(LBM& lbm, const string& file, const float q_level, const float lbm_u) {
	lbm.u.read_from_device();
	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N(), sxy = (ulong)Nx*(ulong)Ny;
	vector<uchar> q8(N), s8(N);
	const float* ux = lbm.lbm_domain[0]->u.data(); const float* uy = ux+N; const float* uz = ux+2ull*N; // single domain: SoA host buffer
	const uchar* fl = lbm.lbm_domain[0]->flags.data();
	parallel_for(Nz, [&](uint z) {
		for(uint y=0u; y<Ny; y++) for(uint x=0u; x<Nx; x++) {
			const ulong n = (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx;
			const float sp = sqrt(ux[n]*ux[n]+uy[n]*uy[n]+uz[n]*uz[n]);
			s8[n] = (uchar)clamp((int)lrintf(sp/lbm_u*0.5f*255.0f), 0, 255);
			if(x==0u||y==0u||z==0u||x==Nx-1u||y==Ny-1u||z==Nz-1u||(fl[n]&TYPE_S)) { q8[n] = 64u; continue; }
			const ulong xp=n+1ull, xm=n-1ull, yp=n+(ulong)Nx, ym=n-(ulong)Nx, zp=n+sxy, zm=n-sxy;
			const float dxx=ux[xp]-ux[xm], dxy=ux[yp]-ux[ym], dxz=ux[zp]-ux[zm]; // D[i][j] = u_i(x_j+1)-u_i(x_j-1)
			const float dyx=uy[xp]-uy[xm], dyy=uy[yp]-uy[ym], dyz=uy[zp]-uy[zm];
			const float dzx=uz[xp]-uz[xm], dzy=uz[yp]-uz[ym], dzz=uz[zp]-uz[zm];
			const float om2 = sq(dxy-dyx)+sq(dxz-dzx)+sq(dyz-dzy);
			const float s2 = 2.0f*(sq(dxx)+sq(dyy)+sq(dzz))+sq(dxy+dyx)+sq(dxz+dzx)+sq(dyz+dzy);
			const float Q = 0.25f*(om2-s2);
			q8[n] = (uchar)clamp((int)lrintf((Q/q_level+1.0f)*63.75f), 0, 255);
		}
	});
	create_folder(file);
	std::ofstream out(file+".part", std::ios::out|std::ios::binary);
	write_header(out, "CRMQS1 "+to_string(Nx)+" "+to_string(Ny)+" "+to_string(Nz)+" "+to_string(lbm.get_t())+" "+to_string(q_level, 9u)+" 2.0");
	out.write((const char*)q8.data(), (std::streamsize)N);
	out.write((const char*)s8.data(), (std::streamsize)N);
	out.close();
	std::rename((file+".part").c_str(), file.c_str()); // the post-processing only picks up complete files
}

// the full velocity, int16 u*1e5 (lattice velocities stay well below 0.3, so nothing clips)
static void write_u(LBM& lbm, const string& file) {
	lbm.u.read_from_device();
	const ulong N = lbm.get_N();
	vector<short> buf(N);
	create_folder(file);
	std::ofstream out(file+".part", std::ios::out|std::ios::binary);
	write_header(out, "CRMU1 "+to_string(lbm.get_Nx())+" "+to_string(lbm.get_Ny())+" "+to_string(lbm.get_Nz())+" "+to_string(lbm.get_t())+" 100000");
	for(int c=0; c<3; c++) {
		const float* v = lbm.lbm_domain[0]->u.data()+(ulong)c*N;
		parallel_for((uint)(N/65536ull+1ull), [&](uint b) { for(ulong n=(ulong)b*65536ull; n<min(N, (ulong)(b+1u)*65536ull); n++) buf[n] = (short)clamp((int)lrintf(v[n]*100000.0f), -32767, 32767); });
		out.write((const char*)buf.data(), (std::streamsize)(N*sizeof(short)));
	}
	out.close();
	std::rename((file+".part").c_str(), file.c_str());
}

void main_setup() { // CRM-HL film-quality run; required extensions in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD
	const auto t_start = std::chrono::steady_clock::now();
	// ############################################################ configuration ##############################################################################################################
	float alpha_deg = 8.0f, re_target = 100000.0f, nx = 509.0f, box_z = 1.0f/3.0f;
	float flowthroughs = 2.6f, settle = 1.6f;
	float snap_n = 72.0f, snap_ft = 1.0f, inst_n = 0.0f, q_level = 1E-4f;
	float mean_every = 40.0f, force_every = 100.0f, s_ref = 383.69f, max_seconds = 0.0f;
	string out_dir = get_exe_path()+"out/";
	vector<string> part_file; vector<int> part_group, part_mirror;
	{
#pragma warning(suppress: 4996)
		const char* env = getenv("CRM_HQ_CASE");
		const string path = env!=nullptr&&string(env)!="" ? string(env) : get_exe_path()+"hq_case.txt";
		std::ifstream cfg_stream(path, std::ios::in);
		if(!cfg_stream.good()) { print_info("FAIL: cannot read case file "+path); return; }
		const string cfg((std::istreambuf_iterator<char>(cfg_stream)), std::istreambuf_iterator<char>());
		cfg_stream.close();
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			if(kv[0]=="alpha_deg")    alpha_deg = to_float(kv[1]);
			if(kv[0]=="re_target")    re_target = to_float(kv[1]);
			if(kv[0]=="nx")           nx = to_float(kv[1]);
			if(kv[0]=="box_z")        box_z = to_float(kv[1]);
			if(kv[0]=="flowthroughs") flowthroughs = to_float(kv[1]);
			if(kv[0]=="settle")       settle = to_float(kv[1]);
			if(kv[0]=="snap_n")       snap_n = to_float(kv[1]);
			if(kv[0]=="snap_ft")      snap_ft = to_float(kv[1]);
			if(kv[0]=="inst_n")       inst_n = to_float(kv[1]);
			if(kv[0]=="q_level")      q_level = to_float(kv[1]);
			if(kv[0]=="mean_every")   mean_every = to_float(kv[1]);
			if(kv[0]=="force_every")  force_every = to_float(kv[1]);
			if(kv[0]=="s_ref")        s_ref = to_float(kv[1]);
			if(kv[0]=="max_seconds")  max_seconds = to_float(kv[1]);
			if(kv[0]=="out_dir")      out_dir = kv[1];
			if(kv[0]=="part") {       // part = <stl path>|<group 0..3>|<mirror 0/1>
				const vector<string> f = split_regex(kv[1], "\\s*\\|\\s*");
				if(f.size()==3u) { part_file.push_back(f[0]); part_group.push_back(to_int(f[1])); part_mirror.push_back(to_int(f[2])); }
			}
		}
	}
	if(part_file.empty()) { print_info("FAIL: the case file lists no parts"); return; }
	if(out_dir.back()!='/') out_dir += "/";

	// ############################################################ units, as the published run ################################################################################################
	const float si_u = 70.0f, si_rho = 1.225f, lbm_u = 0.075f, si_MAC = 7.005f;
	uint3 lbm_N = uint3(to_uint(nx), to_uint(1.5f*nx), to_uint(box_z*nx));
	const float lbm_len = (float)lbm_N.x;

	// ############################################################ geometry: parts in NASA body millimetres ####################################################################################
	// Rz(90) takes body x (aft) to lattice +y (the flow direction) and body y (outboard) to -x, as in the setup in crm-film-shots.
	const float3x3 Rz90 = float3x3(float3(0, 0, 1), radians(90.0f));
	vector<Mesh*> raw;
	for(uint i=0u; i<(uint)part_file.size(); i++) raw.push_back(read_stl(part_file[i], 1.0f, Rz90, float3(0.0f)));
	const float L_mm = raw[0]->get_max_size(); // the wing-body's longest side, the body length, spans Nx cells
	const float s = lbm_len/L_mm;
	const float si_len = 0.001f*L_mm;
	units.set_m_kg_s(lbm_len, lbm_u, 1.0f, si_len, si_u, si_rho);
	const float lbm_nu = units.nu_from_Re(re_target, lbm_len, lbm_u);
	const float cell_m = si_len/lbm_len;
	print_info("alpha = "+to_string(alpha_deg, 2u)+" deg, grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z)+" = "+to_string((double)lbm_N.x*lbm_N.y*lbm_N.z/1E6, 2u)+" M cells, body length "+to_string(si_len, 3u)+" m");
	print_info("tau = "+to_string(3.0f*lbm_nu+0.5f, 8u)+", Re = "+to_string(to_uint(re_target))+", cell = "+to_string(1000.0f*cell_m, 1u)+" mm, MAC spans "+to_string(si_MAC/cell_m, 1u)+" cells, Q level "+to_string(q_level, 9u));
	const float cy = 0.5f*(raw[0]->pmin.y+raw[0]->pmax.y), cz = 0.5f*(raw[0]->pmin.z+raw[0]->pmax.z);

	vector<vector<Mesh*>> per_group(4);
	for(uint i=0u; i<(uint)raw.size(); i++) {
		Mesh* m = raw[i];
		m->translate(float3(0.0f, -cy, -cz));
		m->set_center(float3(0.0f));
		for(uint k=0u; k<m->triangle_number; k++) { m->p0[k] *= s; m->p1[k] *= s; m->p2[k] *= s; }
		m->find_bounds();
		const int g = clamp(part_group[i], 0, 3);
		per_group[g].push_back(m);
		if(part_mirror[i]) {
			Mesh* r = new Mesh(m->triangle_number, float3(0.0f));
			for(uint k=0u; k<m->triangle_number; k++) {
				r->p0[k] = float3(-m->p0[k].x, m->p0[k].y, m->p0[k].z);
				r->p1[k] = float3(-m->p1[k].x, m->p1[k].y, m->p1[k].z);
				r->p2[k] = float3(-m->p2[k].x, m->p2[k].y, m->p2[k].z);
			}
			r->find_bounds();
			per_group[g].push_back(r);
		}
	}
	vector<Mesh*> groups(4, nullptr);
	for(uint g=0u; g<4u; g++) if(!per_group[g].empty()) groups[g] = merge(per_group[g]);
	// the probe carries the body points (0,0,0), (1000,0,0), (0,1000,0), (0,0,1000) mm through every transform
	Mesh* probe = new Mesh(2u, float3(0.0f));
	{
		const float3 b[4] = { float3(0, 0, 0), float3(1000, 0, 0), float3(0, 1000, 0), float3(0, 0, 1000) };
		float3 q[4];
		for(int j=0; j<4; j++) q[j] = s*(Rz90*b[j]-float3(0.0f, cy, cz));
		probe->p0[0] = q[0]; probe->p1[0] = q[1]; probe->p2[0] = q[2];
		probe->p0[1] = q[3]; probe->p1[1] = q[3]; probe->p2[1] = q[3];
		probe->find_bounds();
	}
	vector<Mesh*> all;
	for(Mesh* g : groups) if(g) all.push_back(g);
	all.push_back(probe);
	for(Mesh* m : all) m->rotate(float3x3(float3(1, 0, 0), radians(-alpha_deg))); // nose-up pitch about the span
	float3 pmin(1E9f), pmax(-1E9f);
	for(Mesh* g : groups) if(g) {
		g->find_bounds();
		pmin = float3(fmin(pmin.x, g->pmin.x), fmin(pmin.y, g->pmin.y), fmin(pmin.z, g->pmin.z));
		pmax = float3(fmax(pmax.x, g->pmax.x), fmax(pmax.y, g->pmax.y), fmax(pmax.z, g->pmax.z));
	}
	float3 t(0.0f, -0.5f*(float)lbm_N.y+pmax.y+0.5f*((float)lbm_N.x-(pmax.x-pmin.x)), -0.5f*(pmin.z+pmax.z)); // the published placement
	t += float3(0.5f*(float)lbm_N.x, 0.5f*(float)lbm_N.y, 0.5f*(float)lbm_N.z);
	for(Mesh* m : all) m->translate(t);
	pmin += t; pmax += t;
	print_info("aircraft x "+to_string(pmin.x, 1u)+".."+to_string(pmax.x, 1u)+", y "+to_string(pmin.y, 1u)+".."+to_string(pmax.y, 1u)+", z "+to_string(pmin.z, 1u)+".."+to_string(pmax.z, 1u)+" cells");
	if(pmin.z<1.0f||pmax.z>(float)lbm_N.z-2.0f||pmin.y<1.0f||pmax.y>(float)lbm_N.y-2.0f) print_info("WARNING: the aircraft touches the box boundary");

	LBM lbm(lbm_N, lbm_nu);
	// TYPE_X/TYPE_Y bits keep the groups apart during voxelization (see the setup in crm-film-shots); order: X|Y group, then 0, X, Y
	const uchar flag_of[4] = { TYPE_S, (uchar)(TYPE_S|TYPE_X), (uchar)(TYPE_S|TYPE_Y), (uchar)(TYPE_S|TYPE_X|TYPE_Y) };
	const int order[4] = { 3, 0, 1, 2 };
	for(int k=0; k<4; k++) if(groups[order[k]]) lbm.voxelize_mesh_on_device(groups[order[k]], flag_of[order[k]]);

	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N();
	ulong solid_cells = 0ull;
	for(ulong n=0ull; n<N; n++) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		if(lbm.flags[n]&TYPE_S) { lbm.flags[n] = TYPE_S; solid_cells++; }
		else lbm.u.y[n] = lbm_u;
		if(x==0u||x==Nx-1u||y==0u||y==Ny-1u||z==0u||z==Nz-1u) lbm.flags[n] = TYPE_E;
	}
	print_info("solid cells: "+to_string(solid_cells));
	if(solid_cells==0ull) { print_info("FAIL: voxelization produced no solid cells"); return; }

	{ // grid, units and the body-to-lattice probe for the post-processing (same frame.txt as the earlier film runs, plus the new keys)
		create_folder(out_dir+"frame.txt");
		std::ofstream f(out_dir+"frame.txt", std::ios::out);
		f << "Nx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\ncell_m " << cell_m << "\nlbm_u " << lbm_u << "\nsi_u " << si_u
		  << "\nalpha_deg " << alpha_deg << "\nground_m 0\nground_lattice_z -1\nre_grid " << re_target << "\nlbm_nu " << lbm_nu
		  << "\nq_level " << q_level << "\ns_ref " << s_ref << "\n";
		const float3 q[4] = { probe->p0[0], probe->p1[0], probe->p2[0], probe->p0[1] };
		for(int j=0; j<4; j++) f << "probe" << j << " " << q[j].x << " " << q[j].y << " " << q[j].z << "\n";
		f.close();
		std::ofstream fl(out_dir+"flags.bin", std::ios::out|std::ios::binary);
		fl.write((const char*)lbm.lbm_domain[0]->flags.data(), (std::streamsize)N);
		fl.close();
	}

	// ############################################################ run ########################################################################################################################
	const float flowthrough = (float)Ny/lbm_u;
	const ulong T_settle = to_ulong(settle*flowthrough);
	const ulong T = to_ulong(flowthroughs*flowthrough);
	const uint n_snap = to_uint(snap_n), n_inst = to_uint(inst_n);
	const ulong T_snap0 = T>to_ulong(snap_ft*flowthrough) ? T-to_ulong(snap_ft*flowthrough) : 0ull;
	const ulong dT_snap = n_snap>0u ? max(1ull, (T-T_snap0)/(ulong)n_snap) : 0ull;
	const ulong dT_mean = max(1ull, to_ulong(mean_every)), dT_force = max(1ull, to_ulong(force_every));
	print_info("one flow-through = "+to_string(to_uint(flowthrough))+" steps = "+to_string(flowthrough*units.si_t(1ull), 3u)+" s; settle "+to_string(T_settle)+" steps, run to "+to_string(T)
	          +", "+to_string(n_snap)+" snapshots every "+to_string(dT_snap)+" steps from "+to_string(T_snap0)+", time mean from "+to_string(T_settle)+" every "+to_string(dT_mean)+" steps");
	print_info("setup took "+to_string(seconds_since(t_start), 1u)+" s");

	const float q_dyn = 0.5f*si_rho*si_u*si_u*s_ref; // dynamic pressure times the reference area (full aircraft, both wings)
	std::ofstream fc(out_dir+"forces.csv", std::ios::out);
	fc << "step,flowthroughs,CL,CD,CY\n";
	vector<float> mean_sum(4ull*N, 0.0f); // ux, uy, uz, rho-1
	uint n_mean = 0u;
	double sL=0.0, sD=0.0, sLL=0.0, sDD=0.0; ulong n_force_mean = 0ull;

	lbm.run(0u, T);
	double t_snaps = 0.0, t_mean = 0.0, t_force = 0.0;
	ulong next_snap = n_snap ? T_snap0 : T+1ull;
	uint snaps_written = 0u, inst_written = 0u;
	const auto t_loop = std::chrono::steady_clock::now();
	while(lbm.get_t()<T) {
		const ulong now = lbm.get_t();
		if(now%dT_force==0ull) {
			const auto t0 = std::chrono::steady_clock::now();
			const float3 F = lbm.object_force(TYPE_S);
			const float CD = units.si_F(F.y)/q_dyn, CL = units.si_F(F.z)/q_dyn, CY = units.si_F(F.x)/q_dyn; // freestream +y, up +z
			fc << now << "," << (float)now/flowthrough << "," << CL << "," << CD << "," << CY << "\n";
			if(now>=T_settle) { sL+=CL; sD+=CD; sLL+=(double)CL*CL; sDD+=(double)CD*CD; n_force_mean++; }
			if(!(CL==CL)||fabs(CL)>50.0f) { fc.close(); print_info("FAIL: force diverged (CL = "+to_string(CL)+") at step "+to_string(now)); return; }
			t_force += seconds_since(t0);
		}
		if(now>=T_settle&&(now-T_settle)%dT_mean==0ull) {
			const auto t0 = std::chrono::steady_clock::now();
			lbm.u.read_from_device();
			lbm.rho.read_from_device();
			const float* U = lbm.lbm_domain[0]->u.data();
			const float* src[4] = { U, U+N, U+2ull*N, lbm.lbm_domain[0]->rho.data() };
			parallel_for((uint)(N/65536ull+1ull), [&](uint b) {
				const ulong a = (ulong)b*65536ull, e = min(N, a+65536ull);
				for(int c=0; c<4; c++) { float* d = mean_sum.data()+(ulong)c*N; const float* v = src[c]; const float off = c==3 ? 1.0f : 0.0f; for(ulong n=a; n<e; n++) d[n] += v[n]-off; }
			});
			n_mean++;
			t_mean += seconds_since(t0);
		}
		if(now>=next_snap&&snaps_written<n_snap) {
			const auto t0 = std::chrono::steady_clock::now();
			char name[48];
			snprintf(name, sizeof(name), "qs/qs_%04u.bin", snaps_written);
			write_qs(lbm, out_dir+name, q_level, lbm_u);
			if(n_inst>0u&&inst_written<n_inst&&snaps_written==(inst_written*n_snap)/n_inst) {
				snprintf(name, sizeof(name), "inst/u_%04u.bin", snaps_written);
				write_u(lbm, out_dir+name);
				inst_written++;
			}
			snaps_written++;
			next_snap += dT_snap;
			t_snaps += seconds_since(t0);
		}
		if(max_seconds>0.0f&&seconds_since(t_loop)>max_seconds) { fc.close(); print_info("FAIL: wall-clock limit of "+to_string(max_seconds, 0u)+" s reached at step "+to_string(now)); return; }
		ulong next = T;
		next = min(next, (now/dT_force+1ull)*dT_force);
		if(now<T_settle) next = min(next, T_settle);
		else next = min(next, T_settle+((now-T_settle)/dT_mean+1ull)*dT_mean);
		if(snaps_written<n_snap) next = min(next, max(next_snap, now+1ull));
		lbm.run(next-now, T);
	}
	fc.close();
	{ // the time mean: float32 ux, uy, uz, rho-1, each N values in FluidX3D order n = x+(y+z*Ny)*Nx
		const float inv = n_mean>0u ? 1.0f/(float)n_mean : 0.0f;
		parallel_for((uint)(4ull*N/65536ull+1ull), [&](uint b) { for(ulong n=(ulong)b*65536ull; n<min(4ull*N, (ulong)(b+1u)*65536ull); n++) mean_sum[n] *= inv; });
		std::ofstream out(out_dir+"mean.bin.part", std::ios::out|std::ios::binary);
		write_header(out, "CRMMEAN1 "+to_string(Nx)+" "+to_string(Ny)+" "+to_string(Nz)+" "+to_string(n_mean)+" "+to_string(T_settle)+" "+to_string(T));
		out.write((const char*)mean_sum.data(), (std::streamsize)(4ull*N*sizeof(float)));
		out.close();
		std::rename((out_dir+"mean.bin.part").c_str(), (out_dir+"mean.bin").c_str());
	}
	if(n_force_mean>0ull) {
		const double mL=sL/(double)n_force_mean, mD=sD/(double)n_force_mean;
		const double dL=sqrt(fmax(0.0, sLL/(double)n_force_mean-mL*mL)), dD=sqrt(fmax(0.0, sDD/(double)n_force_mean-mD*mD));
		print_info("FORCES mean over the recording window ("+to_string(n_force_mean)+" samples): CL = "+to_string((float)mL, 4u)+" +/- "+to_string((float)dL, 4u)+", CD = "+to_string((float)mD, 4u)+" +/- "+to_string((float)dD, 4u));
	}
	const double wall = seconds_since(t_loop);
	print_info("TIMING solve "+to_string(wall, 1u)+" s, of which snapshots "+to_string(t_snaps, 1u)+" s ("+to_string(snaps_written)+" + "+to_string(inst_written)+" full u), time mean "+to_string(t_mean, 1u)+" s ("+to_string(n_mean)+" samples), forces "+to_string(t_force, 1u)
	           +" s; "+to_string((double)N*(double)T/fmax(wall-t_snaps-t_mean-t_force, 1.0)/1E6, 0u)+" MLUPs net");
	std::ofstream done(out_dir+"SOLVER_DONE", std::ios::out); done << snaps_written << " " << inst_written << " " << n_mean << "\n"; done.close();
	print_info("done");
}
