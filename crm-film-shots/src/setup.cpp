// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in October 2026. It is not the original software. Change: my own setup, the NASA CRM-HL aircraft with moving slats and flaps, more cameras.
// Licence: see LICENSE.md.
#include "setup.hpp"

// NASA CRM-HL research aircraft, film shots; required extensions in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES,
// SUBGRID, GRAPHICS (the same switches as in crm-first-pictures).
//
// Same physics as the 38 M cell pictures (the setup in crm-first-pictures): D3Q19, FP16C, Smagorinsky, Re_grid 1e5,
// 70 m/s, lbm_u 0.075, the same box and placement. What is new:
//   - the aircraft is a list of parts (wing-body, two slats, two flaps, gear), each voxelized on its own and unioned,
//     so a stowed element tucked into its cove does not cancel the wing under ray parity;
//   - an optional ground plane for the ground-effect case, modelled by the image method: the whole aircraft is
//     mirrored about the box mid-plane, so the mid-plane is a symmetry plane, which is a free-slip ground. A moving
//     no-slip belt (MOVING_BOUNDARIES) was tried first on a 3.5 M cell test and rejected: at tau = 0.5004 its first
//     fluid layer carried wall-normal velocity noise of 18 % of U_inf and a spurious Q-criterion carpet over the
//     whole floor, upstream of the aircraft too, which did not decay over 4.2 flow-throughs;
//   - more cameras, and field snapshots (u and rho, int16) for the Blender pass.
// Everything comes from film_case.txt next to the executable.

static void place(Mesh* m, const float3& t) { m->translate(t); }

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

// u and rho of every cell, int16: u*1e5 and (rho-1)*1e5. Lattice velocities here stay below 0.3 and density deviations
// below 0.3, so nothing clips, and 1e-5 is 0.013 % of the freestream lattice velocity.
// Only the layers z >= z0 are written: with the image-method ground the lower half is the mirror and is not needed.
static void write_snapshot(LBM& lbm, const string& file, const uint z0) {
	lbm.u.read_from_device();
	lbm.rho.read_from_device();
	const ulong N = lbm.get_N(), n0 = (ulong)z0*(ulong)lbm.get_Nx()*(ulong)lbm.get_Ny();
	vector<short> buf(N-n0);
	create_folder(file);
	std::ofstream out(file, std::ios::out|std::ios::binary);
	char header[256] = {0};
	snprintf(header, sizeof(header), "CRMSNAP2 %u %u %u %llu 100000 100000 %u\n", lbm.get_Nx(), lbm.get_Ny(), lbm.get_Nz(), (unsigned long long)lbm.get_t(), z0);
	out.write(header, 256);
	for(int c=0; c<4; c++) {
		for(ulong n=n0; n<N; n++) {
			const float v = c==0 ? lbm.u.x[n] : c==1 ? lbm.u.y[n] : c==2 ? lbm.u.z[n] : lbm.rho[n]-1.0f;
			buf[n-n0] = (short)clamp((int)lrintf(v*100000.0f), -32767, 32767);
		}
		out.write((const char*)buf.data(), (std::streamsize)((N-n0)*sizeof(short)));
	}
	out.close();
}

// direction from a target to a free camera at azimuth rx and elevation ry (degrees), as FluidX3D builds it:
// Rz = (cos rx cos ry, sin rx cos ry, sin ry); the camera looks along -Rz.
static float3 view_dir(const float rx, const float ry) {
	const float a = radians(rx), e = radians(ry);
	return float3(cos(a)*cos(e), sin(a)*cos(e), sin(e));
}

void main_setup() { // CRM-HL film shots; required extensions in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, GRAPHICS
	const auto t_start = std::chrono::steady_clock::now();
	// ############################################################ configuration ##############################################################################################################
	float alpha_deg = 8.0f, vram_mb = 2000.0f, re_target = 100000.0f;
	float flowthroughs = 3.6f, settle = 1.6f, video_s = 6.0f;
	float zoom_top = 1.20f, zoom_3q = 1.35f, zoom_wide = 0.95f;
	float box_z = 1.0f/3.0f;        // Nz/Nx; the grid budget sets Nx and Ny exactly as in the published run
	float ground_m = 0.0f;          // > 0: free-slip ground (image method) this far below the lowest point of the aircraft
	float snap_n = 0.0f, snap_ft = 1.0f; // field snapshots: how many, spread over the last snap_ft flow-throughs
	float slice_y_m = 16.0f;        // spanwise station of the native velocity slice (body y, metres)
	string out_dir = get_exe_path()+"out/", views = "top,wide,nacelle,rear,front,side,slat";
	vector<string> part_file; vector<int> part_group, part_mirror;
	{
		std::ifstream cfg_stream(get_exe_path()+"film_case.txt", std::ios::in);
		const string cfg((std::istreambuf_iterator<char>(cfg_stream)), std::istreambuf_iterator<char>());
		cfg_stream.close();
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			if(kv[0]=="alpha_deg")    alpha_deg = to_float(kv[1]);
			if(kv[0]=="vram_mb")      vram_mb = to_float(kv[1]);
			if(kv[0]=="re_target")    re_target = to_float(kv[1]);
			if(kv[0]=="flowthroughs") flowthroughs = to_float(kv[1]);
			if(kv[0]=="settle")       settle = to_float(kv[1]);
			if(kv[0]=="video_s")      video_s = to_float(kv[1]);
			if(kv[0]=="zoom_top")     zoom_top = to_float(kv[1]);
			if(kv[0]=="zoom_3q")      zoom_3q = to_float(kv[1]);
			if(kv[0]=="zoom_wide")    zoom_wide = to_float(kv[1]);
			if(kv[0]=="box_z")        box_z = to_float(kv[1]);
			if(kv[0]=="ground_m")     ground_m = to_float(kv[1]);
			if(kv[0]=="snap_n")       snap_n = to_float(kv[1]);
			if(kv[0]=="snap_ft")      snap_ft = to_float(kv[1]);
			if(kv[0]=="slice_y_m")    slice_y_m = to_float(kv[1]);
			if(kv[0]=="out_dir")      out_dir = kv[1];
			if(kv[0]=="views")        views = kv[1];
			if(kv[0]=="part") {       // part = <stl path>|<group 0..3>|<mirror 0/1>
				const vector<string> f = split_regex(kv[1], "\\s*\\|\\s*");
				if(f.size()==3u) { part_file.push_back(f[0]); part_group.push_back(to_int(f[1])); part_mirror.push_back(to_int(f[2])); }
			}
		}
	}
	if(part_file.empty()) { print_info("FAIL: film_case.txt lists no parts"); return; }
	if(out_dir.back()!='/') out_dir += "/";

	// ############################################################ units, identical to the published run ######################################################################################
	const float si_u = 70.0f, si_rho = 1.225f, lbm_u = 0.075f, si_MAC = 7.005f;
	uint3 lbm_N = resolution(float3(1.0f, 1.5f, 1.0f/3.0f), to_uint(vram_mb));
	lbm_N.z = to_uint(box_z*(float)lbm_N.x); // only the height changes, so the cell size is the published one
	const float lbm_len = (float)lbm_N.x;

	// ############################################################ geometry: parts in NASA body millimetres ####################################################################################
	// read_stl without auto-scaling: every part keeps the body frame, so the rigging written by the preparation script
	// survives exactly. Rz(90) takes body x (aft) to lattice +y (the flow direction) and body y (outboard) to -x.
	const float3x3 Rz90 = float3x3(float3(0, 0, 1), radians(90.0f));
	vector<Mesh*> raw;
	for(uint i=0u; i<(uint)part_file.size(); i++) raw.push_back(read_stl(part_file[i], 1.0f, Rz90, float3(0.0f)));
	// The wing-body (part 0) sets the scale: its longest side, the body length, spans Nx cells, as in the published run.
	const float L_mm = raw[0]->get_max_size();
	const float s = lbm_len/L_mm;
	const float si_len = 0.001f*L_mm;
	units.set_m_kg_s(lbm_len, lbm_u, 1.0f, si_len, si_u, si_rho);
	const float lbm_nu = units.nu_from_Re(re_target, lbm_len, lbm_u);
	const float cell_m = si_len/lbm_len;
	print_info("alpha = "+to_string(alpha_deg, 2u)+" deg, grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z)+", body length "+to_string(si_len, 3u)+" m");
	print_info("tau = "+to_string(3.0f*lbm_nu+0.5f, 8u)+", Re_grid = "+to_string(to_uint(re_target))+", cell = "+to_string(1000.0f*cell_m, 1u)+" mm, MAC spans "+to_string(si_MAC/cell_m, 1u)+" cells");
	const float cy = 0.5f*(raw[0]->pmin.y+raw[0]->pmax.y), cz = 0.5f*(raw[0]->pmin.z+raw[0]->pmax.z);

	// Four voxelization groups, merged per group, each mirrored where asked. The probe holds the body points
	// (0,0,0), (1000,0,0), (0,1000,0), (0,0,1000) mm and goes through every transform the parts do, so the
	// post-processing can map lattice coordinates back to the body frame without re-deriving any of this.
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
	// nose-up pitch about the lattice x axis (the span), as in the published run
	for(Mesh* m : all) m->rotate(float3x3(float3(1, 0, 0), radians(-alpha_deg)));
	float3 pmin(1E9f), pmax(-1E9f);
	for(Mesh* g : groups) if(g) {
		g->find_bounds();
		pmin = float3(fmin(pmin.x, g->pmin.x), fmin(pmin.y, g->pmin.y), fmin(pmin.z, g->pmin.z));
		pmax = float3(fmax(pmax.x, g->pmax.x), fmax(pmax.y, g->pmax.y), fmax(pmax.z, g->pmax.z));
	}
	// the published placement: centred in z, nose near the inflow with the wake given the rest of the box
	float3 t(0.0f, -0.5f*(float)lbm_N.y+pmax.y+0.5f*((float)lbm_N.x-(pmax.x-pmin.x)), -0.5f*(pmin.z+pmax.z));
	t += float3(0.5f*(float)lbm_N.x, 0.5f*(float)lbm_N.y, 0.5f*(float)lbm_N.z);
	// image method: the ground is the box mid-plane z_g = (Nz-1)/2, which maps cell centres onto cell centres, so the
	// voxelized aircraft and its image are exact mirror copies on the lattice
	const float z_g = 0.5f*((float)lbm_N.z-1.0f);
	if(ground_m>0.0f) t.z = z_g+ground_m/cell_m-pmin.z;
	for(Mesh* m : all) place(m, t);
	pmin += t; pmax += t;
	if(ground_m>0.0f) {
		for(uint g=0u; g<4u; g++) if(groups[g]) {
			Mesh* m = groups[g];
			Mesh* d = new Mesh(2u*m->triangle_number, float3(0.0f));
			for(uint k=0u; k<m->triangle_number; k++) {
				d->p0[k] = m->p0[k]; d->p1[k] = m->p1[k]; d->p2[k] = m->p2[k];
				d->p0[m->triangle_number+k] = float3(m->p0[k].x, m->p0[k].y, 2.0f*z_g-m->p0[k].z);
				d->p1[m->triangle_number+k] = float3(m->p1[k].x, m->p1[k].y, 2.0f*z_g-m->p1[k].z);
				d->p2[m->triangle_number+k] = float3(m->p2[k].x, m->p2[k].y, 2.0f*z_g-m->p2[k].z);
			}
			d->find_bounds();
			delete m;
			groups[g] = d;
		}
		pmin.z = 2.0f*z_g-pmax.z;
		print_info("ground: free-slip symmetry plane at z = "+to_string(z_g, 1u)+" cells, aircraft "+to_string(ground_m/cell_m, 1u)+" cells above it, image below");
	}
	print_info("aircraft x "+to_string(pmin.x, 1u)+".."+to_string(pmax.x, 1u)+", y "+to_string(pmin.y, 1u)+".."+to_string(pmax.y, 1u)+", z "+to_string(pmin.z, 1u)+".."+to_string(pmax.z, 1u)+" cells");
	if(pmin.z<1.0f||pmax.z>(float)lbm_N.z-2.0f||pmin.y<1.0f||pmax.y>(float)lbm_N.y-2.0f) print_info("WARNING: the aircraft touches the box boundary");

	LBM lbm(lbm_N, lbm_nu);
	// TYPE_X/TYPE_Y bits keep the groups apart during voxelization: the kernel only clears a solid cell that lies
	// outside the CURRENT mesh when its bits equal the current flag, so parts of different groups union instead of
	// erasing each other. Order matters: the X|Y group first, then 0, X, Y.
	const uchar flag_of[4] = { TYPE_S, (uchar)(TYPE_S|TYPE_X), (uchar)(TYPE_S|TYPE_Y), (uchar)(TYPE_S|TYPE_X|TYPE_Y) };
	const int order[4] = { 3, 0, 1, 2 };
	for(int k=0; k<4; k++) if(groups[order[k]]) lbm.voxelize_mesh_on_device(groups[order[k]], flag_of[order[k]]);

	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	ulong solid_cells = 0ull;
	for(ulong n=0ull; n<lbm.get_N(); n++) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		if(lbm.flags[n]&TYPE_S) { lbm.flags[n] = TYPE_S; solid_cells++; }
		else lbm.u.y[n] = lbm_u;
		if(x==0u||x==Nx-1u||y==0u||y==Ny-1u||z==0u||z==Nz-1u) lbm.flags[n] = TYPE_E;
	}
	print_info("solid cells: "+to_string(solid_cells));
	if(solid_cells==0ull) { print_info("FAIL: voxelization produced no solid cells"); return; }

	// what the post-processing needs: grid, units and the body-to-lattice map (from the probe)
	{
		create_folder(out_dir+"frame.txt");
		std::ofstream f(out_dir+"frame.txt", std::ios::out);
		f << "Nx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\ncell_m " << cell_m << "\nlbm_u " << lbm_u << "\nsi_u " << si_u
		  << "\nalpha_deg " << alpha_deg << "\nground_m " << ground_m << "\nground_lattice_z " << (ground_m>0.0f ? z_g : -1.0f) << "\nre_grid " << re_target << "\nlbm_nu " << lbm_nu << "\n";
		const float3 q[4] = { probe->p0[0], probe->p1[0], probe->p2[0], probe->p0[1] };
		for(int j=0; j<4; j++) f << "probe" << j << " " << q[j].x << " " << q[j].y << " " << q[j].z << "\n";
		f.close();
		vector<uchar> fb(lbm.get_N());
		for(ulong n=0ull; n<lbm.get_N(); n++) fb[n] = lbm.flags[n];
		std::ofstream fl(out_dir+"flags.bin", std::ios::out|std::ios::binary);
		fl.write((const char*)fb.data(), (std::streamsize)lbm.get_N());
		fl.close();
	}
	// body point (mm) to lattice coordinates, through the probe
	const float3 P0 = probe->p0[0], Ex = (probe->p1[0]-P0)/1000.0f, Ey = (probe->p2[0]-P0)/1000.0f, Ez = (probe->p0[1]-P0)/1000.0f;
	auto lat = [&](const float bx, const float by, const float bz) { return P0+bx*Ex+by*Ey+bz*Ez; };
	const float3 box_c = float3(0.5f*(float)Nx, 0.5f*(float)Ny, 0.5f*(float)Nz);

	// ############################################################ run ########################################################################################################################
	const float flowthrough = (float)Ny/lbm_u;
	const ulong T_settle = to_ulong(settle*flowthrough);
	const ulong T = to_ulong(flowthroughs*flowthrough);
	const uint n_snap = to_uint(snap_n);
	const ulong T_snap0 = T>to_ulong(snap_ft*flowthrough) ? T-to_ulong(snap_ft*flowthrough) : 0ull;
	const ulong dT_snap = n_snap>0u ? max(1ull, (T-T_snap0)/(ulong)n_snap) : 0ull;
	print_info("one flow-through = "+to_string(to_uint(flowthrough))+" steps = "+to_string(flowthrough*units.si_t(1ull), 3u)+" s; settle "+to_string(T_settle)+", record to "+to_string(T)
	          +(n_snap ? ", "+to_string(n_snap)+" snapshots every "+to_string(dT_snap)+" steps from "+to_string(T_snap0) : ""));
	print_info("setup took "+to_string(seconds_since(t_start), 1u)+" s");

	const vector<string> want = split_regex(views, "\\s*,\\s*");
	auto has = [&](const string& v) { for(const string& w : want) if(w==v) return true; return false; };
	// free-camera targets, in body millimetres; the right wing is the mirrored copy at lattice +x
	const float3 c_wing  = lat(36000.0f, 0.0f, 5000.0f);
	const float3 c_slat  = lat(35500.0f, -16000.0f, 5400.0f);   // outboard slat, mirrored side
	const float3 c_sect  = lat(38200.0f, -slice_y_m*1000.0f, 5300.0f);
	const float3 c_mid   = lat(34000.0f, 0.0f, 4000.0f);
	const float span = pmax.x-pmin.x, length = pmax.y-pmin.y;
	const int slice_x = clamp(to_int(lat(0.0f, -slice_y_m*1000.0f, 0.0f).x), 1, (int)Nx-2);
	auto free_cam = [&](const float3& target, const float rx, const float ry, const float dist, const float fov) {
		lbm.graphics.set_camera_free(target+dist*view_dir(rx, ry)-box_c, rx, ry, fov);
	};

	lbm.run(0u, T);
	double t_frames = 0.0, t_snaps = 0.0;
	ulong next_snap = n_snap ? T_snap0 : T+1ull;
	uint snaps_written = 0u;
	const auto t_loop = std::chrono::steady_clock::now();
	while(lbm.get_t()<T_settle) lbm.run(min(2000ull, T_settle-lbm.get_t()), T);
	print_info("settled after "+to_string(seconds_since(t_loop), 1u)+" s; recording");
	while(lbm.get_t()<T) {
		if(lbm.graphics.next_frame(T-T_settle, video_s)) {
			const auto t0 = std::chrono::steady_clock::now();
			lbm.graphics.visualization_modes = VIS_FLAG_SURFACE|VIS_Q_CRITERION;
			lbm.graphics.slice_mode = 0;
			if(has("top"))     { lbm.graphics.set_camera_centered(0.0f, 90.0f, 55.0f, zoom_top);   lbm.graphics.write_frame(out_dir+"frames/top/"); }
			if(has("wide"))    { lbm.graphics.set_camera_centered(-70.0f, 26.0f, 55.0f, zoom_wide); lbm.graphics.write_frame(out_dir+"frames/wide/"); }
			if(has("nacelle")) { lbm.graphics.set_camera_centered(-38.0f, 20.0f, 55.0f, zoom_3q);   lbm.graphics.write_frame(out_dir+"frames/nacelle/"); }
			if(has("rear"))    { free_cam(c_wing, 90.0f, 25.0f, 1.25f*span, 55.0f);                 lbm.graphics.write_frame(out_dir+"frames/rear/"); }
			if(has("front"))   { free_cam(c_wing, -90.0f, 3.0f, 1.15f*span, 55.0f);                 lbm.graphics.write_frame(out_dir+"frames/front/"); }
			if(has("side"))    { free_cam(c_mid, 180.0f, 6.0f, 1.05f*length, 50.0f);                lbm.graphics.write_frame(out_dir+"frames/side/"); }
			if(has("slat"))    { free_cam(c_slat, -35.0f, 32.0f, 0.30f*span, 50.0f);                lbm.graphics.write_frame(out_dir+"frames/slat/"); }
			if(has("section")) {
				lbm.graphics.visualization_modes = VIS_FLAG_SURFACE|VIS_FIELD;
				lbm.graphics.field_mode = 0; lbm.graphics.slice_mode = 1; lbm.graphics.slice_x = slice_x;
				free_cam(c_sect, 0.0f, 12.0f, 0.20f*span, 50.0f);
				lbm.graphics.write_frame(out_dir+"frames/section/");
			}
			t_frames += seconds_since(t0);
		}
		if(lbm.get_t()>=next_snap&&snaps_written<n_snap) {
			const auto t0 = std::chrono::steady_clock::now();
			char name[32]; snprintf(name, sizeof(name), "snap/snap_%04u.bin", snaps_written);
			write_snapshot(lbm, out_dir+name, ground_m>0.0f ? (uint)max(0, (int)z_g-2) : 0u);
			snaps_written++;
			next_snap += dT_snap;
			t_snaps += seconds_since(t0);
		}
		lbm.run(1u, T);
	}
	const double wall = seconds_since(t_loop);
	print_info("TIMING solve+render "+to_string(wall, 1u)+" s, of which frames "+to_string(t_frames, 1u)+" s and snapshots "+to_string(t_snaps, 1u)+" s ("+to_string(snaps_written)+"); "
	           +to_string((double)lbm.get_N()*(double)T/fmax(wall-t_frames-t_snaps, 1.0)/1E6, 0u)+" MLUPs net");
	print_info("done");
}
