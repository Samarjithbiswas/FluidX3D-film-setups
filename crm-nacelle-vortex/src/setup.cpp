// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in October 2026. It is not the original software. Change: my own setup, the wing and engine nacelle of the NASA CRM-HL aircraft.
// Licence: see LICENSE.md.
#include "setup.hpp"

// Nacelle-vortex run for the NASA CRM-HL research aircraft: a box around the inboard wing and the engine nacelle instead of the
// whole aircraft, so the grid is about 2.5 times finer than the 126 mm whole-aircraft run (crm-fine-grid).
// Required extensions in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID; GRAPHICS and FORCE_FIELD off.
//
//
// What differs from the setup in crm-fine-grid:
//   - the box is given in NASA body millimetres (x aft, y outboard on the left wing, z up) and cut through the aircraft:
//     the fuselage passes through the front and back faces, the wing through the outboard face, and the inboard face
//     is the symmetry plane y = 0. Every face is an equilibrium boundary at the freestream (as in the setup in crm-fine-grid).
//   - the aircraft is NOT rotated: the angle of attack is in the freestream, u = U (0, cos a, sin a) in the lattice,
//     so the box does not have to hold the pitched aircraft. The renderer turns the scene by -alpha about the span.
//   - Re is set on the mean aerodynamic chord (7.005 m), not the body length.
//   - snapshots: the same one-byte Q and speed fields (header CRMQS1) as the setup in crm-fine-grid, but at a fixed step spacing
//     after the settling time, so frame spacing is a case setting; no time mean, no forces.
// Lattice <-> body: lattice x = (y1 - y)/c, lattice y = (x - x0)/c, lattice z = (z - z0)/c (cell centres at integers),
// a proper rotation (body y outboard -> lattice -x), with c the cell size in mm. frame.txt records it.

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

// One byte of Q and one of speed per cell, exactly as the setup in crm-fine-grid write_qs (Q byte 127.5 = q_level, 63.75 = 0,
// 255 = 3 q_level; speed byte 255 = 2 U_inf). Q uses FluidX3D's stencil (central differences without the 1/2).
static void write_qs(LBM& lbm, const string& file, const float q_level, const float lbm_u) {
	lbm.u.read_from_device();
	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N(), sxy = (ulong)Nx*(ulong)Ny;
	vector<uchar> q8(N), s8(N);
	const float* ux = lbm.lbm_domain[0]->u.data(); const float* uy = ux+N; const float* uz = ux+2ull*N;
	const uchar* fl = lbm.lbm_domain[0]->flags.data();
	parallel_for(Nz, [&](uint z) {
		for(uint y=0u; y<Ny; y++) for(uint x=0u; x<Nx; x++) {
			const ulong n = (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx;
			const float sp = sqrt(ux[n]*ux[n]+uy[n]*uy[n]+uz[n]*uz[n]);
			s8[n] = (uchar)clamp((int)lrintf(sp/lbm_u*0.5f*255.0f), 0, 255);
			if(x==0u||y==0u||z==0u||x==Nx-1u||y==Ny-1u||z==Nz-1u||(fl[n]&TYPE_S)) { q8[n] = 64u; continue; }
			const ulong xp=n+1ull, xm=n-1ull, yp=n+(ulong)Nx, ym=n-(ulong)Nx, zp=n+sxy, zm=n-sxy;
			const float dxx=ux[xp]-ux[xm], dxy=ux[yp]-ux[ym], dxz=ux[zp]-ux[zm];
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

void main_setup() { // CRM-HL nacelle-vortex run; required extensions in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID
	const auto t_start = std::chrono::steady_clock::now();
	// ############################################################ configuration ##############################################################################################################
	float alpha_deg = 17.05f, re_mac = 30000.0f, cell_mm = 50.0f, mac_mm = 7005.0f, si_u = 70.0f, lbm_u = 0.075f;
	float bx0 = 12000.0f, bx1 = 52000.0f, by0 = 0.0f, by1 = 20000.0f, bz0 = -5000.0f, bz1 = 12000.0f;
	float settle = 2.0f, snap_n = 3.0f, snap_every = 200.0f, q_level = 1.085E-5f, max_seconds = 0.0f, max_cells_m = 120.0f;
	string out_dir = get_exe_path()+"out/";
	vector<string> part_file; vector<int> part_group;
	{
#pragma warning(suppress: 4996)
		const char* env = getenv("NV_CASE");
		const string path = env!=nullptr&&string(env)!="" ? string(env) : get_exe_path()+"nv_case.txt";
		std::ifstream cfg_stream(path, std::ios::in);
		if(!cfg_stream.good()) { print_info("FAIL: cannot read case file "+path); return; }
		const string cfg((std::istreambuf_iterator<char>(cfg_stream)), std::istreambuf_iterator<char>());
		cfg_stream.close();
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			if(kv[0]=="alpha_deg")   alpha_deg = to_float(kv[1]);
			if(kv[0]=="re_mac")      re_mac = to_float(kv[1]);
			if(kv[0]=="cell_mm")     cell_mm = to_float(kv[1]);
			if(kv[0]=="mac_mm")      mac_mm = to_float(kv[1]);
			if(kv[0]=="si_u")        si_u = to_float(kv[1]);
			if(kv[0]=="lbm_u")       lbm_u = to_float(kv[1]);
			if(kv[0]=="box_x0")      bx0 = to_float(kv[1]);
			if(kv[0]=="box_x1")      bx1 = to_float(kv[1]);
			if(kv[0]=="box_y0")      by0 = to_float(kv[1]);
			if(kv[0]=="box_y1")      by1 = to_float(kv[1]);
			if(kv[0]=="box_z0")      bz0 = to_float(kv[1]);
			if(kv[0]=="box_z1")      bz1 = to_float(kv[1]);
			if(kv[0]=="settle")      settle = to_float(kv[1]);
			if(kv[0]=="snap_n")      snap_n = to_float(kv[1]);
			if(kv[0]=="snap_every")  snap_every = to_float(kv[1]);
			if(kv[0]=="q_level")     q_level = to_float(kv[1]);
			if(kv[0]=="max_seconds") max_seconds = to_float(kv[1]);
			if(kv[0]=="max_cells_m") max_cells_m = to_float(kv[1]);
			if(kv[0]=="out_dir")     out_dir = kv[1];
			if(kv[0]=="part") {      // part = <stl path>|<group 0..3>
				const vector<string> f = split_regex(kv[1], "\\s*\\|\\s*");
				if(f.size()==2u) { part_file.push_back(f[0]); part_group.push_back(to_int(f[1])); }
			}
		}
	}
	if(part_file.empty()) { print_info("FAIL: the case file lists no parts"); return; }
	if(out_dir.back()!='/') out_dir += "/";

	// ############################################################ grid and units #############################################################################################################
	const uint3 lbm_N = uint3(to_uint((by1-by0)/cell_mm), to_uint((bx1-bx0)/cell_mm), to_uint((bz1-bz0)/cell_mm));
	const double cells = (double)lbm_N.x*(double)lbm_N.y*(double)lbm_N.z;
	if(cells>1E6*(double)max_cells_m) { print_info("FAIL: "+to_string(cells/1E6, 1u)+" M cells is above the "+to_string(max_cells_m, 0u)+" M cell limit of the case"); return; }
	const float mac_cells = mac_mm/cell_mm, cell_m = 0.001f*cell_mm;
	units.set_m_kg_s(mac_cells, lbm_u, 1.0f, 0.001f*mac_mm, si_u, 1.225f);
	const float lbm_nu = units.nu_from_Re(re_mac, mac_cells, lbm_u);
	const float ca = cosf(radians(alpha_deg)), sa = sinf(radians(alpha_deg));
	print_info("alpha = "+to_string(alpha_deg, 2u)+" deg, grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z)+" = "+to_string(cells/1E6, 2u)+" M cells of "+to_string(cell_mm, 1u)+" mm");
	print_info("tau = "+to_string(3.0f*lbm_nu+0.5f, 8u)+", Re on the MAC = "+to_string(to_uint(re_mac))+", MAC spans "+to_string(mac_cells, 1u)+" cells, Q level "+to_string(q_level, 9u));

	// ############################################################ geometry: NASA body millimetres -> lattice ##################################################################################
	vector<vector<Mesh*>> per_group(4);
	for(uint i=0u; i<(uint)part_file.size(); i++) {
		Mesh* m = read_stl(part_file[i], 1.0f, float3x3(1.0f), float3(0.0f));
		for(uint k=0u; k<m->triangle_number; k++) {
			float3* p[3] = { &m->p0[k], &m->p1[k], &m->p2[k] };
			for(int j=0; j<3; j++) { const float3 b = *p[j]; *p[j] = float3((by1-b.y)/cell_mm, (b.x-bx0)/cell_mm, (b.z-bz0)/cell_mm); }
		}
		m->find_bounds();
		per_group[clamp(part_group[i], 0, 3)].push_back(m);
	}
	// the voxelizer works in cell-index coordinates (kernel voxelize_mesh: position(xyz) + offset = xyz), as mapped above
	vector<Mesh*> groups(4, nullptr);
	for(uint g=0u; g<4u; g++) if(!per_group[g].empty()) groups[g] = merge(per_group[g]);

	LBM lbm(lbm_N, lbm_nu);
	// TYPE_X/TYPE_Y bits keep the groups apart during voxelization (as the setup in crm-fine-grid); order: X|Y group, then 0, X, Y
	const uchar flag_of[4] = { TYPE_S, (uchar)(TYPE_S|TYPE_X), (uchar)(TYPE_S|TYPE_Y), (uchar)(TYPE_S|TYPE_X|TYPE_Y) };
	const int order[4] = { 3, 0, 1, 2 };
	for(int k=0; k<4; k++) if(groups[order[k]]) lbm.voxelize_mesh_on_device(groups[order[k]], flag_of[order[k]]);

	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N();
	ulong solid_cells = 0ull;
	for(ulong n=0ull; n<N; n++) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		if(lbm.flags[n]&TYPE_S) { lbm.flags[n] = TYPE_S; solid_cells++; }
		else { lbm.u.y[n] = lbm_u*ca; lbm.u.z[n] = lbm_u*sa; }
		if(x==0u||x==Nx-1u||y==0u||y==Ny-1u||z==0u||z==Nz-1u) { lbm.flags[n] = TYPE_E; lbm.u.x[n] = 0.0f; lbm.u.y[n] = lbm_u*ca; lbm.u.z[n] = lbm_u*sa; }
	}
	print_info("solid cells: "+to_string(solid_cells)+" ("+to_string(100.0*(double)solid_cells/(double)N, 2u)+" %)");
	if(solid_cells==0ull) { print_info("FAIL: voxelization produced no solid cells"); return; }

	{ // grid, units and the body <-> lattice map for the post-processing and the renderer
		create_folder(out_dir+"frame.txt");
		std::ofstream f(out_dir+"frame.txt", std::ios::out);
		f << "Nx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\ncell_mm " << cell_mm << "\ncell_m " << cell_m << "\nlbm_u " << lbm_u
		  << "\nsi_u " << si_u << "\nalpha_deg " << alpha_deg << "\nre_mac " << re_mac << "\nmac_mm " << mac_mm << "\nlbm_nu " << lbm_nu
		  << "\nq_level " << q_level << "\nbox_x0 " << bx0 << "\nbox_x1 " << bx1 << "\nbox_y0 " << by0 << "\nbox_y1 " << by1 << "\nbox_z0 " << bz0 << "\nbox_z1 " << bz1
		  << "\nmap lattice_x=(box_y1-body_y)/cell_mm lattice_y=(body_x-box_x0)/cell_mm lattice_z=(body_z-box_z0)/cell_mm\n";
		f.close();
		std::ofstream fl(out_dir+"flags.bin", std::ios::out|std::ios::binary);
		fl.write((const char*)lbm.lbm_domain[0]->flags.data(), (std::streamsize)N);
		fl.close();
	}

	// ############################################################ run ########################################################################################################################
	const float flowthrough = (float)Ny/lbm_u;
	const ulong T_settle = to_ulong(settle*flowthrough);
	const uint n_snap = to_uint(snap_n);
	const ulong dT_snap = max(1ull, to_ulong(snap_every));
	const ulong T = T_settle+(n_snap>0u ? (ulong)(n_snap-1u)*dT_snap : 0ull);
	print_info("one flow-through = "+to_string(to_uint(flowthrough))+" steps = "+to_string(flowthrough*units.si_t(1ull), 3u)+" s; settle "+to_string(T_settle)+" steps, then "
	          +to_string(n_snap)+" snapshots every "+to_string(dT_snap)+" steps ("+to_string((float)dT_snap*units.si_t(1ull), 4u)+" s), run to "+to_string(T));
	print_info("setup took "+to_string(seconds_since(t_start), 1u)+" s");

	lbm.run(0u, T);
	double t_snaps = 0.0;
	uint snaps_written = 0u;
	const auto t_loop = std::chrono::steady_clock::now();
	ulong next_snap = T_settle;
	while(snaps_written<n_snap) {
		const ulong now = lbm.get_t();
		if(now<next_snap) {
			const ulong chunk = min(next_snap-now, 2000ull); // short chunks, so the wall-clock limit and divergence are checked
			lbm.run(chunk, T);
			if(max_seconds>0.0f&&seconds_since(t_loop)>max_seconds) { print_info("FAIL: wall-clock limit of "+to_string(max_seconds, 0u)+" s reached at step "+to_string(lbm.get_t())); return; }
			continue;
		}
		if(snaps_written==0u) { // divergence check once, before the first snapshot: a NaN anywhere in u
			lbm.u.read_from_device();
			const float* U = lbm.lbm_domain[0]->u.data();
			ulong bad = 0ull;
			for(ulong n=0ull; n<3ull*N; n+=97ull) if(!(U[n]==U[n])||fabs(U[n])>0.5f) bad++;
			if(bad>0ull) { print_info("FAIL: the flow diverged ("+to_string(bad)+" sampled bad values) at step "+to_string(now)); return; }
		}
		const auto t0 = std::chrono::steady_clock::now();
		char name[48];
		snprintf(name, sizeof(name), "qs/qs_%04u.bin", snaps_written);
		write_qs(lbm, out_dir+name, q_level, lbm_u);
		snaps_written++;
		next_snap += dT_snap;
		t_snaps += seconds_since(t0);
	}
	const double wall = seconds_since(t_loop);
	print_info("TIMING solve "+to_string(wall, 1u)+" s, of which snapshots "+to_string(t_snaps, 1u)+" s ("+to_string(snaps_written)+"); "
	           +to_string((double)N*(double)T/fmax(wall-t_snaps, 1.0)/1E6, 0u)+" MLUPs net");
	std::ofstream done(out_dir+"SOLVER_DONE", std::ios::out); done << snaps_written << " " << T << "\n"; done.close();
	print_info("done");
}
