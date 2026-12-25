// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in September 2026. It is not the original software. Change: my own setup, pictures of the swirling air around the NASA CRM-HL aircraft. The other example setups of the original file are left out.
// Licence: see LICENSE.md.
#include "setup.hpp"

#ifdef BENCHMARK
#include "info.hpp"
#endif // BENCHMARK

void main_setup() { // CRM-HL Q-criterion visualisation; required extensions in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, GRAPHICS
	// ############################################################ configuration ##############################################################################################################
	// Same crm_config.txt as the force setup, so a visualisation run is the
	// same physical case as a measured one rather than a separate thing that
	// only looks right.
	float alpha_deg = 8.0f;
	float vram_mb   = 2000.0f;
	float re_target = 100000.0f;
	float flowthroughs = 5.0f;   // total run length
	float settle    = 1.6f;      // flow-throughs to discard before recording
	float video_s   = 14.0f;
	float ZOOM_TOP = 1.05f, ZOOM_3Q = 1.35f, ZOOM_WIDE = 0.95f;     // seconds of 60 fps video to export
	{
		std::ifstream cfg_stream(get_exe_path()+"crm_config.txt", std::ios::in);
		const string cfg((std::istreambuf_iterator<char>(cfg_stream)), std::istreambuf_iterator<char>());
		cfg_stream.close();
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			if(kv[0]=="alpha_deg")    alpha_deg = to_float(kv[1]);
			if(kv[0]=="vram_mb")      vram_mb   = to_float(kv[1]);
			if(kv[0]=="re_target")    re_target = to_float(kv[1]);
			if(kv[0]=="flowthroughs") flowthroughs = to_float(kv[1]);
			if(kv[0]=="settle")       settle    = to_float(kv[1]);
			if(kv[0]=="video_s")      video_s   = to_float(kv[1]);
			if(kv[0]=="zoom_top")     ZOOM_TOP  = to_float(kv[1]);
			if(kv[0]=="zoom_3q")      ZOOM_3Q   = to_float(kv[1]);
			if(kv[0]=="zoom_wide")    ZOOM_WIDE = to_float(kv[1]);
		}
	}

	const float si_Sref = 383.69f, si_MAC = 7.005f, si_len = 64.593f;
	const float si_u = 70.0f, si_nu = 1.48E-5f, si_rho = 1.225f, lbm_u = 0.075f;

	const uint3 lbm_N = resolution(float3(1.0f, 1.5f, 1.0f/3.0f), to_uint(vram_mb));
	const float lbm_len = 1.0f*(float)lbm_N.x;
	units.set_m_kg_s(lbm_len, lbm_u, 1.0f, si_len, si_u, si_rho);
	const float lbm_nu = units.nu_from_Re(re_target, lbm_len, lbm_u);
	print_info("alpha = "+to_string(alpha_deg, 2u)+" deg, grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z));
	print_info("tau = "+to_string(3.0f*lbm_nu+0.5f, 8u)+", Re_grid = "+to_string(to_uint(re_target)));
	print_info("cell size = "+to_string(1000.0f*si_len/lbm_len, 1u)+" mm, MAC spans "+to_string(si_MAC/(si_len/lbm_len), 1u)+" cells");

	LBM lbm(lbm_N, lbm_nu);

	// ############################################################ geometry, identical to the force setup #####################################################################################
	Mesh* half = read_stl(get_exe_path()+"../stl/crm-hl_reference_ldg.stl", lbm.size(), float3(0.0f), float3x3(float3(0, 0, 1), radians(90.0f)), lbm_len);
	half->translate(float3(-0.5f*(half->pmax.x-half->pmin.x), 0.0f, 0.0f));
	Mesh* mesh = new Mesh(2u*half->triangle_number, float3(0.0f));
	for(uint i=0u; i<half->triangle_number; i++) {
		mesh->p0[i] = half->p0[i];
		mesh->p1[i] = half->p1[i];
		mesh->p2[i] = half->p2[i];
	}
	half->rotate(float3x3(float3(1, 0, 0), radians(180.0f)));
	for(uint i=0u; i<half->triangle_number; i++) {
		mesh->p0[half->triangle_number+i] = -half->p0[i];
		mesh->p1[half->triangle_number+i] = -half->p1[i];
		mesh->p2[half->triangle_number+i] = -half->p2[i];
	}
	delete half;
	mesh->find_bounds();
	mesh->rotate(float3x3(float3(1, 0, 0), radians(-alpha_deg)));
	mesh->translate(float3(0.0f, 0.0f, -0.5f*(mesh->pmin.z+mesh->pmax.z)));
	mesh->translate(float3(0.0f, -0.5f*lbm.size().y+mesh->pmax.y+0.5f*(lbm.size().x-(mesh->pmax.x-mesh->pmin.x)), 0.0f));
	mesh->translate(lbm.center());
	// Where the aircraft ACTUALLY sits, measured after every translation.
	// The model is deliberately placed upstream so the wake has room, so
	// the box centre lies well aft of the nose. set_camera_centered()
	// looks at the BOX centre, which is why the top-down view cropped the
	// nose clean off the frame.
	mesh->find_bounds();
	const float3 ac = 0.5f*(mesh->pmin+mesh->pmax);
	const float ac_len = mesh->pmax.y-mesh->pmin.y;
	const float ac_span = mesh->pmax.x-mesh->pmin.x;
	print_info("aircraft y "+to_string(mesh->pmin.y, 1u)+" to "+to_string(mesh->pmax.y, 1u)+" of "+to_string((float)lbm_N.y, 1u)+" cells");
	print_info("aircraft length "+to_string(ac_len, 1u)+", span "+to_string(ac_span, 1u)+" cells");
	lbm.voxelize_mesh_on_device(mesh);

	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	ulong solid_cells = 0ull;
	for(ulong n=0ull; n<lbm.get_N(); n++) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		if(lbm.flags[n]&TYPE_S) solid_cells++;
		else lbm.u.y[n] = lbm_u;
		if(x==0u||x==Nx-1u||y==0u||y==Ny-1u||z==0u||z==Nz-1u) lbm.flags[n] = TYPE_E;
	}
	print_info("solid cells: "+to_string(solid_cells));
	if(solid_cells==0ull) { print_info("FAIL: voxelization produced no solid cells"); return; }

	// ############################################################ render ####################################################################################################################
	// VIS_Q_CRITERION draws an isosurface of the second invariant of the
	// velocity gradient, coloured by velocity. That is the standard way to see
	// vortices: it isolates regions where rotation dominates strain, so the
	// wake structure shows up instead of a fog of velocity magnitude.
	lbm.graphics.visualization_modes = VIS_FLAG_SURFACE|VIS_Q_CRITERION;

	const float flowthrough = (float)Ny/lbm_u;
	const ulong T_settle = to_ulong(settle*flowthrough);
	const ulong T = to_ulong(flowthroughs*flowthrough);
	print_info("one flow-through = "+to_string(to_uint(flowthrough))+" steps");
	print_info("settling for "+to_string(T_settle)+" steps, then recording to "+to_string(T));

	// The wake has to exist before it is worth filming. Recording from step
	// zero would spend the first third of the video on the starting transient,
	// which is an artefact of the impulsive start and not the flow.
	lbm.run(0u, T);
	while(lbm.get_t() < T_settle) lbm.run(min(2000ull, T_settle-lbm.get_t()), T);
	print_info("settled; recording");

	while(lbm.get_t() < T) {
		if(lbm.graphics.next_frame(T-T_settle, video_s)) {
			// set_camera_centered() orbits the BOX centre at distance
			// 0.5*max(N)/zoom. set_camera_free() sets a position but takes its view
			// DIRECTION from the angles, not a look-at point, so repositioning the
			// free cameras without recomputing angles pointed them at empty space.
			// Centred mode is used instead, with the zoom chosen by measurement:
			// the aircraft sits upstream of the box centre (y 11 to 349 of 505),
			// so a zoom tight enough to fill the frame cropped the nose.
			lbm.graphics.set_camera_centered(0.0f, 90.0f, 55.0f, ZOOM_TOP);
			lbm.graphics.write_frame(get_exe_path()+"export/top/");
			lbm.graphics.set_camera_centered(-38.0f, 20.0f, 55.0f, ZOOM_3Q);
			lbm.graphics.write_frame(get_exe_path()+"export/nacelle/");
			lbm.graphics.set_camera_centered(-70.0f, 26.0f, 55.0f, ZOOM_WIDE);
			lbm.graphics.write_frame(get_exe_path()+"export/wide/");
		}
		lbm.run(1u, T);
	}
	print_info("done");
}
