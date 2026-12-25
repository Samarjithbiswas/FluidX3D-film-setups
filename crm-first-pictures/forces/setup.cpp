// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in September 2026. It is not the original software. Change: my own setup, forces on the NASA CRM-HL aircraft. The other example setups of the original file are left out.
// Licence: see LICENSE.md.
#include "setup.hpp"

void main_setup() { // CRM-HL force sweep; required extensions in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD
	// ############################################################ read the run configuration from a file next to the exe ########################################################################
	// The angle of attack, grid budget and step count come from crm_config.txt
	// rather than from constants, so a sweep is a loop over runs instead of a
	// loop over rebuilds. They are NOT taken from the command line: FluidX3D
	// already reads main_arguments as a list of OpenCL device IDs (lbm.cpp:658),
	// so an argument here would be parsed as a device selection.
	float alpha_deg = 8.0f;   // angle of attack, degrees, positive = nose up
	float vram_mb   = 1000.0f;// grid budget; sets the resolution via resolution()
	float steps     = 20000.0f;
	float report    = 500.0f; // print the running force every this many steps
	float flowthroughs = 0.0f;// if > 0, sets the run length instead of `steps`
	string stl_name = "crm-hl_reference_ldg.stl"; // geometry, relative to ../stl/
	string tag = "";          // free-form label carried through to the CSV
	float re_target = 0.0f;   // if > 0, set viscosity from THIS Reynolds number instead of from air
	{
		// Read the file directly rather than through read_file(): read_file()
		// calls print_error() when the file is missing, and print_error() on
		// Windows waits for the Enter key before exiting, which would hang a
		// scripted sweep instead of failing it.
		std::ifstream cfg_stream(get_exe_path()+"crm_config.txt", std::ios::in);
		const string cfg((std::istreambuf_iterator<char>(cfg_stream)), std::istreambuf_iterator<char>());
		cfg_stream.close();
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			if(kv[0]=="alpha_deg") alpha_deg = to_float(kv[1]);
			if(kv[0]=="vram_mb"  ) vram_mb   = to_float(kv[1]);
			if(kv[0]=="steps"    ) steps     = to_float(kv[1]);
			if(kv[0]=="report"   ) report    = to_float(kv[1]);
			if(kv[0]=="flowthroughs") flowthroughs = to_float(kv[1]);
			if(kv[0]=="stl")       stl_name  = kv[1];
			if(kv[0]=="tag")       tag       = kv[1];
			if(kv[0]=="re_target") re_target = to_float(kv[1]);
		}
	}

	// ############################################################ CRM-HL reference quantities, full scale ####################################################################################
	// From the NASA CRM-HL definition. MAC = 275.8 in, semi-span = 1156.75 in,
	// Sref/2 = 297360 in^2. Converted here to SI. The aspect ratio these imply,
	// b^2/Sref = 58.76^2/383.69 = 9.0, matches NASA's stated AR of 9.0, which is
	// the only independent check available on the three numbers.
	const float si_Sref = 383.69f;  // m^2, FULL aircraft (both wings) since the half model is mirrored below
	const float si_MAC  = 7.005f;   // m
	const float si_len  = 64.593f;  // m, longest dimension of the STL; read_stl scales THIS, not the span

	// ############################################################ flow conditions ############################################################################################################
	const float si_u   = 70.0f;     // m/s, representative landing approach speed
	const float si_nu  = 1.48E-5f;  // m^2/s, air at sea level
	const float si_rho = 1.225f;    // kg/m^3
	const float lbm_u  = 0.075f;    // lattice velocity; keeps Mach low enough for the LBM equation of state

	const uint3 lbm_N = resolution(float3(1.0f, 1.5f, 1.0f/3.0f), to_uint(vram_mb));
	const float lbm_len = 1.0f*(float)lbm_N.x; // model longest dimension, in cells
	units.set_m_kg_s(lbm_len, lbm_u, 1.0f, si_len, si_u, si_rho);
	// Viscosity: two options, and the choice is the whole accuracy story.
	//
	// re_target = 0 uses the viscosity of real air. On this grid that gives
	// Re_MAC ~ 3.3e7 and a relaxation time of 0.50000024, which is the LBM
	// stability floor. At that tau the scheme carries no physical viscosity at
	// all and the result is whatever Smagorinsky and FP16 rounding produce.
	//
	// re_target > 0 instead sets the viscosity the GRID can actually support,
	// via nu = L*u/Re with L the model length in cells. This is not the flight
	// Reynolds number and the run must not be described as if it were, but it
	// puts tau in a range where the forces mean something.
	const float lbm_nu = re_target>0.0f ? units.nu_from_Re(re_target, lbm_len, lbm_u) : units.nu(si_nu);
	print_info("tau = "+to_string(3.0f*lbm_nu+0.5f, 8u)+", Re_grid = "+to_string(to_uint(lbm_len*lbm_u/lbm_nu)));

	const float cell_m = si_len/lbm_len;
	print_info("alpha = "+to_string(alpha_deg, 2u)+" deg, grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z));
	print_info("cell size = "+to_string(1000.0f*cell_m, 1u)+" mm, MAC spans "+to_string(si_MAC/cell_m, 1u)+" cells");
	print_info("Re_MAC = "+to_string(to_uint(units.si_Re(si_MAC, si_u, si_nu)))+", lbm_nu = "+to_string(lbm_nu, 8u));

	LBM lbm(lbm_N, lbm_nu);

	// ############################################################ geometry ###################################################################################################################
	// NASA ships a HALF aircraft. It is read, centred on x=0, then mirrored
	// across the x=0 plane to make the full aircraft. The mirror is a 180 deg
	// rotation about x followed by a point inversion, whose composition is
	// (x,y,z) -> (-x,y,z), i.e. a reflection in x and not a rotation.
	// The rigging variants are separate STLs written by a separate script. They
	// are scaled by their own longest dimension, exactly like the reference,
	// so a rigging change does not silently rescale the aircraft.
	print_info("geometry: "+stl_name);
	Mesh* half = read_stl(get_exe_path()+"../stl/"+stl_name, lbm.size(), float3(0.0f), float3x3(float3(0, 0, 1), radians(90.0f)), lbm_len);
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

	// Freestream runs along +y, so the nose points toward -y. A rotation about
	// +x by theta sends the nose at (0,-L,0) to (0,-L cos, -L sin), so a
	// NEGATIVE theta lifts the nose. Hence radians(-alpha_deg) for nose-up.
	// The sign is checked after the run: CL must rise with alpha.
	mesh->rotate(float3x3(float3(1, 0, 0), radians(-alpha_deg)));
	mesh->translate(float3(0.0f, 0.0f, -0.5f*(mesh->pmin.z+mesh->pmax.z)));
	mesh->translate(float3(0.0f, -0.5f*lbm.size().y+mesh->pmax.y+0.5f*(lbm.size().x-(mesh->pmax.x-mesh->pmin.x)), 0.0f));
	mesh->translate(lbm.center());
	lbm.voxelize_mesh_on_device(mesh);

	// object_force() sums over cells carrying a marker flag, so the solid cells
	// produced by voxelization must additionally be tagged TYPE_X.
	ulong solid_cells = 0ull;
	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	for(ulong n=0ull; n<lbm.get_N(); n++) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		if(lbm.flags[n]&TYPE_S) { lbm.flags[n] |= TYPE_X; solid_cells++; }
		else lbm.u.y[n] = lbm_u;
		if(x==0u||x==Nx-1u||y==0u||y==Ny-1u||z==0u||z==Nz-1u) lbm.flags[n] = TYPE_E; // all non periodic
	}
	print_info("solid cells: "+to_string(solid_cells)+" ("+to_string(100.0f*(float)solid_cells/(float)lbm.get_N(), 3u)+"% of domain)");
	// Not print_error(): that blocks on Enter under Windows. Reporting and
	// returning lets the driver see the message and move to the next case.
	if(solid_cells==0ull) { print_info("FAIL: voxelization produced no solid cells; check the STL path and scale"); return; }

	// ############################################################ run and measure ############################################################################################################
	const float q = 0.5f*si_rho*si_u*si_u*si_Sref; // dynamic pressure times reference area
	// Run length in FLOW-THROUGHS, not steps, whenever a grid study is being
	// run. One flow-through is Ny/lbm_u steps, and Ny scales with the grid, so
	// a fixed step count gives a fine grid FEWER flow-throughs than a coarse
	// one: at 30,000 steps the 250 MB case gets 7.6 and the 3000 MB case 3.3.
	// Differences between grids would then be partly convergence rather than
	// resolution, which is the one thing a grid study must not confound.
	const float flowthrough = (float)lbm.get_Ny()/lbm_u;
	const ulong T = flowthroughs>0.0f ? to_ulong(flowthroughs*flowthrough)
	                                  : to_ulong(steps);
	const ulong dT = flowthroughs>0.0f ? (T/30ull>0ull ? T/30ull : 1ull)
	                                   : to_ulong(report);
	// The flow starts impulsively, so the first samples are dominated by the
	// starting pressure wave rather than by the aircraft. One flow-through is
	// Ny/lbm_u steps; averaging begins only after HALF the run, and the number
	// of flow-throughs completed by then is printed so it can be judged.
	print_info("one flow-through = "+to_string(to_uint(flowthrough))+" steps; run is "+to_string((float)T/flowthrough, 2u)+" flow-throughs");
	const ulong T_avg = T/2ull;
	double sL=0.0, sD=0.0, sLL=0.0, sDD=0.0; ulong ns=0ull;
	print_info("t, CL, CD, Cside, L/D");
	lbm.run(0u, T);
	while(lbm.get_t()<T) {
		lbm.run(dT, T);
		const float3 F = lbm.object_force(TYPE_S|TYPE_X);
		// Freestream is +y and up is +z, so drag is Fy and lift is Fz. Fx is the
		// side force: the aircraft is symmetric about x=0, so a converged run
		// must give Cside near zero. A large Cside means the mirrored half did
		// not voxelize, or the mesh is off-centre in the box.
		const float CD = units.si_F(F.y)/q;
		const float CL = units.si_F(F.z)/q;
		const float CY = units.si_F(F.x)/q;
		if(lbm.get_t()>=T_avg) { sL+=CL; sD+=CD; sLL+=(double)CL*CL; sDD+=(double)CD*CD; ns++; }
		print_info(to_string(lbm.get_t())+", "+to_string(CL, 4u)+", "+to_string(CD, 4u)+", "+to_string(CY, 4u)+", "+to_string(CD!=0.0f?CL/CD:0.0f, 2u));
	}
	if(ns>0ull) {
		const double mL=sL/(double)ns, mD=sD/(double)ns;
		// Standard deviation over the averaging window. This is the honest error
		// bar on the mean: if it is the same size as the mean, the run has not
		// converged and the mean is not a result.
		const double dL=sqrt(fmax(0.0, sLL/(double)ns-mL*mL)), dD=sqrt(fmax(0.0, sDD/(double)ns-mD*mD));
		print_info("MEAN over last "+to_string(ns)+" samples: CL = "+to_string((float)mL, 4u)+" +/- "+to_string((float)dL, 4u)+", CD = "+to_string((float)mD, 4u)+" +/- "+to_string((float)dD, 4u));
		const string csv = get_exe_path()+"crm_results.csv";
		std::ifstream probe(csv, std::ios::in); const bool exists = probe.good(); probe.close();
		std::ofstream out(csv, std::ios::app);
		if(!exists) out << "alpha_deg,vram_mb,re_target,Nx,Ny,Nz,steps,CL,CL_sd,CD,CD_sd\n";
		out << (tag==""?"ref":tag) << "," << alpha_deg << "," << vram_mb << "," << re_target << "," << lbm.get_Nx() << "," << lbm.get_Ny() << "," << lbm.get_Nz()
		    << "," << T << "," << mL << "," << dL << "," << mD << "," << dD << "\n";
		out.close();
		print_info("appended to crm_results.csv");
	}
	print_info("done");
}
