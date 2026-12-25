// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in November 2026. It is not the original software. Change: my own setup, the test wing above a moving floor.
// Licence: see LICENSE.md.
#include "setup.hpp"

// The test wing of the winglets setup with a moving floor. Changes from that setup, nothing else altered:
//   floor_h > 0: the z = 0 cell plane is a no-penetration wall moving with the free stream (TYPE_S, u = U, as the root wall),
//   and the pitch centre (root quarter chord) sits floor_h cells above it; floor_h = 0: free air as in the winglets setup (z_r = Nz/2).
//   nowing = 1: empty box (floor check).
// Required in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD, MOVING_BOUNDARIES; GRAPHICS off.
// Lattice: x = free stream, y = span (root wall at y = 0), z = up.
//
// Test wing: aspect ratio 9 (full span), taper 0.3, 30 deg quarter-chord sweep, NACA 0012 section, no
// twist, no dihedral; semi-span s cells. Winglet: 0.1 s long, canted 15 deg outward from the vertical, root chord = wing tip
// chord, taper 0.5, 30 deg quarter-chord sweep, NACA 0012, no toe, no twist. The geometry is voxelized analytically at the cell
// centres (inside test of the section), with a minimum half thickness of hmin cells so thin trailing edges and the winglet tip
// stay closed. The whole wing is pitched nose-up by alpha about the root quarter chord.
// Root wall: the y = 0 cell plane is a no-penetration wall moving with the free stream (TYPE_S, u = U): it stops flow through the
// plane of symmetry without growing a boundary layer from the inlet. It is not an exact symmetry plane (the wall also holds
// u = U, w = 0 next to the wing root); the film looks at the tip.
// Far field: x = 0, x = Nx-1, z = 0, z = Nz-1, y = Ny-1 are equilibrium boundaries at the free stream.
// Wing cells are flagged TYPE_S|TYPE_X so that object_force sums the wing alone (without its first cell row at the wall, see below).
//
// Outputs (out_dir): frame.txt (all parameters and geometry), forces.csv (CL, CD of the wing on the plain wing's half area),
// planes/mean_XX.bin (time-averaged u_x, u_y, u_z float32 in the y-z planes at the listed x stations, averaged from avg_from on),
// qs/qs_NNNN.bin (signed-sqrt Q byte + cross-flow speed byte over the crop box, every snap_every steps from snap_from on),
// solid.bin (the wing's cells over the crop box, 1 byte per cell), SOLVER_DONE.

static double seconds_since(const std::chrono::steady_clock::time_point& t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }
static void write_header(std::ofstream& out, const string& text) { char h[256] = {0}; snprintf(h, sizeof(h), "%s\n", text.c_str()); out.write(h, 256); }
static float naca(const float x) { return x<=0.0f||x>=1.0f ? 0.0f : 0.6f*(0.2969f*sqrt(x)-0.1260f*x-0.3516f*x*x+0.2843f*x*x*x-0.1015f*x*x*x*x); }

void main_setup() { // required in defines.hpp: FP16C, EQUILIBRIUM_BOUNDARIES, SUBGRID, FORCE_FIELD, MOVING_BOUNDARIES
	const auto t_start = std::chrono::steady_clock::now();
	float semi = 300.0f, AR = 9.0f, taper = 0.3f, sweep_deg = 30.0f, alpha_deg = 6.0f, winglet = 0.0f;
	float wl_len = 0.1f, wl_cant_deg = 15.0f, wl_taper = 0.5f, hmin = 0.75f;
	float lx = 700.0f, ly = 400.0f, lz = 190.0f, x_root_le = 120.0f, re = 100000.0f, lbm_u = 0.075f;
	float settle_ct = 12.0f, avg_ct = 12.0f, snap_from_ct = 14.0f, snap_n = 200.0f, snap_every = 25.0f, force_every = 20.0f, avg_every = 100.0f;
	float crop_x0 = 100.0f, crop_y0 = 150.0f, max_seconds = 0.0f, floor_h = 0.0f, nowing = 0.0f;
	string out_dir = get_exe_path()+"out/";
	{
#pragma warning(suppress: 4996)
		const char* env = getenv("WL_CASE");
		const string path = env!=nullptr&&string(env)!="" ? string(env) : get_exe_path()+"wl_case.txt";
		std::ifstream cs(path, std::ios::in);
		if(!cs.good()) { print_info("FAIL: cannot read case file "+path); return; }
		const string cfg((std::istreambuf_iterator<char>(cs)), std::istreambuf_iterator<char>());
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			const string& k = kv[0];
			if(k=="out_dir") { out_dir = kv[1]; continue; }
			const float v = to_float(kv[1]);
			if(k=="semi") semi = v; if(k=="AR") AR = v; if(k=="taper") taper = v; if(k=="sweep_deg") sweep_deg = v;
			if(k=="alpha_deg") alpha_deg = v; if(k=="winglet") winglet = v; if(k=="wl_len") wl_len = v; if(k=="wl_cant_deg") wl_cant_deg = v;
			if(k=="wl_taper") wl_taper = v; if(k=="hmin") hmin = v; if(k=="lx") lx = v; if(k=="ly") ly = v; if(k=="lz") lz = v;
			if(k=="x_root_le") x_root_le = v; if(k=="re") re = v; if(k=="lbm_u") lbm_u = v; if(k=="settle_ct") settle_ct = v;
			if(k=="avg_ct") avg_ct = v; if(k=="snap_from_ct") snap_from_ct = v; if(k=="snap_n") snap_n = v; if(k=="snap_every") snap_every = v;
			if(k=="force_every") force_every = v; if(k=="avg_every") avg_every = v; if(k=="crop_x0") crop_x0 = v; if(k=="crop_y0") crop_y0 = v;
			if(k=="max_seconds") max_seconds = v; if(k=="floor_h") floor_h = v; if(k=="nowing") nowing = v;
		}
	}
	if(out_dir.back()!='/') out_dir += "/";
	const uint3 lbm_N = uint3(to_uint(lx), to_uint(ly), to_uint(lz));
	const float s = semi, cr = 4.0f*s/(AR*(1.0f+taper)), ct = cr*taper, cmean = 0.5f*(cr+ct), S_half = s*0.5f*(cr+ct);
	const float tsw = tan(radians(sweep_deg)), al = radians(alpha_deg), ca = cos(al), sa = sin(al);
	const float Lw = wl_len*s, cw = cos(radians(wl_cant_deg)), sw = sin(radians(wl_cant_deg));
	const float lbm_nu = lbm_u*cmean/re;
	const ulong T_ct = to_ulong(cmean/lbm_u); // steps per convective time (mean chord / U)
	const float x_r = x_root_le+0.25f*cr, z_r = floor_h>0.0f ? floor_h : 0.5f*(float)lbm_N.z; // pitch centre: root quarter chord
	print_info("grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z)+" = "+to_string((double)lbm_N.x*lbm_N.y*lbm_N.z/1E6, 2u)+" M cells, semi-span "+to_string(s, 0u)
	           +", root chord "+to_string(cr, 1u)+", tip chord "+to_string(ct, 1u)+", mean chord "+to_string(cmean, 1u)+", alpha "+to_string(alpha_deg, 3u)+" deg, "+(winglet!=0.0f ? "WINGLET" : "PLAIN TIP")
	           +", Re "+to_string(re, 0u)+", tau "+to_string(3.0f*lbm_nu+0.5f, 6u)+", one c/U = "+to_string(T_ct)+" steps");

	LBM lbm(lbm_N, lbm_nu);
	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N();
	const uchar FW = (uchar)(TYPE_S|TYPE_X);
	auto inside = [&](const float xw, const float yw, const float zw) { // world (lattice) point -> inside the wing?
		if(nowing!=0.0f) return false;
		const float dx = xw-x_r, dz = zw-z_r;
		const float xb = dx*ca-dz*sa, zb = dx*sa+dz*ca, yb = yw; // body frame: undo the nose-up pitch
		if(yb<=s) { // wing panel
			const float c = cr+(ct-cr)*fmax(yb, 0.0f)/s, xle = fmax(yb, 0.0f)*tsw-0.25f*c, xi = (xb-xle)/c;
			if(xi>0.0f&&xi<1.0f&&fabs(zb)<fmax(c*naca(xi), hmin)) return true;
		}
		if(winglet!=0.0f) {
			const float eta = (yb-s)*sw+zb*cw, zeta = (yb-s)*cw-zb*sw;
			if(eta>=0.0f&&eta<=Lw) {
				const float c = ct*(1.0f+(wl_taper-1.0f)*eta/Lw), xle = s*tsw+eta*tsw-0.25f*c, xi = (xb-xle)/c;
				if(xi>0.0f&&xi<1.0f&&fabs(zeta)<fmax(c*naca(xi), hmin)) return true;
			}
		}
		return false;
	};
	parallel_for(N, [&](ulong n) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		// root wall first: the wing starts at y = 1, so no wing cell has a (periodic) link to the far-side boundary at y = Ny-1
		if(y==0u) { lbm.u.x[n] = lbm_u; lbm.flags[n] = TYPE_S; return; } // root wall moving with the free stream
		if(floor_h>0.0f&&z==0u) { lbm.u.x[n] = lbm_u; lbm.flags[n] = TYPE_S; return; } // floor moving with the free stream
		// the wing's first cell row (y = 1) touches the moving wall: its links to the wall carry the wall's free-stream momentum,
		// which the momentum-exchange sum would count as drag on the wing. That row is solid but left out of the wing's force sum.
		if(inside((float)x, (float)y, (float)z)) { lbm.flags[n] = y==1u ? (uchar)(TYPE_S|TYPE_Y) : FW; return; }
		lbm.u.x[n] = lbm_u;
		if(x==0u||x==Nx-1u||z==0u||z==Nz-1u||y==Ny-1u) lbm.flags[n] = TYPE_E;
	});
	ulong solid = 0ull, solid_wl = 0ull;
	for(ulong n=0ull; n<N; n++) if(lbm.flags[n]==FW) { solid++; uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z); if((float)y>s+0.5f) solid_wl++; }
	// tip geometry in the world frame (for the post-processing): trailing edge of the wing tip, top of the winglet
	auto world = [&](const float xb, const float yb, const float zb) { return float3(x_r+xb*ca+zb*sa, yb, z_r-xb*sa+zb*ca); };
	const float3 tip_le = world(s*tsw-0.25f*ct, s, 0.0f), tip_te = world(s*tsw+0.75f*ct, s, 0.0f);
	const float cwt = ct*wl_taper;
	const float3 wl_top_te = world(s*tsw+Lw*tsw+0.75f*cwt, s+Lw*sw, Lw*cw);
	print_info("wing cells "+to_string(solid)+" (outboard of the tip: "+to_string(solid_wl)+"), tip trailing edge at x "+to_string(tip_te.x, 1u)+", z "+to_string(tip_te.z, 1u));
	if(nowing==0.0f&&(solid==0ull||(winglet!=0.0f&&solid_wl==0ull))) { print_info("FAIL: empty geometry"); return; }
	// crop box for the film snapshots: x from crop_x0 to the outlet, y from crop_y0 to the far side, all z
	const uint cx0 = min(to_uint(crop_x0), Nx-1u), cy0 = min(to_uint(crop_y0), Ny-1u);
	const uint CX = Nx-cx0, CY = Ny-cy0, CZ = Nz;
	const ulong CN = (ulong)CX*CY*CZ;
	// mean planes: x stations behind the tip trailing edge, in mean chords
	const float st_c[6] = { -0.5f, 0.25f, 0.5f, 1.0f, 2.0f, 3.0f };
	vector<uint> px; for(int i=0; i<6; i++) { const float xx = tip_te.x+st_c[i]*cmean; if(xx>1.0f&&xx<(float)Nx-2.0f) px.push_back(to_uint(xx)); }
	const ulong sp = (ulong)Ny*Nz;
	vector<double> acc(px.size()*3ull*sp, 0.0); uint n_acc = 0u;
	{
		create_folder(out_dir+"frame.txt");
		std::ofstream f(out_dir+"frame.txt", std::ios::out);
		f << "Nx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\nsemi " << s << "\nAR " << AR << "\ntaper " << taper << "\nsweep_deg " << sweep_deg << "\nalpha_deg " << alpha_deg << "\nfloor_h " << floor_h << "\nz_r_used " << z_r << "\nnowing " << nowing
		  << "\nwinglet " << winglet << "\nwl_len " << wl_len << "\nwl_cant_deg " << wl_cant_deg << "\nwl_taper " << wl_taper << "\nhmin " << hmin
		  << "\nroot_chord " << cr << "\ntip_chord " << ct << "\nmean_chord " << cmean << "\nS_half " << S_half << "\nx_root_le " << x_root_le << "\nx_r " << x_r << "\nz_r " << z_r
		  << "\nlbm_u " << lbm_u << "\nlbm_nu " << lbm_nu << "\nre " << re << "\nsteps_per_ct " << T_ct << "\nsolid_cells " << solid << "\nsolid_cells_outboard " << solid_wl
		  << "\ntip_le_x " << tip_le.x << "\ntip_le_z " << tip_le.z << "\ntip_te_x " << tip_te.x << "\ntip_te_z " << tip_te.z
		  << "\nwl_top_te_x " << wl_top_te.x << "\nwl_top_te_y " << wl_top_te.y << "\nwl_top_te_z " << wl_top_te.z
		  << "\ncrop_x0 " << cx0 << "\ncrop_y0 " << cy0 << "\ncrop_nx " << CX << "\ncrop_ny " << CY << "\ncrop_nz " << CZ << "\nsnap_every " << snap_every << "\ncross_ref " << 0.75f*lbm_u
		  << "\nq_ref " << sq(lbm_u/cmean) << "\nplanes";
		for(uint i=0u; i<(uint)px.size(); i++) f << " " << px[i];
		f << "\n";
		vector<uchar> sb(CN);
		parallel_for(CZ, [&](uint z) { for(uint y=0u; y<CY; y++) for(uint x=0u; x<CX; x++) sb[(ulong)x+((ulong)y+(ulong)z*CY)*CX] = lbm.flags[(ulong)(x+cx0)+((ulong)(y+cy0)+(ulong)z*Ny)*(ulong)Nx]==FW ? 1u : 0u; });
		std::ofstream so(out_dir+"solid.bin", std::ios::out|std::ios::binary);
		write_header(so, "WLSO1 "+to_string(CX)+" "+to_string(CY)+" "+to_string(CZ)+" "+to_string(cx0)+" "+to_string(cy0));
		so.write((const char*)sb.data(), (std::streamsize)CN); so.close();
	}
	const ulong T_avg0 = to_ulong(settle_ct*(float)T_ct), T = T_avg0+to_ulong(avg_ct*(float)T_ct);
	const ulong T_sn0 = to_ulong(snap_from_ct*(float)T_ct), dT_sn = max(1ull, to_ulong(snap_every)), dT_f = max(1ull, to_ulong(force_every)), dT_a = max(1ull, to_ulong(avg_every));
	const float qa = 0.5f*lbm_u*lbm_u*S_half; // rho = 1
	print_info("average from step "+to_string(T_avg0)+" to "+to_string(T)+", "+to_string(to_uint(snap_n))+" snapshots every "+to_string(dT_sn)+" steps from "+to_string(T_sn0)+", crop "+to_string(CX)+"x"+to_string(CY)+"x"+to_string(CZ)
	           +"; setup "+to_string(seconds_since(t_start), 1u)+" s");
	std::ofstream fc(out_dir+"forces.csv", std::ios::out);
	fc << "step,ct,CL,CD\n";
	lbm.run(0u, T);
	const auto t_loop = std::chrono::steady_clock::now();
	double t_io = 0.0; uint k_snap = 0u;
	const float q_ref = sq(lbm_u/cmean), cross_ref = 0.75f*lbm_u;
	while(true) {
		const ulong now = lbm.get_t();
		if(now%dT_f==0ull) {
			const float3 F = lbm.object_force(FW);
			const float CL = F.z/qa, CD = F.x/qa;
			fc << now << "," << (float)now/(float)T_ct << "," << CL << "," << CD << "\n";
			if(!(CL==CL)||fabs(CL)>50.0f) { fc.close(); print_info("FAIL: force diverged at step "+to_string(now)); return; }
		}
		const bool do_avg = now>=T_avg0&&(now-T_avg0)%dT_a==0ull;
		const bool do_sn = now>=T_sn0&&(now-T_sn0)%dT_sn==0ull&&k_snap<to_uint(snap_n);
		if(do_avg||do_sn) {
			const auto t0 = std::chrono::steady_clock::now();
			lbm.u.read_from_device();
			const float* ux = lbm.lbm_domain[0]->u.data(); const float* uy = ux+N; const float* uz = ux+2ull*N;
			auto idx = [&](const uint x, const uint y, const uint z) { return (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx; };
			if(do_avg) {
				parallel_for((uint)px.size(), [&](uint i) {
					double* a = acc.data()+(ulong)i*3ull*sp;
					for(uint z=0u; z<Nz; z++) for(uint y=0u; y<Ny; y++) { const ulong n = idx(px[i], y, z), m = (ulong)y+(ulong)z*Ny; a[m] += ux[n]; a[sp+m] += uy[n]; a[2ull*sp+m] += uz[n]; }
				});
				n_acc++;
			}
			if(do_sn) {
				vector<uchar> q8(CN), s8(CN);
				parallel_for(CZ, [&](uint zz) {
					for(uint yy=0u; yy<CY; yy++) for(uint xx=0u; xx<CX; xx++) {
						const uint x = xx+cx0, y = yy+cy0, z = zz;
						const ulong c = (ulong)xx+((ulong)yy+(ulong)zz*CY)*CX, n = idx(x, y, z);
						s8[c] = (uchar)clamp((int)lrintf(sqrt(uy[n]*uy[n]+uz[n]*uz[n])/cross_ref*255.0f), 0, 255);
						if(x==0u||y==0u||z==0u||x==Nx-1u||y==Ny-1u||z==Nz-1u) { q8[c] = 128u; continue; }
						const ulong xp=idx(x+1u,y,z), xm=idx(x-1u,y,z), yp=idx(x,y+1u,z), ym=idx(x,y-1u,z), zp=idx(x,y,z+1u), zm=idx(x,y,z-1u);
						const float dxx=0.5f*(ux[xp]-ux[xm]), dxy=0.5f*(ux[yp]-ux[ym]), dxz=0.5f*(ux[zp]-ux[zm]);
						const float dyx=0.5f*(uy[xp]-uy[xm]), dyy=0.5f*(uy[yp]-uy[ym]), dyz=0.5f*(uy[zp]-uy[zm]);
						const float dzx=0.5f*(uz[xp]-uz[xm]), dzy=0.5f*(uz[yp]-uz[ym]), dzz=0.5f*(uz[zp]-uz[zm]);
						const float om2 = sq(dzy-dyz)+sq(dxz-dzx)+sq(dyx-dxy);
						const float ss = sq(dxx)+sq(dyy)+sq(dzz)+0.5f*(sq(dxy+dyx)+sq(dxz+dzx)+sq(dyz+dzy));
						const float Q = 0.25f*om2-0.5f*ss, qn = sqrt(fabs(Q)/q_ref);
						q8[c] = (uchar)clamp((int)lrintf(128.0f+(Q>=0.0f ? 1.0f : -1.0f)*fmin(127.0f, 127.0f*qn/10.0f)), 1, 255); // byte 255 = sqrt(Q/q_ref) 10
					}
				});
				char name[64];
				snprintf(name, sizeof(name), "qs/qs_%04u.bin", k_snap);
				create_folder(out_dir+name);
				std::ofstream out(out_dir+name+string(".part"), std::ios::out|std::ios::binary);
				write_header(out, "WLQS1 "+to_string(CX)+" "+to_string(CY)+" "+to_string(CZ)+" "+to_string(now)+" "+to_string(q_ref, 9u)+" "+to_string(cross_ref, 6u)+" sqrtQ/10 cross/0.75U");
				out.write((const char*)q8.data(), (std::streamsize)CN); out.write((const char*)s8.data(), (std::streamsize)CN);
				out.close(); std::rename((out_dir+name+string(".part")).c_str(), (out_dir+name).c_str());
				k_snap++;
			}
			t_io += seconds_since(t0);
		}
		if(now>=T) break;
		if(max_seconds>0.0f&&seconds_since(t_loop)>max_seconds) { fc.close(); print_info("FAIL: wall-clock limit at step "+to_string(now)); return; }
		ulong next = min(T, (now/dT_f+1ull)*dT_f);
		next = min(next, now<T_avg0 ? T_avg0 : T_avg0+((now-T_avg0)/dT_a+1ull)*dT_a);
		if(k_snap<to_uint(snap_n)) next = min(next, now<T_sn0 ? T_sn0 : T_sn0+((now-T_sn0)/dT_sn+1ull)*dT_sn);
		lbm.run(next-now, T);
	}
	fc.close();
	for(uint i=0u; i<(uint)px.size(); i++) {
		vector<float> m(3ull*sp);
		for(ulong j=0ull; j<3ull*sp; j++) m[j] = (float)(acc[(ulong)i*3ull*sp+j]/(double)max(1u, n_acc));
		char name[64]; snprintf(name, sizeof(name), "planes/mean_%02u.bin", i);
		create_folder(out_dir+name);
		std::ofstream pl(out_dir+name, std::ios::out|std::ios::binary);
		write_header(pl, "WLPL1 "+to_string(Ny)+" "+to_string(Nz)+" "+to_string(px[i])+" "+to_string(n_acc)+" ux uy uz float32 y fastest");
		pl.write((const char*)m.data(), (std::streamsize)(m.size()*sizeof(float))); pl.close();
	}
	const double wall = seconds_since(t_loop);
	print_info("TIMING "+to_string(wall, 1u)+" s, io "+to_string(t_io, 1u)+" s, "+to_string(k_snap)+" snapshots, "+to_string(n_acc)+" averaged fields, "+to_string((double)N*(double)T/fmax(wall-t_io, 1.0)/1E6, 0u)+" MLUPs");
	std::ofstream done(out_dir+"SOLVER_DONE", std::ios::out); done << k_snap << " " << T << " " << n_acc << "\n"; done.close();
	print_info("done");
}
