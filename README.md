# FluidX3D-film-setups

The flow simulations behind my short films on cars, aircraft and jets. Each folder is one version of
the program I ran, with the setup, the settings and one to three example cases.

**The solver is not mine.** It is [FluidX3D](https://github.com/ProjectPhysX/FluidX3D) by
Dr. Moritz Lehmann. This repository holds only the files I changed, as its licence asks when
results from an altered version are published. Each file is marked as altered.

All versions start from the same FluidX3D commit,
[`9f3a995`](https://github.com/ProjectPhysX/FluidX3D/tree/9f3a995599740082690ace8cdc7a82b0396adddd) (7 September 2026).

## Which film used which folder

| Film | Folder |
|---|---|
| [Road car vs race car: the air around a McLaren 720S](https://www.samarjithbiswas.com/watch/road_vs_race_mclaren.html) | `car-and-aircraft-tunnel` |
| [This smoke was not filmed: a computed wind tunnel around a supercar](https://www.samarjithbiswas.com/watch/smoke_tunnel_car.html) | `car-and-aircraft-tunnel` |
| [F-22: the cloud in the turn](https://www.samarjithbiswas.com/watch/f22_vapour_cloud.html) | `car-and-aircraft-tunnel` |
| [Why do fighter jets make their own clouds?](https://www.youtube.com/watch?v=dFYU1oj-F8s) and its [Short](https://www.youtube.com/shorts/ne0CLJitS90) | cloud: `car-and-aircraft-tunnel`, streamlines: `aircraft-tunnel-split-grid` |
| [How the F-35B lands straight down](https://www.samarjithbiswas.com/watch/f35b_hover.html) | `hover-and-jets` |
| [Where landing noise really comes from](https://www.samarjithbiswas.com/watch/landing_noise.html) | `landing-noise` |
| [AeroPhon](https://www.samarjithbiswas.com/aerophon.html), and one shot in [How Engineers Make Airplanes Quieter](https://www.samarjithbiswas.com/watch/aircraft_noise.html) | `crm-first-pictures` |

The film about wake vortices has its own repository, [WakeVortexPair](https://github.com/Samarjithbiswas/WakeVortexPair).

## What I changed

| Folder | What it computes | Files changed |
|---|---|---|
| `car-and-aircraft-tunnel` | Air around a car or an aircraft; moving road and turning wheels are possible | setup, defines, kernel, lbm |
| `aircraft-tunnel-split-grid` | The same, with the grid split in pieces so that a larger one fits on one card | setup, defines, kernel, lbm |
| `quiet-car` | The same tunnel, with pressure probes on the side of a car | setup, defines, kernel, lbm |
| `hover-and-jets` | Jets from a hovering aircraft over a deck, and free jets | setup, defines, kernel, lbm |
| `landing-noise` | Sound from a landing gear and a wing section | setup, defines, kernel, lbm |
| `landing-gear-smoke` | Air behind a landing gear, saved in blocks with restart files | setup, defines, kernel, lbm |
| `open-rotor` | Two rows of blades turning against each other | setup, defines, kernel, lbm |
| `wing-tip-vortex` | The vortex behind a wing tip, as in a NASA wind-tunnel test | setup, defines, lbm, opencl |
| `winglets` | A wing with a plain tip or a winglet | setup, defines, lbm |
| `ground-effect` | The same wing above a moving floor | setup, defines, lbm |
| `airfoil-spoiler` | An airfoil with an opening spoiler | setup, defines, lbm |
| `crm-first-pictures` | NASA's CRM-HL research aircraft: swirls, and in `forces` the force runs | setup, defines |
| `crm-film-shots` | The same aircraft with separate slats and flaps, and more cameras | setup, defines |
| `crm-fine-grid` | The same aircraft on a finer grid, saved for 3D pictures | setup, defines, lbm |
| `crm-nacelle-vortex` | Only the wing and engine nacelle of that aircraft | setup, defines, lbm |

What the changes in the core files do:

- `defines.hpp`: switches on and off, nothing else.
- `lbm.cpp`: choose the graphics card by name with `AN_REQUIRE_DEVICE`, and stop if it is not there. Where the kernel is changed too, extra settings are passed on to it.
- `opencl.hpp`: open only the card named in `AN_REQUIRE_DEVICE`.
- `kernel.cpp`: a layer at the edges of the box that soaks up waves (`AN_SPONGE`). In the tunnel and hover folders also a correction for the force on moving walls, such as a turning wheel.

## How to run one

1. Get FluidX3D at the commit above.
2. Copy the files from the folder's `src` over the ones in its `src` folder, and compile it as its own documentation says.
3. Point the program to a case file with the environment variable below, and start it.

| Folder | Case file |
|---|---|
| `car-and-aircraft-tunnel`, `aircraft-tunnel-split-grid`, `quiet-car`, `hover-and-jets`, `landing-noise`, `landing-gear-smoke` | `AN_CASE` |
| `winglets`, `ground-effect` | `WL_CASE` |
| `wing-tip-vortex` | `CHOW_CASE` |
| `airfoil-spoiler` | `AF_CASE` |
| `open-rotor` | `ORN_CASE` |
| `crm-fine-grid` | `CRM_HQ_CASE` |
| `crm-nacelle-vortex` | `NV_CASE` |
| `crm-first-pictures`, `crm-film-shots` | `crm_config.txt` or `film_case.txt` next to the program |

**The shapes are not included.** The car and aircraft models belong to other people, so lines such as
`geometry/mask3d.u8` in the case files point to files you have to make yourself. The CRM-HL geometry is
available from NASA. `winglets`, `ground-effect`, `wing-tip-vortex` and `airfoil-spoiler` need no shape file.

The `defines.hpp` files store the flow in 16 bits (`FP16C`), except in `landing-noise`, which used 32 bits.
Some small checks for the tunnel and hover films also ran in 32 bits; for that, switch `FP16C` off.
For `crm-first-pictures/forces`, the switches are named in the first line of its `main_setup`.

## What they cannot tell you

These runs show how the air moves. The Reynolds numbers are far below those of the full-size cars and
aircraft, the walls have no special treatment, and air at high speed is outside what this method covers.
They are not a source of drag or lift figures for any vehicle.

## Licence

These files are part of FluidX3D and stay under its licence, see `LICENSE.md`: public research,
education and personal use, no commercial use, no military use.

Samarjith Biswas, [samarjithbiswas.com](https://samarjithbiswas.com)
