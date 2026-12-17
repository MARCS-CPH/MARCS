# Earth, 81 layers, surface layer with albedo 0.34 (`earth_surface_k81_a_034`, earlier `w81_a034`)

Companion of `earth_surface_k81_a_013`: the same model with only the albedo changed (`ALBEDO=0.34` instead of 0.13; the deck and the held water profile
differ in nothing else). Rosseland-depth grid of 81 layers; the lowest layer is the planet surface, modelled as an extra layer with its own
temperature T_surf (`SURFAC=2`), Lambertian albedo below 4 um, a surface energy balance and a damped Newton step on T_surf.
Pressure-broadened opacities for CO2, H2O, CH4 (air), O3, N2O. Water is held on a pressure profile taken from earlier converged models
(`noneq_init_abund.dat`); convection is on (`KORT=5`), `LATENT=0`, `CNDNSA=0`, `VIRGA=1` (no condensation feedback on Earth).
Chemistry: KROME network `full_network_earth_v5`.

## Provenance
- Source: `marcs_new_surface.f` (sha256 starts 11afb69c), binary `marcs_earth_surf_alb` built 2026-12-12 (ifort 19.1.1.217), the same binary as for `earth_surface_k81_a_013`.
- Job 1352966, ran 2026-12-14 on astro2_long: `COMPLETED`, 2 h 32 min for 81 iterations (log time).
- `marcsh check`: `VERDICT: CONVERGED`, 81/100 iterations. The last five temperature corrections were -2.2, -1.5, -3.3, 1.3, 1.0 K
  (threshold `TCONV` 2.0 K). T_surf varied by about 1.4 K (standard deviation of the last 10 iterations).
  Warning in every run of this network: 6 species with a source but no sink (printed once at start).
- The run used the earlier script name `execute_scripts/runmarcs_earth_surface_w81_a034` (identical setup). The run script in this folder is the
  `earth_surface_k81_a_013` one with the albedo and paths changed; it has not been rerun, so there is no byte-identical rerun check as for a_013.

## Result (iteration 81)
| Quantity | Value |
|---|---|
| Surface pressure (last layer) | 0.592 bar |
| T_surf / lowest-layer T | 278.6 K / 268.0 K |
| Cold trap | 207 K at 0.21 bar |
| Warm layer | 244 K at 1.2 mbar (Earth: about 270 K) |
| Height | the model is about 6.3 km thinner than the US standard atmosphere between the same pressures (cold warm layer, g = 1000 cm/s2 from `GRAV=3.00`) |
| CO2 | about 615 ppm, estimated from the a_013 value (632 ppm at 0.574 bar); the CO2 line is a fixed density, so the mixing ratio follows the bottom pressure |

Compared with a_013 (T_surf 296.4 K, cold trap 216 K at 0.18 bar) the higher albedo cools the surface by about 18 K and the cold trap by 9 K.

## Files
`earth_surface_k81_a_034.input` deck; `start.arciv` start model (the same 81-layer start as a_013); `noneq_init_abund.dat` held abundances; `noneq_surface_flux.dat` surface fluxes
(`species flux[molec cm-2 s-1] vdep[cm/s]`); `elabund_modern_earth_5xH2O.dat` element abundances; `stellar_spectrum_solar_modern_16937.dat`;
`marcs2ggchem.in` GGchem template; `call_virga.py`, `virga2marcs_script.py` VIRGA drivers (FSED=5);
`mol_names_pb_allair.dat` opacity list; `runmarcs_earth_surface_k81_a_034` run script (build recipe in its header).

## Build
Build GGchem first and without `-j` (module order matters): `(cd GGchem/src16 && make)`. Then follow the header of the run script.

## Data outside the repository (cluster paths in `mol_names_pb_allair.dat`)
- Broadened tables `CO2/H2O/CH4/O3/N2O_air_v3`: `/lustre/astro/tbalduin/pressure_broadening/tables/`.
- Ten species from `/groups/astro/tbalduin/marcs_opac_converter/combined_UV_IR/output/combined/`; the rest from `/lustre/hpc/astro/uffegj/marcs_sw/OS/3D2025/`.

## Known limits
Surface pressure is 0.59 bar, not 1 bar: the 81-layer grid ends at a fixed Rosseland depth. The warm layer is about 25 K too cold.
`marcs_new_surface.f` does not have the Newton-guard and step-limiter fixes ported to `marcs.f` (`MIHAL_GUARD` and related).
`mol_names_pb_allair.dat` has header count 75 but 81 entries, so N2O (entry 77) is never read.
