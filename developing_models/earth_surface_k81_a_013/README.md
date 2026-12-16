# Earth, 81 layers, surface layer with albedo 0.13 (`earth_surface_k81_a_013`, earlier `w81_a013`)

Reference model of the surface work. Rosseland-depth grid of 81 layers; the lowest layer is the planet surface,
modelled as an extra layer with its own temperature T_surf (`SURFAC=2`), Lambertian albedo below 4 um (`ALBEDO=0.13`),
a surface energy balance and a damped Newton step on T_surf. Pressure-broadened opacities for CO2, H2O, CH4 (air), O3, N2O.
Water is held on a pressure profile taken from earlier converged models (`noneq_init_abund.dat`); convection is on (`KORT=5`),
`LATENT=0`, `CNDNSA=0`, `VIRGA=1` (no condensation feedback on Earth). Chemistry: KROME network `full_network_earth_v5`.

## Provenance
- Source: `marcs_new_surface.f` (sha256 starts 11afb69c), built as `marcs_earth_surf_alb` on 2026-12-12 (ifort 19.1.1.217).
- Job 1352947, ran 2026-12-14 on astro2_long: `COMPLETED`, 2 h 04 min for 65 iterations.
- `marcsh check`: `VERDICT: CONVERGED`, 65/100 iterations. The last five temperature corrections were 13.5, -9.4, -3.1, -1.9, -1.8 K
  (threshold `TCONV` 2.0 K), so it passed only on the final iteration. T_surf varied by about 2 K (standard deviation of the last 10 iterations).
  Warning in every run of this network: 6 species with a source but no sink (printed once at the start).

## Result (iteration 65)
| Quantity | Value |
|---|---|
| Surface pressure (last layer) | 0.574 bar |
| T_surf / lowest-layer T | 296.4 K / 282.2 K |
| Cold trap | 216 K at 0.18 bar |
| Warm layer | 244 K at 1.1 mbar (Earth: about 270 K) |
| Height between pressure levels | matches the US standard atmosphere to 0.2 km per interval up to 0.05 bar; the model is 5.8 km thinner in total, from the cold warm layer and g = 1000 cm/s2 (`GRAV=3.00`) |
| CO2 | 632 ppm (the CO2 line is a fixed density, so the mixing ratio follows the bottom pressure) |

## Files
`earth_surface_k81_a_013.input` deck; `start.arciv` start model; `noneq_init_abund.dat` held abundances; `noneq_surface_flux.dat` surface fluxes
(`species flux[molec cm-2 s-1] vdep[cm/s]`); `elabund_modern_earth_5xH2O.dat` element abundances; `stellar_spectrum_solar_modern_16937.dat`;
`marcs2ggchem.in` GGchem template; `call_virga.py`, `virga2marcs_script.py` VIRGA drivers (FSED=5);
`mol_names_pb_allair.dat` opacity list; `runmarcs_earth_surface_k81_a_013` run script (build recipe in its header).

## Build
Build GGchem first and without `-j` (module order matters): `(cd GGchem/src16 && make)`. Then follow the header of the run script.

## Data outside the repository (cluster paths in `mol_names_pb_allair.dat`)
- Broadened tables `CO2/H2O/CH4/O3/N2O_air_v3`: `/lustre/astro/tbalduin/pressure_broadening/tables/`.
- Ten species from `/groups/astro/tbalduin/marcs_opac_converter/combined_UV_IR/output/combined/`; the rest from `/lustre/hpc/astro/uffegj/marcs_sw/OS/3D2025/`.

## Rerun check
Job 1403894 (submitted 2026-12-15) ran this folder's run script with the same binary: `VERDICT: CONVERGED`, 65/100 iterations.
`marcs_output.dat`, `marcs_output.arciv`, `noneq_final_output.dat` and `surface_diag.dat` are byte-identical to job 1352947.
The rerun used the existing binary; a build from a fresh export has been compiled but not run.

## Known limits
Surface pressure is 0.57 bar, not 1 bar: the 81-layer grid ends at a fixed Rosseland depth. The warm layer is about 25 K too cold.
84-layer runs reaching about 1 bar have since converged with developing code (`KORT=8` and helpers) that is not part of this commit.
`marcs_new_surface.f` does not have the Newton-guard and step-limiter fixes ported to `marcs.f` (`MIHAL_GUARD` and related).
