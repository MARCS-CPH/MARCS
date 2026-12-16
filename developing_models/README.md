# Developing models

Test cases for work in progress. They are not benchmarks: the code they
test can still change, and some of them do not converge yet.

## K2-18b, 200x solar, with and without a water cloud

All three use `marcs_cloud.f`. On a fresh checkout, first build GGchem
(the runs call `GGchem/ggchem`) and the KROME code in
`krome/MARCS_build/`; neither is in git. The runs have chemistry off
(NONEQ=0), so any KROME network links; the line below uses the v8
network that made the references. Then build MARCS once on the login
node and submit from the MARCS root directory:

```
module load astro gdb python/mamba/2023
(cd GGchem/src16 && make)
(cd krome && ./compile_KROME_k2_18b_planet.sh)
/groups/astro/tbalduin/marcs_harness/marcsh build --src $PWD/marcs_cloud.f --exe marcs_cloud
sbatch developing_models/k2_18b_z200/<model>/runmarcs_k2_18b_z200_<model>
```

`marcsh` is the build and run harness on the Copenhagen cluster; it
lives outside this repository. It compiles with the same flags as the
Makefile, links `krome/MARCS_build/`, and first checks the code for new
implicitly typed names.

All three are in `k2_18b_z200/`:

| Model | What it is | Restarts from | Status |
|---|---|---|---|
| `origin` | cloud-free, no latent heat (VIRGA as a diagnostic only) | an earlier 200x model (archive in `input_files/`) | converges in about 27 iterations |
| `cloudfree` | origin with latent heat and moist convection on | origin | converges in 3 iterations; energy flux balanced in all 86 layers |
| `frozencloud` | cloudfree with a VIRGA water cloud frozen in place once it forms, TCONV = 0.1 | origin | converged for practical purposes: ends in a +0.1/-0.4 K cycle at layer 49 (formally above TCONV = 0.1, so `marcsh check` says NOT_CONVERGED); flux balanced in 84 of 86 layers |

Each folder has the run script, the deck, `input_files/` (the restart
archive) and `reference/` (the output of the original run and a
temperature-pressure plot made with
`python_scripts/coplot_PT_abun_full_output.py`). A run writes into
`output/`, which git ignores.

The frozen cloud model is a solver test, not a physical result: the frozen cloud sits where
the final water vapour is only 0.5-12% saturated. Clouds that are
recomputed during the run (the dynamic case) do not converge yet;
`marcs_cloud_development.f` holds everything tried for that (step floor,
cloud blending, convection update with clipping).

Deck labels: `KRADEQ=` (formerly `MIHAL =`) is the last layer that uses
local radiative equilibrium; `TDIFF =` (formerly `KPP   =`) is the
largest temperature step. The labels are only cosmetic; the code reads
the values by position.
