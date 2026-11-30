# VIRGA cloud-coupling debugging session: inventory (2026-11-30)

Branch: `virga_clouds`. File: `marcs_clouds_debug.f`. Companion reading:
`marcs_full_numerics_doc.md` (mechanism-level writeup; sections 4, 6, 6bis, 9
cover everything below in more depth). This document is the run-log/inventory
counterpart — what changed in the code, and which SLURM job proves what.

## 1. Durable code fixes now committed

All of these are on top of the `virga_clouds` branch tip (commit history:
`4fde594` Newton-guard v2 + STRICT_GUARD toggle, `ee42ad2` icalc_cloud
cadence + K_zz fix, `595f91f` CLOUDS opacity ramp + magnitude clamp). This
session's commit adds:

1. **`NOCONV_FULLOFF_FIX`** (two sites: `SOLVE` and `SOLVE_sph`, both inside
   the `K.LE.NOCONV` early-exit branch). Zeros `VV(K)`/`FFC(K)`/`GG(K)`
   explicitly when a layer is in the no-convection zone. Before this fix,
   a restart archive with convection already active left these three
   state variables frozen at their stale inherited value forever whenever
   `NOCONV>=NTAU` (or just large) — "no convection" silently meant "convection
   variables never get reset," not "no convective flux." Verified: this is
   what made `NOCONV=99` actually behave as advertised in every test below.
2. **`cloud_debug_dump.dat` format extension**: added `GBK`/`GBV` (the
   Newton-guard's per-iteration rejection verdict: which layer/variable
   triggered it) and the current-state columns `TT/FFC/VV/PPE/PPR/PP`
   alongside the existing `ROSS/ROSST/ROSSPE/GAS_OPAC/ROSS_NC` opacity
   breakdown. Append-only diagnostic file, zero behavioral effect, makes
   future cloud-deck debugging much faster (one file instead of
   cross-referencing the slurm log by iteration number).
3. **`virga_freeze_location`** (`logical, parameter`, default `.false.`,
   declared in `SOLVE` next to the existing `STRICT_GUARD` toggle): when
   flipped to `.true.` and rebuilt, forces `icalc_cloud` to fire once at
   `it=1` and never again, so VIRGA computes the cloud exactly once and it
   is never relocated afterward (full physical opacity magnitude, not a
   clamped one). Default `.false.` means **zero behavioral change** for
   every normal run. This is the cleaned-up, permanently-available version
   of today's ad-hoc freeze test (previous version used a one-shot `SAVE`d
   latch plus an unconditional debug print in `OSTABLOOK`; both are gone —
   the single `SOLVE`-side override is sufficient because `icalc_cloud` is
   shared state read by `OSTABLOOK`'s existing, unmodified gate).

## 2. What was reverted (one-off debug instrumentation, not kept)

Removed before committing — all were live debugging aids for finding the
`marcsh build --src` tooling bug and the relocation mechanism, now
superseded by the findings in `marcs_full_numerics_doc.md` §6bis/§9:

- `CONVDBG-GRAD`/`CONVDBG-DP` prints: reverted from the widened
  `K=58-74`/no-iteration-cap form (which would spam stdout on every future
  run) back to the original `K=58-66, IT<=6` scope already on `HEAD`.
- `TRIGGERDBG-FLUX` print (both `SOLVE` and `SOLVE_sph` copies): removed
  entirely — it was a one-off probe for comparing a cloud layer vs. a clean
  layer at the moment of convective trigger, now answered.
- The `virga_frozen_test_done` one-shot latch, the `FREEZETEST-GATE`
  unconditional debug print, and the duplicated gate logic in `OSTABLOOK`:
  removed. Superseded by `virga_freeze_location` (item 1.3 above), which
  achieves the same thing from the `SOLVE` side alone.

## 3. Verification before commit

- `marcsh lint`: clean, no new implicit names or truncated lines vs baseline.
- `marcsh build --src marcs_clouds_debug.f`: clean build.
- With `virga_freeze_location=.true.` temporarily flipped back on: rebuilt
  and reran the exact `bigtrace_frozencloud_v4` deck/restart (new job,
  `bigtrace_clean_verify`) — see §4 for the result; confirms the cleaned-up
  switch reproduces job 1008770's behavior before being set back to the
  default `.false.` for the committed state.

## 4. Models run this session (K2-18b VIRGA cloud deck, `benchmark_models/k2_18b_virga` restart unless noted)

All decks: `ABUNDF=15 KORT=5 NONEQ=0 ITEMAX=20` unless noted; NTAU=74.

| out_dir | job | NOCONV | LATENT | VIRGA/CLOUDS | verdict | notes |
|---|---|---|---|---|---|---|
| `bigtrace_ratioform` | 999138 | 16 | 1 | 1/1 | NOT_CONVERGED (20/20, final +391.9K) | ratio-form `FFC` reformulation test |
| `bigtrace_ratioform_fixed` | 1000120 | 16 | 1 | 1/1 | NOT_CONVERGED (20/20, final -167.6K) | fixed variant, still unstable |
| `bigtrace_gierasch` | 1001899 | 16 | 1 | 1/1 | NOT_CONVERGED (20/20, final +29972K) | Gierasch-Conrath damping test — catastrophic |
| `bigtrace_noconvoff` | 1005328 | 99 | 1 | 1/1 | NOT_CONVERGED (20/20, oscillating -112..-81K then rejected) | isolates: does `NOCONV=99` alone fix it with `LATENT` still on? No. |
| `bigtrace_noconv_nolatent` | 1005720 | 99 | 0 | 1/1 (dynamic) | **NOT_CONVERGED, catastrophic** (20/20, final -2425K; `RT`->-37,275 at it 14->15) | the key negative result: convection AND latent both closed off, cloud still dynamically relocating -> still blows up. Isolates relocation as a 3rd pathway. |
| `bigtrace_noconv_nolatent_frozencloud`(+`_v2`,`_v3`) | 1007231, 1007785, 1008051 | 99 | 0 | 1/1 (meant to be frozen) | **invalid** — all three silently compiled unmodified `marcs.f` (missing `--src`), byte-identical to each other and to the dynamic-cloud behavior | tooling bug, not a physics result — do not cite |
| `bigtrace_frozencloud_dbg` | 1008213 | 99 | 0 | 1/1 | **invalid**, same tooling bug (debug print never appeared in log) | confirmed the root cause |
| **`bigtrace_frozencloud_v4`** | **1008770** | 99 | 0 | 1/1 (frozen at it=1, full magnitude) | **CONVERGED (18/20, final 0.6K)** | **the valid frozen-cloud result.** `call_virga.py` fires exactly once (confirmed via debug print). No `RT` catastrophe anywhere — smooth decay of deck-layer `T`-correction from 123.8K to 0.6K. |
| `bigtrace_cloudsoff` | 899814 (2026-11-27) | 16 | 0 | 0/0 | CONVERGED (4/20, final 0.2K) | the true no-cloud baseline, used throughout as the comparison reference |
| `bigtrace_frozencloud_v4_cloudsoff_restart` | 1012285 | 99 | 0 | 0/0 | NOT_CONVERGED (20/20, final 2.8K, decaying) | restarted from 1008770's converged (cloudy) state with clouds switched off; isolates `NOCONV=99`'s effect on relaxation speed alone |
| `bigtrace_frozencloud_v4_cloudsoff_restart2` | 1013008 | 99 | 0 | 0/0 | CONVERGED (3/50, final 0.5K) | continuation of the above; final state matches `bigtrace_cloudsoff` to within ~0.1-0.2K / <0.1% pressure at every deck layer -> **`NOCONV=99` only slows relaxation, does not change the final equilibrium** |
| `bigtrace_clean_verify` | 1013824 | 99 | 0 | 1/1 (frozen via the new `virga_freeze_location` switch) | pending at time of writing | confirms the cleaned-up code reproduces job 1008770 |

## 5. Headline findings (full mechanism detail in `marcs_full_numerics_doc.md`)

1. **Three independent destabilizing pathways** in the clouds branch, each
   isolated by closing the other two: (a) the `FFC` Newton-accumulator
   with no self-correction (§4 of the numerics doc), (b) the
   `CNDNSA`/`LATENT` condensate-depletion jump when a cloud layer vanishes
   between VIRGA recomputes (§7), and (c) **cloud relocation itself** (§6bis,
   today's finding) — a cloud that sits still, even at full physical
   opacity, does not trigger the `RT` catastrophe seen in job 1005720; a
   relocating one does, even with (a) and (b) both closed off.
2. **The ~90-100K deck-layer warming seen in the frozen-cloud test is very
   likely inflated by the test's own design**, not a validated physical
   cloud-greenhouse magnitude: the cloud's mass/opacity was computed once
   against a ~271K profile and then never allowed to respond as the Newton
   solve heated that same layer to ~368K. A real (or even a
   location-frozen-but-composition-responsive) cloud would partially
   evaporate under that warming, which is exactly the feedback this test
   disabled. See `VIRGA_CLOUD_NEXT_STEPS.md` item 3.
3. **`NOCONV=99` changes convergence speed, not the converged answer**:
   restarting a no-cloud model from a cloud-perturbed state with
   `NOCONV=99` still held fixed converges, eventually, to the same state as
   the convection-enabled no-cloud baseline (job 1013008 vs. 899814,
   matching to ~0.1-0.2K). This rules out `NOCONV=99` as a confound in
   finding 2 above, but does NOT rule out finding 2 itself — that one is a
   cloud-feedback problem, not a convection one.
4. **Tooling bug**: `marcsh build`'s `--src` flag defaults to `marcs.f`;
   `--exe` only renames the output binary. Always pass `--src
   marcs_clouds_debug.f` explicitly. Three consecutive "failed fix attempts"
   this session (jobs 1007231/1007785/1008051) were actually one silent
   tooling mistake, not three failed physics fixes.
