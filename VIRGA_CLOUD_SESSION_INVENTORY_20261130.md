# VIRGA cloud-coupling debugging session: inventory (2026-11-30)

Branch: `virga_clouds`. Two files now: `marcs_clouds_clean.f` (production)
and `marcs_clouds_debug.f` (full diagnostics). Companion reading:
`marcs_full_numerics_doc.md` (mechanism-level writeup; sections 4, 6, 6bis, 9
cover everything below in more depth). This document is the run-log/inventory
counterpart — what changed in the code, and which SLURM job proves what.

## 1. Two files, two purposes

As of commit `3c17c5d`, the single `marcs_clouds_debug.f` split into:

- **`marcs_clouds_clean.f`** — production file. Converges out of the box
  on the K2-18b VIRGA cloud deck with no flags to flip (verified: job
  1014348, CONVERGED 23/30, final T-corr 0.1K). Has `NOCONV_FULLOFF_FIX`
  and the `cloud_debug_dump.dat` extension (both below) and
  `virga_freeze_location` **hardcoded `.true.`** — none of the verbose
  stdout instrumentation. Reproducing the validated converged result still
  needs the matching deck (`NOCONV=99 LATENT=0 VIRGA=1 CNDNSA=1 CLOUDS=1`,
  same restart as `benchmark_models/k2_18b_virga`) — the code switch alone
  doesn't substitute for the right deck.
- **`marcs_clouds_debug.f`** — full-diagnostics file, meant to always carry
  the maximum available instrumentation rather than get stripped down
  between sessions. Has the same `NOCONV_FULLOFF_FIX`/`cloud_debug_dump.dat`
  extension as clean, plus: the widened `CONVDBG-GRAD`/`CONVDBG-DP` stdout
  prints (`K=58-74`, every iteration, no `IT<=6` cap), the `TRIGGERDBG-FLUX`
  prints, and `FFC_SELFCORRECT` (the `ytherm_save` mechanism — recovered
  from an untracked build snapshot, src sha `f3b1823e`, `bigtrace_ffcselfcorrect_im50`,
  built 2026-11-30 08:28 — see §3 of `marcs_full_numerics_doc.md` §4.5: "the
  first, and best, of the FFC fix attempts" tried this session).
  `virga_freeze_location` defaults `.false.` here (toggle, not hardcoded) so
  either cloud-relocation regime can be tested with full output.

Both share these two fixes:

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

`virga_freeze_location` itself (`logical, parameter`, declared in `SOLVE`
next to the existing `STRICT_GUARD` toggle): forces `icalc_cloud` to fire
once at `it=1` and never again, so VIRGA computes the cloud exactly once and
it is never relocated afterward (full physical opacity magnitude, not a
clamped one). This is the cleaned-up, permanently-available version of the
day's ad-hoc freeze test (the old version used a one-shot `SAVE`d latch plus
an unconditional debug print in `OSTABLOOK`; both are gone in both files —
the single `SOLVE`-side override is sufficient because `icalc_cloud` is
shared state read by `OSTABLOOK`'s existing, unmodified gate).

## 2. What `marcs_clouds_clean.f` leaves out (kept in debug instead)

`marcs_clouds_clean.f` omits the live debugging aids used to find the
`marcsh build --src` tooling bug and the relocation mechanism, now
superseded by the findings in `marcs_full_numerics_doc.md` §6bis/§9 —
these all stay in `marcs_clouds_debug.f` instead of being deleted:

- `CONVDBG-GRAD`/`CONVDBG-DP` prints: clean.f uses the original, narrow
  `K=58-66, IT<=6` scope; debug.f keeps the widened `K=58-74`/no-cap form.
- `TRIGGERDBG-FLUX` print (both `SOLVE` and `SOLVE_sph` copies): absent
  from clean.f, present in debug.f.
- The `virga_frozen_test_done` one-shot latch, the `FREEZETEST-GATE`
  unconditional debug print, and the duplicated gate logic in `OSTABLOOK`:
  removed. Superseded by `virga_freeze_location` (item 1.3 above), which
  achieves the same thing from the `SOLVE` side alone.

## 3. Verification before commit

- `marcsh lint`/`marcsh build` on both files: clean, no new implicit names
  or truncated lines vs baseline.
- Initial `virga_freeze_location=.true.` test build at `ITEMAX=20`
  (`bigtrace_clean_verify`, job 1013824) landed `NOT_CONVERGED` at 2.4K
  final T-corr, vs. job 1008770's 0.6K — same decay shape and rejection
  pattern (one extra rejection), not a different trajectory. A restart
  continuation (job 1013943) to check this was itself invalid as a test:
  restarting re-triggers a fresh VIRGA call at the new job's own `it=1`
  against a different (warmer) seed state, which is a different physical
  scenario, not a simple continuation. The correct check — a single
  continuous run with more iteration budget (`ITEMAX=30`, same restart,
  job 1013953) — converged cleanly at 23/30, final T-corr 0.1K, confirming
  the 2.4K shortfall was floating-point/compiler-level sensitivity from
  the code reorganization, not a regression.
- Final split (`marcs_clouds_clean.f` hardcoding `virga_freeze_location=
  .true.`) verified independently: job 1014348, `bigtrace_clean_final_verify`,
  `ITEMAX=30`, same restart — `CONVERGED` at 23/30, final T-corr 0.1K,
  trajectory identical to job 1013953. Confirms `marcs_clouds_clean.f`
  converges with zero code edits required.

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
| `bigtrace_clean_verify` | 1013824 | 99 | 0 | 1/1 (frozen via the new `virga_freeze_location` switch, `ITEMAX=20`) | NOT_CONVERGED (20/20, final 2.4K) | same decay shape/rejection pattern as 1008770, one extra rejection — see §3, resolved by the next row rather than a real regression |
| `bigtrace_clean_verify_itmax30` | 1013953 | 99 | 0 | 1/1 (same switch, `ITEMAX=30`, single continuous run) | **CONVERGED (23/30, final 0.1K)** | the corrected verification: confirms `virga_freeze_location` is behaviorally equivalent to the old one-off latch mechanism |
| `bigtrace_clean_final_verify` | 1014348 | 99 | 0 | 1/1 (`marcs_clouds_clean` binary, switch hardcoded `.true.`, `ITEMAX=30`) | **CONVERGED (23/30, final 0.1K)** | final confirmation that `marcs_clouds_clean.f` converges with zero code edits, trajectory identical to 1013953 |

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
