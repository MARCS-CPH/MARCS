# VIRGA cloud coupling: next steps (handoff, 2026-11-30)

Context: `marcs_full_numerics_doc.md` (mechanism) and
`VIRGA_CLOUD_SESSION_INVENTORY_20261130.md` (what was run and what was fixed)
cover everything up to this point. This document is the forward-looking list
— what's still open, in roughly the order it's probably worth tackling.

## 1. Investigate the `LATENT` pathway properly

Status: identified (`marcs_full_numerics_doc.md` §7) but never isolated the
way relocation was today. What we know: when a cloud layer's condensate
vanishes between VIRGA recomputes, `FFL` (latent flux) drops to exactly
zero there, producing a ~100x jump in the energy-equation residual in a
single step. What we don't know yet:

- Does `LATENT`'s pathway survive the same relocation-freeze test that
  cleared pathway 3 (cloud relocation)? i.e. with `virga_freeze_location =
  .true.` and `LATENT=1` (instead of today's `LATENT=0`), does the run
  converge cleanly, or does it still blow up? If it still blows up, that's
  a 4th, independent pathway through `FFL` that doesn't need relocation at
  all — the condensate-vanishing jump could happen even at a fixed
  location if the condensate amount itself crosses zero. If it converges,
  `LATENT`'s instability *also* needed relocation, and pathways 2 and 3
  are the same underlying mechanism wearing two names.
- Build: flip `virga_freeze_location=.true.` in `marcs_clouds_debug.f`,
  rebuild, take the `bigtrace_frozencloud_v4` deck and just set `LATENT=1`.
  One job, directly comparable to job 1008770.

## 2. Investigate the `FFC`-with-ramping interaction

Status: `FFC` self-correction (§4.5) is the standing best fix for pathway 1,
but it was never tested *combined with* the `virgaramp`/`virga_frac` ramp
mechanism (§6) at full strength, nor against `onemor`'s forced
100%-ramp final pass (§8), which the doc already flags as "a specific
source of end-of-run instability." Concretely:

- Does the self-corrected `FFC` stay stable through `onemor`'s
  bypass-the-ramp final iteration, or does forcing 100% cloud strength in
  one step reintroduce the same kind of single-iteration spike that
  self-correction was supposed to prevent (it only stops *compounding
  across* iterations, per §4.5's own caveat)?
- A clean test: take a deck that still has convection on (`NOCONV=16`, not
  99) with `FFC` self-correction active, run it through to `onemor`, and
  watch `ffcffl_dump.dat` specifically at the `onemor` iteration. Compare
  against the same deck with `onemor`'s forced ramp-to-1.0 behavior
  disabled (if there's a clean way to gate that) to see whether the spike
  is from `onemor` specifically or from the self-correction's known gap.

## 3. The real fix for the magnitude question: freeze location, not composition

This is the direct follow-up to today's "boiling hot air" catch. The
`virga_freeze_location` switch added this session (see inventory §1.3)
freezes *location* and *composition* together — VIRGA runs once and its
output is never touched again. That's clean for isolating relocation, but
it's not a physically defensible cloud: a real cloud's mass/opacity
responds to the local temperature even if it doesn't move.

The next version needed: freeze the cloud's **location** (still prevents
the Newton-solver relocation crash) but let VIRGA **recompute the
condensate mass/opacity** at that fixed location every `icalc_cloud` cycle,
so it can respond to the evolving local T — specifically, so it can
*evaporate* as the layer warms past the condensation point, which is the
negative feedback that's currently missing and the likely reason job
1008770 showed ~90-100K of deck-layer warming.

Concretely, in `OSTABLOOK`: VIRGA's write/call/read currently depends on
`icalc_cloud`, which under `virga_freeze_location` only fires at `it=1`.
The location (which layer the cloud sits at) and the composition
(condensate mass at that layer) both come out of that same VIRGA call, so
freezing `icalc_cloud` freezes both together. Decoupling them means: either
(a) pin VIRGA's *location* input (whatever determines where in the P-T
profile the cloud base sits) while still calling VIRGA every iteration for
the mass/opacity at that fixed location, or (b) call VIRGA every iteration
as normal, but intercept its *location* output specifically and hold it at
the `it=1` value while passing the current T through for the mass/opacity
calculation. (b) is probably less invasive — check how `marcs2virga.dat`
is written and whether the T profile handed to VIRGA can be separated from
the P-grid/location information before touching this.

Expected result if the "missing negative feedback" diagnosis is right: the
deck-layer warming should be substantially smaller than today's ~90-100K,
and should track something closer to what Earth cloud-radiative-effect
literature shows (a few K to ~10-20K locally), not open-ended.

## 4. Other open items, lower priority

- **Historical `--src` bug exposure**: the user did not want this chased
  further this session ("marcs.f was changed on friday so I think we are
  good"), but it was also never formally closed off. If any pre-2026-11-30
  binary name doesn't appear in a `marcsh build --src marcs_clouds_debug.f
  ...` invocation in its own build record, treat its result as unverified
  until rebuilt and rerun.
- **Gierasch-Conrath / ratio-form tests** (jobs 999138, 1000120, 1001899):
  all three NOT_CONVERGED, none diagnosed to a root cause yet — they
  predate today's relocation finding, so it's worth asking whether
  `virga_freeze_location` clears them too before investing more time
  in the ratio-form approach itself.
- **K2-18b high-metallicity followup** (noted in an earlier session): z5-z200
  CNOS `elabund` files already exist; user said "z=2000" — confirm which
  metallicity they actually meant before resuming that thread.
- Once items 1-3 above land, fold their results into
  `marcs_full_numerics_doc.md` the same way §6bis was added today (new
  section, don't silently overwrite the existing relocation writeup).
