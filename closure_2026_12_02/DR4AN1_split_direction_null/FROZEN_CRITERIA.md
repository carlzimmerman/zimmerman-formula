# DR4AN1 -- is the wide-binary orientation split tied to the external-field direction? (FROZEN CRITERIA)

Written 2026-12-02 (release day), before any harness touched either catalogue. The lead commits this
file alone before the result.

**Status: POST HOC, INFORMATION ONLY.** The anisotropy split (checklist item 5) was read on DR4 before
this lane was conceived. This lane is a diagnostic of the MEASUREMENT (sample geometry, the |b| > 15
cut, the classing rule). It carries no weight for or against any theory, changes no registered label,
and prints no verdict about gravity. The fit errors used everywhere are statistical only; the
registered systematic error for the main wide-binary fit does not exist yet.

## Inputs (read-only)
- Frozen pipeline `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` (sha256 7c884e0e0a4c...,
  last commit 2a18b570e8). Never edited. Importing it has no side effects (top level = imports,
  constants, numpy grids, function definitions; the run is behind `if __name__ == "__main__"`).
- DR4: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` (7,416 pairs);
  reference lines `pipeline_dr4_fitlines.out` / `pipeline_dr4.log` in the same folder.
- DR3 (an earlier release, comparison only, never a result):
  `real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv` (6,210 pairs; byte-identical to
  `dr4_push_2026_11_05/DP3_release_day/dry_run_dr3/wb_dr3_extract_builder.csv`); reference lines
  `dry_run_dr3/pipeline_dr3_extract_builder_fitlines.out`.

## What the pipeline does (read from the source)
- `anisotropy_split`: for each pair, `pa_gc = atan2(sin(-l), cos(b) tan(0) - sin(b) cos(-l))`, the
  great-circle bearing from star 1 (l, b) to the Galactic centre (l, b) = (0, 0) measured in the
  GALACTIC frame (from Galactic north towards increasing l). `dphi = |wrap(pa - pa_gc)|` folded to
  [0, pi/2]; `parallel = dphi < pi/4`, perpendicular otherwise. Each half (if >= 200 pairs) is fitted
  with `run_fit` (PARALLEL first, then PERPENDICULAR); split = gamma_perp - gamma_par, error =
  hypot of the two fit errors.
- The "external-field direction" of the pipeline is therefore the Galactic-centre direction (0, 0).
- `pa_deg` in both catalogues is the position angle of star 2 from star 1 east of CELESTIAL
  (equatorial) north (`catalog_builder/build_catalog.py`). The bearing `pa_gc` is measured from
  GALACTIC north. Noted here before any run: the two angles are in different frames; the pipeline's
  convention is what is reproduced and scored below; N5 reports the frame-consistent variant as
  information only.
- `run_fit` draws its data bootstrap (200 resamples per bin) from the shared generator seeded
  20261216 in `main()`, after the master model MC, the gate, the spread check, the eccentricity
  bracket and the main catalogue fit. Exact reproduction therefore needs the pipeline's own call order.

## Harness
- Run the pipeline's own `main()` (argv `--catalog <csv>`, default seed) inside the harness with
  `anisotropy_split` wrapped: the wrapper records the generator state, the model medians, gN, vt,
  extra and a0 at each call, then calls the original unchanged. No step of `main()` is re-implemented.
- Re-classing for another direction t uses the bearing of t computed in the same convention as the
  pipeline (Galactic-frame bearing compared with the given `pa_deg`): unit-vector form
  `PA_t = atan2(t . e_E, t . e_N)` with e_N, e_E the local Galactic north/east at star 1. For
  t = (0, 0) this must give the pipeline's classes for every pair (checked: identical class vector).
- Every null fit calls `run_fit` with the pipeline's PARALLEL-then-PERPENDICULAR order and the >= 200
  rule, starting from the generator state recorded for that footing's original call (common random
  numbers; the true direction then reproduces the pipeline exactly). Printed fit text is captured and
  discarded; the returned numbers are stored.
- Footings "canonical" and "alt footing" are never pooled. DR4 and DR3 are never pooled.

## Blocks
- **K0 reproduction (gate).** The harness output from `main()` must contain, character for character,
  the committed `catalog [a0 ...]` gamma lines, the four `proj-PARALLEL / proj-PERPENDICULAR` lines and
  the two `[aniso]` lines, per release (DR4 and DR3); and the re-classing harness at the true direction
  must return the same four projected fits and two splits to all printed decimals. If K0 fails nothing
  else is reported as a number.
- **N1 random directions.** 200 directions uniform on the sphere, `numpy.random.default_rng(20261202)`,
  t = normalised standard-normal 3-vectors in Galactic Cartesian coordinates. Same 200 for both
  footings and both releases. Report per footing: rank of the true split among the 200, p_hi = #(draw
  >= true)/200, p_lo = #(draw <= true)/200, p_abs = #(|draw| >= |true|)/200, the 2.5 / 50 / 97.5 %
  points, mean and standard deviation of the draws.
- **N2 rotation scan.** t at (l0, 0) for l0 = 0, 30, ..., 330 deg (l0 = 0 is the true direction), and the
  Galactic pole (0, 90). Split and error against angle.
- **N3 orientation shuffle.** 200 permutations of `pa_deg` among pairs,
  `numpy.random.default_rng(20261203)`, everything else kept; true direction. Same statistics as N1.
- **N4 sample geometry.** At the true direction: count per class; median and 16-84 % range of sep_kAU,
  d_pc, b_gal, |b_gal|, M_tot, v_perp_kms and log10(gN/a0) per footing; number of pairs per class in the
  deep bins (log10 y < 0.5) per footing.
- **N5 (added, information only).** The true direction with the bearing taken in the EQUATORIAL frame
  (local celestial north from the NCP at l = 122.93192, b = 27.12825), i.e. frame-consistent with
  `pa_deg`; the fraction of pairs whose class changes; the split; and its rank among the same 200 N1
  directions re-classed the same way. No word attaches to N5.

## Twins (the harness is "validated" only if both behave as stated)
- **T1 planted axis, t* = (l, b) = (90, 0)** (in the N2 scan, 90 deg from the true direction).
  Reading of `fit_gamma` before running: a uniform 1.05 scaling of v_perp in one half is nearly
  degenerate with that half's anchored nuisance kappa (the anchor bins log10 y >= 0.5 rescale too), so
  the literal plant may barely move gamma. Two forms are run on a copy of the DR4 catalogue:
  - T1a (literal): v_perp x 1.05 for every pair classed perpendicular to t*. Reported; no pass/fail
    weight, because of the degeneracy above.
  - T1b (validating): v_perp x 1.05 for pairs classed perpendicular to t* AND with
    gN < 10^0.5 x A0_CAN (below the canonical anchor bins).
  T1b PASSES on a footing if the change of the split (planted minus unplanted catalogue) is positive
  and largest at t* among the 13 N2 directions, and the change at t* is at least +0.02. Both footings
  must pass.
- **T2 random orientations.** A copy of the DR4 catalogue with `pa_deg` replaced by uniform [0, 360)
  values, `numpy.random.default_rng(20261204)`. PASSES on a footing if |split| <= 2 x its quoted error
  at the true direction. Both footings must pass.

## Words (one per footing per release, never pooled)
With N = 200 draws in N1 and in N3:
- `SPLIT FOLLOWS THE FIELD DIRECTION` if p_hi < 0.01 in N1 AND p_hi < 0.01 in N3 (at most one draw of
  200 at or above the true split in each).
- `SPLIT NOT SPECIFIC TO THE FIELD DIRECTION` if the true split lies inside the central 95 % of N1
  (2.5 % < rank fraction < 97.5 %, i.e. p_hi > 0.025 and p_lo > 0.025) OR inside the central 95 % of N3.
- `INTERMEDIATE` otherwise.
Whatever the word: the fit errors are statistical only, and the registered systematic error for the
main fit does not exist yet. No word speaks to any theory.

## Limits and fallbacks
- At most 2 processes at nice 15 before 21:40 UTC, 4 after; total memory under 12 GB (one `main()` peaks
  near 4 GB). If the full plan would exceed about 90 minutes wall time, N1 and N3 drop to 100 draws each
  (the first 100 of the same seeded streams), said so in RESULT.md.
- Scratch under `real_research/data/widebinaries/dr4_extract_bulk/an1/` (git-ignored). No number in
  RESULT.md typed by hand.
