# MWK2 FROZEN CRITERIA: G12 on MWH1's halo-free census corners with form B's own law in place of CFG553's nu_mono

Committed alone on 2026-12-08 (about 00:30 UTC), before any MWK2 code or number exists.
- **The go.** The owner's "keep all lanes cranking" and "we gotta figure this out bro..", relayed by the coordinating
  session at about 00:05 UTC on 2026-12-08: choose a Milky Way curve lane, with no fetch and no publication.
- **Not overlapping.** The coordinating session's RKZ4 (vertical force) is not touched.

kappa = 1/2 and the share 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED; no dark-matter particle. Not
theory closed. Self-built only: the Milky Way curve is built by this project. Nothing here says the data favour either
model. **Adopts nothing.** GTL1's G12 word and MWH1's census word change only by the owner's dated decision.

## 0. Why this lane

**The kernel defect (MWK1, closure_2026_12_04, RESULT section 1).** Every Milky Way row of the record uses CFG553's
`nu_mono` = 1 / (1 - exp(-sqrt y)) (`cfg514_directional.py:91-93`, bound by `cfg516_mw.py`, `cfg532_mw_curves.py` and
`cfg553_predict.py:124`). That is McGaugh's function, not form B's law nu = 1/2 + sqrt(1/4 + 1/y) (STANDING section 8,
rule 1).

**What MWK1 already did.** It re-graded the rows with the law on McMillan's baryons, with the baryon scale s free in its
+-10.5 % band, and every word held. The law raises RM-v at s = 1 by +3.7 km/s at 5 kpc and +0.5 km/s at 27 kpc, and the
fit moved s down (1.025 -> 0.983) to absorb the change.

**What is still open.** The halo-free census lanes of 2026-12-07 (MWS1, MWS2, MWC1, MWH1) graded G12 with CFG553's
nu_mono again.
- A census pins s, so the law's change of level is no longer absorbed.
- MWH1's census word is BRACKETS THE FLIP on both footings.
  - canonical: H1 FAILS (Delta -20.96), H2 ON THE KNIFE EDGE (-8.97), H3 PASSES (-1.38);
  - alt: H1 FAILS (-14.69), H2 PASSES (-5.04), H3 PASSES (+0.44).
- **The question:** with form B's own law, does any corner word move, and where do MWC1's flip masses go?

**Not blind.** MWH1's corner Deltas on nu_mono, MWK1's McMillan numbers and the SB1 curve are known. No Delta with the law
on any census tag has been computed before this file.

## 1. Inputs (all on disk, read-only; no fetch)

- **Curve, primary:** G12's own curve, SB1 (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json`).
- **Curve, beside (information only):** MWD1's design-B curve (`closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_dr4_mwb1.json`).
  - Its gates failed (word NO VERDICT (DISTANCE SCALE)), so it carries no word here.
- **Census tags:** MWH1's committed `run/mwh1_inputs.json`:
  - H1, H2, H3 (band convention, the headline);
  - QH1, QH2, QH3 (point convention, beside);
  - mcm (McMillan, control);
  - P_mcm_3.65, P_mcm_3.70, P_mcm_4.15, P_mcm_4.20, P_lian_4.00, P_lian_4.05, P_lian_4.60, P_lian_4.65 (flip pairs, information).
- **Scorers, unchanged:** MWB1 (`closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py`) and LFL1
  (`closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py`).

## 2. Build: two kernels, one route

For each tag, MWH1's tab route is run unchanged:
- MWC1's `mwc1_common` density hook;
- MWH1's `mwh1_shapes` (shape E);
- MWS1's `mws1_tab.py`, executed read-only, so that CFG553's sealed script runs on the census.

It is run twice, with all outputs written only inside this lane's folder:
- **kernel "mono":** exactly as MWH1 ran it.
- **kernel "law":** one extra source substitution, through the same read hook, in `cfg514_directional.py` as it is read.
  - `return 1.0 / (-np.expm1(-np.sqrt(y)))` becomes `return 0.5 + np.sqrt(0.25 + 1.0 / y)`. This is MWK1's `nu_simple`, and the substitution must occur exactly once.
  - cfg516, cfg532 and cfg553 bind that one function object, so RM-v, RM-phi and PD all take the law.
  - The baryons, grids, NFW fit and predicted halo do not use nu, and K3 checks that they do not move.

## 3. Grades and words

**G12 per tag and footing.**
- MWS1's G12 block logic: MWB1 `score_analysis` and LFL1 `score` on the curve, unchanged. Delta = chi2_halo_best - chi2_formB.
- **MWH1's word rule (its criteria section 3.1), unchanged:**
  - **FAILS** if any MWB1 row is EXCLUDED;
  - else **ON THE KNIFE EDGE** if abs(Delta + 9) < 1;
  - else **PASSES** if Delta >= -8;
  - else **FAILS**.

**Census word per footing (H1, H2, H3, the band convention).**
- If all three corners agree: G12 ON THE HALO-FREE CENSUS PASSES / FAILS / ON THE KNIFE EDGE.
- Otherwise: BRACKETS THE FLIP, with the corners named.

**Lane word per footing.** "G12 ON THE HALO-FREE CENSUS WITH FORM B'S LAW: <census word>".
- Beside it: MWH1's nu_mono census word, and each corner's MOVES (word changed) or HOLDS.
- The point words (QH1-QH3) are printed beside, at no weight.

**Information, no word:**
- **Flip masses.** For each shape (mcm, lian) and footing, Delta at the two P tags of MWC1's pair. M*_flip is the linear crossing of Delta = -9 (MWC1's point definition).
  - If both tags fall on the same side, it is extrapolated with the pair's slope and marked EXTRAPOLATED.
  - Printed beside MWC1's nu_mono flips (4.165 / 3.692e10 McMillan shape, 4.604 / 4.033e10 Lian shape).
- **Kernel size.** Per corner and footing, the law-minus-mono shift of RM-v at s1 at R0 and at 20 kpc (km/s).
- **MWD1's curve** on H1-H3 by the same rule, printed "information; MWD1's distance gates failed".

## 4. Controls (all must pass, else the lane word is "NO VERDICT (CONTROL)" with the as-computed word after it)

- **K0, the law as substituted.**
  - nu(1) = (1 + sqrt 5) / 2 to 1e-12.
  - nu_law >= nu_mono at 300 log-spaced y in [1e-4, 1e4].
  - nu_law equals MWK1's `nu_simple` there to 1e-15.
- **K1, code path.** Every "mono" build equals MWH1's committed `run/tab_<tag>.json`: every number under `predictions` and `bands`, to a maximum relative deviation of 1e-12.
- **K2.** On the mono builds, the scorer reproduces MWH1's committed G12 Delta (`run/out/<tag>/rows.json`) for H1-H3 and QH1-QH3, per footing, to 1e-9, and MWH1's corner words (`run/mwh1_grade.json`).
- **K3, the kernel touches form B only.** For every tag, the law build's NFW-kind predictions and `baryon_variants` equal the mono build's (maximum relative deviation 1e-12), and so does LFL1's predicted-halo table built from it.
- **K4, the kernel really changed.** In every law build, RM-v `P2.Vc_R0` exceeds the mono build's by more than 0.5 km/s for every variant and footing.
- **K5, against MWK1.** The law build of tag mcm, scored on SB1, reproduces MWK1's nu_simple LFL1 numbers (`mwk1_rows_simple.json`: chi2_F, s_F, Delta per footing) to a relative 1e-6.
- **MUTATE (MWK2_MUTATE=1).** The kernel substitution is silently skipped in the law build. K4 must then FAIL (the bite). The run exits 0 on a bite and 1 otherwise.

## 5. Twins (law build of H2; synthetic curves on SB1's radii with SB1's sigma_stat and norm_frac)

- **T-F.** Truth = the law's RM-v at s1. PASS if Delta > 0 and no MWB1 row is EXCLUDED.
- **T-L.** Truth = LFL1's predicted halo at M200 1.01e12, s1. PASS if Delta < 0.
- Any twin failing makes the lane word "NO VERDICT (TWIN)", with the as-computed word after it.

## 6. Lean, outputs, order, machine

- **Lean.** `MWK2.lean` certifies every corner word (Delta x 100 as integers, MWH1's encoding) and both census words, by `decide`. `MWK2_MUTATE.lean` changes one literal and must fail.
- **Outputs.** `mwk2.py` writes `run/tab_<tag>_<kernel>.json` (gitignored if over 5 MB, sha256 printed), `mwk2.out` and `mwk2.json`.
- **Order.** This file is committed alone; then the code; then the run; then RESULT.md and the Lean files. Push.
- **Machine.** nice 10, at most 3 builds at once, about 5 s each; stop if free disk is below 150 GB.
- **Nothing is deposited without the owner.**
