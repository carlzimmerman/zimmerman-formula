# MWK3 FROZEN CRITERIA: G12 along the disc-scale-length family at fixed local column, against RKZ5's vertical discs

Committed alone on 2026-12-08 (about 01:00 UTC), before any MWK3 code or number exists.
- **The go.** The owner's "keep all lanes cranking" / "we gotta figure this out bro..", relayed by the coordinating session
  (Milky Way curve lanes, no fetch, no publication).
- **The lane.** Offered by the coordinating session after RKZ5 (origin b3fe6004c9) and claimed here, so that no second
  session writes it.

kappa = 1/2 and the share 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED; no dark-matter particle. Not
theory closed. Self-built curve. Nothing here says the data favour either model. **Adopts nothing**; no gate word changes.

## 0. Question

RKZ5 fitted the 43 published K_z(R, 1.1 kpc) rows with MWH1's shape E (single exponential, Lian's vertical profile), with:
- the local stellar column held at 33.06 Msun/pc^2;
- the scale length R_d free on 1.6-3.2 kpc;
- two bulges: V = H3's Mb, 1.5621e10, and Li = H1's Mb, 6.981e9.

Form B's round reading RM-v needs R_d = 2.10 +- 0.05 (V) / 2.03 +- 0.03 (Li) on canonical, and 2.16 +- 0.05 / 2.06 +- 0.03 on
alt (E1, the table's errors). The predicted halo needs 2.22 +- 0.05 / 2.08 +- 0.03. Star counts give 2.64 +- 0.13.

**MWK3 asks the rotation curve the same question, like for like:** what R_d does G12's curve want for form B (RM-v, the
reading LFL1 scores) and for the predicted halo? Is it the vertical rows' disc? What is G12's word at that disc?

**Not blind.** RKZ5's numbers, MWH1 / MWK2's G12 at R_d 2.64 (H3 / QH3) and the SB1 curve are known. No G12 number at any
other R_d has been computed before this file.

## 1. Inputs (on disk, read-only; no fetch)

- **Curve, primary:** SB1, G12's own curve.
- **Curve, beside (information only):** MWD1's design-B curve. Its distance gates failed, so it carries no word.
- **Route:** MWK2's build (`closure_2026_12_07/MWK2_census_corners_on_the_law/mwk2.py` at 1229de1175). That is MWH1's tab route with MWC1's hook, MWH1's shape E and MWS1's `mws1_tab.py` read-only, kernel = **form B's law** (MWK2's one substitution).
- **One change:** shape E's scale length is passed through MWC1's `make_comp` name (in memory) as R_d. Nothing else changes.

## 2. The family

**Tags.** For each bulge b in {V, Li} and each R_d in {1.6, 1.7, ..., 3.2} plus 2.64 (18 values), the spec is
{"kind": "comp", "disc": "E", "Sigma0": 33.062855103266195, "Mb": Mb_b}.
- M = disc_mass(E, 33.06, R_d) + Mb_b, with MWH1's analytic disc mass at R_d (R = 0-60 kpc).
- **Point convention:** err = 0.001 M, as MWH1's QH tags and MWC1's flips. That gives 36 builds.

**Not in the family.** (E, Li) is not an MWH1 corner (MWH1 section 2.4). It is used here as RKZ5 used it, as a second bulge. The band
convention is not run: the R_d grid is itself the scan. Stated: the band convention was more lenient by about +2 in Delta
at H3 (MWK2: band -1.66 / point -3.57 canonical).

## 3. Grades

**G12 per tag and footing.** On SB1 by MWK2's `g12()` (MWB1 `score_analysis` + LFL1 `score`, unchanged), and MWH1's
section 3.1 word rule:
- **FAILS** if an MWB1 row is EXCLUDED;
- else **ON THE KNIFE EDGE** if abs(Delta + 9) < 1;
- else **PASSES** if Delta >= -8;
- else **FAILS**.

**Rotation disc per footing and bulge, for form B and, separately, for the halo.**
- **Form B** uses chi2_F (LFL1's form-B chi2) on the 0.1 kpc grid (2.64 excluded from the fit).
  - **R_rot** is the vertex of the parabola through the grid minimum and its two neighbours.
  - **sigma_rot** = 1 / sqrt(a), where a is the parabola's quadratic coefficient (Delta chi2 = 1).
  - If the grid minimum is 1.6 or 3.2: **UNBOUNDED** (no R_rot).
- **The halo:** the same, on chi2_L_best.

**Lane word per footing and bulge (form B, like for like with RKZ5's RM-v at E1):**
- z = (R_rot - R_vert) / hypot(sigma_rot, sigma_vert), with R_vert, sigma_vert = RKZ5 RM-v E1:
  - canonical V 2.10 +- 0.05, canonical Li 2.03 +- 0.03;
  - alt V 2.16 +- 0.05, alt Li 2.06 +- 0.03.
- **SAME DISC:** abs(z) <= 2.
- **TENSION:** 2 < abs(z) <= 3.
- **DIFFERENT DISC:** abs(z) > 3.
- **UNBOUNDED:** R_rot not bounded on the grid.

Every lane word carries **"G12 at the vertical disc: <word>"**. This is the MWH1 rule applied to Delta interpolated
linearly on the 0.1 grid at R_vert. Exclusion is taken from the nearer grid point.

**Beside, no word:**
- the halo's z against RKZ5's halo (E1: V 2.22 +- 0.05, Li 2.08 +- 0.03, footing-independent);
- z of R_rot against star counts (2.64 +- 0.13);
- the E2 comparison (RKZ5's E2 RM-v values: 2.12 / 2.04 / 2.17 / 2.07, +- 0.05 / 0.03 / 0.05 / 0.03);
- the G12 word at 2.64;
- the R_d window where G12 PASSES;
- MWD1's curve: R_rot, and the G12 word at R_vert.

## 4. Controls (all must pass, else "NO VERDICT (CONTROL)" with the as-computed word after it)

- **C1, code path.** Tag (V, 2.64) equals MWK2's law QH3 table (every number under `predictions` and `bands`, max rel dev 1e-12). Its Delta per footing equals MWK2's QH3 law Delta (`mwk2.json`) to 1e-9.
- **C2, masses.** M at the RKZ5 points matches RKZ5's RESULT table to 0.0051e10:
  - V: 1.8 -> 7.70, 2.0 -> 6.38, 2.2 -> 5.60, 2.64 -> 4.70;
  - Li: 1.8 -> 6.83, 2.0 -> 5.52, 2.4 -> 4.23, 2.64 -> 3.84.
- **C3, the column is held.** In every build, (M / 5.43e10) x (Mg_mcm / Mg_shape) (the hook's grid masses) lies within 1 % of 1. That ratio is the effective disc column at R0 over 33.06.
- **C4, monotone.** RM-v P2 Vc_R0 at B1_s1 falls strictly with R_d, for each bulge and footing.
- **MUTATE (MWK3_MUTATE=1).** The R_d override is silently skipped, so the shape stays at 2.64 while M follows R_d. It is built for (V, 2.0) and (V, 3.0), and C3 must FAIL (bite). The run exits 0 on a bite.

## 5. Twins (form B's law tables, SB1 radii, SB1's sigma_stat and norm_frac)

- **T-R.** Synthetic truth = RM-v at s1 of tag (V, 2.2), graded along the V family. PASS if R_rot is within 0.1 kpc of 2.2.
- **T-H.** Synthetic truth = the predicted halo (M200 1.01e12, s1) of tag (V, 2.2), graded along the V family on chi2_L_best. PASS if the halo's R_rot is within 0.1 kpc of 2.2, or UNBOUNDED with the minimum at 2.2's side. This is information on how well the halo's R_d is defined: a PASS is required only for T-R.
- If T-R fails: "NO VERDICT (TWIN)", with the as-computed word after it.

## 6. Lean, outputs, order, machine

- **Lean.** `MWK3.lean` certifies the four lane words: z x 100 as integers, and the word rule by `decide`. It also certifies the G12 words at the vertical disc. `MWK3_MUTATE.lean` changes one literal and must fail.
- **Outputs.** `mwk3.py` writes `mwk3.out` and `mwk3.json`. Tables go in `build/`, which is gitignored; their sha256 is printed.
- **Order.** This file is committed alone; then the code; then the run; then RESULT.md and Lean. Push.
- **Machine.** nice 10, at most 3 builds at once; stop if free disk is below 150 GB.
