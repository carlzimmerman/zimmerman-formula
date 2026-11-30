# RNP1 CRITERIA: the five scorecard rows never re-read under the adopted rule 6 (rows 9, 10, 17, 18, 26)

2026-11-30. Rule-6 check 4 of 4. Committed alone (with CRITERIA_SHA256.txt) before any script or number of this lane.
Never edited; an amendment is a new dated entry in AMENDMENTS.md, committed alone, marked "before any graded number" or
POST HOC. TEST lane, not blind: every committed reading quoted below was read first. It adopts nothing, relabels
nothing and changes no scorecard word; the words below are this lane's. Rule 6 stays ADOPTED (the law unscaled inside
the third caustic R_3, k = 3, XJ1's exact junction outside; a rule, not a derivation). Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, side by side, never pooled. Cold dark energy is a gravitating field component,
never a particle. No outcome here says the data favour the framework or the standard model.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 0. Source of the task

`closure_2026_11_29/RSC1_rule_six_row_census/RESULT.md` section 5: rows 9, 10, 17 and 18 (word NO POWER) were not
re-read; row 26 (word EQUALS THE LAW) was left out by a criteria error and classed NP. Source lanes, from
`closure_2026_11_29/paper72_v1_8/CJ1_SCORECARD_before_placement_2026-11-29.md` rows 9, 10, 17, 18, 26:
- row 9, ALPAKA ring curves: ALP1, ALP1R (`closure_2026_11_13/`);
- row 10, the ALMA limit on one disc: U4L1 (`closure_2026_11_12/`);
- row 17, groups f_ret at R500: RB1 (`closure_2026_11_09/`), JNT2, JNT2R (`closure_2026_11_13/`);
- row 18, groups to turnaround: GO1 (`closure_2026_11_10/`), GO2 (`closure_2026_11_12/`);
- row 26, flat a0 at z 2.33: AZ2, AZ2R (`closure_2026_11_12/`), MDZ1 (`closure_2026_11_14/`).
XJ1's RESULT section 5 also lists rows 17 and 18 as "Not re-graded here".

## 1. The adopted layout (re-used, not re-derived)

- **Galaxy-scale bodies (rows 9, 10, 18, 26).** XJ1's `profile_E(ft, log M_b, z, "k3")`, reached exactly as RSC1 does:
  `xj1_lens3.py` executed read-only up to its marker "# ---------------- JNT2's boundary (main mode), copied", then
  `halo`, `profile_E`, `Mph`, `surf_kpc`. R_3 = x_set r_M (kpc); the law's halo is min(Mph(x), X); the adopted cold
  mass is M3(x). Mass change at radius r: RSC1's `mratio` = (1 + M3) / (1 + law) in units of M_b (point baryons),
  quoted in dex.
- **Groups (row 17).** RB1's gate G-H as run by SRJ1 / JNT2: `srj1.py` executed read-only up to its CHECKS marker, as
  `jnt2_clusters.py` does; RB1's anchored M200, SRJ1's reference C_R and SRJ1's law layout C_B (FRZ1 mode B for a
  cluster: fc share m_in + min(W phi, (1 - fc) share) + rem min(r, r_ta) / r_ta + outside). The adopted layout is
  XJ1's exact junction transcribed into SRJ1's system, with nothing else changed:
  - R_3 = [surf_kpc(ft, z, lM, 7) / surf_kpc(ft, z, lM, 2)] x fld_kpc(ft, z, lM), lM = log10 of SRJ1's fold mass
    (M200 / 6.41, its default); R_set = min(R_3, r_ta).
  - Inside R_set: the law's own halo, unscaled: C_in(r) = C_B(r) - rem min(r, r_ta) / r_ta (as in `profile_E`, where
    the unused share is spread only when R_set reaches r_ta).
  - Outside: C_in(R_set) + t [C_R(r) - C_R(R_set)], t = (T - C_in(R_set)) / (T - C_R(R_set)), T = C_R(r_ta).
  - If R_set = r_ta: C_B itself (the law's layout with the share spread), as `profile_E` does.
  - Membership as JNT2's primary rule (make_system's v200 against v*(z), mode main); a group above v* keeps C_R.
  - q = C(R500) / (M500 - M_b), RB1's class statistic (bootstrap median, label FAILS if lo > 1, else CONSISTENT).
- **Membership everywhere:** JNT2's primary rule (the lemma's v_L = (10 G 6.41 M_b H(z))^(1/3), or v200 for the
  groups, against v*(z) = v*(0) / E(z), `jnt2_common.py`). A body above v* keeps the reference at every radius under
  rule 6, as every source lane here already did for its above-v* bodies; rule 6 changes only bodies below v*.

## 2. Does rule 6 enter, decided per row before any number

A row is **entered** on a footing when, for a graded body below v*, the adopted prediction of the row's graded quantity
differs from the source lane's graded prediction. Tests:
- **Containment (rows 9, 10, 26).** e = r_obs / R_3 per body. If e <= 1 the adopted halo inside r_obs is the law's,
  unscaled, so the prediction equals a law-at-every-radius prediction; the check |log10 mratio(r_obs)| <= 1e-9 is
  printed. If e > 1, Delta = |log10 mratio(r_obs)| is the entry size.
- **Charge at the gate (row 18).** The graded quantity is f_ret(< r_ta) against 1. Entry size |M3(x_ta) / X - 1|.
- **Re-run (row 17).** The layout of section 1 changes C(R500) through the junction and the share spread, whatever
  R500 / R_3 is, so row 17 is re-run, not tested for containment.
- **No layout at all (row 26, AZ2 / AZ2R).** The statistic is a0(z) / a0(0) from the expansion history; the lane's
  script is searched for any halo or layout term (`halo`, `profile`, `caustic`, `R_3`, `Mph`, `layout`) and the count
  is printed. A count of 0 means rule 6 cannot enter.

Where r_obs is not in the source lane's files it is set as below (each a stated assumption, listed as a limit):
- row 9: ALP1's `Rmax_kpc` per disc (`alp1.json`, each run's own members);
- row 10: U4L1's aperture radius R = 2 R_e, recomputed with U4L1's own formula (`u4l1.py` lines 43-47; check 8.27
  +- 0.01 kpc), at z = 1.41933, M_b = 10^10.74 + 10^req for each framework cell of `u4l1_results.json` (non-null req);
- row 26, MDZ1: the largest radius at which a body of mass M_b can put a point into MUSE-DARK's base window W0
  (log g_bar >= -11.5): r_win = sqrt(G M_b / 10^-11.5), an upper bound for a point mass; grid log M_b 8.8 to 11.3 in
  steps of 0.1, z = 0.333, 0.5, 0.824, 1.046, 1.274, 1.434;
- row 18: a grid log M_b 12.0 to 14.0 step 0.25, z = 0.05, 0.15, 0.22, 0.30 (GO1 / GO2's ranges), and r_ta itself.

## 3. Word rules (frozen)

**Rows 9, 10, 18 (word NO POWER).**
- Not entered on a footing: the source lane's graded numbers are the adopted form's numbers; **NO POWER stays**.
- Entered (row 9): ALP1's BELOW chi2 and word rule are recomputed with the adopted g = g_law + G M_b [M3 - law](r / r_M)
  / r^2 at each ring (ALP1's `model_y`, `chi_d`, its own word rule). The word is ALP1's word for that run; NO POWER
  stays only if that word is NO POWER.
- Entered (row 10): the word stays NO POWER whatever the cells read, because the governing plan (CFG806, A-U6) forms no
  Delta_m on a non-detection and U4L1 is a secondary reading with no verdict weight; the size of the move in D is
  reported.
- Entered (row 18): NO POWER stays only if both GO lanes' NOT EVALUABLE reasons are data reasons (r_ta not reached;
  sigma(f_ret) above the frozen 0.20); they are, from their RESULT files, so an entry of size > 1e-9 is reported and the
  word stays NO POWER, flagged.

**Row 17 (word NO POWER).** The gate is RB1's one-sided G-H class. With L_ref the reference's label (RB1, f = 0) and
L_adopt the adopted layout's:
- L_adopt = CONSISTENT and L_ref = CONSISTENT: **NO POWER stays** (the gate passes under the reference, the law and the
  adopted form alike).
- L_adopt = FAILS and L_ref = CONSISTENT: power appears; the word would be **FAILS UNDER THE ADOPTED RULE**.
- L_ref = FAILS (not expected; RB1 reads 0.597): **NO VERDICT** (a known answer is off).

**Row 26 (word EQUALS THE LAW).**
- AZ2 / AZ2R: if the layout-term count is 0, the a0(z) these lanes test is the law's whatever the layout:
  **EQUALS THE LAW stays** for that part.
- MDZ1: on each footing, if every grid node is below v* and either e <= 1 or Delta <= 0.02 dex (RSC1's line, frozen and
  not bracketed there either), the law carries: **EQUALS THE LAW stays**. If a node is above v* or Delta > 0.02 dex,
  the row is entered and, with no per-galaxy data on disk (MDZ1 limit), cannot be re-run: the word becomes
  **NO VERDICT (ENTERED, NOT RE-RUN)**.

**Labels (as RGD1 / RGE1).** READING UNCHANGED if the row's word under the adopted rule equals the scorecard's word,
READING CHANGED if not. ROBUST if every bracket of section 4 gives the same word, FRAGILE (naming the bracket) if one
does not. A bracket that enters a row that the primary did not enter, without changing the word, is reported and does
not make the label FRAGILE.

## 4. Brackets (each footing separately)

- Row 9: every one of ALP1's own runs (k0, k2, GASm, GASp, MSm, MSp, REx15, REd15, MEAS, STARS, CONVALL), each with
  its own members, M_b and R_max; and the main run with log M_b -0.3 / +0.3 dex in R_3 only.
- Row 10: log M* 10.74 -0.2 / +0.2 dex; measured-speed membership (the case's speed against v*(z)). A cell above v*
  under that bracket keeps the reference halo: its requirement is re-solved in a stated simplified model (spherical
  enclosed mass, exponential discs with U4L1's R_d and R_g = R_d, n = 1 law) for both the law and the reference
  (XJ1's C_R at the solved M_b) and the shift req_ref - req_law is applied to U4L1's D; reported, word unchanged by
  section 3.
- Row 17: B-REM (inside R_set the law's layout with the share spread kept, C_B unscaled); B-FOLD (fold mass = the
  group's M_b, SRJ1's fold option); B-MEAS (measured-speed membership, JNT2's secondary rule); B-R3 (R_3 x 0.8 and
  x 1.25).
- Row 18: the grid of section 2 is itself the bracket.
- Row 26 (MDZ1): M_b = M* x 2 (gas, +0.3 dex) is covered by the grid to 11.3; r_win x 1.2 (a disc's g_bar can exceed
  the point mass's near 2 to 3 R_d).

## 5. Known answers (a failure stops the row's word; nothing is printed for it)

- **KA1** (layout): Milky Way, log M_b log10(6.681e10), z 0: R_3 99.5 / 99.4 +- 0.2 kpc and R_fold 185.8 +- 0.5 kpc
  (RSC1); mratio = 1 to 1e-9 at r = 10, 50, 90 kpc.
- **KA2** (row 9, law mode): ALP1's v_L and v* recomputed from each member's (log M_b, z) equal `alp1.json` to 1e-6
  relative, and the above / below split equals ALP1's in every run.
- **KA3** (row 10): R = 8.27 +- 0.01 kpc from U4L1's formula; the cell count equals the framework cells with non-null
  req in `u4l1_results.json`.
- **KA4** (row 17, law mode): with f = 0 the G-H class equals `rb1.json` gate1 G-H (median, lo, hi) to 1e-6; through
  JNT2's own split with SRJ1's make_system, the model-rule rows f 0.75 and f 1.00 equal `jnt2_clusters.json`'s stored
  'c' triples to 1e-6; surf_kpc column 2 equals fld_kpc to 1e-6 relative at every group's fold mass; the adopted layout
  is continuous at R_set (relative 1e-9), conserves T at r_ta (relative 1e-9) and is non-decreasing (SRJ1's
  junction_ok).
- **KA5** (row 18): M3(x_ta) / X = 1 within 1e-9 is also the known answer of the construction; any node outside is
  printed.
- **KA6** (row 26): AZ2's script `az2_flat_a0.py` and AZR's `azr.py` are found and read by the script.

## 6. Twins

- **TW1 (must fail):** `--mutate` puts R_fold in place of R_3 (k = 1, RSC1's twin). KA1 must fail; the script then
  prints no word and exits 1.
- **TW2 (must bite, reported):** R_3 x 0.1. Row 17's adopted q median must move by more than 0.005 from the primary on
  at least one footing, and row 9 must gain a disc with e > 1. If TW2 does not bite on a row, that row's label is
  NO VERDICT (TWIN DOES NOT BITE) as frozen.

## 7. Record

- Scripts and outputs in this folder; RESULT.md with the frozen words first, post hoc apart, then limits and compute.
- Lean 4: `RNP1.lean`, the arithmetic of the graded margins (each e, Delta and q bound against its line, rounded against
  the word), must compile with exit 0; `RNP1_MUTATE.lean` (false variants) must fail. Logs `compile.txt` and
  `compile_MUTATE.txt`, built as RKB1 / REB1 / K3B1 (`lake env lean` from `fable_independent_2026/lean_2026`).
- Commits with explicit paths only; nothing is pushed; history is never rewritten.
- At most 2 heavy processes at a time, under about 4 GB, at nice 19.

## 8. PROVISIONAL inputs (not read in full by this lane)

ALPAKA I ring curves, gas conversions and sizes (via ALP1); the KMOS3D speed and the ALMA limit on U4_27928 (via
U4L1 and AC1); Lovisari et al. group masses and the KVM18 stellar relation (via RB1 / SRJ1); the DESI and eRASS1 group
stacks (via GO1 / GO2); the DESI DR2 Lyman-alpha AP pair (via AZ2); MUSE-DARK's a0(z) and its base window (via MDZ1,
figure reads). None is re-read here.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
