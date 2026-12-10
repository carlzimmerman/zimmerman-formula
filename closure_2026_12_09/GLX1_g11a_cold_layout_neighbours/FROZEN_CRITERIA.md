# GLX1: G11a with the cold layout the rules force and the lens sample's own neighbour weights (frozen criteria, 2026-12-09)

**Carl's words (2026-12-09):** "swing it with my value".

Committed alone, before any GLX1 script or number. Information only: adopts nothing, changes no gate word. kappa = 1/2
and 5.41 FITTED. Cold dark energy is a gravitating field component. Footings (canonical a0 9.3603e-11, alt 1.1312e-10)
never pooled. No network.

## 1. Why, and what the record already says

- **EGA1** (`closure_2026_12_09/EGA1_elastic_mass_slope_action/RESULT.md`): form B's bare law on the isolated point
  lens, no cold share, neighbours summed linearly, scores G11a CENTRAL chi2 113.7 / 126.8, against the record's
  199.1 / 195.8. The 1.3-2.7 Mpc group over-predicts by 0.136 / 0.177 dex.
- **The record's G11a** is ISO1's regrade (`closure_2026_12_03/ISO1_g11a_isolation_selection/iso1_g11a.py`, R6cX
  CENTRAL; B21's processed data, 48 points, W10's own neighbour recount `iso1_nb_iso.npz`). Read before freezing (record
  numbers, not GLX1 numbers): CENTRAL G1M +0.185 / +0.181 and G3M +0.273 / +0.272 (data above the model in both outer
  groups). The older -0.316 at G3M belongs to the pre-ISO1 SLS1 counts.
- **Astra's pair regrade** (`deepseek_push/AGENTS_2026_12_10/MUT2/audit_astra_2026_12_09/kids_pair_regrade/
  raw11_w10_pair_regrade.json`): on RAW11's raw-KiDS stack (44 points, GRADE-S), the record's R6cX model with W10's own
  recount, evaluated at bin midpoints and as pair-weighted bin averages. Shipped as JSON only, no script.
- **The record's per-galaxy layout** (XJ1 / RGK1 `rgk1_layout.npz`, variant c, z 0.3 node): the share is PD1's
  Lagrangian share X = 59.49 / 59.50 M_b (the dust inside the Lagrangian sphere of the shell turning around today). The
  law's own halo lies inside R_set (43-136 kpc over the lens range), the reference (NFW-shape) layout lies between R_set
  and r_ta (0.58-1.8 Mpc), and there is nothing beyond r_ta except the measured neighbours (a1).

## 2. The grader (the record's, unchanged)

ISO1's `build(iso1_nb_iso.npz, all-true mask)`: KRR1's harness on B21 Fig-3, CENTRAL and FAVOURABLE corners, KRR1's
`grade` (five groups G100, G200, G300, G1M, G3M; each needs |A - 1| <= 2 sigma; chi2 p >= 0.01 on 48 points).
Record word rule: PASSES if CENTRAL passes, NOT DECIDED if only FAVOURABLE passes, else FAILS. Every layout below is
injected by replacing `M3_formB` (the lens and every neighbour) and, where stated, the a1 / a2 terms. Nothing else in
the harness changes.

## 3. Step 1: decomposition of the record's 199.1 / 195.8 (CENTRAL, both footings)

A ladder, each rung graded in full. For each rung: the five group logA and sigma, chi2, and per group the block chi2
(the group's own sub-covariance; not additive, stated as such), plus data / model at every radius of every mass bin.

| rung | lens | neighbours |
|---|---|---|
| D0 | baryons only (point M_b) | baryon points |
| D1 | bare law to every radius (form A's M3) | none (a1 off) |
| D2 | bare law (EGA1's BLAWPT) | bare law, linear |
| D3 | law capped at the share: M_b (1 + min(Mph(x), X)) | the same, linear |
| D4 | rule-6 layout (R6cX) | none (a1 off) |
| D5 | rule-6 layout | rule-6 layout at every separation (no counted-once fix) |
| D6 | rule-6 layout = the record | outside r_ta full layout, inside r_ta baryons only |

Pieces: law = D2 - D0; cold-share cap = D3 - D2; rule-6 layout = D5 - D3; neighbour term = D6 - D4;
counted-once fix = D6 - D5. Each is quoted per group and per mass bin.

## 4. Step 2: the layouts (enumerated before any number; no free placement)

Per footing, each layout is graded with three neighbour treatments (section 5).

| id | what | status under the rules |
|---|---|---|
| C0 | the record's rule-6 layout (XJ1 junction, variant c) | **FORCED** for slow systems (rules 5, 6 as adopted) |
| C1 | smooth: law inside R_set, the rest of the share unclustered (M flat at C_in beyond R_set) | NOT ALLOWED: rule 6 says the rest of the share keeps the reference shape outside R_3. Bracket only |
| C2 | reference (hot-branch) layout at every radius (mode 0) | NOT ALLOWED for systems slower than v*(z). Bracket only |
| C3 | branch by halo mass: each lens on the hot branch iff its v_ta = sqrt(G (1 + X) M_b / r_ta) exceeds v*(z) (668.5 / 807.9 km/s x H0 / H(z)) | the record's own rule; computed. If no lens node is above v*, C3 = C0 identically and is not counted twice |
| C5 | C0 plus the region's own baryons: the Lagrangian sphere that holds X of dust holds X / 5.41 of baryons, of which M_b is the galaxy; the rest, (X / 5.41 - 1) M_b (about 10 M_b), is added between R_set and r_ta | **AMOUNT FORCED** (rules 2 and 5: the region brought charge and baryons in the ratio 5.41); **SHAPE NOT FORCED**: three shapes, each counted: C5r reference (NFW) shape, C5u uniform density, C5s thin shell at r_ta. Nothing is added inside R_set, so SPARC / G10a are untouched |
| C4a | beyond r_ta the correlated matter follows the matter field with the record's bias: KRR1's two-halo a2 (Tinker bias at the Moster halo mass, EH linear P(k) of each footing's CMB fit, exclusion at r_ta) replaces a1 | CHOSEN: the bias is the record's LCDM-calibrated input and a2 ignores the isolation selection that a1 measures |
| C4b | a1 + a2 together | CHOSEN, upper bracket (counts the catalogued neighbours' regions twice) |
| C4a+C5x, C4b+C5x | combinations, x in {r, u, s} | CHOSEN |

The forced set is {C0} and the C5 family. The C5 neighbours carry the same added baryons outside their own r_ta (inside
the lens's r_ta they stay baryon points, as the record's counted-once fix has them; the added gas of a neighbour inside
r_ta is part of the lens region's own count).

**Other rows each layout touches (stated, not hidden):**
- G14 / CMB lensing / fsigma8: every layout keeps the share's total and its w = 0 dust behaviour on linear scales; C5
  and C4 are bookkeeping of matter the cosmology already holds. G14 is carried unchanged with that reason. Row 25
  (weak-lensing amplitude, small scales) is not regraded; the mass each layout moves inside r_ta is printed.
- G13a: clusters are hot-branch systems (rule 5) and already count all their baryons, so C0-C5 leave them unchanged.
  C4 (two-halo beyond r_ta) would apply to clusters beyond their own r_ta; the lane computes the cluster r_ta from the
  same reference halo and, if r_ta lies inside G13a's outer window, regrades G13a; otherwise G13a is carried with that
  number printed.
- G10a: nothing is added inside R_set (largest R_set 136 kpc), so G10a is carried (0.0563 / 0.0558); the lane prints
  the largest SPARC outermost radius against the smallest R_set to show it.
- G11c: its model is F2's law stack (R <= 0.31 Mpc), independent of the layout. For C5 the lane prints the ratio of
  the stacked model at R <= 0.31 Mpc with and without the added baryons and rescales V3W's A (1.129 / 1.035) by it,
  as a scaled re-read. G11b is carried (NOT DECIDED, NO POWER placed by Carl on rows 12, 13).

## 5. Neighbours

- **N-LIN**: the record's model, KRR1's point values at B21's radii.
- **N-PAIR**: the model (lens term, neighbour term and host term together) averaged over each B21 radial bin with
  pair weights. B21's bins are the 15 log bins 0.03-3 Mpc (RAW11's `R_edges`). Within a bin the pairs of a uniform
  source field go as R dR, so the weight in ln R is R^2. Counts are W10's own recount in both (already in the record).
- **N-QNL**: the nonlinear QUMOND sum. Not re-solved: WEB1 reading 1 (form B as adopted: the law acts on the total
  baryon field inside R_set) measured per-group shifts of at most 0.0033 dex. GLX1 adds WEB1's per-group shifts
  (its `reading1`, e_N, A added) to N-PAIR and confirms that no group's pass flag can flip by more than that.

## 6. Controls

- **K0** (exact, rel <= 1e-9): D6 / N-LIN reproduces ISO1's R6cX CENTRAL chi2 199.1 / 195.8 (iso1_g11a.json); D2
  reproduces EGA1's BLAWPT CENTRAL chi2 113.7 / 126.8 (ega1_g11a.json).
- **K1**: Astra's pair regrade on RAW11's stack. (a) midpoint: RAW11's D7 information row rebuilt through
  `raw11_info.py`'s chain must reproduce Astra's `midpoint` chi2 and every group logA (rel <= 1e-6 on chi2) on K1000
  and LEGACY, both footings. (b) pair-weighted: GLX1's own pair weights from the staged pair counts NN (the pair
  density in each bin taken as the power law in R through the neighbouring bins' NN) must match Astra's
  `pairweighted` group logA within 0.005 dex and chi2 within 1.0. If (b) misses, Astra's method differs from GLX1's;
  that is reported and GLX1's B21 grade, which needs no staged counts, stands on its own K2.
- **K2** (planted signal): (i) the data vector replaced by a model's own CENTRAL vector grades logA 0 and chi2 0 to
  1e-9 (N-LIN and N-PAIR); (ii) a point mass plus SIS (KRR1 KA4's analytic ESD) bin-averaged in closed form against
  N-PAIR's numerical average, max rel <= 1e-3; (iii) a planted G1M gap of x 10^0.1 on the C0 vector fails G1M.
- **MUTATE**: (i) C5 with amount 0 equals C0 to 1e-12; (ii) X x 0.5 must move G1M by >= 0.05 dex (the layout bites);
  (iii) the pair weight R^2 replaced by R^0 must move at least one group by >= 0.002 dex (N-PAIR bites).

A failing control in K0, K2 or MUTATE makes the word NO VERDICT on that footing.

## 7. Words per footing (graded by N-PAIR + QNL shifts, the record's estimator corrected; N-LIN beside)

Let a layout "pass" mean its CENTRAL passes the record's grader (all five groups and chi2 p >= 0.01).

- **G11a PASSES WITH A LAYOUT THE RULES FORCE**: C0 passes, or every one of C5r, C5u, C5s passes (amount forced,
  shape free, so a pass must not depend on the shape).
- **PASSES ONLY WITH A CHOSEN LAYOUT**: some but not all C5 shapes pass, or only a C4 layout (alone or with C5)
  passes. Look-elsewhere: n = number of distinct layouts graded (C0, C5 x 3, C4a, C4b, C4a/b + C5 x 3 = 12; C1, C2
  brackets excluded); the passing layout's chi2 is also read with 2 ln n added (p on 48), and the word is quoted with
  "k of n pass".
- **MOVES**: no allowed layout passes, but the best forced layout (C0 or C5 x) lowers CENTRAL chi2 by >= 20 % from the
  record or moves G1M or G3M by >= 0.05 dex toward the data.
- **NO**: none of the above.
- A FAVOURABLE-only pass is reported as the record's NOT DECIDED for that layout and does not raise the lane word.

**Card.** For the best honest layout (the best-chi2 forced layout; chosen ones beside), the full 17-gate card is form B's
record card (10 / 5 / 2, G0..G16) with G11's word re-derived by the record's reading rule (FAILS if any sub-row FAILS,
else NOT DECIDED if any is not decided, else PASSES): G11a from this lane, G11b carried NOT DECIDED, G11c from section
4. G10a, G13a, G14 as section 4 says. Lean certifies the word arithmetic and the tallies (a mutant twin must fail).

## 8. Machine

Peak RSS under 4 GB (RAW11's 2.7 GB stage files are read by memory-mapping the stored npz members, one variant at a
time). Disk watchdog keyed only on free disk: SIGSTOP below 15 GB, SIGCONT at 20 GB, no swap condition. No git gc, no
maintenance. No network. Explicit-path commits.

## 9. By-hand guess (before any number)

- K0 exact; K1(a) exact; K1(b) within tolerance or close.
- Decomposition: the cap at the share is the big cost (the law's phantom mass grows past X at 0.3-1 Mpc); the
  counted-once fix is small; the neighbour term is a few hundredths at G3M.
- C5 (+10 M_b, about +17 % of the mass at r_ta): G1M +0.185 -> about +0.12, G3M +0.273 -> about +0.21. Still fails.
- N-PAIR moves groups by <= 0.03 dex; QNL <= 0.003.
- C4a lifts G3M strongly; with C5 it may pass G3M but G1M stays 0.05-0.1 short.
- Words: **MOVES / MOVES**; no forced pass; the best chosen layout still fails G1M. Card unchanged 10 / 5 / 2.
