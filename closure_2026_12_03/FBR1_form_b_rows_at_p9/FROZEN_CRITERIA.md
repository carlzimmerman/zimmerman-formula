# FBR1 — FROZEN CRITERIA: form B's open gate rows at the adopted stiffness point P9, with rule 6

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings. Nothing here reads any fit as a pass or a
> fail of the wide-binary test. kappa = 1/2 and 5.41 FITTED; footings never pooled; rule 6 stays ADOPTED; cold dark
> energy is a gravitating field component, never a particle; this lane adopts nothing and edits no frozen file.

Committed ALONE, before any script or number of this lane. Later changes go in `DEPARTURES.md`, dated.

## 0. Inputs and standing

- **Who asked:** the lead session, relaying the owner (2026-12-03 about 12:00 UTC): "plese continue working rigorously on
  a full realtivistic theory please until 95% usage". The lead's list: G11a, G13a, G8 (H2 by calculation, an H3 memo),
  G10b / G10d, a wide-binary memo, and an addendum to `CLOSING_STATEMENT.md`.
- **The stiffness point:** P9 (mu_K = 1e9 per Mpc) is form B's adopted stiffness by owner decision 2026-12-03d
  (`closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md`, e02cac81c8).
  - P9 is the pure-dust limit.
  - P0 is superseded for the adopted form. It is reported here as information only.
- **Gate rows:** form B's table `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md` (G11a at
  line 59, G13a at line 64).

## 1. G11a: KiDS large-radius lensing, re-graded with rule 6's adopted layout (the one computed row)

- **Data and harness: KRR1 as committed** (`closure_2026_11_24/KRR1_kids_large_radius_reread/`, 7261248f38).
  - The data: B21 Fig-3 raw ESD, 4 mass bins x 11 radii >= 0.08 Mpc, with the full covariance.
  - The harness: KRR1's projection, stacking over `lr_lenses.npz`, its corrections and its corners. The corrections
    are (a1) measured neighbours, (a2) the two-halo term, (b) hosted contamination and (c) stellar-mass systematics.
    The corners are UNCORRECTED, CENTRAL and FAVOURABLE.
  - The harness is executed unchanged, up to its "graded runs" line. One change is made: the form B model.
- **The model: rule 6's adopted layout.**
  - The layout is RGK1's `rgk1_layout.npz`, which carries XJ1's exact junction at R_3 and the reference layout above
    v*(z). It is evaluated by RGK1's `rgk1_layout_eval.M3`. Both files are imported read-only.
  - Cold enclosed mass: M(r) = M_b [1 + M3(p, r / r_M)]. The layout's node is the nearest one in log M_gal (step 0.05)
    at z = 0.3, the cell KRR1 grades.
  - The same layout is used for the lens, the neighbours and the host term.
  - The variant is c for the word; the m and p variants (R_3 at M x 10^-0.2 / 10^+0.2) are reported.
- **The two-halo term with rule 6.** The (a2) option adds KRR1's two-halo term but NOT NDT1's T1 reference dust,
  because rule 6's layout already holds the reference layout outside R_3; adding T1 would count it twice. The two-halo
  exclusion radius stays KRR1's (RRG1's x_ta at k = 3), as committed.
- **Words per footing, KRR1's logic for a single layout:**
  - The CENTRAL corner passes -> PASSES.
  - Else the FAVOURABLE corner passes -> NOT DECIDED (KRR1's "NOT SEPARATED").
  - Else -> FAILS.
  - A grade passes when every radius group's amplitude A is within 2 sigma of 1 AND the chi^2 p-value is >= 0.01
    (KRR1's `grade`).
  - If the word differs between the c, m and p variants, it is printed as FRAGILE.
- **Known answers, which must all pass before any word is printed; else the word is NO VERDICT:**
  - **KA-R0, reproduction.** The executed harness reproduces KRR1's committed CENTRAL chi^2 for form B (k = 3, S1) on
    both footings, to 1e-6 relative.
  - **KA-R1, the law inside R_3.** At x = 0.5 x_set the layout's cold mass equals the law's (sqrt(1 + 4x^2) - 1)/2,
    to 1e-12 relative, at every graded node below v*(z).
  - **KA-R2, units.** The layout's r_M at each used node equals sqrt(G M / a0) with KRR1's a0, to 1e-3 relative.
  - **KA-R3, the Milky Way's R_set.** At log M_b 10.825, z 0, R_set is 99 +- 1 kpc on both footings (RGK1's KA-L1).
  - **KA-R4, the share at turnaround.** The cold mass at x_ta equals the layout's X, to 1e-9.
- **Twin.** The same script, reading `rgk1_layout_MUTATE.npz` (R_fold in place of R_3), must fail KA-R3 and print NO
  VERDICT.
- **Second route.** An independent SI projection: Sigma(R) by direct quadrature of the 3D density with scipy, then
  ESD = Sigma_bar - Sigma, for one galaxy (log M_gal 10.5, z 0.3) at 0.56, 0.76 and 1.04 Mpc. It must agree with the
  harness's `esd_at` within 2 %.
- **Lean.** None for this lane unless its row goes into a deposit; this lane deposits nothing.

## 2. G13a: outer cluster shear (scorecard row 20), carried, not recomputed

- **At P9:** the owner-adopted rule-6 scorecard word (decision 2026-11-29c; SWA1 `DRAFT_WORDS.md` row 20) is
  "FAILS | FAILS | Untouched: clusters keep the reference these lanes graded". Clusters are faster than v*(z), so rule 6
  keeps the reference layout, which is the pure-dust layout P9 assumes. The word is carried: FAILS / FAILS.
- **At P0 (information only):** the cold component stays smooth below about 100 Mpc (STF2 line 53), and STF2's C5 gives
  n(> 1e14.5 Msun) at 4e-39 of P9's. The shear the cold share adds is >= 0, and the row fails with the data ABOVE the
  prediction (ZN4 +4.41). So removing the share cannot carry it to a pass: FAILS, by that monotonicity, not computed.

## 3. G8 (health)

- **H2 (G8b) is NOT computed in this lane.** The owner's meter stop (94 %) leaves no room for the spectral-ladder
  precision run that would settle it, which misses its 5 % line at 14.6 %. The row stays NOT DECIDED, and the lane
  says so.
- **H3 (G8c): a one-page memo for the owner, `G8C_DECISION_MEMO.md`.**
  - It states both criteria as the record wrote them (light cone: FAILS; one global time: PASSES) and what each makes
    of the row.
  - It changes no reading. The choice of criterion is the owner's.

## 4. G10b / G10d

These are not computed here: both turn on measured inputs (mass-to-light ratios; a measured IMF), as TABLE.md says.
The rows stay as graded.

## 5. Wide-binary memo (information only): `WB_SECTOR_MEMO.md`

- **What it covers:**
  - The four post hoc DR4 lanes (DR4SX1, DR4SR1, DR4EC1, DR4JM1) read from their RESULT files.
  - What they imply for Arm A's band, for form B's Newtonian prediction, for a slight boost and for the seven dead
    families' wide-binary numbers.
  - A PROPOSED wording of G2 and G15 for the owner to decide.
- **What it must not do:**
  - The registered label stays UNDECIDED.
  - No post hoc number is given registered weight.
  - Nothing is adopted.

## 6. Addendum

A dated addendum is appended to `closure_2026_12_03/CLOSING_STATEMENT.md`: form B's gate table at P9 (adopted) with P0
beside it, after sections 1-4. It is an addendum, not a rewrite.

## 7. Working rules

- **Compute:** nice 17, one worker. The DR4CS1 chain keeps priority.
- **Files:** no home paths, personal names or e-mail addresses.
- **Commits:** explicit-path commits. Push as results land.
