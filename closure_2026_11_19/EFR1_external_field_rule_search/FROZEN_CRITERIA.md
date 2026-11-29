# EFR1 FROZEN CRITERIA: an external-field rule for form B that fixes row 36 and breaks nothing?

2026-11-19. Written before `efr1.py` exists and before any number of this lane is computed. TEST lane. Every rule
below is a **candidate, NOT ADOPTED**; adoption is the owner's call. Relabels no lane and changes no scorecard word.
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10), never pooled.

**Not blind.** The author has read RB2, RB2R, NH2, X1's per-system table, U1, DSB1, DG1, EFC1, X19 and the CJ1
scorecard before writing this. The rules are taken from the record's own action and rules, or from one stated
principle each; none carries a constant fitted to row 36, except R8, which is tuned on purpose and labelled so.

## Inputs (read only, never edited)

- X1 per-system table `rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv` (178 rows, both footings): Delta
  (dex in g, measured minus predicted) under Newton, the isolated law (L* = 0) and AQUAL + EFE exact (D10 2D solver,
  L* = 0, actual host field x_e = host baryons under the law), each with its sdMC; y (Plummer internal strength), x_e,
  s_i. RB2 (form B) equals the isolated column to 0.006 dex on every graded class (RB2 KA4).
- DF2 / DF4: RB2's constants and estimator (copied), NGC 1052 = 1e11 Msun of baryons under the law at the projected
  distance (a lower bound on the 3D distance, so the strongest field). EFE ratio from the D10 solver (imported read
  only), applied to RB2's isolated prediction.
- Coma UDGs: RB2's B posterior (main widths) and RB2's law-with-static-field value (+1.120 / +1.0755, M1); U1's
  dust-free value (+1.41, r_h = 0 for all 9) quoted.
- Row 35 budget: DSB1 amended intervals (ultra-faint +0.572 [-0.043, +1.173] / +0.542 [-0.087, +1.127]; bright M31
  +0.171 [-0.245, +0.609] / +0.134 [-0.271, +0.547]; MW classical, Coma, LG field likewise).

## The rules (each FROZEN here; one principle each; no per-object constant)

- **R0** form B as deposited: the isolated phantom, cut only by tides. Baseline.
- **R1** full AQUAL / QUMOND external-field effect with the actual host field, static (the action's static limit
  read as a field equation, i.e. form A's EFE). X1's exact column; D10 solver for DF2 / DF4; RB2 M1 for Coma.
- **R2** field-dominance switch: R1 where x_e >= g_iso(r_W) / a0 (the host's actual field at least the system's own
  isolated law field at the Wolf radius), R0 elsewhere.
- **R3** host-speed switch (rule 6's crossing speed): R1 where the host is slower than v* (law-layout host: MW, M31,
  NGC 1052), R0 where the host is faster (Coma). Field dwarfs keep R1 with their X1 field.
- **R4** field-held phantom (U1's native capture law, theorem T3, derived from the action's dust equation): the
  system holds its isolated phantom only inside r_h with g_iso(r_h) = x_e (a0 units, Plummer, same algebra as RB2's
  tidal cut with r_J replaced by r_h); outside r_h baryons plus the held phantom. Coma: U1's r_h = 0 (quoted).
- **R5** rule 5 with a formation tag (not an EFE): a system with a published tidal or collisional origin brought
  no charge and is Newtonian. Tagged: DF2 and DF4 (the 2022 collision-trail reading). Everything else R0.
- **R6** U1's literal single-stream hold (D6): phantom held only where 2 G M_b(<r) / r >= V_rel^2, with the
  record's speeds (MW satellites LVD, median about 193 km/s; M31 satellites the host circular speed 230 km/s;
  DF2 / DF4 179 km/s; Coma the beta-model speed). Field dwarfs move at the BS cap (<= 2 km/s; U1 A2) and keep R0.
  Systems that hold nothing are Newtonian.
- **R7** host-field threshold: R1 where x_e >= 1 (host field at or above a0), R0 elsewhere.
- **R8** best monotone threshold, TUNED (ad hoc by construction): R1 where the dominance index
  D = x_e / g_iso(r_W) is at least min(D_DF2, D_DF4), R0 elsewhere. Variant R8y with D_y = x_e / y. This rule
  exists to test the statement "no monotone EFE switch separates DF2 / DF4 from the dwarfs that need no EFE".
- **R9** tidal-radius-limited EFE: R1 only for stars beyond r_J. Equal to R0 wherever r_J > r_W; reported from
  RB2 / RB2R's r_J, not recomputed.

## Rows and gates (each footing separately)

- **Row 36** (DF2, DF4, NGC 147, IC 1613): an object is rescued iff residual + 2s >= 0 (RB2R's line; DF2 / DF4 in
  ln with u, the others in dex with RB2R's s). Word: FIXES ROW 36 (all four rescued), PARTIAL (some), NONE.
- **Row 35** (MW ultra-faints, bright M31): the rule's class-median change (XF1 boot_median on per-row Delta and
  sdMC, measurement only) added to DSB1's amended interval. BREAKS if either class's shifted interval excludes 0.
  The measurement-only interval is reported beside it.
- **Row 37** (Coma UDGs, MW classical): the same shift applied to RB2's B interval (Coma, main widths) and to DSB1's
  interval. BREAKS if either class's shifted interval excludes 0 under DSB1's budget, or Coma's under RB2's main
  widths.
- **LG field control** (13 isolated LG dwarfs; B = the law there): same rule; BREAKS if the shifted DSB1 interval
  excludes 0.
- **Row 30** (MW outer masses) under the owner's ACTUAL-FIELD reading: changed iff the rule moves the MW line inside
  300 kpc. Read from EFC1 (field takeover near 790 / 870 kpc); not recomputed.
- **Row 38** (Gaia DR4 wide binaries), read only: does the rule change form B's registered gamma = 1.000? A rule
  that acts only through a held phantom leaves binaries (no charge brought, rule 5; screened below L* >= 21.7 pc)
  unchanged. A rule that makes the law an unscreened field equation changes it; the pre-registration's MG-EFE target
  is quoted, never re-derived or edited.

**Score.** A rule PASSES the search iff FIXES ROW 36 on both footings and BREAKS nothing. Each rule is also tagged
FORCED (follows from the action or an existing rule without a new choice), RECORD RULE + INPUT (an existing rule
plus an external classification), or AD HOC. If no rule passes, the lane states which row blocks it (a closure
statement).

## Known answers (must pass before any word is read)

- KA1: X1's iso column class medians reproduce RB2's B class medians (measurement only) within 0.01 dex.
- KA2: the D10 solver, isolated, against the analytic simple-law Plummer Wolf sigma^2 for DF2 / DF4 within 0.01 dex.
- KA3: RB2's DF2 / DF4 isolated E reproduced from the copied constants within 1e-3 (-1.710 / -2.171 canonical).
- KA4: R4 with x_e -> 0 returns R0 exactly; with x_e -> infinity returns Newton within 1e-6 dex.
- KA5: R1 per row from X1's column, so R1 - R0 on IC 1613 (x_e 0.013) below 0.01 dex.

## Mutation (must bite)

- MU1: swap the roles of x_e and y in R2 (a nonsense switch); the row-35 shift must differ from R2's.
- MU2: set every x_e to 10 a0 in R1; DF2 / DF4 must read rescued (the gate can see a rescue).

## Hand estimate (frozen)

- R1 does not rescue DF2 at NGC 1052's law field (x_e ~ 0.17): EFE moves the prediction about 0.15 dex of 0.74. 0.7.
- No EFE rule rescues NGC 147 (below Newton by 0.17 dex) or IC 1613 (field 0.013 a0). 0.95.
- R1 / R2 / R4 / R6 break row 35 and row 37 (Coma). 0.85.
- R5 fixes DF2 / DF4 only and breaks nothing; row 36 stays FAILS on NGC 147 and IC 1613. 0.75.
- No rule passes. 0.9.
