# EFR1R result (blind re-run): NO RULE WORKS (both footings)

Criteria: `FROZEN_CRITERIA.md` (sha256 65044068e912..., frozen 2026-11-19 15:09 EST, before any script). One post hoc
amendment (`AMENDMENT_A1.md`: a SPARC file-reader bug fix in a control; no line moved). Nothing is committed (lane rule).
TEST lane: adopts nothing, relabels nothing; every rule is a **candidate, NOT ADOPTED**. kappa = 1/2 FITTED; not theory
closed. Cold dark energy is a gravitating field component, no particle. Run: `python3 -I -B efr1r.py` (85 s, 0.65 GB) and
`--mutate`.

## What the action forces

The static limit of PAPER68's action is AQUAL in the total potential (mu(x) = x/(1+x), plus the L* screen). A dwarf in a
host's field therefore has an external field effect whose strength is fixed by the host's actual field, with no free
constant (R1). The same action's dust identity (Xi = Phi + C for a static host) makes hosted dwarfs Newtonian (R2).
Form B's "no external field effect" is outside the static limit: it is rule 5's choice, not a consequence of the action.
The external field can only lower a prediction toward Newton.

## Table (canonical / alt; row 36 = objects still LOW)

| rule | row 36 | row 35 | row 37 | row 38 | word |
|---|---|---|---|---|---|
| R0 form B | 4 / 4 | kept | kept | unchanged | FAILS (36) |
| R1 external field everywhere (forced by the static limit) | 4 / 4 | BROKEN | BROKEN | unchanged | FAILS |
| R2 hosted Newtonian (forced by the dust identity) | 1 / 1 (IC 1613) | BROKEN | BROKEN | unchanged | FAILS |
| R3 field threshold e >= 0.1 a0 (any threshold: bracket) | 4 / 4 | BROKEN | BROKEN | unchanged | FAILS |
| R4 external >= internal field (any ratio: bracket) | 4 / 4 | BROKEN | BROKEN | unchanged | FAILS |
| R5 hosts above v* (rule 6 carried to hosts) | 4 / 4 | kept | BROKEN (Coma +1.41) | unchanged | FAILS |
| R6 maximal tides (host's whole charge share) | 4 / 4 | BROKEN (UFD budget +1.18, fails high) | kept | unchanged | FAILS |
| R7 formation origin (DF2, DF4 charge-less) | 2 / 2 (NGC 147, IC 1613) | kept | kept | unchanged | FAILS |
| R8 M* >= 1e8 charge-less | 0 / 0 | kept | BROKEN (Coma +0.70 / +0.67, fails high) | unchanged | FAILS; breaks SPARC (154 of 175 Newtonian, last point +0.62 dex) |

## Why no rule works

- **No external-field rule reaches NGC 147 or IC 1613.** Under the full static-limit field (R1) they stay at -0.558 / -0.536
  dex (canonical), the same as with no field. They would need an actual host field of 6.8 a0 (NGC 147, now 0.12) and
  0.46 a0 (IC 1613, now 0.013, and it has no host). Because both are LOW under R0 and under R1, they are LOW for every
  threshold of R3 and R4.
- **The field does not rescue DF2 / DF4 either** with NGC 1052's recorded baryons: x_e 0.17 / 0.08 moves DF2 from -0.743
  to -0.603 dex (E + 2u -0.31) and DF4 by 0.02 dex. Meanwhile it sends the ultra-faints to +1.48 and Coma to +1.12 (both
  fail high under DSB1's budget). Any rule that switches the field on for these dwarfs also switches it on for the
  ultra-faints and Coma UDGs, which sit in stronger fields, both absolutely and relative to their own fields.
- **Only Newton reaches all four**, which is a charge rule, not an external-field rule. Tagging by origin (R7) reaches two.
  A mass threshold (R8) reaches all four but turns Coma UDGs and, for an isolated field dwarf like IC 1613, every
  SPARC galaxy above the threshold Newtonian. In the scan, a narrow window (threshold between 1.37e8 and 1.5e8) keeps
  rows 35 and 37. That window is fitted to Coma's 1.37e8 UDG and DF4's 1.5e8, and it still turns 150 of 175 SPARC
  galaxies Newtonian (last point +0.62 dex against the law's -0.01).
- Row 38: every rule keeps the L* screen and adds no boost, so the governing screened Newtonian DR4 prediction (CQ2 / the
  11-05 D2 rows) does not move under any of them.

**Closure statement.** No external-field rule, whether forced by the action's static limit or set by a single frozen
threshold in host field, field ratio, crossing speed or tidal radius, lifts row 36 while keeping rows 35 and 37. IC 1613
is a field dwarf that would need 35 times the field it has, and NGC 147 would need about 57 times its host's field, so no
external field reaches either of them.
The only reach is to remove their charge, and every non-per-object version of that breaks Coma or SPARC.

**Best candidate (NOT ADOPTED):** R7, the formation-origin rule. It follows theory rule 5 ("a body that brought no charge
has no halo"), keeps rows 35, 37 and 38, and fixes DF2 and DF4 (their Newtonian residuals are +0.13 / -0.10 dex). It
leaves NGC 147 and IC 1613 LOW, and its flag rests on a literature origin claim that is not on disk (PROVISIONAL).

## Known answers and mutations (all pass)

KA1 RB2's row-36 residuals (NGC 147 -0.560 / -0.590, IC 1613 -0.537 / -0.577; DF2 -0.743 / -0.781, DF4 -0.943 / -0.981
dex), difference 0. KA2 DSB1's row-35 budget (UFD +0.572 [-0.043, +1.173] / +0.542 [-0.087, +1.127]; bright M31 +0.171
[-0.245, +0.609] / +0.134 [-0.271, +0.547]), difference 0. KA3 RB2's C2 and Coma, 0. KA4 R1 = RB2's M1 (classical +0.3563,
bright M31 +0.6326, Coma +1.1203), 0. KA5 Newton = X1, 0. KA6 the solver's zero-field limit (1e-3) and quasi-Newtonian
limit (2.9 %). MU1 (oracle Newton for the four by name) reads WORKS: the machinery can say yes. MU2 threshold identities
are exact. MU3 (planted dispersion lift) reads FIXED.

## Limits

Spherical, isotropic equilibrium dwarfs, Wolf estimator, Upsilon_V 2, no gas term. Host fields are the lanes' conventions.
Inside the budget the R1 reading is a central offset per row; censored rows take class medians. R7's flag is a literature
claim. The SPARC control uses last points only, with Upsilon 0.5 / 0.7.

Files: FROZEN_CRITERIA.md, AMENDMENT_A1.md, efr1r.py, efr1r_rb2_base.py and efr1r_dsb1_base.py (verbatim copies; the
DSB1 copy carries two hook lines), rb2_d10_copy.py, efr1r.out / .json, efr1r_MUTATE.out / .json.
