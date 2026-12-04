# KSI2 result: the 0.5-1.1 Mpc gap is THE SAME IN BOTH HALVES of every split (canonical / alt)

**The gap does not live in one part of the KiDS sample.** Split by sky (KiDS-N or KiDS-S), by lens brightness
(r < 19.5 or 19.5-20) or by lens redshift (z < 0.25 or >= 0.25), every half carries the 0.5-1.1 Mpc gap over form B
(+0.13 to +0.21 dex). The two halves of each split agree to within 1.2 sigma.

**Record.**
- **Criteria:** `FROZEN_CRITERIA.md`, origin 49a2af55cb, committed alone first. POST HOC, a follow-up named in KSI1's
  RESULT. Not blind: see the criteria.
- **Checks:** all pass. ISO1's chi^2 and recount are reproduced; the random-half null passes on both footings
  (+0.039 +- 0.040); the redshift halves' counts sum to W10's exactly (D1).
- **Departures:** D1-D5 in `DEPARTURES.md`. An independent Opus review found no material defect.
- **Files:** `ksi2.py` -> `ksi2.out` / `ksi2.json` (log `run_ksi2.txt`, 689 s).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. G11a's frozen word (FAILS) is unchanged. No download. Adopts nothing.

## G1M (0.5-1.1 Mpc), log of data / model, each half on its own model (canonical / alt)

| split | half 1 | half 2 | Delta (half 1 - half 2) | word |
|---|---|---|---|---|
| SKY | KiDS-N (90,804): +0.154 (4.2 s) / +0.150 | KiDS-S (90,673): +0.210 (6.3 s) / +0.206 | -0.056 +- 0.048 / -0.056 | THE GAP IS THE SAME IN BOTH HALVES |
| BRIGHT | r < 19.5 (64,720): +0.157 (4.4 s) / +0.154 | 19.5-20 (116,757): +0.205 (6.3 s) / +0.201 | -0.048 +- 0.045 / -0.047 | THE GAP IS THE SAME IN BOTH HALVES |
| ZED | z < 0.25 (48,768): +0.138 (2.5 s) / +0.135 | z >= 0.25 (132,709): +0.192 (7.1 s) / +0.189 | -0.054 +- 0.056 / -0.054 | THE GAP IS THE SAME IN BOTH HALVES |
| null (random halves) | +0.198 / +0.194 | +0.158 / +0.155 | +0.039 +- 0.040 | PASS |

Every half FAILS G1M and FAILS G11a as a whole. The G3M and chi^2 columns in `ksi2.out` are not readings of the sky in
this data form (D4).

## What it says

1. **No single sample cut carries the gap.**
   - The KiDS-N, bright and low-z halves each sit about 0.05 dex lower than their partners, about 1 sigma in each split.
     That is consistent with noise.
   - Each of those halves still shows a gap of 0.13-0.16 dex at 2.5-4.4 sigma.
2. **KSI1's matched lenses do not fit the pattern of any one split.** They read -0.03 at G1M, and they are KiDS-N,
   bright and mostly low-z. Each of those halves alone still carries a 0.13-0.16 dex gap. Whatever removes the gap from
   the matched lenses is not their sky, their brightness or their redshift taken one at a time. It may be the
   combination, or the spectroscopic match itself. This lane cannot say which.
3. **The lever the record now has is isolation.** KSY1 (origin 8499183abb) found the gap shrinking monotonically as
   photometric isolation tightens (W10 -> f20 -> f30 -> host-free) and closing around host-free lenses on both footings.
   KSI1 found satellites carrying 2.5 times the matched sample's 0.5-1.1 Mpc signal. KSI2 adds that the gap is spread
   evenly over sky, brightness and redshift. That fits a contamination of the isolated sample, not a defect of one
   region or one population.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Corrections, 2026-12-04 (after an independent review of the KIL1 draft note; no word changes)

The lead session relayed these points from `closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/REVIEW_INDEPENDENT.md`
(origin 7cbc8ddd57), findings 28, 8(b) and 1-3. Each was checked against this lane's files and holds. No word moves.

1. **Rounding.** The canonical BRIGHT Delta is -0.0475 in `ksi2.json` (-0.047). The table printed -0.048. Alt is
   -0.0470 (-0.047), as printed.
2. **An even spread does not pick an account.**
   - Item 3 of "What it says" reads the evenness as fitting a contamination of the isolated sample.
   - It fits equally well a shortfall of form B's harness for hosted lenses that is spread the same way, or a dependence
     of the outer signal on projected environment.
   - This lane does not separate the three.
3. **KSY1's host-free set is not the last step of a nested ladder.**
   - The nested ladder is W10 -> f20 -> f30.
   - Host-free is a separate rule: no galaxy at least 0.3 dex more massive in projection within R_h and
     |dchi| < 230 Mpc. 24,141 of its 40,667 lenses are not in f30.
   - It selects emptier sight lines: -2.14e11 Msun of excess neighbour baryons per lens (ISO1, section 4).
   - KSY1's addendum of 2026-12-04 records this.
