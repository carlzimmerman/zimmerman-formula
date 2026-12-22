# CLD02 PLAN: one published baryon-loss curve for both models (written before any row is graded with it)

2026-12-21. Fixes what the frozen criteria left open. Read so far: the stored rows of JCF1 (known to all lanes), the gas fractions below (`cld02_curve.py`, no lensing number in it) and one paper's fit. No row has been
graded with either curve. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; cold dark energy, never a particle. Information only.

## 1. The curve (primary): pointed hydrostatic gas fractions plus SBC1's stars
Hydrostatic sources on disk: Lovisari+20 (120), Lovisari+15 (20), Sun+09 (23), Landry+13 (34) cluster by cluster; Vikhlinin+09 and Pratt+09 as published relations. Left out: Eckert+16 and Mahdavi+13 (lensing in the mass or radius),
Croston+08 and Maughan+08 (no hydrostatic mass), X-COP (a graded row). Slope and scatter from the 197 clusters; level = plain mean of the six sources, one vote each (Landry+13 reads 0.06 dex high, the two relations 0.07 low).

    lg Mgas(<R500) = 12.9543 + 1.2090 lg(M500 / 1e14)     h 0.7, no hydrostatic bias     level +- 0.021 dex, slope +- 0.025, scatter 0.061 dex in gas at fixed mass
    stars: Akino+22 x 1.07 (SBC1's primary) at the same M500

| M500 (h 0.7) | 5e13 | 1e14 | 2e14 | 4e14 | 7e14 | 1.2e15 |
|---|---|---|---|---|---|---|
| gas fraction / star fraction | 0.078 / 0.025 | 0.090 / 0.023 | 0.104 / 0.021 | 0.120 / 0.019 | 0.135 / 0.017 | 0.151 / 0.016 |
| retained fraction d = sum / 0.157, h 0.7 (h 0.672) | 0.66 (0.70) | 0.72 (0.76) | 0.79 (0.84) | 0.88 (0.93) | 0.97 (1.02) | 1.06 (1.12) |

**Above about 7e14 the curve asks for more baryons than either model allows** (d > 1) when hydrostatic masses are taken as true. The primary is not capped, because the frozen rule says "solve"; the cap is a bracket.
Hydrostatic bias 20 % (bracket): M500 / 0.8, gas read inside the larger radius (x 1.093); X-COP's own masses, which are hydrostatic, are raised alike, so its row does not feel it.

## 2. Second curve: one published simulation
Magneticum, Angelinelli et al. 2023 (arXiv 2305.09733, PDF sha256 fc84d22b...c3d85b, one page read), eq. 12 and table A.2 for all baryons at r = R500: d = 0.821 (M500 / 5e14 h^-1 M_sun)^-0.051, h 0.704, no redshift term at R500; cosmic
share 0.168 in their units, here d x 0.157. Picked for its closed form at R500 before I knew its trend: it is **weak and rises toward light clusters** (0.94 at 5e13, 0.82 at 7e14). Other simulations lose more; none is graded here.

## 3. Solve, per cluster (or per relation for eFEDS)
M = [gas x S(R500(M) / R500 catalogue) + stars] / (gas fraction(M) + star fraction(M)). Gas and stars exactly as in JCF1's rows (SBC1 stars, catalogue gas x 10^0.005 for eRASS1); S is the record's gas shape (core 0.15 R500, slope 2.777 beyond),
as in JCF1's `own`. Standard cosmology's own distances: q = 0.7 / h, masses x q, gas and stars x q^2.5, so the solution is q times the h 0.7 one. This framework's distances: every calibrator converted with its own redshift, level refitted.

## 4. Rows
- **Standard cosmology.** HSC, KiDS: JCF1's `shear` at the solved mass. eFEDS: its band function. LoCuSS, CCCP, XXL: NFW mass inside the lensing aperture. SPT: M500. X-COP: NFW at the record's five radii (h 0.7 at both h, as stored).
  CLASH (aperture r2500): same-code difference between the curve and the fixed 10 % loss, so that only the loss enters. Shift = new row minus JCF1's stored row (own distances, base).
- **Form B, rule 5 as written.** Cold share = the record's own cold function for lambda times the cluster's baryons (CFF1 addendum, "halo of a richer cluster"); the baryon term stays; lambda is set so that the total mass inside its own R500 is the
  solved mass in this framework's distances. Shift = lg(prediction at lambda 1 / at lambda) in the same grader, put on JCF1's stored row. lambda < 1 is allowed in the primary (the curve asks for it at the heavy end) although the rule forbids it: cap bracket.
- e (extra independent error): 0.061 / 1.209 dex in mass per cluster x the row's response / sqrt(effective number), HSC and KiDS rows only; pointed errors are bootstraps and hold it already; eFEDS is a mean relation.

## 5. Graded number and words
`cld_joint.py` on shifts.json with the primary curve. JCF1's three words from the worse h; LOSS CURVE HELPS / HURTS / NO CHANGE as frozen (4 in chi-square at both h). [FRAGILE] if that second word changes under any of: hydrostatic bias 20 %;
cap (d <= 0.90 for standard cosmology, lambda >= 1 for form B); level +- 0.021; the second curve. All repeated without XXL and without eFEDS.
Printed only: slope +- 0.025; gas alone (no stars on either side); the optical-stack gas fractions of Popesso+24 (2.23e-7 M^0.39, not X-ray selected) as the low extreme; the curve's own shared errors (level, slope, hydrostatic scale 0.041 dex on every row but X-COP) in my own copy of the joint test.
**Selection bracket.** Mock clusters: Tinker+08 mass function at z 0.25, gas scatter 0.061 dex, luminosity ~ gas^2 / M with 0.10 dex more, limit set so that the median mass is the row's; shift = lg mean(M_solved^0.8) - lg mean(M_true^0.8), for calibrators (a) complete and (b) chosen the same way.

## 6. Checks
- KNOWN ANSWER: with d fixed at 0.90 the code returns JCF1's stored rival rows and its stored own-R500 rows (0.001 dex); form B at lambda 1 returns MIC1's S1_G0 HSC row (0.001); CFF1's stored layout-2 solutions reproduce its KiDS and X-COP responses (0.02).
- MUTATE: the curve's mass trend reversed about 4e14. It must turn the sign of eFEDS 5e13's shift and move the tool's mass trend the other way.
- SECOND ROUTE: HSC outer and eFEDS rows with closed-form NFW lensing (Wright and Brainerd) and a bracketing root finder (0.01 dex); chi-square by fitting every shared offset (1e-6).

## 7. Expected
eFEDS falls by 0.05 to 0.12 dex, HSC hardly moves, XXL falls below zero, the pointed rows rise because hydrostatic gas fractions at h 0.67 exceed 0.90 x 0.157. Chi-square: no clear expectation; the bias bracket should hurt.
