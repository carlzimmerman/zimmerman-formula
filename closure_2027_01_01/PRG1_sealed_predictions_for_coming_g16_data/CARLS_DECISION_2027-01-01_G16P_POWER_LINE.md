# Carl's decision, 2027-01-01: the minimum-power line PL1 to PL3 binds every G16-P grade

**Asked** (after lane PRG1): should the power line PL1 to PL3, proposed in PRG1's frozen criteria section 6 before any data were read, be adopted? Carl agreed.

**Decision.** From 2027-01-01, a G16-P grade (Carl's decision of 9 December 2026, item 3, as widened on 1 January 2027 to the flattened shape ODF1 fixes) can give PASSES only under the following line. It is quoted from `FROZEN_CRITERIA.md` section 6 of this folder (criteria commit 092767da36, committed alone before any fetch or program).

Gap of a datum i against a rival X (X = the round reading RM-v, or the predicted LCDM halo): gap_i,X = the minimum over the four census rows r (and, for the halo, over the four masses) of |ODF1_r(i) - X_r(i)| at the datum's position (d50 for a pulsar).

- **PL1, a datum counts.** A pulsar or K_z bin counts toward a G16-P pass against X only if sigma_i,tot < gap_i,X, where sigma_i,tot^2 = sigma_i,meas^2 + sigma_i,band^2, and sigma_i,band is half the width of ODF1's distance band (the largest over its five rows; 0 for a K_z bin). Data that do not count still enter PRX1 7's kill-only grade as before. PL1 limits only what can give PASSES.
- **PL2, the set has power.** This is computed from predictions and errors only, before unsealing. Take the counted data and every pair (ODF1 row r of five, X row r' of four, every halo mass). Let lambda = sum_i ((ODF1_r(i) - X_r'(i))/sigma_i,tot)^2 and k = the number of counted data. The probability that a set drawn from ODF1_r gives p < 0.0027 for X_r' (noncentral chi-square, k degrees of freedom, noncentrality lambda) must be at least 0.5 for the worst pair. There must be at least 3 counted data. K_z bins use the paper's covariance if it is published; otherwise they are treated as independent and the word carries the flag COVARIANCE ASSUMED.
- **PL3, a pass.** G16-P reads PASSES on a footing only if, on the counted data, all three hold:
  - PL2 holds for X;
  - X is excluded: p < 0.0027 on every X row and, for the halo, every mass;
  - ODF1 is not rejected: p >= 0.05 on at least one of its five rows.

  The word names X: PASSES AGAINST THE ROUND READING or PASSES AGAINST THE HALO. This also meets the survivor rule of 12-09.

**Which rival G16 PASSES needs.** PRG1 left open whether one of the two words alone, or both, is needed for G16 PASSES. Carl's adoption did not settle that point separately. This file applies PRG1's recommendation: **G16 PASSES needs PASSES AGAINST THE ROUND READING** (G16-P is about the shape), with the halo word printed beside it. If Carl wants both, a dated line added below this file changes it before any grade.

**Footings.** Each is graded alone; a pass on one is never carried to the other.

**What it rests on.** PRG1 (`RESULT.md` in this folder). Predictions for 393 binary pulsars and a vertical-force grid were frozen and hashed on both footings, with no measured value of those data read. PRG1's own word is NOT SEALED by the letter, because sabotage S5 could not bite: the radial term of Sigma(<z) is 0.3 % at the Sun. The numbers are unaffected.

**What the line does today.**

- **Pulsars:** with a generic error forecast, not each pulsar's real error (which was not read), 0 pulsars count against the round reading now and 2 in 10 years. Against the halo it is 1 now, and 16 (canonical) or 9 (alt) in 10 years. No forecast set meets PL2.
  - J1125+7819, the one blind pulsar, counts only with an error below about 7.8e-12 m/s^2 (canonical) or 9.2e-12 (alt). Its present error is about 1.5e-10.
- **Vertical force:** K_z at (R0, 0.5 kpc) or at (12 kpc, 1.1 kpc), measured to about 3 Msun/pc^2 (canonical) or 4 (alt) at 1 sigma, can meet the line.
- So a G16-P pass is reachable through a published vertical-force analysis, not through pulsars for about a decade.

**Order of events.** The line was written in PRG1's frozen criteria before any pulsar column or vertical-force value was read, and adopted after PRG1's forecast counts were known. Those counts rest on predictions and generic errors, not on measured values.

**Card.** No gate word moves: 9 PASS / 5 FAILS (G0b, G2, G10c, G11a, G12) / 3 NOT DECIDED (G13a, G15, G16) on each footing. The reachable maximum stays 11/17 on each footing, and G16 stays reachable.

**Scope.** `STANDING.md` gets one item. Not edited: `README.md` (it waits for a completed theory); PRX1 and its addenda; the sealed rows; PRG1's frozen predictions; every deposit. The public website is not synced.

This file is committed alone, before the STANDING item. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; nothing here says the data favour the framework.
