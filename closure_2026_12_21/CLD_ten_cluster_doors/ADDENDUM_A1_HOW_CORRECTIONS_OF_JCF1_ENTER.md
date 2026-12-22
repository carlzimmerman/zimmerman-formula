# Addendum A1: how corrections of JCF1 itself enter the combined run

Written by the lead, 2026-12-22T02:33Z. **Not blind to six lanes:** the results of CLD01, 03, 06, 07, 08 and 10 had been read, with their own joint-fit numbers. The results of CLD02, 04, 05 and 09 had not been opened. One preliminary run (CLD03 + CLD07 on JCF1's old errors) had been made and shown: form B 15.1 / 13.0 for 17, standard cosmology 17.4 / 15.2. That run was too kind to both models, for reason A.1 below.

**Why it is needed.** The frozen rule lists the lanes whose corrections of data or prediction enter together. It did not foresee that lanes would find errors in the lead's own JCF1. Choosing among those afterwards would be picking, so all of them enter, whichever way they move the fit.

## A. Corrections of JCF1: all enter, for both models
1. KiDS rows' own errors times CLD10's measured factors (inner 0.60, outer light / middle / heavy 0.54 / 0.62 / 0.92, middle band 1). JCF1 added two null tests that are noise. Hurts both.
2. X-COP with the h scaling every other row has (CLD10). Hurts both a little.
3. HSC scatter 0.024 / 0.018 and CCCP 0.0275 as extra error (CLD10). Helps both a little.
4. Standard cosmology's KiDS rows get the cluster-centre offsets form B's already have (CLD01's shifts.json). Helps standard cosmology only.
5. XXL's stars (CLD10) are not added on top of CLD03, whose XXL row already takes them at the HSC mass. When CLD03 is left out, CLD10's value enters instead.

## B. What "a lane whose known answer fails" means, the same for every lane
- If the lane's PLAN.md named a replacement before the numbers and the replacement was used, the lane stays in (CLD03's stack-like fit, CLD06's count-rate relation).
- If no replacement was named, what rests on the failed check stays out. CLD08: the failed check is its main measurement, so the lane stays out. CLD06: the DES direct comparison failed; leaving that piece out moves its centres by 0.005 dex at most, so its numbers enter as given and the variant is printed.
- CLD06's DES rows failed their second route (0.04 to 0.07 dex against a line of 0.04), so they are not in the headline. **They lower p for both models, so they are printed next to the headline wherever it is quoted,** with and without that lane's 0.05 dex method error.
- CLD08's exclusion favours form B, so the run with CLD08 in is printed as well.

## C. Shear scales
CLD06's centres and sizes replace JCF1's 0.059 and CLD10's 0.055. The errors of the two surveys are 0.85 correlated and are put in that way. Treating them as independent, as cld_joint.py does, would let the surveys drift apart by 0.049 dex where the measurement allows about 0.019, and would flatter both models.

## D. Overlaps
- CLD06's hidden-source shift on the KiDS rows enters with its error common to all seven rows. CLD10's 0.02 dex on the inner row is then not added. The run without the hidden-source shift (and with that 0.02) is printed, because the shift is largest where it is least tested.
- CLD07's gas enters as in its shifts.json. Printed too: eFEDS gas +0.07 only (its strongest objection).
- If CLD09 gives eFEDS a new weighing, CLD03's eFEDS shift is multiplied by the weight HSC keeps.
- CLD04 enters on form B's rows as given. CLD05 enters as a row only if its word is not UNDECIDED.

## E. What is printed
All of the above together, both models, both h, both footings; each lane left out in turn; the variants named above; the largest score on lensing error alone. The baseline for "better" (chi-square lower by 4 or more, no single lane carrying it) is JCF1 with A put in, not JCF1 as published.
CLD01 and CLD02 stay apart, as frozen. Gate G13a stays NOT DECIDED whatever this run gives. kappa = 1/2, 5.41 and L* are FITTED; footings are never pooled; nothing is adopted.
