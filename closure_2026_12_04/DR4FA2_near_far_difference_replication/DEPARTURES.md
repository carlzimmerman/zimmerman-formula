# DR4FA2 departures (append-only)

## D-FA2-01 (2026-12-04, written after fa2_twins.py's one run, before fa2_run.py forms any data Delta)

**What the twins showed (mock skies only).** Every gate passed (T-N 10/10 and 0/10 words; T-TP6 10/10 both footings, e_TP6
+0.0003 / +0.0005; T-APP 10/10, power 10/10; T-PZ 8/10, power 10/10; T-Q5 10 / 10 / 9). But on the 10 Newton skies the Q5
differences scatter more than their stated sigmas: SD of z is 1.23 (d01), 0.84 (d12), 1.25 (d23), **1.80 (d03)** and 1.08
(C). d03 compares the nearest slice (0-150 pc, faint absolute magnitudes) with the farthest (350-500 pc, bright); they share
few cells with >= 20 pairs, and the per-cell sigmas there are understated. On D_UV itself the Newton SD is 0.0084 against a
mean sigma of 0.0112, so D_UV's sigma is, if anything, conservative.

**Consequence, fixed now:** the frozen Q5 rule and word are unchanged. As information, `RESULT.md` prints each Q5 difference
also with its sigma multiplied by the Newton-sky z SD above (minimum 1), and states that a SMOOTH TREND reading (which needs
d03 / sigma >= 2) is weak if it does not hold with d03's sigma x 1.80. No word changes because of this note.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
