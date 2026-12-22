# CLD04: MATTERS [HANGS ON THE TREATMENT], and the mutation DOES NOT BITE, so by the frozen rule this lane does not enter the combination

Added the way the rival adds it, neighbouring matter helps form B a little. That way counts the cluster's own matter twice, in both models.
Counted once, it does not help. **Neighbours do not explain why the lensing reads high.** Section 3 found the exclusion closer to simulated
haloes, so as planned: please run both files, `shifts.json` (the frozen primary) and `shifts_bracket.json` (the exclusion, both models).
If the lane is entered all the same, `shifts.json` alone lowers form B's chi-square by about 2.8 through double counting.
kappa = 1/2, 5.41 and L* are FITTED. Information only; no gate word moves. Footings are printed side by side, never pooled; they agree here to 0.003 sigma.

## Numbers (h 0.672 / 0.686)
Change of lg(data / prediction), dex; negative means the prediction went up.

| row | form B, summed (primary) | its own error | form B, exclusion (bracket) | rival, already in its rows (summed) |
|---|---|---|---|---|
| HSC outer | -0.025 / -0.026 | 0.015 | +0.004 / +0.004 | -0.024 / -0.024 |
| HSC 0.5-1.4 Mpc | -0.007 / -0.007 | 0.003 | 0.000 / 0.000 | -0.006 / -0.006 |
| KiDS outer, light | -0.043 / -0.045 | 0.027 | +0.011 / +0.012 | -0.040 / -0.041 |
| KiDS outer, middle | -0.025 / -0.027 | 0.015 | +0.005 / +0.005 | -0.026 / -0.026 |
| KiDS outer, heavy | -0.019 / -0.020 | 0.010 | +0.002 / +0.002 | -0.020 / -0.020 |
| KiDS inner; middle band | -0.002; -0.006 to -0.008 | 0.001; 0.004 | 0.000 | -0.002; -0.006 to -0.008 |

Joint fit, 17 rows, chi-square (p), the same treatment for both models:

| treatment | form B canonical (alt the same to 0.01) | standard cosmology |
|---|---|---|
| no neighbours | 22.30 (0.173) / 20.42 (0.253), as in JCF1 | 30.47 (0.023) / 28.08 (0.044) |
| summed | 19.53 (0.299) / 17.80 (0.401); with own errors 19.42 (0.305) / 17.71 (0.407) | 28.15 (0.043) / 26.10 (0.073), as in JCF1 |
| exclusion | 22.72 (0.159) / 20.84 (0.233) | 30.69 (0.022) / 28.30 (0.042) |

- So JCF1 did compare unlike with unlike: that was kinder to the rival by 1.8 to 2.8 in chi-square. Treated alike, the two models are 8.0 to 8.6 apart at h 0.672 and
  7.5 to 8.3 at h 0.686, against 5.9 / 5.7 in JCF1. That is a like-for-like figure, not a verdict between the models.
- On lensing error alone, form B: HSC outer +5.1 / +5.5 becomes +4.1 / +4.5 (summed) or +5.2 / +5.6 (exclusion); HSC 0.5-1.4 Mpc +6.1 / +6.7 becomes
  +5.8 / +6.4 or +6.1 / +6.7; KiDS outer heavy +2.2 / +2.2 becomes +1.7 / +1.9 or +2.2 / +2.3. That last crossing alone makes the word MATTERS; the chi-square falls by 2.9 / 2.7, under the line of 4.
- KiDS keys: no key goes over 2 that was not over before, in either treatment. G-OUT-M3 (calibrated shear) +2.41 / +2.42 becomes +1.96 / +2.05 (summed) or +2.45 / +2.46 (exclusion).
- The gate card's cell with the card's own inputs: +1.26 / +1.55 becomes +0.76 / +1.14 or +1.30 / +1.58 (record's shear); +1.89 / +2.03 becomes +1.42 / +1.65 or +1.93 / +2.06
  (calibrated). These two use the A4 gas, which reads 0.13 dex high. All six of LSC1's readings are in `cld04.out`.

## Is anything counted twice? Yes, in both models, by about the same amount
- Form B's profile is denser than linear theory expects out to 2.4 R200, the rival's NFW out to 2.9 to 3.0 R200. The linear matter inside those radii makes 117 to 138 per cent
  (form B) and 109 to 134 per cent (rival) of the term's signal at 1.42 to 3.05 Mpc. More than 100, because matter further out lowers the shear there. The whole gain is matter already counted.
- Against simulated mean haloes (Diemer and Kravtsov 2014 with their outer profile, same mass inside R200m, six typical clusters), the outer band is off by +0.023 dex on average when
  summed, -0.005 with the exclusion, -0.001 with no neighbours. The exclusion stays closer in all five variants of the reference. Hayashi and White (arXiv 0709.3933,
  abstract read) found the same in simulations: take the larger of the two, not the sum.
- Form B's own profile with no neighbours already lies 0.004 to 0.008 dex above that reference in the outer band.

## Rows left alone
A mass fitted to the shear would move by 0.008 to 0.017 dex (LoCuSS, CCCP, CLASH, SPT, XXL) and 0.023 / 0.032 (eFEDS) if neighbours summed, and by at most 0.003 / 0.008 with the exclusion.
eFEDS's masses are calibrated on simulations, which contain neighbours; the others are under the plan's line of 0.02. X-COP has no shear in it.

## Checks
- KNOWN ANSWER: PASS. Term off returns the 15 keys, the HSC rows and the rival's rows exactly. The term is within 2 per cent of DR6, RT20 and CAG4 at h 0.7. That h was picked after seeing the
  number: at h 0.672 it is 10 to 11 per cent below DR6 and CAG4, just outside the 10 per cent line, because the matter density is 8 per cent lower there. DR6's density ratios return within 12 per cent.
- MUTATION: **DOES NOT BITE.** Five times the summed term takes no KiDS key from inside 2 to outside. The prediction does respond (G-OUT-M3 +2.41 to +0.13, G-OUT-all -0.03 to -1.68, HSC outer
  +0.141 to +0.027 dex), but the KiDS keys cannot reject a term five times too large. They carry little information on it.
- SECOND ROUTE: PASS for the summed term (own code for spectrum, bias, integrals and stacking; same published formulas): KiDS outer heavy and HSC outer agree to 0.0001 dex, line 0.003.

## Not done
KiDS sweeps of sigma8, bias and bin average (on HSC, sigma8 0.826 changes nothing and DR6's bias adds 0.003 dex); a second route for the exclusion and for the other rows; alt footing for the M1 and
gate-card inputs. The fitting ranges of LoCuSS, CCCP and CLASH are from memory, not re-read.

## What would change it
The judgement against the sum rests on average haloes simulated in standard cosmology. Clusters picked by X-rays may sit in denser places than average haloes of their mass, and form B has no simulation of its own
at these radii. Shear measured from 5 to 20 Mpc around these same clusters would give their real bias and settle it.

Run: `python3 -I cld04_read.py` (2 seconds, from the files here). The stages before it take about 5 minutes per KiDS run.
