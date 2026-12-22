# W2: from the shape back to an equation (set A only, 2026-12-21)

**Verdict: no variable is secure once the search itself is paid for (best chance level 4 per cent within one sample, about 12 over the three), and no equation follows. Inside, the best single variable is a rise of the DISC STARS' pull with radius (a property of the star model, not visibly of gravity); beyond two lengths it is the action's own effect T with the WRONG sign (-0.91 +- 0.26).**
**What is left over is one dip of 14 +- 4 per cent in speed near half a disc length. From 0.8 to 11 lengths the round relation holds within 1 to 2.4 per cent (errors 2 to 4).**

Information only. No gate word moves. kappa = 1/2 stays FITTED. Footings are not pooled: a0 is free unless a column says canonical or alt.

## 1. Which variable does the leftover follow?
115 templates in ln g, each with one free size: 24 single variables (the brief's 13, three more of gravity type, eight ordinary ones) and all 91 products of the first 13, squares included. All use the predicted speed, never the observed one.
Score: size, a0 and ripple factor fitted on a random half of the galaxies, gain in -2 ln L over the round relation on the other half; ten halvings, both ways, same halves for all. The screening is a linear expansion; the leaders were repeated with full fits (agree within 1).
Price of the search: the same procedure on 400 samples in which whole galaxies' pulls are flipped in sign at random. "p of all" = how often the best of 115 does as well there.

| sample | variable | held-back gain | halves won | full gain | size | without its top 3 | p alone | p of all |
|---|---|---|---|---|---|---|---|---|
| clean (56) | sheet's pull share x ln orbital time | +9.2 | 95% | 21.3 | | 9.6 | .003 | .06 |
| clean | stars' pull rises with radius | +5.0 | 75% | 15.7 | pull x (R/Rd)^(0.22 +- 0.08) | 7.6 | .003 | .30 |
| clean inside (34) | stars' pull rises with radius | +7.4 | 90% | 14.9 | exponent 0.29 +- 0.10 | 6.7 | <.003 | .14 |
| clean inside | ln orbital time x T | +7.2 | 90% | 16.1 | | 4.8 | .003 | .13 |
| clean inside | plain ln R/Rd | +3.7 | 95% | 7.1 | exponent of g 0.09 +- 0.04 | 2.4 | .010 | .34 |
| beyond (54) | T | +7.1 | 90% | 16.6 | -0.91 +- 0.26 | 4.9 | .005 | .04 |
| beyond | gas mass offset (same as gas share) | +6.3 | 90% | 14.4 | 71 +- 21 per cent less gas (linear) | 6.9 | <.003 | .08 |
| beyond | enclosed-mass pull over g_N | +5.4 | 80% | 14.5 | | 4.5 | .007 | .09 |

- If the best variable is also CHOSEN on the training half, the mean held-back gain is negative: clean -3.9 (24 singles) and -9.9 (all 115); clean inside -0.3 and -4.6; beyond +1.0 and -3.0. The products buy nothing.
- Never useful in the clean sample: g_N/a0, sheet's pull share, slope of the pull, local over mean surface density, R/R_last, Toomre ratio, potential depth, V over last speed. A repaired law nu(g_N/a0) is not what is missing.
- The three outer entries are one direction in the data ("the curve falls outward more than the round relation"): with T free the other two drop to 1.5 to 2 errors.

## 2. What it means
**Inside.** The rise is no smooth trend. In free steps the leftover is -4, -15, -1, -1 per cent at 0.25, 0.5, 0.8, 1.2 lengths (TARGET_clean.tsv). Restricted to R > 0.8 lengths the exponent is 0.09 +- 0.10.
- It is not the beam: 0.31 without beams against 0.29 with them, and points within two beams of the centre show no deficit once the disc-length dip is in (-2 +- 4 per cent in ln V).
- It is stronger in slow discs (0.36 +- 0.16 against 0.13 +- 0.09 in fast ones), and in the sharp curves, class S (0.48 +- 0.09, or 0.52 without beams; corrected by their authors, C, 0.16 +- 0.10; uncorrected, U, -0.01 +- 0.32). These differences are 1 to 3 errors.
- Part is our own choice: the fixed mass-to-light gradient (.03 dex per length, brighter inside) accounts for 0.08 of the clean 0.22; without it the exponent is 0.13 +- 0.08.
- Reading: the star model pulls too hard near half a length. Ordinary candidates are a lower mass-to-light ratio there, or gas that does not move on circles (bars, streaming). Neither is tested here. A field that depends on radius, acceleration or density smoothly would not switch between 0.5 and 0.8 lengths.
- Limits: 28 galaxies carry the dip; without the top three it is 10 +- 4 per cent. The data prefer "stars" over plain ln R/Rd by only 3.7 on the held-back halves, so gravity is not excluded, only not indicated.

**Beyond.** T has the opposite sign to the action's. It is carried by discs seen up to 55 degrees (-1.14 +- 0.25; above 70 degrees -0.58 +- 0.55) and three galaxies hold two thirds of the gain (UGC00731, DDO170, UGC06446; T goes to about -0.6 without them). Letting star and gas mass float gives -0.62 +- 0.32. Real or not, it does not help the action, which needs +1.

**Action.** With the stars' rise free, T in the clean sample moves to -0.81 +- 0.28: the ordinary freedom does not bring the action's field back.

## 3. From variable to equation
| variable | static action? | reason |
|---|---|---|
| stars' pull share | no | gravity that tells stars from gas breaks the equality of free fall |
| T with negative size | no local one | Kuzmin wall: the sign of T is fixed for every local theory with this round law |
| orbital time x T (T switched by g/R, a tide) | no local one | argument below |
| sheet's share x orbital time | only a term inside the matter layer | closed by the vertical pull, below, and by the fit |

*Tide switch.* Assume a local theory of potentials whose equation may contain second derivatives, with mu = x/(1+x) outside a point mass at EVERY radius. Then the point-mass field solves it for all r, so the new terms vanish on it. Above a Kuzmin disc the field is that same solution moved by b, so they vanish there too and the disc has the action's field, T unchanged. A dependence on the tide can act only inside the matter. Assumes no surface term and a unique solution; not certified in Lean.

*Layer term.* Add 2 pi G lam^2 rho_b^2 to the action: matter feels Phi - 4 pi G lam^2 rho_b, which adds an in-plane pull 2 pi G ell |dSigma/dR| with ell = lam^2/h. One constant, FITTED.

| scored with s39_try.py (log parts/trials_W2.tsv) | clean, over round / over action | inside | beyond | leftover T clean, beyond |
|---|---|---|---|---|
| action + layer term, ell = 0.1 kpc | -72 / -11 | -14 / -7 | -50 / +1 | -1.10, -1.86 |
| ell = 0.2 | -85 / -24 | -23 / -16 | -50 / +1 | -1.00, -1.81 |
| ell = 0.4 | -114 / -53 | -43 / -35 | -52 / -1 | -0.83, -1.71 |
| ell = 0.8 | -168 / -107 | -76 / -69 | -62 / -11 | -0.54, -1.50 |
| ell = 1.6 | -254 / -193 | -115 / -107 | -91 / -40 | -0.05, -1.12 |
| T x [1 - t_orb H0 / tau], tau = .02 (description) | +21 / +84 | +14 / +22 | +6 / +57 | -0.27, -0.36 |
| tau = .04, .07, .12, .2 (description) | -8, -29, -42, -50 | +5, 0, -3, -5 | -11, -25, -35, -41 | -0.76 to -1.13, -1.13 to -1.75 |

- With ell free on top of the action: -0.10 +- 0.16 kpc (clean). The layer term is not wanted. In the vertical direction it changes a disc's pull by a share of order ell/h, so ell above about 0.03 kpc is already a 10 per cent change for h = 0.3 kpc. For real stars, which are points, rho_b between them is zero and the term does nothing.
- The switched T is the only entry that beats both references by 9 in the clean sample, but it is not an equation: it needs T reversed at long orbital times. tau = .02 is the edge of the five values tried, chosen by the data. It fails survival: without its top three galaxies +7.9 clean, +5.8 inside, -3.9 beyond; without the mass-to-light gradient +13.3, +10.0, +5.1.

**Light, Solar System, vertical pull.** No equation survived, so there is no new prediction. The layer term would vanish outside matter: no change to lensing beyond the disc or to planets, and a vertical pull changed by about ell/h.

## 4. The target
`TARGET_clean.tsv`: ln V against R/Rd and g_N/a0, for a0 free and at both footings. Free a0 (1.20), per cent, reference 2 lengths:
0.25: -4.4 +- 4.3 | 0.5: -14.5 +- 4.0 | 0.8: -1.1 +- 3.3 | 1.2: -1.2 +- 2.2 | 3: +1.2 +- 1.7 | 4.5: -2.4 +- 2.3 | 7: -2.1 +- 2.9 | 11: -1.2 +- 4.1
Against g_N/a0 no node from .02 to 15 is more than 1.5 errors from zero (a0 free 1.07). An equation must keep the round relation from 0.8 lengths outward; the dip should not be a goal until its ordinary causes are tested.

## 5. Shared tools: what to correct
1. **The +9 rule in BRIEF section 5 is too weak.** Gains in -2 ln L do not count the scatter between galaxies. For T in the clean sample the resampling variance is 4 times the curvature variance: the "61" between action and round is about 4.2 errors, not 7.8. For most templates the factor is 1.2 to 2. Quote sizes with resampling errors, or held-back gains.
2. Best-of-many: with no real effect the best of 115 variables reaches a held-back gain of 7 to 10 in one search out of twenty.
3. `s39_fit.py` was corrected at 21:11 while this lane ran. Sections 1 and 4 were rerun with the corrected file (changes below 0.3 in gain). The layer-term rows were partly scored before it; "action over round" in the clean sample went from -61.1 to -62.4.
4. The noise matrix is built around half the action's effect and without the gas effects (`white`). It is the same for all candidates; its effect was not measured.

## 6. What would change this
A dip at half a length that survives with bar-free galaxies and star maps in two colours; or an outer T still below -0.9 without discs under 55 degrees, on set B.
Rerun: `sh rerun.sh` (sections 1 and 4), `sh rerun.sh all` (everything). Outputs in `out/`.
