# WBM29: are the stars that look too red close doubles?

Written 2026-12-27, committed alone, before the program was run on any real colour. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. No motion of a wide pair is read; it is about the hidden stars, not gravity.

## 1. Why

[WBM26](../../closure_2026_12_26/WBM26_do_colours_see_the_hidden_stars/RESULT.md) asked whether the colours of the wide pairs' stars see the hidden companions that our reading (WBM21 A1) takes off. The answer hangs on a second kind of companion: those too close to disturb the motion, which redden a star all the same. Fitted to the colours, 10 per cent of all stars would have one (7 near, 8 far, 14 in the never-used list), and then the colours see only about half of A1's hidden stars. I called 10 per cent high enough to suspect that something else reddens single stars (dust, metals, blends).

For a star brighter than 11 in Gaia's velocity band the error of its line-of-sight speed is made from the scatter of the visits. A companion inside half an au with half the star's mass swings it by 15 km/s and more, against a noise of a few km/s a visit. **So a bright star with a quiet speed has no such companion. Are the quiet ones less often too red?**

## 2. The numbers

Pairs of WBM13's lists with RUWE under 1.10, as in WBM26, its colour model (seed 1), A1's chances with WBM27's three zones of weights (canonical), multiplied by phi. The bright star of a pair, if brighter than 11 (RVS; from G and colour) and BP-RP over 0.6, falls in one of three classes by y = its speed error over that of like stars (40th percentile of the 100 most alike in brightness, colour and place):

quiet: y under 1.3; middle: 1.3 to 2; noisy: over 2.

Fitted together: t, the share of stars reddened by a companion too close to disturb (mass ratios even from 0.1 to 1, twins half again), for quiet, middle and noisy bright stars, for all other stars list by list; and phi. **t(quiet) against t(all bright), the mean of the three classes by their numbers.** Errors: 100 resamplings of the pairs, and half the range of the rows in quadrature.

**Seen before:** WBM26's numbers above, and how many bright stars there are (3,233 near, 3,043 far, 2,631 never used). Not seen: any colour by class, how many are quiet.

## 3. Checks

- **C1, the sign works:** t(noisy) is over 0.20 and at least 3 errors above t(quiet).
- **C2, the program:** made-up colours with t(quiet) = 0 and 0.10 come back within 0.015 (mean of 5).
- **C3:** with one t for all, the fit gives WBM26's 0.102 and 0.55 again within 0.01 and 0.05.

## 4. Words

- **CLOSE DOUBLES REDDEN THEM:** t(quiet) is under a third of t(all bright), and lower by 3 errors or more.
- **SOMETHING ELSE REDDENS THEM:** t(quiet) is over two thirds of t(all bright), and 3 errors or more above 0.
- **BOTH:** neither, with t(quiet) 3 errors above 0 and 3 below t(all bright). Else **CANNOT TELL**. Failed C1 or C2: NOT EVALUABLE.
- FRAGILE if a row changes the word: each list alone; quiet as y under 1.15; old weights; another seed of the colour model; its models with more and with fewer hidden stars that do not show; stars brighter than 10; BP-RP over 0.8; phi held at 1.

## 5. What follows

- **Close doubles:** WBM26's 10 per cent is a count of real companions, and its phi of about a half stands: A1 has too many hidden stars, at least in the farther lists.
- **Something else:** the red stars are no count of companions. phi then hangs on whether that something knows about RUWE, and the colours cannot judge A1. In both cases nothing is read again.
- The noisy share itself is given beside what surveys of stars like the Sun find inside half an au (about 4 to 6 per cent, from memory).

## 6. What it cannot say

It sees bright stars only, near and little reddened; the lists' 14 per cent is among faint ones. Two like stars with crossed lines may have no speed at all. Stars solved as doubles by Gaia are not in the lists.

## 7. My guess

t(quiet) 0.04, t(all bright) 0.06: BOTH or CANNOT TELL (0.5), CLOSE DOUBLES (0.3), SOMETHING ELSE (0.2).
