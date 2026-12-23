# WBJ1 frozen criteria: wide pairs of stars, both Gaia DR4 samples, with the ordinary causes in

Written 2026-12-23, committed alone, before any program of this lane. **Information only: adopts nothing, moves no gate word, changes no registered label (both stay UNDECIDED).** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## 1. Question

Two known causes raise our wide-pair value without new gravity: Gaia's parallax offset (PZA1) and hidden third stars (TRIP1). They were never put in together, and the second sample (DR4CS1, 250 to 500 pc) was never read with either. With both in, on both samples, which sky do the pairs look like: Newton's, or the unscreened law's boost?

## 2. Seen before (not blind)

- U: 7,416 pairs inside 250 pc: 1.1375 / 1.1575 as registered, 1.1100 / 1.1450 with Gaia's own correction (PZA1).
- R: 13,111 pairs at 250 to 500 pc, none in U: 1.0525 / 1.0450 as registered; near half 1.1525 / 1.1475, far half 0.9750 / 1.0025. Its mock skies read 0.979 for Newton. Its nuisance factor kappa_fit is 1.067 / 1.069, outside the pipeline's window 0.95 to 1.05.
- Hidden stars at the published share 0.179 raise U's Newton value to about 1.03 (TRIP1).
- For this page only the corrections of U's stars were looked at: median -0.060 mas, spread 0.005, predicted from magnitude, colour and ecliptic latitude with mean error 0.0002 and scatter 0.005 mas on stars left out.

Not seen: R with a correction; any mock sky of either sample with hidden stars in it; any joint number.

## 3. Data

Membership fixed for both. Each star's parallax minus its own correction: U Gaia's values (`pza1_bias.csv`), R the mean of the 8 nearest of U's stars in (G, colour, sine of ecliptic latitude), nothing fetched. Distance, separation, masses and speed redone with PZA1's formulas. Values G_U and G_R from a byte copy of the frozen pipeline, default seed.

## 4. Mock skies

DR4CS1's per-pair skies (`cs1_mocks.py`, imported unchanged): each real pair keeps its separation, distance, brightness and Gaia errors, gets a random orbit, and must pass the real cuts. Here built on the corrected catalogues; the cuts act on the uncorrected values, as they did on the sky. 64 skies for each case.

- **Hidden stars:** TRIP1's published population (arXiv:2612.01848), a share f = 0.179 of the pairs, its extra speed added before the cuts.
- **Newton's sky:** no boost.
- **Boosted sky:** the registered shape with its registered lower band edge, 1.1614 canonical and 1.1917 alt (the kindest boost for low data).

## 5. Joint number

For each sample and sky: residual = G minus the mean of the skies. Error of a sample: scatter of its skies and its registered systematic error (U 0.0412 / 0.0300, R 0.0200 / 0.0279), in quadrature. Weights 1 / error squared. The joint error takes the scatters as independent and the systematic errors as fully shared. z_N and z_B are the joint residuals from Newton's and the boosted sky over the joint error.

If kappa_fit of a sample with the correction lies outside 0.95 to 1.05 on a footing, that sample does not vote there and the other stands alone.

## 6. Words, per footing

- **NEWTON SIDE:** |z_N| < 2 and z_B at or below -3.
- **BOOST SIDE:** |z_B| < 2 and z_N at or above 3.
- **LEANS NEWTON / LEANS BOOST:** the same with 2 to 3 in place of 3.
- **NEITHER:** both 2 or more away.
- **CANNOT TELL:** both nearer than 2.
- **THE SAMPLES DISAGREE** (goes before all others): the residuals of U and R differ by 3 or more of their joint error in both skies.

FRAGILE if a voting row gives another word; the rows are named.

**Voting rows:** f = 0; f = 0.06; f = 0.373 (the published share before cuts); f = 0.373 in R only (hidden stars are harder to see far away); hidden stars in both members 1.4 times as often as chance (arXiv:2612.21015); eccentricities flat; eccentricities as e^1.3; systematic errors doubled; no parallax correction; R without the kappa_fit rule or, if R votes, U alone.
**Shown, no vote:** R alone; near and far half of R; upper band edge; kappa_fit of data and skies.

## 7. Checks (a fail of K1 to K3 or K6 means no word)

- K1: U with Gaia's correction gives 1.1100 / 1.1450; R without gives 1.0525 / 1.0450.
- K2: with f = 0 and no correction the skies give DR4CS1's conditioned Newton values within 0.01: U 0.9931 / 0.9971, R 0.9793 / 0.9788.
- K3: U with predicted instead of Gaia's corrections within 0.01 of K1.
- K4: each mock sky read as if it were the data: the share that gets the wrong side's word (NEWTON or BOOST SIDE), at most 2 in 100.
- K5 (power): the share of boosted skies that would get NEWTON SIDE, LEANS or CANNOT TELL is printed.
- K6, sabotage: hidden stars in every pair must raise the Newton value of both samples by at least 0.05.

A second program, written from this page alone without sight of the first one's numbers, follows if the first word is NEWTON SIDE or BOOST SIDE. The word is final only if both agree.

## 8. What each word would mean

NEWTON SIDE speaks against the law acting on wide pairs without a screen. Form B, which predicts Newton for them, passes with ordinary gravity; that is no win over it. BOOST SIDE would speak against form B's screen. G2 and G15 keep their words either way (G15 waits for Gaia DR5).

## 9. My guess

z_N about +0.6 and z_B about -4 on both: NEWTON SIDE (0.55), LEANS NEWTON (0.2), THE SAMPLES DISAGREE (0.15), other (0.1). Weakest point: R's near and far halves differ by about 3 errors and nobody knows why.
