# WBM9 frozen criteria: weigh the stars of wide pairs by brightness and colour, then read gravity again

Written 2026-12-24, committed alone before any speed was read in this lane. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED.
Canonical (a0 = 9.3603e-11) and alt (1.1303e-10) are never pooled. Form B predicts Newton for wide pairs, so neither answer is a win for it. "The law" is the form without that screening at the registered target (1.1614 / 1.1917).

**Seen before (not new evidence).** The 20,472 pairs of WBM2, WBM3 and WBM5. Known: the frozen fit gives a share of the law's boost of 0.13 / 0.14, the matched comparison 0.64 / 0.55 with colours matched and about 0.2 without. Among strong-pull pairs the reddest tenth is 5 (near) and 14 (far) per cent fast, the bluest 4 to 8 per cent slow; red stars
are over-represented among weak pairs against their partners (21 against 16, 19 against 13 per cent). So the sign of the colour slope is known; its size at given brightness, its kind and what it does to the weak pairs are not.

## 1. Pairs, and how strong and weak are kept apart

Wide lists `U_main` (near) and `R_main` (far). **Strong: gN above 4 a0; weak: below a0; both by the mass from brightness alone, fixed once.** A correction never moves a pair from one set to the other. The correction is fitted on strong pairs only; pairs between 1 and 4 a0 and weak pairs never enter it.
Strong pairs are used twice (to weigh stars and to compare with). Therefore **every made-up sky goes through the whole chain: its own strong pairs give its own correction, which is then applied to it.** The scatter of the skies so carries the error of the correction. Row: correction from pairs above 8 a0 only.

## 2. The correction

- Colour excess x of a star: bp_rp minus the running middle colour (301 stars) at its absolute magnitude MG, near and far stars together; cut off at +-0.3 mag.
- ln(true mass / our mass) of a star = [b0 + b1 (MG - 7) / 2] x. **Two numbers, the same for near and far.** The pair's mass is the sum of the two corrected ones; scaled speed goes as mass^-1/2, pull as mass.
- Fit: r = ln(scaled speed) - ln(middle speed of the same pair in 256 Newton skies of WBM5). Smooth median regression (psi = tanh(r / 0.2)) on the two colour terms, with free levels for near and far and **one free term that follows the law's extra speed pair by pair** (so that left-over gravity above 4 a0 does not go into the masses). Footings apart. The mean of the same fit on the skies is taken off.
- Error: the larger of the scatter over skies and 300 resamplings.
- **Cross-checks:** near alone against far alone; two random halves (fit on one, slope left on the other); above and below the middle separation.

## 3. Mass or a hidden companion? (strong pairs, then the close lists cU, cR)

1. Slope of r on the colour term at the deciles 0.2, 0.35, 0.5, 0.65, 0.8, 0.9. Two planted patterns are made on skies: a pure mass error, and hidden companions (0.179 of the pairs, published mix; which star has one is drawn from a mock photometry of main-sequence stars with companions, given its brightness and colour; the companion adds light, its mass, and its kick).
   Each pattern is scaled to fit best. MASS if its chi2 is lower by 4 or more, COMPANION if higher by 4 or more, else CANNOT TELL.
2. The slope for low and high RUWE, clean and misshapen images (ipd_frac_multi_peak 0 against above 0), low and high change of motion DR3 to DR4 (WBJ4's measure), low and high separation, bright (brighter star MG < 4.5, may be evolved) and faint, low and high dust (SFD). A difference above 2 errors is named; six splits are tried, so one such is not a finding.
3. Beside it: what main-sequence stars should do, from general knowledge (metals, dust, companions, evolved stars), marked as such.

If the word is COMPANION, the correction is not a mass. It is then still printed, but the lane's word needs the same word without the correction too.

## 4. The two readings of the weak pairs

- **(a) The fit:** WBM3's chain (frozen gamma fit, 2 streams) on corrected masses, all pairs, against skies made with WBM2's engine in which the true masses are the corrected ones and the reported ones ours; cuts act on the reported ones. 128 skies.
- **(b) The match:** weak pairs against strong ones. Each weak pair takes its 3 nearest strong pairs in WBM5's seven properties, **without a limit in distance**; the partners' weights are then tilted (entropy balancing, smallest change) until the means of all seven properties and the shares of stars with x above 0.1, below -0.1 and above 0.2, for the brighter and the fainter star, equal those of the weak pairs.
  Read: ln of the ratio of weighted middle corrected speeds. Same skies.
- Both as a share A of the boost (0 Newton, 1 the law): near, far, together; each footing. Registered systematic errors (0.0412 / 0.0300 near, 0.0200 / 0.0279 far on gamma) as in WBM2 and WBM5, fully shared by near and far. For (b) also 300 resamplings of the real pairs, the correction fitted again each time; the larger error counts.

## 5. Words

For each reading, z from Newton's and from the law's skies, near and far together. FAVOURS NEWTON / FAVOURS THE BOOST: within 2 of one, 3 or more from the other, on both footings. LEANS: the same with 2 for 3. Else CANNOT TELL.

- **DO THE TWO READINGS AGREE?** YES if A(b) - A(a) lies within 2 of its own errors (scatter over skies of either gravity, the larger) of the skies' mean, on both footings; else NO.
- **The lane's word:** if they agree and point the same way, the weaker of the two words; else CANNOT TELL.
- **FRAGILE** by any voting row that gives another lane word.

**Voting rows:** published orbit shapes; no hidden stars; 0.373; slow ones only; pairs with a star odder than 0.10 mag left out, and 0.15 (everywhere: fit, both readings); correction from the close lists; from pairs above 8 a0; near's correction on far and far's on near; with a slope of mass with brightness as a third number; no correction; match (b) weighted from all strong pairs instead of the 3 nearest.
**Shown, no vote:** WBM5's matching as it was, with and without the correction; near alone; far alone.
Rows on orbit shapes and hidden stars use WBM5's 128 skies of that kind (masses as reported there), moved by the difference between the corrected and the plain main skies.

## 6. Checks on made-up pairs, first

- **C1** Planted mass error (b0 = 1.0, b1 = 0.4; engine, 48 skies each of Newton and the law): b0 and b1 come back within 2 errors of the mean or 0.1; both readings lie on average below 0.5 errors from the truth, near and far together.
- **C2** Nothing planted (WBM5's 64 fresh skies): correction zero within 2 errors of the mean; the same line for the readings.
- **C3** Planted hidden companions: which word section 3 gives in how many of 48 skies, what false correction comes out, how far it moves (a) and (b). No line; if a companion is called MASS in more than a quarter of the skies the test is said to be blind.
- **C4** After weighting: no mean off by more than 0.05 of its spread and no tail share by more than 0.01; the partners count as at least 300 equal ones in each sample.
- **C5** The two gravities stay at least 2 errors apart for each reading, all errors in. If not, that reading gets no word.

If C1, C2 or C4 fails, no word is given and the numbers are information.

## 7. Order

Criteria; programs and checks on skies; then the strong pairs (sections 2 and 3); then the corrected skies; then the weak pairs, once.

## 8. My guess

b0 about 0.7 +- 0.25 per mag, near and far alike within errors; mass or companion CANNOT TELL. The fit stays near 0.15, the match falls to about 0.4; they agree; lane word CANNOT TELL.
