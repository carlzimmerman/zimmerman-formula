# NWT32R, review of NWT32's point about the masses in gate G11a (2026-12-22)

Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. The two footings are never pooled. My blind answer is `BLIND.md`,
committed alone (dffb21b6a8) before NWT32's and NWT30's folders were opened.

## Verdict: CONFIRMED WITH CORRECTIONS

The gate sorts its lenses into bins with one mass and then pulls with a mass 0.095 dex larger. The published bins are cut in a mass that already sits on the
larger scale. So the gate's lenses are 0.08 to 0.09 dex too heavy for the bins they are compared with. Put right, every arm fits the published profile worse.
**No word changes:** what failed still fails, by more.

Corrections to NWT32's wording and numbers:

1. **It no longer needs the label "provisional".** The paper's text, the released files and a rebuilt lens list agree (`BLIND.md`, parts b and c).
2. **The published mass does not contain "that 0.095".** It is MASS_BEST + a flux scale for each galaxy + 0.056 dex. The gate uses MASS_MED + 0.15, then + 0.095.
   The two land on the same scale (GAMA's) by different routes: GAMA DR4 minus the published mass is +0.003 dex. The shift is an average; lens by lens it runs
   from +0.035 to +0.171 dex (16 to 84 per cent).
3. **NWT32's 266.9 / 257.0 and 171.5 / 124.6 return to every printed digit, but two other changes are mixed in.** It recounted the neighbours, and it worked out
   the cold gas on the lower mass, which adds up to 0.03 dex of pull. With neither, the numbers are 284.7 / 274.0 and 187.2 / 137.8.
4. **NWT32's numbers still hold the gate's extra 0.15 dex for early types,** which the paper does not have. That is a separate choice of the gate, about the mix of
   small stars. Without it the pull equals the published masses, and the misfit grows again, to 378.7 / 363.8 and 252.1 / 192.5.

## The regraded numbers

chi2 on the published profile, 48 points, line 73.68, CENTRAL corner, canonical / alt. From `r32_grade.out`.

| Lenses and masses | form B | law alone |
|---|---|---|
| gate as stored (control, returns exactly) | 199.1 / 195.8 | 127.0 / 95.1 |
| the gate's own lenses, only the cut moved by 0.095 | 261.3 / 252.1 | 171.3 / 126.0 |
| NWT32's setting, rerun here | 266.9 / 257.0 | 171.5 / 124.6 |
| **A. published cut and mass, early-type + 0.15 kept** | **284.7 / 274.0** | **187.2 / 137.8** |
| A, pull 0.1 dex lighter | 394.2 / 379.4 | 268.8 / 209.3 |
| A, pull 0.1 dex heavier | 194.2 / 190.7 | 121.6 / 88.9 |
| **B. published cut and mass, exactly as in the paper** | **378.7 / 363.8** | **252.1 / 192.5** |
| B, pull 0.1 dex lighter | 494.0 / 477.4 | 340.4 / 274.8 |
| B, pull 0.1 dex heavier | 269.6 / 259.2 | 173.0 / 124.5 |
| A, pull moved per bin to GAMA DR4 | 275.1 / 264.0 | 180.9 / 132.3 |
| A, lenses drawn by their lensing weight | 279.4 / 269.1 | 183.0 / 134.4 |

A corrects only the point under review. B is what `BLIND.md` (d) literally asks for. I had marked A as the main row in the script before any grade was seen, but
that choice is not written in `BLIND.md`, so both are given.

## Could a word change within the honest mass uncertainty?

**No.** The honest range is 0.1 to 0.2 dex. I moved the pull from -0.2 to +0.4 dex, on both settings, both footings and three corners of the gate. No case passes.

- **Form B** never comes under the line. Its lowest value in the CENTRAL corner is 116.3 / 134.8 (setting B, + 0.35 dex). There it pulls too little beyond
  0.5 Mpc (3 to 4 sigma) and too much inside 0.35 Mpc (1.6 to 3.7 sigma). More mass mends one end and spoils the other.
- **The law alone** comes closest. On alt the total just touches the line with 0.2 dex more pull (73.4, setting A) or with 0.25 to 0.3 dex more (72.2, 71.8,
  setting B). On canonical it does so only at + 0.35 dex (72.4, setting B). It still fails the gate's second test, every radius group within 2 sigma. With
  setting A at + 0.2 dex on alt it pulls too much at 0.1 Mpc (2.4 sigma) and too little at 0.5 to 1.1 Mpc (2.2 sigma).
- **The stored grades are about what the corrected gate gives with masses 0.1 dex heavier** (194.2 / 190.7 and 121.6 / 88.9). So the mismatch is no larger than the
  mass uncertainty. It is still a mismatch, not a draw from that uncertainty: the middle value should be free of it.

## NWT32's part B: does NWT30's rule for random points lean towards galaxies?

**Yes, and the 7 per cent returns on NWT32's own points. About half of it is holes in the map.** From `r32_points.out`; excess of bright galaxies within
1 arcmin of the points kept, over all points:

| Points | Kept | Excess |
|---|---|---|
| NWT32's even points | 0.785 | +7.5 +- 0.1 per cent |
| the same, only where the lenses' mask allows a lens | 0.822 | +3.7 +- 0.1 per cent |
| my even points (own definition of covered sky, 822 deg^2) | 0.811 | +5.7 +- 0.1 per cent |
| mine, only where the sky all around is full | 0.885 | +1.9 +- 0.1 per cent |
| mine, sources first moved at random by up to 1.5 arcmin | 0.815 | +3.3 +- 0.1 per cent |

The rule drops about a fifth of the points, as NWT32 says. The excess halves once points are held to the lenses' own mask, so much
of it comes from holes and edges, where sources and bright galaxies are both missing. A smaller part remains in full sky and is tied to the single sources. So a
fair size for the lean, where lenses can be, is about 4 per cent. I did not repeat the light-bending
sums, so I cannot say whether this lean is what gave NWT30's random points a signal.

## Not checked

- The authors' own lens list is not public. My rebuild and NWT32's both use FN4c's calibration of one magnitude (+0.0441), which I did not repeat; on this they are not independent.
- The brief and the commit titles named the claim and its numbers, so step 1 was blind to the files, not to the claim.
- The neighbour counts in settings A and B are the ones stored for the gate's own lenses. NWT32's recount lowers chi2 by about 6 to 8; I read how it was built, but did not redo it.
- The gate's early-type 0.15 was not judged here, only switched on and off.
- The harness's error table, its halo model and the published profile were taken as they are. NWT32's own profile (its parts A and C) was not reviewed.
- The harness was not fully untouched: rows B set the early-type addition to zero, the law alone uses another mass function, and repeated sums are remembered for speed
  (a plain run gives the same chi2 to every digit).

## In plain language

Astronomers weighed galaxies and sorted them into four boxes by weight. Then they measured how strongly each box bends light. Our test did the same sorting, but
with a scale that reads about a fifth too low, and only afterwards corrected the weights. So each of our boxes held galaxies that were too heavy for its label, and
our theory was given extra pull it should not have had.

With the right scale, the theory fits this measurement worse than we had written down, not better. It had already failed this test, and it still does. Galaxy weights
are uncertain by about as much as this mistake, or a little more, but no weight in that range makes the theory pass. The other lane was right about the problem; its
corrected numbers were somewhat too kind.
