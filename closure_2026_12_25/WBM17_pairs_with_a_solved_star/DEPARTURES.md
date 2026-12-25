# WBM17: choices the rules leave open, and slips

Written 2026-12-25 before any speed was read, unless a line says otherwise. Information only; adopts nothing; no gate word moves.

## Slips found before the reading

1. **Published orbit shapes.** The rules say that Newton would read -0.13 and the law 0.54 if the published shapes were true. That test used 1.6 for the widest orbits; the published value is 1.17 (1.30 and 1.32 for the closer ones). With the right numbers: **-0.18 +- 0.04 and 0.75 +- 0.07** (`wbm17_fit_power_published.out`). Row 7 uses the right ones.
2. **Chance pairs.** The far list gives no chance number below 2 thousand au. The first count dropped those close pairs; now the line at 0.01 holds above 2 thousand au only. It touches row 11 alone.

## Choices

1. Templates: 36 made-up skies for pairs below 4 a0, 6 above, for each boost, clean and with a hidden star in every pair, at WBM8's middle shapes. ln x in steps of 0.05, smoothed by 0.06. Between the four boosts a cubic in the log of the density.
2. The hidden star's share in the calibration skies is 0.09: half of the record's 0.179, since one of the two stars is solved. h is free in the fit.
3. Red dwarfs below the pipeline's last star (M_G 11.1) get usual masses, joined there: 0.176 at M_G 12, 0.100 at 14, 0.074 at 16. They are partners of heavier stars, and the scale is held by the strong pairs.
4. A solved star's period is that of its orbit in the main table; for short-orbit stars the longest of its orbits.
5. G2 and the second way are judged against the skies (Newton's or the law's) nearer to the reading. G3 uses five bins from 2 to 30 thousand au; the scatter of the skies, orbit shapes drawn anew, is its error.
6. Row 10: strong pairs weighted in 27 cells (thirds of the weak pairs in distance, brightness, period), no weight above 5.
7. Rows use 40 skies for each truth, the main reading 100.
8. Parallax offset: the 8 most alike stars of PZA1's list, as WBM8 did for stars not on it. Solved stars are on no such list.
9. Resolved triples (a third star at its own place in the sky) are not taken out, unlike in WBM8. They add to h.

## How it was built

Power was measured on made-up skies before the rules, with eight sets of cuts (`wbm17_power.out`), then with short orbits and fainter partners added (three runs, printed only: 2.5, 2.4 and 3.2 errors with the registered gamma on canonical); the choice was made on counts, errors and distances. The finder's own speed cut was applied by the finder; no speed or direction of a real pair was printed or looked at.

## After the first pass (2026-12-25)

10. **G3 failed,** so the shapes were fitted to these pairs as `ADDENDUM_A.md` lays down (`wbm17_shapes.out`): alpha 0.78 +- 0.15, 1.26 +- 0.23, 1.25 +- 0.36 at 2.5, 8 and 20 thousand au; ordinary pairs have 1.60, 1.01, 0.84. They fit the directions (chance 0.60). With 0.09 hidden stars instead of 0.18: 0.75, 1.19, 1.26.
11. **G4 on alt in the far half** fails (3.5 errors; canonical 2.4). The rules ask G4 of the whole sample, where it passes (1.4 on both). It is printed and named in the result.
12. The first pass finds more hidden stars (h about 0.2) than its skies held (0.09). The second pass uses 0.18.
13. **Fault in the first program, found after both passes:** the comparison spreads were built from too few random draws, so beta hung on them by about 0.3. `ADDENDUM_B.md` tells it and lays down the mend. The mended programs are `wbm17_mend.py` (how many skies), `wbm17_mended.py` and `wbm17_mended.sh` (spreads, calibration, reading).
14. In the mended programs WBM8's orbit solver stops once an orbit no longer moves (1e-13), instead of always taking 40 steps. A spread made both ways is the same number for number.
15. "The same draws for all four boosts" holds for the first round of each sky; a pair the finder's speed cut throws out is drawn again, and from there the streams part. The test of the mend was made with this as it is.
