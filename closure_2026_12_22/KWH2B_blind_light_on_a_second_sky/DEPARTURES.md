# KWH2B: choices where the page leaves one open, and slips

Written before any tangential signal of a lone lens on DECADE was printed or fitted (written 07:56, 2026-12-23), except where a time says otherwise.

1. **Catalogue.** The copy ML (WFI10) gives 22,028 lenses on KiDS's sky, not 22,031: its star masses differ slightly from the copy CLF5 read. The copy under `_external_data/mss1` gives CLF5's 22,031, row for row. It is used for star masses on both skies. Colour (used in the repair only): ML's repaired label.
2. **Distances.** Loop: c = 2.998e8 m/s as in GAP1 and FSK1; lens rule: 299,792.458 km/s. With one value for both, checks (a) or (b) miss by one lens or a few sources at ring edges.
3. **Random points.** 40 a lens, in the lens's own patch (200 patches by k-means on the lenses), on fine cells of 0.02 degrees with a source and a DESI target within 0.15 degrees. The first way of drawing them was too slow; no shear was printed.
4. **Shear sums.** Per distance bin without any distance; the bending strength, averaged over WFI7's stretched distributions, is multiplied on afterwards. Repair: weights round lenses over weights round random points, per mass bin, colour, distance bin and ring, over H (lightest mass bin, bins 3 and 4 together); applied to the shear sums of the lenses only; held fixed in the jackknife; taken from all lenses and the 0.2 rule in every row.
5. **Halos.** KWH1B's solver stopped at theta 0.5, alt, 7 per Mpc: the constant read off its curve for one share had no halo. The nearest constant that has one is taken; size of the step printed in `tables.out`.
6. **Check (e).** The weakest row counts, as in section 5: S at theta 0.5, 6.3 per Mpc, DECADE alone, 2 or more in every row. Error matrix: that of the cross shear. If it fails: NO POWER on that footing, and the counts of section 5 are printed without a word (rule confirmed by the coordinator at about 07:55, before any outcome was known here).
7. **Added check, asked for by the coordinator, no vote:** ordinary halos planted on both skies at once.
8. **Check (c)** is made against KWH1B's stored scores (its halos are used here), not KWH1's.
9. **Skies disagree:** KiDS alone is then KWH1's light as it stands in the closing page's sum.
10. **Reference of S:** ordinary halos or the best of the settings that exist here, per row and per footing.
11. **[FRAGILE], extra sources left in / far bins only:** S_J of that row alone in place of the weakest row. Without the Milky Way: plain errors with four numbers.
12. **Settings:** those KWH1B has (theta 0.5 at 3.5, 5, 6.3; theta 0.8 at 6.3, 10) and those made here (listed in `kwh2b_fit.out`).
13. **Written 08:08, before the light was read.** Checks (e) and (f) fail (see `kwh2b_checks.out`), so no word is given; the counts are read all the same. The light is read first with nine settings (theta 0.5: 3.5, 5, 6.3, 7, 8; theta 0.8: 6.3, 7, 8, 10) and once more when further settings are solved; both tables are kept. New settings can only change the reference of S and add places to the sum.
14. **Beside (e), no vote:** the same power without any noise. The page asks for one draw of noise (the cross shear); that draw moves S by up to several units.
15. **Written 08:34, after the reading.** All 18 settings of the page were solved in the end. Between the first table (`kwh2b_real_nine.out`) and the last (`kwh2b_real.out`) nothing changed but the settings; no number at a setting both have moved. Theta 0.95 at 7 per Mpc has no place in the closing page's sum and is scored for light only.
16. **Slip.** Two early runs of the lens step were stopped (wrong catalogue copy; slow random points). They printed counts only.

KWH2B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
