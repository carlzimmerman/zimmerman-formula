# CLD07 departures and notes

## Before any number of this lane was seen
- **N1. eFEDS is published at another Hubble constant.** Bahar et al. 2022 use H0 67.74 and matter 0.3089, and 1.1548 for the mean weight per electron where eRASS1 uses 1.18. GPC1 compared their gas with eRASS1's as if both used 70. Here eFEDS gas and light are moved to 0.70 / 0.30 at fixed angle (gas about -0.032 dex, light -0.026). KA3 is run in GPC1's own frame.
- **N2. WITHDRAWN, it was wrong.** I had written that the eFEDS rows sit at gas 13.16 and 12.42. The rows use Chiu et al. 2022's relation as it stands (13.03 and 12.32 inside R500; the rest of their baryons is stars and gas further out). The plan's read-off points, 13.08 and 12.36, are used.
- **N3. The eFEDS rows rest on a relation, not on the table.** I planned to add the step table to relation. See A3.
- **N4. Pages read:** Bahar et al. 2022 (arXiv 2110.09534) and the abstract of Turner et al. 2022 (arXiv 2109.11807: 29 eFEDS clusters with XMM light "in excellent agreement", XMM temperatures 25 +- 9 % higher, 8 clusters). The limit of two is used up.

## After numbers were seen
- **A1.** Errors in both variables are fitted for gas mass only; counts, flux and redshift get a straight line with bootstrap errors (their own errors are small against the range). The first print of the first fit had its sign reversed (+0.024 for -0.024); corrected. Not graded.
- **A2.** KA3 needed GPC1's rule that two eFEDS clusters may share one eRASS1 source (58 rows, mine one to one 56). Check only.
- **A3. Table to relation is not added** (N3 dropped). It is 0.00 +- 0.02 for massive clusters and +0.03 to +0.07 for light ones: that is how selection of gas-rich clusters looks, not a calibration error, and the plan only asks to print it. Added, it would help both models a little; shown as a variant.
- **A4. The eFEDS 5e13 row does not take the plan's line.** The plan reads a line through the matched clusters at 5e13: +0.26 +- 0.06, an extrapolation (4 of 56 clusters lie below lg gas 12.6). A second look, eRASS1 at the same lensing mass, gives +0.01 (catalogue gas) to +0.07 (gas from light) there. The two agree at 2e14 (+0.155 and +0.152). So `shifts.json` uses +0.144 for both rows, with +- 0.12 on the 5e13 row.
  Made after the joint fit was seen, and in the direction that helps both models less; the plan's line is printed beside it.
- **A5.** Added: eFEDS as the judge of the ladder in thirds of catalogue gas (KiDS edges); the closure with the core taken out of the light; eRASS1 against the relation at fixed mass; a joint fit with all gas errors shared (the two HSC rows are the same clusters, the tool treats their own errors as independent).
- **A6.** GS4's input table lists M500 of its XXL source (E16) about five times too low against the table's own radii. Nothing here or in GS4's match uses that column.
