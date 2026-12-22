# CLD07 PLAN: is eROSITA's gas scale the same in light, faint clusters as in heavy, bright ones?

Written 2026-12-21 (UTC time and sha256 in `PLAN_SHA256.txt`), before any gas or light ratio of this lane is computed. X-ray data only.

**Seen before writing.** GS4 (pointed / eRASS1 gas +0.005 +- 0.017, 45 clusters; its light third +0.032 +- 0.061, 10), GDC1 (catalogue / published +0.017 +- 0.032; raw photons / catalogue +0.144, +0.114, +0.094 for the light, middle and heavy KiDS thirds),
GPC1 (eFEDS / eRASS1 gas -0.048 +- 0.033, 58 faint clusters), JCF1 (wants eRASS1's gas 0.057 dex higher), eRASS1's paper (light 15 % below Chandra on bright SPT clusters, equal to eFEDS). Also seen: counts, masses and stated gas errors of the lensing
clusters; the number of position matches with the SPT-Chandra table; unit checks (cosmology h 0.70, 0.30 confirmed; soft-band emissivity flat within 12 % from 1.5 to 7 keV). No ratio of gas or light between catalogues was looked at.
**Hand estimate:** light minus heavy +0.02 +- 0.03; the KiDS light row's own gas low by about 0.05 because that row is sorted by a noisy gas mass.

## Sign and frame
d = lg(true gas / catalogue gas) inside the catalogue's R500: **positive = the catalogue is too low.** h 0.70, matter 0.30. Light / heavy line: gas 1.73e13 (GDC1's line, the edge of the heavy KiDS third).

## Data (all on disk)
- **Pointed gas (sets the scale):** GS4's table (L20, L15, C08, E16, M08, L13, S09, M13, X-COP; V09 out as in GS4) and, **new here, CH = Chiu et al. 2018, 91 SPT-selected clusters with Chandra gas** (chosen by the SZ effect, so with no X-ray selection; faint in eRASS1).
  L20 and M13 radii are recomputed: GS4's `r500` uses H 2.3 % too high, radius 1.5 % too small.
- **eFEDS** (Bahar et al. 2022): same telescope, about 15 times the exposure. It cannot set the scale; its own scale is under test.
- Light: eRASS1 L500 (0.5-2 keV); eFEDS Lx500; REXCESS (Pratt et al. 2009, 0.5-2 keV); L20 (0.1-2.4 keV) and M08 (bolometric), moved to 0.5-2 keV with AtomDB 3.1.3 at the published temperature; XXL within 300 kpc.
- Lensing clusters: KiDS 326 (`set_LEGACY`), HSC 63 (ESH1).

## Matching
GS4's rule: nearest eRASS1 cluster within 3 arcmin and |dz| < 0.01; CH 2 arcmin and |dz| < 0.02 (photometric redshifts); eFEDS GPC1's rule (1.5 arcmin, |dz| <= 0.03, limits out). Gas moved to the catalogue's R500 with slope 1.19 (GS4). A cluster in several tables takes the median.

## Three routes
1. **Ladder (graded).** Gas from light: lg M_L = q0 + [lg L500 + 3 lg R500 - lg Lambda(T, 0.3 solar Asplund)] / 2 from the eRASS1 catalogue alone, T from a T-L relation fitted to REXCESS and XXL. It carries far less noise than MGAS500 in faint clusters.
   A = lg(pointed gas / M_L) on the matched clusters; B = lg(M_L / MGAS500) on the lensing clusters themselves. d = A + B. q0 cancels.
   Groups: A by the POINTED gas (the better measured mass), light 2e12-1.73e13, heavy 1.73e13-1e14; B by M_L, same edges. **D = (med A + med B) light - (med A + med B) heavy.** Error: bootstrap of clusters (5000, seed 7) for each median, plus 0.015 for the radius slope and metallicity of light clusters.
2. **Direct (second route).** med lg(pointed / MGAS500), light minus heavy, same groups.
3. **Emissivity closure.** Q = lg M_gas - [lg L500 + 3 lg R500 - lg Lambda] / 2 inside each catalogue; Q(eROSITA) - Q(pointed) at the same gas mass, light and heavy; and on matched clusters the split d = l / 2 + c into light (l) and conversion (c).

## Words
| word | rule on D (route 1) |
|---|---|
| SCALE HOLDS | abs(D) <= 0.03 and error <= 0.03 |
| LIGHT CLUSTERS' GAS IS LOW / HIGH | D >= +0.05 / <= -0.05 and at least 2 sigma |
| NO POWER | anything else |
[FRAGILE] if the word changes under any sweep: radius slope 1.0, 1.4, 1.3 for light only; grouping by M_L, by MGAS500, by the mean of the two; no upper mass edge; each table left out; matched clusters above 20 counts only; band 0.2-2.3 keV; CH out; route 2.
If routes 1 and 2 differ by more than 2 sigma of their difference the word is NO POWER.

## Trends (printed)
d and A against lg gas, lg counts, lg flux, redshift: errors-in-variables fit (bivariate normal likelihood with stated errors and intrinsic scatter) and 5000 permutations. Faint against bright at fixed mass: heavy clusters below / above 100 counts.

## Gas centre and size of each eROSITA row
- KiDS and HSC rows: centre = A(row) + lg(sum w M_L / sum w MGAS500) over the row's own clusters (predictions are linear in the gas, so sums; w = stored lensing weight for KiDS, equal for HSC, equal weights printed). A(row) from a least-absolute-deviation plane A = a0 + a1 (lg M_L - 13.24) + a2 (lg CTS500 - 2) on the pointed matches, read at the
  row's clusters; bootstrap error. This contains the effect of sorting rows by a noisy gas mass.
- eFEDS rows: centre = lg(true / eFEDS) = A - lg(eFEDS gas / M_L) on the clusters common to eFEDS and eRASS1 (eRASS1's light is the transfer standard), a line in lg gas read at 12.36 (5e13) and 13.08 (2e14) plus the relation's own values printed; checked by closure.
- Size: bootstrap plus 0.015 per row; the part all rows share goes into `ge`, the eFEDS part into `de`, the rest into each row's own error. Predictions of KiDS and HSC already carry gas x 10^0.005; eFEDS's do not.
- `shifts.json` holds every row, helpful or not, whatever the word is. Response -1.15 (form B); the rival's from JCF1's stored gas + 0.05 variant. Joint fit before and after, both h, both models, both footings.

## Checks
- KA1 my matching returns GS4's +0.005 (45 clusters; tolerance 0.001 with GS4's own radii). KA2 GDC1's catalogue / published on its 9 clusters, +0.017 (tolerance 0.015: its radius step differs). KA3 GPC1's -0.048 (tolerance 0.010).
- MUTATE: MGAS500 x 10^-0.06 on every cluster with M_L below the line: D must rise by 0.06 +- 0.01, reach 2 sigma and leave SCALE HOLDS. Second mutation: pointed masses permuted among matches: the rms of A must at least double.
- A fail of KA1 or of the first mutation gives NO POWER.

kappa = 1/2, 5.41 and L* FITTED. Adopts nothing, moves no gate word. Footing does not enter an X-ray ratio.
