# GNW1 RESULT: one new measurement meets a waiting gate's rule, G16's, but it is too weak to decide it

2026-12-22. Rules: `FROZEN_CRITERIA.md` (e736370edc, before any search). **Nothing is graded; no word moves.**
Canonical a0 = 9.3603e-11 m/s^2, alt 1.1312e-10, never pooled. kappa = 1/2, 5.41 and L* FITTED.

**Verdict.** European pulsar timing published two pulsars that G16's text accepts. Their errors are about twice the widest gap between our stored models, so NOT DECIDED is the likely word.
Its grading rules are frozen in `G16_EPTA_FROZEN_CRITERIA.md` (70bb4dc10b, committed alone). G13a has a near miss. G10c, G12 and G15 have nothing new.

## Per gate

| gate | word | what would let it vote | what the record had checked | what is missing now |
|---|---|---|---|---|
| G10c | NOT ARRIVED | resolved gas motions with a tilt for 2 more of the 105 diffuse galaxies, and for AGC 114905 a distance not from the Hubble flow | sweep 19 Dec, RHOC2 21 Dec | both parts; FRIDA II is not out |
| G12 | NOT ARRIVED | a published Gaia DR4 speed at R0, 20 or 30 to 60 kpc, or a whole curve with its correlations | SWP1, papers of 2 to 19 Dec | no fifth vote; the four voting papers are all still version 1; Monari's curve has no covariance yet |
| G13a | NEAR | shear at 1.42 to 3 Mpc round the same clusters, by a survey team, not from KiDS-1000; and their outer gas | FINAL_CLOSURE 12 Dec, RHOC2 21 Dec | a plain shear profile for the heavy third; the outer gas |
| G15 | NOT ARRIVED | Gaia DR5 | sweep 19 Dec | DR5: ESA says not before the end of 2030 |
| G16 | ARRIVED, by the letter | (i) orbit timing of pulsars outside the 69, or (ii) a pull profile K_z(R, z) from Gaia DR4 | pulsars 19 Dec; (ii) never searched before | (i) enough precision; (ii) none found |

## Hits

| paper | date | number | meets the rule? | form B says | ordinary halos say |
|---|---|---|---|---|---|
| Liu et al., seven binary pulsars, European Pulsar Timing Array, [2611.07363](https://arxiv.org/abs/2611.07363) | 5 Nov | withheld (G16 is blind); error 6.9e-11 m/s^2 for J0125-2327, 1.5e-10 for J1125+7819 | **G16 (i): yes, by the letter** | J0125-2327: -3.2 to -6.2e-11 canonical, -3.2 to -6.5e-11 alt | -3.3 to -4.6e-11 |
| Mistele et al., cluster density to 35 Mpc from DES Y3 and DECADE, [2611.35104](https://arxiv.org/abs/2611.35104) | 25 Nov | a feature near the turnaround radius, over 5 sigma | G13a: no. Its Figure 34 does use eRASS1 clusters, but as rescaled density, all masses together | no stored number | the paper: the r^-3 fall fits, the feature is unexplained |
| Yushchenko et al., lensing with measured source distances, [2612.29519](https://arxiv.org/abs/2612.29519) | 17 Dec | ratio to ordinary lensing 1.00 +- 0.05 (abstract) | G13a: no, optical clusters | no stored number | none stored |
| Kleinebreil et al., [2402.08456](https://arxiv.org/abs/2402.08456) (old; this comparison is not in the G13a pages searched) | Feb 2024 | same clusters: DES minus KiDS -0.117 +- 0.066, HSC minus KiDS +0.212 +- 0.082 | G13a: no, a difference, not a profile | not computed; the two surveys pull opposite ways | same |
| DESI halo stars, [2612.00171](https://arxiv.org/abs/2612.00171) | 30 Nov | mass inside 80 kpc 6.41 +0.59 -0.53 e11 Msun (abstract) | G12: no, uses Gaia DR3 | no sealed row at 80 kpc | same |
| Bayraktar, wide pairs, DR4, [zenodo.25467061](https://doi.org/10.5281/zenodo.25467061) | 21 Dec | 0.15 +- 0.12 +- 0.17 (0 Newton, 1 MOND) | G15: no, DR4 is information only | Newton: fits | Newton: fits |
| Eckert, wide pairs, DR4, [zenodo.25219862](https://doi.org/10.5281/zenodo.25219862) | 14 Dec | 0.99 +- 0.055 of Newton's pull | G15: no, same | fits | fits |
| Prodromov, wide pairs, DR4, [zenodo.25443409](https://doi.org/10.5281/zenodo.25443409) | 20 Dec | speed ratio 1.05 +- 0.05 | G15: no, same | fits | fits |

The Zenodo items are not peer reviewed; their numbers are from their own record pages.

## Could be made from public data within a day (none would vote)

1. **G13a, the same clusters on other shapes: the best one.** DECADE's public table (`delve_dr3.decade_shear`, datalab.noirlab.edu, 1.34 billion rows) covers **50 of the 52** heavy clusters in KiDS-North. About 280,000 shapes are needed, some 12 MB. Expected error: about one and a half times that of KiDS.
   The other 57 lie in KiDS-South, on DES sky: `DESY3_metacal_v03-004.h5`, 312 GB, plus 63 and 37 GB; not a day's work unless read in slices.
   No vote, because the rule wants a survey team's own profile. It can only read FAILS or NOT FALSIFIED.
2. **G10c, a distance for AGC 114905.** Supernova 2025nbh sits in it. Public light curve: 117 ZTF detections (ZTF25aauhsoe, api.alerce.online, 88 kB). At day 45 it had r = 18.80 (2609.30361), so about -15.8 at 78.7 Mpc but only -13.8 at the 32.7 Mpc form B needs on canonical, very faint for its type. My rough estimate, not a measurement. No vote: the two extra galaxies are still missing.
3. **G12, Monari's curve with its own covariance**, from Gaia DR4 and the public Cepheid distances (2,615 stars). No vote: not published.
4. **G16 (ii), a K_z profile from Gaia DR4.** More than a day, and self-made. **G15:** nothing.

## Checks

- Known papers came back on all four routes; the nonsense query returned nothing. The first, narrow pulsar query missed its known paper and was replaced (DEPARTURES 1).
- 840 abstracts since 1 December read or filtered, every title of 18 to 21 December in six arXiv sections, and 173 full texts scanned for speeds, masses and vertical pull. The scan finds all four known G12 papers and no fifth.
- `gnw1_coverage.py`: live counts confirm two covered cells and one empty one; one differs from the coarse map by 9 per cent. Sabotage (wrong cell order) gives 25, not 50.

## What this hangs on, and what is not covered

- Calling G16 ARRIVED is a reading: PRX1 sets no smallest number of pulsars and no precision, and the paper prints orbit rates, not accelerations. Carl's decision whether to grade it.
- **One blinded number was seen by accident** (J0125-2327). A fresh session must do the grading.
- Not reached: the ATNF pulsar catalogue, NED (so AGC 114905's distance list was last seen empty on 19 December), the CDS tables, the eROSITA site, the supernova name server. Papers announced after 21 December are not covered.

Information only; adopts nothing; changes no gate word.
