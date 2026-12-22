# RGX1 FROZEN CRITERIA: do a few heavy galaxy groups carry the extra lensing of red galaxies?

2026-12-22. Committed alone, before any script of this lane, before any lens is matched to a group and before any lensing number of a subset. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
Footings canonical and alt are graded separately and never pooled. "Cold" always means cold dark energy.

## Question
GAP1 (origin fb5810deb9, post hoc part): at the same star mass, log M* 10.9 to 11.3, red KiDS galaxies lens at 60 to 250 kpc as if they held about 4 to 4.7 times their stars under rule 6 (the law's own halo, unscaled), blue ones about 0.8 to 0.9.
HGR1 (origin 04e5b7e490): stars, hot gas and companions' stars supply at most about 2.8 star masses. Two lone galaxies (NGC 720, NGC 1521) fit the law on measured baryons. So: does the red average hang on the minority of red galaxies that sit in
groups and clusters, or does the typical red galaxy need it?

## What is already on record
CFG96 (stricter photo-z isolation), CFG446 (companion count) and CFG471 (GAMA groups, underpowered) asked this for the lighter isolated list (log M* below 11, K1 bins): the red/blue split stayed the same with few and with many companions.
None used X-ray groups, none reached log M* 11 to 11.3, none was read against a baryon supply line. This is not blind to those three, nor to GAP1's totals. No number of any subset below has been seen.

## Lenses and signal
GAP1's "filled" sample, unchanged: 136,890 KiDS DR4 bright-sample galaxies that are the brightest within 1 Mpc and |dz| < 0.04 (1 + z), 0.1 < z < 0.5, its per-lens shear sums, randoms, 40 patches, rings 60-100, 100-160, 160-250 kpc, and its star masses.
Positions are rebuilt by GAP1's own selection code and must return mid, z and u - r exactly (KA1). Red: u - r > 2.2. Headline mass range: 10.9 to 11.3. Red and blue are weighted to the same mass histogram (GAP1's `matched`), separately for the full and
for the cleaned samples.
A = lensing signal over the law's at N = 1 (stars only), three rings, weights from the full sample's jackknife covariance of that colour, the same weights for full, cleaned and removed lenses, so that differences are linear. N = GAP1's fit.

## What counts as "in a group" (the same rule for red and blue; positions, redshifts and counts only, no group mass, no halo model)
- **M1, X-ray and pressure groups:** within 1 Mpc (projected, proper) and |dz| < 0.05 (1 + z) of a centre in eRASS1 v3.2, eFEDS (Bahar 2022 table 2) or PSZ2. eRASS1's public half covers KiDS-N and only part of KiDS-S (Galactic longitude above 180).
- **M2, groups with measured redshifts:** the lens has a DESI DR1 or GAMA redshift within 1 arcsec and at least 4 other galaxies with measured redshifts lie within 1 Mpc and 1000 km/s.
- **M3, crowding (whole survey):** Lambda = galaxies within 500 kpc and near the lens redshift, minus the local background from the 2 to 4 Mpc ring scaled by area. Counted: brighter than r_lim(z) = distance modulus - 20.3 + 1.2 z (cap 22.6); for r < 20 the bright
  sample with |dz| < 0.04 (1 + z), for r >= 20 the KiDS gold catalogue with |Z_B - z| < 0.08 (1 + z). The lens itself is not counted. Sources behind the lens (Z_B > z + 0.2) are never counted, so the count shares no galaxy with the shear.
  **Line on Lambda:** the value above which 80 per cent of X-ray hosts lie, X-ray hosts = the brightest lens (any colour, any mass of the sample) within 300 kpc and |dz| < 0.05 (1 + z) of an eRASS1 or eFEDS centre; but never so low that more than 35 per cent of the
  red lenses of the headline range are flagged. Set before any signal of a subset is read.
- **Flagged = M1 or M2 or M3. Clean = the rest.** The masked and unmasked rules of the parent sample stay.
- **Completeness c** = the smaller of (share of X-ray hosts flagged by M3 alone) and (share of lenses that are the central, by position within 1 arcsec, of a GAMA G3C group with at least 5 members, flagged by M3 alone).

## Numbers
- Gap: E_all = A(red, all) - A(blue, all); E_clean the same on clean lenses. Share of the gap carried by lenses in groups: s = (1 - E_clean / E_all) / c.
- Contrast L = (E_all - E_clean) / c - 0.5 E_all, with its jackknife error. L > 0: groups carry more than half the gap.
- N_clean = N of the clean red lenses (mass-matched as above) with its 2-sigma range. Supply line: N = 2.8 (stars 1, hot gas 0.9 with 40 per cent uncertainty upward, companions' stars 0.5).

## Words (per footing)
- **GROUPS CARRY IT:** L > +2 sigma, and s lies above the 97.5th percentile of the sham (below), and N_clean <= 2.8.
- **TYPICAL RED NEED IT:** L < -2 sigma and N_clean > 2.8. Add "ABOVE THE SUPPLY AT 2 SIGMA" if the lower end of N_clean's range is above 2.8.
- **NOT SETTLED** otherwise; name the side of L and its sigma.
- **FRAGILE** if any stress row changes the word. **NOT EVALUABLE** if a known answer or a twin fails.
- If c < 0.5 the word holds only "for groups we can see" and says so.

## Sham
500 draws: the flag is shuffled among lenses of the same colour, 0.1 dex mass cell and 0.05 redshift cell. Gives the spread of s when the flag means nothing.

## Known answers and twins (run first, in a controls-only mode that prints no signal of any subset)
- KA1 rebuilt lens list equals GAP1's (mid, z, u - r) exactly. KA2 A on the full sample, log M* 10.6 to 11.3, with GAP1's own covariance: red 1.91 +- 0.10, blue 1.14 +- 0.11 (canonical), to 0.01.
- KA3 the count Lambda at random points has mean zero within 3 standard errors. KA4 cross shear of clean and of flagged red and blue lenses: p > 0.001 each.
- KA5 planted signal with N = 1 for every lens: s contrast and both gaps zero within 0.02 (no noise).
- **Twin G:** planted excess only in flagged red lenses, sized so that all red give A = 2.1, everything else N = 1, with the real cross-shear noise: must read GROUPS CARRY IT. **Twin T:** the same excess spread over all red lenses: must read TYPICAL RED NEED IT.
  For the twins c is set to 1 (in twin G the flag is the truth).
- Power: chance of each word under both truths from the jackknife errors, printed before the unsealing.

## Stress rows
Star masses -0.15 and +0.15 dex; blue masses -0.2 dex; colour cut 2.0 and 2.4; matching in mass and redshift (0.1) together; mass range 10.6 to 11.3; Lambda line for 65 and for 90 per cent of X-ray hosts (the 35 per cent cap lifted to 50 for the latter); c set to 1.

## Reported, no word
Counts flagged per marker, colour and mass; s for each marker alone; A and N of the removed lenses; A against Lambda in four steps for red and for blue; rings 250 to 1000 kpc; lenses with no counted neighbour at all; lenses with measured redshift and none of M2.

## Expectation, written before the run
TYPICAL RED NEED IT 60 per cent, NOT SETTLED 30, GROUPS CARRY IT 10, because the three earlier lanes found no trend with companions at lower mass.

## After the run
A separate agent re-measures the headline from the raw catalogues with its own code, without seeing any number of this lane. A decided word that it does not repeat is reported as NOT REPEATED.
