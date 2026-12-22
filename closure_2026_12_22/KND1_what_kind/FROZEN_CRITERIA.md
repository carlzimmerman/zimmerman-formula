# KND1 FROZEN CRITERIA: is it colour, or the speed of the stars in the middle, that goes with the extra mass?

2026-12-22. Committed alone, before any script of this lane and before any companion speed or any weighed star mass was split by the properties below. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled. "Cold" always means cold dark energy.

## Question
At equal star mass, lone red galaxies need 2.7 to 3.1 star masses under the law and lone blue ones about 1.1 to 1.3 (RBS1, LVM1). The law knows baryons only; colour cannot be a cause in it. So what is it about red galaxies?
1. **Is it colour itself, or the central speed** (the spread of star speeds in the middle)? Red galaxies have faster centres. If red and blue of the same star mass AND the same central speed agree, colour was only a label.
2. **Do heavier stars settle it?** The motions inside a galaxy weigh its stars without using their light. Put that weight in place of the star mass from light: does the law then hold outside, with the gas that is known?

Company is not asked here: lane WFI1 (another session) asks that. CFG721 and CFG722 asked colour against structure in KiDS lensing and could not tell.

## Not blind to
- RBS1, LVM1, FSK1, RGX1, HGR1 as published in the record; WFI1's first output (blue galaxies with much company still stay near the law).
- From the literature, from memory: at fixed star mass, galaxies with faster centres sit in heavier halos (Wake et al. 2012 and later); red ones too (More 2011, Mandelbaum 2016). Red galaxies' stars weigh more than light with a standard star mix says, the more so the faster the centre (ATLAS3D). Standard cosmology expects a slope with central speed.
- Seen before freezing: counts, and the central speeds themselves. Of LVM1's lone hosts with companions 3,439 red and 920 blue have one; medians 200 and 149 km/s, 16 to 84 per cent ranges 156 to 245 and 114 to 190. No companion speed and no weighed mass was split or printed.

## Data (all on disk)
- Hosts, companions, star masses, colour: exactly LVM1's motion side (RBS1's lone hosts, log star mass 10.9 to 11.3, z 0.02 to 0.16; pairs 30 to 300 kpc, |dv| < 2000 km/s).
- Central speed v: SDSS spectra, Wisconsin catalogue (VDISP_MEDIAN, WARNING 0, match 1.5 arcsec and 0.002 in z).
- MaNGA DR17 maps, DynPop JAM table (Qual 1 or better): star speed inside the half-light radius (Sigma_Re) and the total mass inside the half-light sphere.
- **S = the expected log Sigma_Re of a host**, from a straight-line fit in log v and log star mass on MaNGA galaxies of 10.6 to 11.5 with DESI star masses, one fit per colour (465 red, 108 blue). This removes the pull of measuring errors toward each colour's own mean.

## Part 1: measurement
- Width of the companions' speeds round host i: V_h(M*) s_c 10^(e (S_i - S0)), Gaussian on a flat floor whose share is free per ring and colour (RBS1's fit). S0 = weighted mean S of the blue hosts. One slope e for both colours. Every host counts once; red hosts weighted to the blue hosts' mass and redshift cells, as in RBS1, on this sample.
- N_red and N_blue at S0 from s_c by the law (LVM1's `one`, companions' measured number profile). **X0** = N_red / N_blue with e = 0; **X_S** = the same with e free.
- Errors: at least 200 bootstrap draws of the hosts, with the calibration of S redrawn each time. All in ln X, 2 sigma lines from the draws.

| word 1, per footing | when |
|---|---|
| **CENTRAL SPEED CARRIES IT** | X_S agrees with 1 within 2 sigma, and ln X0 - ln X_S is above 0 by 2 sigma |
| **COLOUR KEEPS IT** | X_S is above 1 by 2 sigma, and ln X0 - ln X_S is not above 0 by 2 sigma |
| **SHARED** | X_S above 1 by 2 sigma and ln X0 - ln X_S above 0 by 2 sigma |
| **CANNOT TELL** | neither |

**FRAGILE** if a stress row changes the word. Rows: red hosts matched to blue in cells of mass, redshift and S (0.05 dex) in place of the slope; slope from the red hosts alone; pairs weighted; pairs 30 to 200 and 75 to 300 kpc; z below 0.1 and above; Wisconsin star masses in place of DESI's; v as it stands without calibration; g - r > 0.85 in place of the spectrum; beta +0.25 for red and -0.25 for blue, and the reverse.

## Part 2: weighing the stars
- For MaNGA galaxies with DESI star mass 10.8 to 11.4: M_t = JAM mass inside the half-light sphere r (cylindrical, stars plus NFW, table 4), g = G M_t / r^2, and by the law the baryons inside are M_t g / (g + a0). **W = twice that over the DESI star mass**: how many times heavier the stars are than their light says.
- W per colour at the hosts' own mix of star mass and S: fit ln W = a + b (S - S0) + c (log M* - 11.1) per colour with Sigma_Re, evaluated over the hosts, averaged as the square root (as speeds do).
- **Room for gas: R_c = N_c - W_c**, with N_c of the same hosts (e = 0). Known gas: red 0 to 1.5 star masses (HGR1 0.9, at most 1.5), blue 0 to 0.8 (cold about 0.15, hot about 0.5).

| word 2, per footing | when |
|---|---|
| **RED STILL SHORT** | R_red - 2 sigma > 1.5 |
| **TOO HEAVY INSIDE** | R_red + 2 sigma < 0 or R_blue + 2 sigma < 0 |
| **WEIGHING CLOSES IT** | neither, sigma of R_red below 0.5, R_red below 1.5 and above 0, R_blue below 0.8 and above 0 |
| **CANNOT TELL** | otherwise |

Rows: other JAM tables (2, 3, 5); Qual 3 only; z above 0.04; W 0.05 dex up and down; two-body force; Wisconsin star masses throughout; N of LVM1's full sample.

## Known answers and twins (before any real split is read)
- KA1 mocks on the real hosts and pair places, true S scattered round the expected one by the calibration's own scatter, with planted e and X: e and ln X_S come back within 0.05 and 0.10 on average, and the 1 sigma errors cover 55 to 80 per cent.
- KA2 S shuffled among hosts of one colour within mass cells: e agrees with 0 within 3 sigma (mean of 20 shuffles on mocks).
- KA3 calibration of S: fitted on half of the MaNGA galaxies, tested on the other half: slope 1 within 3 sigma for both colours.
- KA4 with e = 0 on all of LVM1's hosts, N comes back to 3.08 / 1.28 (canonical) within 0.05.
- KA5 planted galaxies (stars of known mass, law's own pull at the half-light radius) return W to 1 per cent. MaNGA galaxies and hosts sit on one star-mass scale: median DESI less Wisconsin differs by less than 0.05 dex per colour.
- Twins, on both footings: truth CARRIED (X_S = 1, slope that gives the known X0), KEPT (e = 0) and HALF. The share of each word is printed. A word that its own truth reaches in fewer than 70 per cent is marked WEAK TEST.

## Reported, no word
- N in thirds of S at fixed star mass, red and blue. Slope of ln N with ln sigma beside the slope of ln W.
- Age: an index D of the 4000 angstrom break from the Wisconsin spectral components, calibrated on DESI's own DN4000; within the red galaxies, slopes of the companions' speeds on S at fixed D and on D at fixed S.
- The light side: LVM1's lone red lenses in halves of S, and in halves of compactness (KiDS half-light radius at fixed star mass and redshift).
- Hosts that are only the brightest within 1 Mpc.

## What may be said
- CARRIED: colour is a label; what goes with the extra mass is how fast the stars move in the middle. The law allows that only through more or heavier baryons: Part 2 says whether they are there. Standard cosmology expects heavier halos for faster centres. No support for the law by itself.
- KEPT: two galaxies with the same star mass and the same central speed have different pulls outside. A law fed by baryons alone then needs unseen gas in red ones only; the hardest outcome for it.
- WEIGHING CLOSES IT: the need of red galaxies outside is what their weighed stars and known gas give. The law is not in trouble here. An ordinary halo would do as well, so this does not favour the law.
- RED STILL SHORT / TOO HEAVY INSIDE: the law fails between 5 kpc and 200 kpc of the same galaxies.

**Second program:** an agent that sees this file and the catalogues, none of this lane's code or numbers.

**Expected, written now:** word 1 SHARED 0.40, CARRIED 0.35, KEPT 0.15, CANNOT TELL 0.10. Word 2 CLOSES 0.5, CANNOT TELL 0.3, TOO HEAVY INSIDE 0.15 (blue), RED STILL SHORT 0.05.

Termination line: KND1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
