# GOC1: what is the extra weight of light clusters? Weigh the gas just outside them

Written 2026-12-21, committed alone, before any cluster was looked at on the pressure map. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No number here uses a0, so both footings read the same.

## The question
Light clusters weigh more per baryon they still hold (CLD01: 1.65 +- 0.25 and 1.55 +- 0.08 times rule 5's floor; heavy ones 1.14 +- 0.06). What is it? Each explanation says something different about the shell from R500 to 2 R500.

| explanation | gas share in the shell, s_out (1 = the full cosmic baryon share) |
|---|---|
| A. gas fell in and was pushed out (rule 5 as written; standard cosmology says the same) | 0.92 (full share less stars) or more: the lost gas piles up there |
| H. light clusters never had the full baryon share, inside or outside | the same as inside, s_out = s_in |
| B. the law's own pull added to the cold share | about 0.3: the extra pull grows outward |
| C. X-ray gas read 0.14 dex too low in light clusters | says nothing on s_out; the gas weighed by pressure inside R500 is 1.38 times the X-ray gas, relative to heavy clusters |

## Not blind to
The map's noise on empty sky (2,936 random places) and mocks built on it; GO1 (102 of these light groups: gas outside at 2 sigma, share 0.60 +- 0.17 at 3 R500); every published number used in part 3; CLD01 to CLD10. **Not seen:** any cluster stack from this map in these bins.

## Part 1. The weight of the outer gas (graded)
Gas has weight, and pressure further in must carry it. In balance dP/dr = -rho_gas G M(<r) / r^2, so the pressure profile and the total mass give the gas in every shell, with no temperature and no X-rays.
- **Clusters:** eRASS1 primary v3.2 (`_external_data/erass1_clusters_bulbul2024`), PCONT < 0.1, 0.04 < z < 0.35, -61 < Dec < 3, theta500 > 2.5 arcmin, MGAS500 > 0. Bins in catalogue M500 (weak-lensing calibrated): light 0.5-1.5, middle 1.5-2.5, heavy above 2.5 (1e14 M_sun). Angles with the catalogue's H0 = 70, Omega_m = 0.3.
- **Map:** ACT DR6.02 NILC Compton-y on disk (`../_external_data/act_dr6_nilc`, south and strip pieces), beam 1.6 arcmin, 0.5 arcmin pixels. Mean y in annuli of x = r/R500 with edges 0, .25, .5, .75, 1, 1.25, 1.5, 1.85, 2.25, 2.75, 3.35, 4, 5, 6, 7, 8; at least 90 % good pixels in every annulus.
- **Stack:** y / (sigma_T/m_e c^2 P500 R500), P500 = 1.65e-3 E(z)^(8/3) (M500/3e14)^(2/3) keV cm^-3; weights (P500 R500 theta500)^2 / rms^2, rms = pixel scatter in x 5 to 8. Errors: 1,000 resamplings of whole clusters.
- **Model, linear:** gas shells 0-.15-.3-1-2-4 R500, each with a constant share of the cosmic baryon share 0.156 times the total mass; total mass NFW with M500 of the catalogue and Diemer-Joyce 2019 concentration at the bin's mean; pressure = weight of all gas further out (P_gas/P_e = 1.14/0.59); projected, beam-smoothed; plus a neighbours' term (projected linear matter correlation function, nothing inside 2.4 R500, free amplitude) plus a constant. Generalised least squares.
- **Read off:** s_in = gas share inside R500, s_out = gas share of the shell 1 to 2 R500, s_far = 2 to 4 R500. Turbulence would carry part of the weight, so thermal pressure gives a **floor** on the gas; the bracket multiplies the thermal part by Nelson et al. 2014.

**Word, light bin** (sigma = resampling error; where s_out is compared with 0.92 add 24 % of s_out for a 0.05 dex mass-scale error):
- **FOUND OUTSIDE**: s_out - s_in > 0 at 3 sigma or more, and s_out + 2 sigma >= 0.92.
- **SOME FOUND**: the first holds, the second does not.
- **MISSING THERE TOO**: s_out - s_in below 2 sigma, and s_out with the turbulence bracket still 3 sigma or more below 0.92.
- else **UNDECIDED**.
[FRAGILE] if the word changes in any of: dust-deprojected map; neighbours' term all the way in; last shell 2-6; equal weights; other catalogue clusters masked; concentration x 0.7 and x 1.4; true mass 0.75 and 1.1 of the catalogue's (KiDS-Legacy reads 0.74 +- 0.14 in this bin, HSC about 1, DES about 0.95); turbulence bracket; shells split at 1.5 and 2.25; CTS500 > 50; PCONT < 0.02; clusters more than 5 sigma off removed. Printed only: halves in z and in mass; the usual pressure curve (biased low on mocks).

**Two-sided check on rule 5 as written:** baryons inside 2 and 4 R500 (gas from the weighing; stars = record's star-to-gas ratio 0.57 / 0.32 / 0.22 inside R500, 1.2 % of the mass outside) over 0.156 of the total. More than 1 by 3 sigma (with the mass-scale error) in any bin: **TOO MANY BARYONS**, and the rule fails there. Less than 1 at 4 R500 does not fail it.

## Part 2. Is the X-ray gas too low in light clusters? (explanation C)
Q = (pressure-weighed gas inside R500 / X-ray MGAS500) in the light bin over the same in the heavy bin; error = resampling and 0.05 dex on the light-to-heavy mass scale. **X-RAY GAS SOUND**: Q below 1.38 by 2 sigma or more and within 2 sigma of 1. **X-RAY GAS LOW**: Q above 1 by 2 sigma or more and within 2 sigma of 1.38. Else **NO POWER**. The same sweeps.

## Part 3. Published measurements put through the same question (printed, no word)
1. eROSITA stack of 680 clusters, median M500 2.6e14 (arXiv:2509.25317v2): density fit to gas mass; shell share R500 to r200m with and without their clumping factor 1.5. Must return their printed 0.65 and 0.80 within 15 %.
2. 25 groups, median 2.5e13 (arXiv:2608.17735): 4.32 +- 0.42 % at R500, 5.78 +- 0.69 % at R200.
3. kSZ over lensing around DESI BGS and LRG bin 1 (arXiv:2609.22466v3, tables of Zenodo 25099431): the same shells fitted through their filter; is a share that is the same at all radii allowed?

## Checks
- KA1 map geometry against the header, below 0.01 pixel. KA2 mocks: planted shares (0.6 inside, 0.6 or 1.17 outside) come back within 0.05 (median of 24 mocks). KA3 heavy bin: s_out/s_in within 0.30 of X-COP's directly measured 0.547 / (m(1.5) - 1), m = NFW mass over M500.
- KA4 the clusters of part 3.1 (z 0.034-0.2, M500 1.3-11.6e14) weighed by pressure against their X-ray density in the same shell: ratio between 1/1.5 and 1.15.
- Null: the same clusters at random places: s_in and s_out within 3 sigma of 0. Mutations: y beyond R500 halved must remove the word FOUND OUTSIDE if it stands; clusters moved by 1 to 3 degrees must give s_in = 0.
- A second program, written from this file alone by an agent that does not see mine, repeats part 1. Agreement: s_in and s_out within 1 sigma.

## Power and hand estimate (from the noise)
Error on s_out 0.13, on s_in about 0.04. If X-ray gas is right, s_in is about 0.37; a full share outside is then 4 sigma from "the same as inside" and 4.5 from B. My guess: s_out 0.8 to 1.0, FOUND OUTSIDE with 70 %; Q 1.0 +- 0.2, NO POWER or SOUND.

## What it cannot tell
Pushed out against never let in (both leave gas outside). Pushed-out gas in form B against the same in standard cosmology. Whatever it says, clusters count neither for nor against form B.
