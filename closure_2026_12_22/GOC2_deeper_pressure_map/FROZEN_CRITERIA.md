# GOC2: are light clusters short of gas only on the inside? The same question on a second telescope's deeper map

Written 2026-12-22, committed alone, before any pixel of this map was looked at. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No number here uses a0, so both footings read the same.

## Why
GOC1 (`closure_2026_12_21/GOC1_gas_outside_clusters/RESULT.md`) read UNDECIDED. Its better fit, chosen after the result was seen, put the gas share of the shell from R500 to 2 R500 around light and medium clusters at 0.76 +- 0.08 of a full cosmic share against 0.41 of X-ray gas inside (4.6 sigma), and at 0.56 against 0.57 for heavy ones. That fit is frozen here first and then used on a map that has not been opened.

| explanation of the light clusters' extra weight | gas share from R500 to 2 R500, thermal pressure only |
|---|---|
| A. gas fell in and was lost from the inside | back near a full share; GOC1 read 0.76 |
| H. light clusters never had the full share, inside or outside | as inside, 0.41; at most what heavy clusters show relative to their inside |
| B. the law's own pull added to the cold share | about 0.3 |

## Not blind to
All of GOC1, its papers, and mocks made from the ACT map's noise (`goc1_next.py`: 3.1 to 4.8 sigma expected here if A holds as GOC1 read it, without the filter below). 282 of the 374 graded clusters were in GOC1, on the other map. **Not seen:** any pixel, noise level or stack of this map.

## Data
- **Map:** South Pole Telescope SPT-3G D1 Compton-y, minimum variance, full (arXiv:2602.11279; NASA LAMBDA, `spt3g_d1_ymap_mv_full_nside8192.fits.gz`, 134,859,350 bytes, in `../_external_data/spt3g_d1_ymap`). HEALPix 8192 RING, equatorial, y in units of 1e-6, beam 1.4 arcmin FWHM, pixel window included, zero outside the field, sources above 6 mJy at 150 GHz replaced.
- **Clusters:** eRASS1 primary v3.2 with GOC1's cuts (PCONT < 0.1, 0.04 < z < 0.35, theta500 > 2.5 arcmin, MGAS500 > 0), RA 310 to 52.5, Dec -70 to -42, at least 90 % good pixels in every ring out to 8 R500. **Graded: light and medium together, M500 0.5 to 2.5e14** (374 before the pixel cut, 200 light and 174 medium). Heavy, above 2.5e14 (165): the like-for-like reference.
- **Filter.** The telescope scans along right ascension, and the release has lost most of the modes with azimuthal number m below about 220. I therefore remove, on every ring of constant declination, all Fourier modes with m <= 230, rising as a squared cosine to full strength at m = 290, **from the map and from every model picture alike**. Nothing the release did below 230 can then matter. The zero level goes with it, so none is fitted.

## Stack and fit
As GOC1: ring means at x = r/R500 with edges 0, .25, .5, .75, 1, 1.25, 1.5, 1.85, 2.25, 2.75, 3.35, 4, 5, 6, 7, 8; y over sigma_T/(m_e c^2) P500 R500; weights (P500 R500 theta500)^2 / rms^2 with rms the pixel scatter in x 5 to 8; errors from 1,000 resamplings of whole clusters; pressure = weight of all gas further out in an NFW halo with the catalogue's M500 and Diemer-Joyce 2019 concentration at the sample's mean; neighbours' term with free amplitude, nothing inside 2.4 R500.
Changed, because GOC1 showed that the beam cannot separate them: the two innermost shells are one. **Gas shells 0-.3-1-2-4 R500**, linear least squares, no constant. Model pictures are made for every cluster at its own place: smoothed, cut like the map, filtered, averaged in the same rings.
- s_out = gas share of the shell 1 to 2 R500 (a floor: turbulence would carry part of the weight). X = X-ray gas share inside R500, MGAS500 / (0.156 M500), same weights and same resamplings.
- **S = s_out - X.** Rise R = s_out / X; RR = R of the graded sample over R of the heavy clusters.

## Word
- **SHORT ONLY INSIDE**: S > 0 at 3 sigma or more, and RR > 1 at 2 sigma or more.
- **SHORT OUTSIDE TOO**: S below 2 sigma, and s_out at least 2 sigma below 0.76.
- else **UNDECIDED**.
- **NO POWER**, whatever comes out, if mocks on this map's own empty sky expect less than 2.5 sigma for S when the truth is 0.41 inside and 0.76 outside. Decided and committed before any cluster is read.

**[FRAGILE]** if the word changes in any of: no gas share below zero; rings inside 0.5 R500 left out; own filter from m = 300 to 360; concentration x 0.7 and x 1.4; true mass 0.75 and 1.1 of the catalogue's (the X-ray share moves with it); turbulence bracket (Nelson et al. 2014); neighbours' term all the way in; last shell 2 to 6; equal weights; CTS500 > 50; PCONT < 0.02; the 5 clusters left out that raise S most; clusters more than 5 sigma off removed.
**[DISPUTED]** if the blind second program reads another word.
Printed, no word: light and medium bins alone; the 92 clusters south of Dec -61, which GOC1 never used; s_out against 0.3 (B) and against 0.92 with the 24 % that a 0.05 dex mass-scale error makes; gas weighed inside R500 over X-ray gas, light over heavy (explanation C needs 1.38); baryons inside 2 R500 over a full share (rule 5 as written must stay below 1 within 3 sigma).

## Checks
1. Geometry: my pixel positions against healpy's, below 0.01 pixel.
2. Mocks: planted shares (0.41 inside and 0.76, 0.41 or 0.30 outside) on this map's empty sky come back within 0.05; their scatter gives the power.
3. Empty places: s_out and s_in within 3 sigma of 0.
4. Second telescope: the heavy clusters' ring means on the ACT map, put through the same filter, agree inside 2 R500 to 10 %.
5. The filter: rings split into north-south and east-west halves, which the filter treats very differently, give the same s_out within 2 sigma.
6. Mutations: y beyond R500 halved must remove SHORT ONLY INSIDE if it stands; clusters moved by 1 to 3 degrees must give nothing.
7. Blind second program, written from this file alone: s_out and S within 1 sigma.

Pixels the release replaced (bright sources) are to be recognised on the map by their missing small-scale noise. That rule, and anything else that must be settled on empty sky, goes into an amendment committed before any cluster is read.

## My guess
S = +0.33 +- 0.10. SHORT ONLY INSIDE 60 %, UNDECIDED 35 %, SHORT OUTSIDE TOO 5 %.

## What it cannot tell
Gas blown out against gas never let in. Whether all of the lost gas is there. Form B against standard cosmology, which predicts the same gas: clusters count neither for nor against form B, whatever the word.
