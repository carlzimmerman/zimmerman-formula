# WFI21, hand-off for the second program

Work from `../FROZEN_CRITERIA.md` and this page. **Do not open** any other file of this lane, of `closure_2026_12_22/WFI7_equal_mass_by_light`, `WFI10*`, `WFI11*`, `WFI17*`, `WFI19*`, `WFI20*`, `KWH2*`, `_external_data/wfi7`, `_external_data/wfi21`, except the list of old blocks named below. No git log. Write programs and outputs here; big files into `_external_data/wfi21_blind/`. Paths from the repository's root. `python3` has numpy, scipy, astropy, healpy; cc is there. At most 6 processes, `nice -n 5`.

## Data
- **Galaxies:** the FITS file named by `WFI7_CAT` in `_external_data/wfi21/env.sh` (source that file, it only sets paths). Extension 1: `RA DEC Z LOGMSTAR QUIESCENT` (1 = red) `Z_ASSIGNED_FLAG` (0 or -1: measured redshift; anything else: no measured redshift) `APP_MAG_R`.
- **Shapes:** `_external_data/sup2/raw/<a>_<b>.npy` (skip names with `.tmp`): sky cells a to b, HEALPix nside 64 nested. Whole numbers, columns ra x 1e5, dec x 1e5, g1 x 1e4, g2 x 1e4, weight x 100, distance bin 1 to 4. Use the blocks that hold at least one cell of `_external_data/sup1/need.npy` (638 blocks, 50,852,861 shapes).
- **Response** per bin: north 0.836 0.771 0.741 0.621, south 0.844 0.778 0.748 0.626. Shear bias m: north -0.00923 -0.01895 -0.04004 -0.03733, south -0.0133 -0.0226 -0.0367 -0.0572. Shape = g / (response x (1 + m)); weight x (response x (1 + m))^2. North: ra 95 to 285 degrees.
- **Sign:** with x = ra cos(dec) growing to the east and y = dec, tangential shear = -(g1 cos 2p - g2 sin 2p), p the angle of the source from the x axis; cross = g1 sin 2p + g2 cos 2p.
- **Source distances:** `_external_data/decade_nz/2pt_decade_{ngc,sgc}_*.fits`, extension `nz_source`: `Z_LOW Z_MID Z_HIGH BIN1..BIN4`. Published means, for "a bin counts if its mean is more than 0.2 behind the lens": 0.3304 0.5079 0.7177 0.9106.
- **KiDS's sky, to be cut out:** `_external_data/fsk1/sky.npz`, `FRESH | OLD`, cells of 0.1 degree from ra 120, dec -7.
- **WFI7's blocks,** for new and old part: names in `_external_data/wfi7/blocks.txt` (open this file only).
- **Simulated signal** of lone galaxies: `_external_data/wfi21_blind/simulated_signal.npz`: `T[class, star-mass bin of 0.05 dex from the class's lower edge, ring]` in Msun/pc^2, area mean over each ring; weight it to the star masses of the sky's lenses, each lens with its source weight inside 300 kpc.

## The measure, in words
- Usable cells of 0.1 degree: at least a quarter of the median number of shapes per area (median over cells with more than 20), KiDS's cells out.
- Lenses: measured redshift; classes 10.6 to 10.9 (z 0.05 to 0.20), 10.9 to 11.2 (0.05 to 0.25), 11.2 to 11.7 (0.05 to 0.30); on a usable cell; at least one other catalogue galaxy in each of eight directions within 0.25 degrees. Lone: no measured galaxy above its log star mass less 0.15 within 1 Mpc (physical) and 1500 km/s; no unmeasured target brighter in r within 300 kpc. Distances: flat, matter 0.3, H0 70.
- Excess surface density in physical kpc, rings 60 75 95 120 150 190 240 300 (seven count), sources weighted by shape weight over critical surface density squared, the inverse critical density averaged over the bin's own distribution, 0 in front of the lens.
- Random points: 60 per lens at the lens's redshift, on cells with sources, in the same twentieth of right ascension; their signal is taken off.
- Extra sources (A2): per class, colour, distance bin and ring, the shear sums (not the weights) are multiplied by C / H; C = weight of sources round lenses over round random points; H = the same ratio per ring for the light class, bins 3 and 4 together. The divisor stays the lenses' own weights.
- Amplitude a per class: least squares of signal on simulated signal over the seven rings, weights from the variance of the cross shear. f_light: plain mean of the three. Errors: the larger of a jackknife over the 20 strips of right ascension and a bootstrap over lenses.
- Q1's chi-squares: three a against 1 with own errors, 0.05 per class and 0.04 common to all; the same against the best single factor.
- Q2, Q4: as in the criteria. New part: lenses on cells that would not be usable with WFI7's blocks alone.

## Known answers to run before the reading
(1) the simulated signal planted as shear in the real sources, through the whole chain: 1 within 0.02; (2) cross shear zero; (3) random points against random points zero.

## Hand back
`RESULT_BLIND.md` here, short: lens counts per class and part; a per class with errors, f_light, for the whole sky, new part, old part; near and far bins and Q2's word; blue over red per class; chi-squares; Q4's shift and word; known answers; what worries you about the method. State what you saw by accident.
