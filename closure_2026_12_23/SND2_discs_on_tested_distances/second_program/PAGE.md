# Page for the writer of the second program (SND2)

## 0. What you may not open
The folder above this one, any other `closure_*` folder except the two files named in section 2, any RESULT.md, any memory folder; no git command. Write only in this folder. If you meet a slope of these discs by accident, say which on the first line of your report.

## 1. Question
Discs in crowded places seem to turn slower at like ordinary mass. That hangs on their distances. Build a map of cosmic streams from the 2M++ galaxies, test it on supernovae, give each disc the map's distance, and measure the slope again.

## 2. Files (paths from the repository's root, three folders up)
- `_external_data/snd2/2mpp_vizier.tsv` (Lavaux and Hudson 2011): Ksmag, Vcmb, c11.5, c12.5 (completeness), M1, M2 (1 = deep part, complete to 12.5; else to 11.5), Ref ("zoa" = made-up galaxies behind the Milky Way, keep them), _RA, _DE. The header lines start with #.
- `_external_data/kmp3/fresh.csv`: the discs. set (one, edge, cf4), ra, dec, cz (heliocentric km/s), D (listed distance, Mpc), lms (log star mass at D), lmhi (log hydrogen mass at D, no helium), W50, W20 (km/s; cf4 has W20 only), inc (tilt in degrees), snr, d26, sersic, and more.
- `real_research/data/2mrs_catalog.csv`: RAJ2000, DEJ2000, Ktmag, cz (heliocentric).
- `real_research/data_cache/PantheonPlusSH0ES.dat`: supernovae (CID, zCMB, zHEL, m_b_corr, m_b_corr_err_DIAG, RA, DEC, IS_CALIBRATOR). Join rows of one supernova.
- You may read `closure_2026_12_23/KMP3_fresh_radio_discs/second_program/PAGE.md` and its `numbers.json` for how the disc reading, the clean-up and the slope are made. Nothing else there.
- Heliocentric to CMB: add 369.8 km/s times the cosine of the angle to RA 167.94, Dec -6.93.

## 3. The map
Linear streaming as in Carrick and others 2015. Lengths in Mpc/h, h = 1. Light weights: each galaxy counts its K light, made up for galaxies below the limit with a Schechter law (alpha -0.73, M* -23.17), over the completeness. Overdensity = light over its mean, 0 outside 125 Mpc/h (200 in the deep part), smoothed with a Gaussian of 4 Mpc/h. Velocity = 0.43 x 100 / (4 pi) x integral of overdensity x (r' - r) / |r' - r|^3, plus an outside flow of (89, -131, 17) km/s in galactic axes. Put galaxies at cz/100, get the velocities, move them, repeat until it settles. Pull the fingers of clusters together first.
Distance of an object: weigh every place on its line of sight by exp(-(cz - 100 r - v_r)^2 / 2 / 300^2) x r^2 x (1 + overdensity), take the mean of log r. Then distance = r / 0.7 Mpc.
Check: the Local Group should move about 620 to 740 km/s towards l 272 b 28.

## 4. Numbers
1. **Supernovae first** (20 to 120 Mpc by cz_cmb/70, 10 degrees off the Milky Way's plane): r = log10(10^(m_b_corr/5) / ((1 + zHEL) x comoving distance at zCMB, matter 0.3)); x = log10(map distance / (cz_cmb/70)). Slope **b** of r on x, with a constant, log distance and its square taken out, weights 1/error^2, misses pulled in (not dropped) at 3 robust spreads; error = the larger of a bootstrap over 40 Mpc cubes and shuffles. b = 1 means the map is right. Also b with y fitted beside it (y as below), and the slope left on y.
2. **Discs**, both footings: masses moved to the map's distance (log mass + 2 log10 of the distance ratio), keep cz_cmb/70 between 20 and 120 Mpc and log ordinary mass 9 to 11.5. y = log10(1 + n), n = 2MRS galaxies with M_K < -24 within 8 Mpc over the mean at that distance, **disc and galaxies all at cz_cmb/70**, own entry left out (1 arcmin, 300 km/s). Slope of the reading on y for: **all**; the **lone** (as the other page says); **line shape and size out**. Each set and joined.
3. Controls before each real step: shuffles give 0, a planted slope comes back.
4. Rows: W50; each set out; snr 15 up; beyond 60 Mpc; most crowded tenth out; plain cz_cmb/70 for the masses; the listed D for the masses; one of your own.
5. Attacks of your own, after the fact.

## 5. Report
`REPORT.md`, at most 50 lines, plain English, answer first. Programs `s_*.py` with their outputs. No home paths, names or e-mail addresses. Large files (over 1 MB) go to `_external_data/snd2b/`.
