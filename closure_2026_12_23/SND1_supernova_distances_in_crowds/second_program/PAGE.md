# Page for the writer of the second program (SND1)

## 0. What you may not open
The folder above this one, `closure_2026_12_23/KMP3*`, `closure_2026_12_22/KMP1*`, `closure_2026_12_23/OPC1*`, any RESULT.md, any memory folder; no git command. Write only in this folder. If you meet a result on supernovae and crowding by accident, say so on the first line of your report.

## 1. Question
Galaxies in crowded places may sit at distances that their redshift does not give. Two sets of distances disagree there: plain cz/70, and distances from a model of cosmic streams. Do supernovae back either?

## 2. Files (paths from the repository's root, three folders up)
- `real_research/data_cache/PantheonPlusSH0ES.dat`, space separated with a header. Use zCMB, zHEL, m_b_corr (standard brightness, magnitudes), m_b_corr_err_DIAG, HOST_RA, HOST_DEC, HOST_ANGSEP (host place is good if HOST_RA > 0 and HOST_ANGSEP >= 0; else RA, DEC), IS_CALIBRATOR, HOST_LOGMASS, PKMJD (day of peak), zHD (redshift after another stream model, 2M++). Several rows can be one supernova (same CID, upper and lower case mixed): join them.
- `real_research/data/2mrs_catalog.csv`: RAJ2000, DEJ2000 in degrees, cz (km/s, heliocentric), Ktmag. The survey is complete to K = 11.75.
- `_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv`: ra, dec, v_opt (km/s, heliocentric), distance (Mpc, from the stream model).
- Heliocentric to CMB: add 369.8 km/s times the cosine of the angle to RA 167.94, Dec -6.93.

## 3. Numbers
Sample: 20 to 120 Mpc by cz_cmb/70, 10 degrees or more off the Milky Way's plane.
- **r** = log10(supernova distance / distance by redshift). Supernova distance: 10^(m_b_corr/5), zero point free. Distance by redshift: (1 + zHEL) times the comoving distance at zCMB, flat universe, matter share 0.3.
- **y** = log10(1 + n), n = number of 2MRS galaxies with M_K < -24 (distance cz_cmb/70, 5 to 140 Mpc) within 8 Mpc of the supernova's place (at cz_cmb/70), over the mean number at that distance. Leave out the host's own entry (2 arcmin, 400 km/s). For the mean use a parabola in distance: 6.9, 6.4, 8.0 and 10.2 at 30, 60, 90 and 110 Mpc.
- **r_L** = middle of log10(distance x 70 / cz_cmb) of the FASHI sources within 6 Mpc of the supernova's place, all put at cz_cmb/70; at least 3 sources, else none.
- Weights 1/error^2. Take out a constant, log distance and its square. Pull misses in (not drop) at 3 robust spreads. Error = the larger of a bootstrap over whole 40 Mpc cubes and shuffles of the misses.

Give, with errors: **beta** = slope of r on r_L alone; **t** = slope of r on y alone (dex per unit of y); **beta and t'** fitted together. beta = 1 means the stream distances are right, 0 means plain redshift is right.

## 4. Order
1. Counts, the spread of y and r_L, and how r_L goes with y. 2. Controls with the misses dealt out again: mean 0, a planted beta of 1 and a planted t of -0.04 come back. Save them. 3. Only then the real numbers. 4. Rows: beyond 40 Mpc; no calibrators; 20 degrees off the plane; host mass as a term; nothing pulled in; peak after 1 July 2015 (MJD 57204); one more of your choice. 5. The second stream model: r_2 = log10 of (distance at zHD / distance at zCMB) in place of r_L, and both together. 6. Attacks of your own, marked after the fact: what could fake beta = 1 or beta = 0? What could fake t?

## 5. Report
`REPORT.md`, at most 50 lines, plain English, answer first. Programs `s_*.py` with their outputs. No home paths, names or e-mail addresses.
