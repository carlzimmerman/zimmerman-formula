# SAC1: page for the second writer

You write a program of your own that answers two questions. You have not seen the first program's reading and must not look for it.

**Do not open:** any file of this folder other than this page, `FROZEN_CRITERIA.md` and `AMENDMENT_A1.md`; the memory folder; `git log`, `git show` or `git diff`; any `RESULT.md` written today. Write only in `second_program/` here and in `_external_data/sac1b/`.

**Given:** `_external_data/sac1/given.csv`, 10,728 discs: `ra, dec` (optical centre, degrees), `cz` (km/s), `D` (Mpc), `inc` (tilt), `k` (row number in the atlas), `gr` and `r0` (g - r and r, our own dust out), `ebv`, `w1` (WISE flux, nanomaggies, dust not out), `lms` (listed log star mass), `lmhi` (log hydrogen mass; gas = 1.33 times it), `S_can`, `S_alt` (d log speed / d log a0 of the law's forecast on each footing), `err` (error of log speed), `set` (five sets), `like` (number of its group of like discs: same set, side of the sky, tenth of distance), `y` (crowding), `lone`.
- Atlas: `_external_data/dtf1_desi_tf/sga.csv`; z magnitude `z_mag_sb26`.
- Spectra: `_external_data/gsp2/sdss_ra*.csv` (one comment line, then a header).
- Star models: `_external_data/sac1/ssp/*.fits` (E-MILES BaSTI, IMF bi 1.30, flux per Angstrom per unit of starting mass, wavelength 1680.2 + 0.9 i Angstrom, metals and age in Gyr in the name); mass left in stars and remnants: `_external_data/lam9_emiles_bi_basti/out_mass_BI_BASTI`, columns in `HEADER_out_mass`.

**Do:**
1. Match and clean as criteria 3 say. Make your own library of star histories, dust and metals (your choices; write them down), and your own slopes of hidden star mass on the marks left over at one colour. State the share of the hidden spread your marks see.
2. First word (criteria 5): slope A of Dn4000 left over at one colour, star light, distance and tilt, on y, compared among like discs (`like`).
3. m (criteria 4 and the amendment). gamma, if you want it short: 0.5 - S, times the stars' part of the ordinary mass. Fit: error-weighted, slope on S times y, with a level for each `like` group and terms in star mass, gas share, distance and tilt of your choice. Error: the larger of whole 40 Mpc cubes and shuffles of y inside `like`.
4. Before the reading: shuffles of y (100) and a planted error of -0.10 dex per unit of y through metals and through dust. Only then read.
5. Systematic: at least four libraries of your own. Both divisions (whole, by share), both footings. Give both words by the frozen rules.

**Write** `second_program/REPORT.md` (one page: the words, A, m whole and by share with errors, share seen, your checks, what you noticed, any fault you find in the criteria) and your programs and outputs beside it. No home paths or user names in any file. Commit nothing. Keep each run near a minute, with at most two threads (`OMP_NUM_THREADS=2`): the computer is busy.
