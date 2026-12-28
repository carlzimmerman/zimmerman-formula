# WBM32, brief for the second program

You write a second, independent program for `../FROZEN_CRITERIA.md`, part 1 and part 2, and read the pairs once. The first program has been run. **Do not look for its numbers or its word.**

**You may open:** `../FROZEN_CRITERIA.md`; this page; the second programs of WBM20 and WBM21 (`closure_2026_12_25/WBM20_companion_census/second_program/`, `closure_2026_12_25/WBM21_hidden_share_by_sign/second_program/`: your base, reuse them freely) with WBM20's and WBM21's rules pages; the tables named below.
**You may not open:** any other file in this folder (all `wbm32_*`, `known_*`, `queue32*`), `_external_data/wbm32/` other than the three tables below, any page of 28 December about WBM32, the map WBM1, the notes in the memory folder.

**Tables** in `_external_data/wbm32/`:
- `table.npz`, one row a pair (19,636; use `err` under 0.15): `s` separation (thousand au), `d` (pc), `th` (arcsec), `u` unit vector between the stars (east, north), `ca`, `cd`, `cx` variances and covariance of the relative motion (mas/yr)^2, `eps` relative error of the distance, `pers` what the perspective correction took off (km/s), `G`, `c` (BP-RP), `MG`, `ru` (RUWE), `wd` (white dwarf) for both stars, `M1`, `M2`, `M` (suns), `err` (error of one part of the motion over the circular speed), `grp` 0 = W, 1 = L, `ra`, `dec`, ids.
- `locked_motion.npz`: `dv` relative motion (km/s, east, north), same order. **Open it only in the final reading**, after your made-up skies and one whole rehearsal have passed.
- `locked_fast.npz` for part 1 (strong pairs, no cut on signs): `kind` 0 white dwarf + ordinary, 1 white dwarf + white dwarf or very light, 2 ordinary + ordinary; `s`, `d`, `err`, `M`, `host` (M_G of the ordinary star, of the brighter one in ordinary pairs), `ruwe`, `u` (speed over the circular one). Speeds of kind 2 may be used at any time; those of kinds 0 and 1 only in the final reading.

**Make your own:** the masses of the white dwarfs (from colour and brightness) and of the very light stars; the law of orbit sizes of each group from the separations (a pair is seen from the larger of 0.3 thousand au and 4 arcsec to where its error passes 0.15, at most 30); the matching of part 1 (another way than the 12 nearest); orbits, hidden stars, skies and fit from your own base. Use A1's numbers as told in section 4 from WBM21's SECOND PROGRAM, not from the first.

**Manners.** Python 3, local only, no download. Your files go into this folder, large ones into `_external_data/wbm32_second/` (keep it under 300 MB; the disk is nearly full). Never more than 6 programs at a time, `nice -n 6`, `OMP_NUM_THREADS=1`; each command about a minute, long ones in the background. Never `pkill`; stop only what you started, by its number. Do not commit, do not push, no star numbers, names or home paths in any file here. Do not start agents.

**Write `SECOND.md`** (one page, plain English, verdict first): word of part 1 with counts; word of part 2 with beta, error and its pieces, checks, rows that say otherwise; what you chose yourself; what was unclear on the page. Report back the same in under 250 words.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
