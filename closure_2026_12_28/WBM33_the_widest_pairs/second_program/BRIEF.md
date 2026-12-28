# WBM33, brief for the second program

You write a second, independent program for `../FROZEN_CRITERIA.md` and read the pairs once. The first program has been run. **Do not look for its numbers or its word.** The page asks for a second program whatever the first one said, so this brief tells you nothing about it.

**You may open:** `../FROZEN_CRITERIA.md`; this page; the second programs of WBM20, WBM21 and WBM32 (`closure_2026_12_25/WBM20_companion_census/second_program/`, `closure_2026_12_25/WBM21_hidden_share_by_sign/second_program/`, `closure_2026_12_28/WBM32_white_dwarfs_and_the_lightest_stars/second_program/`: your base for hidden stars, orbits and skies, reuse them freely) with the rules pages of WBM20 and WBM21; the tables named below.
**You may not open:** any other file in this folder (all `wbm33_*`, `known_*`, `bias_*`, `rehearsal_*`, `queue33*`), anything else in `_external_data/wbm33/`, the map WBM1, later pages about WBM33, the notes in the memory folder.

**Tables** in `_external_data/wbm33/`:
- `table.npz`, 772 rows: `s` separation (thousand au), `d` (pc), `th` (arcsec), `p1` parallax of the brighter star (mas), `u` unit vector between the stars (east, north), `ca`, `cd`, `cx` variances and covariance of the relative motion (mas/yr)^2, `eps` relative error of the distance, `pers` what the perspective correction took off (km/s, already taken off the motion), `G`, `c` (BP-RP), `MG`, `ru` (RUWE) of both stars, `M1`, `M2`, `M` (suns), `err` (error of one part of the motion over the circular speed).
- The finder's limit on the relative motion, before the perspective is taken off: 0.44428 `p1`^1.5 `th`^-0.5 mas/yr plus twice its error. Pairs over it are not in the list.
- `chance.npz` is not needed; the page gives the number of strangers.
- `locked_motion.npz`: `dv` relative motion (km/s, east, north), same order. **Open it only in the final reading**, after your made-up skies and one whole rehearsal a truth have passed.

**Make your own:** masses (from M_G by the relation your base uses; compare with `M`, use yours), orbits and their motion in the law (the page's boost: pull times 1.35 / 1.42 here; use your base's form of the law), hidden stars, strangers, skies, cells and fit. Another way than the page's 33 cells is welcome (for instance a likelihood without bins, or other cells), if it uses speed and direction together. Keep the page's facts told from outside, checks, rows and words. Use A1's odds as told in section 3, turned into your base's units if they differ; say so.

**Manners.** Python 3, local only, no download. Your files go into this folder, large ones into `_external_data/wbm33_second/` (keep it under 200 MB; the disk is nearly full). Never more than 5 programs at a time, `nice -n 6`, `OMP_NUM_THREADS=1`; each command about a minute, long ones in the background. Never `pkill`; stop only what you started, by its number. Do not commit, do not push, no star numbers, names or home paths in any file here. Do not start agents.

**Write `SECOND.md`** (one page, plain English, verdict first): word, beta with error and pieces on each footing, checks, rows that say otherwise, known answers, what you chose yourself, what was unclear on the page. Report back the same in under 250 words.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
