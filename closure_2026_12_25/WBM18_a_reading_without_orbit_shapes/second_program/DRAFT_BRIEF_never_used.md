# Brief for the second program

Write your own program for the reading described in `../FROZEN_CRITERIA.md`, from that page alone, and run it on the pairs.

- **Do not open** any other file of this folder (`../wbm18_*`, `../*.out`, `../*.json`), nor results of other wide-pair lanes (WBM1 to WBM19), nor recent commit messages. You may open `closure_2026_12_24/WBM8_blind_rebuild/wbm8.py` for two things only: the function `hidden` (kicks of a hidden star, published kind and `slow=True`) and the constants. You may import it.
- Input: `_external_data/wbm18/second/pairs_{old,solved,new}.npz`. Columns: s [thousand au], d [pc], M, M1, M2 [Msun], v [km/s, east, north] = motion of star 2 against star 1, u = unit vector from star 1 to star 2, cov = Gaia's error covariance of v without any factor, th [arcsec], ruwe (larger of the two), group (0 near, 1 far; in `old` only), wide, id1, id2. a0 = 9.36e-11 (canonical), 1.13e-10 (alt) m/s^2; gN = G M / s^2 with s the separation on the sky; "weak" = gN below a0.
- Everything else is yours: the orbits in both laws, k(s) and C(s), B, L, H, S, the fit, the made-up skies.
- Orbit shapes: main = eccentricity law p(e) ~ e^al with al = 0.45 for orbit size under 1 thousand au, 0.9 at 5, 1.2 at 20 and above (straight lines in the log between); also al = 1.3 throughout ("long") and al = 0.3 throughout ("round").
- First show on made-up skies (the pairs' own places, masses and errors, one in four with a hidden star, half of each kind) that 0 and 1 come back within 0.12 in the old set. Only then read the pairs.
- Report, for each set and both footings: beta with each kind of kick and their mean, its statistical error from made-up skies, A, m, c, f; the systematic pieces of section 5; the checks G2 to G4; the word by section 7 (rows: do at least shapes long and round, errors squared times 1.00 and 1.68, cut 1.5 and 2.0, near only, far only, error under 0.05, RUWE under 1.1, separation under 15 thousand au, c = 0). Say in what you had to choose yourself, and any place where the page is unclear or wrong.
- Write programs and outputs into this folder only (`second_*.py`, `second_*.out`, `SECOND.md`, half a page). Big files go to `_external_data/wbm18/second/`. Commit nothing.
- The computer is shared: at most four processes at a time, `nice -n 8`, each step about a minute, no more than 4 GB.
