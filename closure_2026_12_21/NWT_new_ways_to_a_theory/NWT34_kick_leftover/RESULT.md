# NWT34 RESULT: NOT RELIABLE

The shell code gives the standard lump when nothing is kicked, but it does not reproduce L388's box: 12 of 16 kept shares lie within 0.10, the worst is off by 0.138. By the frozen rule the kept-share grid was not run, no kept-share file exists, and **the join must not be run on this lane**. Information only; moves no gate word. a0 does not enter. kappa = 1/2, 5.41 and L* are FITTED.

## In plain words

The question was how much cold dark energy stays in a galaxy or a cluster if every bit of it gets one kick. We wrote a program that lets thin shells of matter fall together into a lump, and tested it before trusting it. Without a kick it builds the right lumps. With a kick it had to agree with an older, fuller computer run of a whole piece of universe. It agrees for lighter clusters, roughly, but for the heaviest it throws out too much: it keeps about 70 of every 100 parts where the older run keeps about 80. The agreed limit was 10 in 100, and the miss is 12 to 14. So we do not give its predictions. One separate part does stand, because it does not use the shell program: which kicks the early universe allows. Random kicks spread over cosmic time are nearly ruled out. Kicks on entering a lump are allowed only if small lumps, below about a million million suns, do not kick, or if the kick is slow. One kick everywhere at one time is allowed if it came late and was no faster than about 500 km/s.

## 1. The test that failed (C6)

Cold part kept inside 1 Mpc/h, lane against L388, 16 seeds, both repairs (graded; error of the lane's mean about 0.01). Masses are inside 1 Mpc/h, in Msun/h.

| v_k km/s | 8.8e13 | 1.15e14 | 1.7e14 | 3.2e14 |
|---|---|---|---|---|
| 575 | 0.28 / 0.34 | 0.57 / 0.50 | 0.72 / 0.68 | **0.72 / 0.85** |
| 600 | 0.21 / 0.28 | 0.48 / 0.40 | 0.69 / 0.63 | **0.70 / 0.82** |
| 625 | 0.16 / 0.22 | 0.40 / 0.34 | 0.66 / 0.56 | **0.67 / 0.80** |
| 650 | 0.12 / 0.17 | 0.32 / 0.27 | 0.61 / 0.52 | **0.65 / 0.79** |

- History: as first run 5 of 16 (worst 0.17). Two repairs, both facts of L388's code: a softer mesh force, and baryons that answer the loss. With 4 seeds, repair 1 alone gave 16 of 16 exactly on the line; with 16 new seeds it gives 10 of 16 (worst 0.136). The mode with both was fixed as the graded one before that run. No third repair was tried.
- The miss is one-sided: all four misses are in the heaviest bin, where the lane keeps too little. That bin holds 7 lumps in L388, and their scatter was not used as an excuse. The cause was not found. Untested candidates: round shells cannot model mergers; L388's trigger reads the local density, the lane's the mean inside a shell; L388's extra pull on baryons is left out.

## 2. The other checks

| Check | Word | Number |
|---|---|---|
| C1 single shell falls in on time | PASS | within 0.6 per cent |
| C2 balanced Plummer sphere stays put | **FAIL** | 5 per cent high at 20 kpc (line 3), within 1 per cent from 50 kpc; energy drift 1.7 per cent (line 1). Shell noise: DEPARTURES 4 |
| C3 energy of a growing lump | PASS | 0.7 per cent of the potential energy |
| C4 more shells, half step, finer grid, bigger box | **FAIL** | line 0.03. 1e12: at most 0.035 (seed error 0.021); 1e14: 0.04 to 0.05, and 0.10 with the bigger box (seed error 0.070). Moves are of the size of the 4-seed noise, so convergence is not shown rather than shown to fail |
| C5 no-kick lump today, 12 masses, new seeds | PASS | M200 within 10 per cent of the standard, mass profile within 18 per cent of NFW from 10 kpc to R200 |

C5 was graded today only. At z 1 and 2 the no-kick lumps are too light inside 30 kpc at 1e14 Msun and above, down to 0.1 of NFW at 10 kpc, so inner radii there would not have been usable in any case. MUTATE: v_k read as v_k/3 moves the kept shares of section 1 by up to 0.86 (0 of 16 then agree) and widens the surviving region of section 3 (K1 1e11 then passes to 700 km/s, K2 to z 2 at every speed); exit 1, it bites. The word itself stays NOT RELIABLE, since it already is.

## 3. Which kicks the cosmology lines allow (stands on its own)

CK4's solver and gates, on CK4's background. CK4's own forest and sigma8 numbers are reproduced to four digits, and its two early-galaxy redshifts. "Rule E" is the primary: bits enter a lump falling in and are only weakly bound to it. Bracket B is CK4's (bits at rest deep inside, 2.69 v_vir to escape), A lets nothing be held. Speeds in km/s from the grid 200 to 1000.

| Kick | Rule E | Bracket B | Bracket A |
|---|---|---|---|
| K1, M_min 1e10 | none | 200 to 300 | none |
| K1, M_min 1e11 | 200 | 200 to 550 | none |
| K1, M_min 1e12 | 200 to 800 | 200 to 1000 | 200 to 500 |
| K2, z_k 0.3 | 200 to 700 | 200 to 700 | 200 to 600 |
| K2, z_k 0.5 | 200 to 500 | 200 to 500 | 200 to 400 |
| K2, z_k 1 | 200 to 550 | 200 to 550 | 200 to 500 |
| K2, z_k 1.5 | 200 to 500 | 200 to 500 | 200 to 400 |
| K2, z_k 2 | 200 to 500 | 200 to 500 | 200 to 500 |
| K2, z_k 3 | none | none | none |
| K3, tau 3 to 30 Gyr | none | none | none |
| K3, tau 50 Gyr | 200 to 300 | 200 to 300 | 200 to 300 |

What the escaped part does today, rule E, linear theory, kick over no kick:

| Kick | forest z 2 / 3 / 4 | sigma8 | power at k 0.1 / 1 / 5 h/Mpc | escaped share today |
|---|---|---|---|---|
| K1 1e11, 200 | 0.934 / 0.972 / 0.990 | 0.999 | 1.00 / 0.97 / 0.80 | 0.10 |
| K1 1e11, 550 | 0.799 / 0.907 / 0.964 (fails) | 0.988 | 1.00 / 0.68 / 0.51 | 0.28 |
| K1 1e12, 550 | 0.926 / 0.980 / 0.996 | 0.993 | 1.00 / 0.80 / 0.67 | 0.18 |
| K1 1e12, 800 | 0.902 / 0.971 / 0.994 | 0.982 | 0.99 / 0.64 / 0.58 | 0.24 |
| K2 z 1, 500 | 1 / 1 / 1 | 0.972 | 0.99 / 0.23 / 0.13 | 0.86 |
| K2 z 2, 500 | 0.988 / 1 / 1 | 0.958 | 0.98 / 0.08 / 0.01 | 0.93 |
| K3 50 Gyr, 200 | 0.928 / 0.955 / 0.969 | 0.999 | 1.00 / 0.97 / 0.72 | 0.19 |

- The forest decides K1 and K3; growth decides K2. Early galaxies pass everywhere on the grid. Lensing with the corrected kernel moves chi^2 by at most 0.8 and has no power (quoted only).
- **CK4's pass at 550 km/s with M_min 1e11 rests on its rule that bits sit at rest deep inside the lump when kicked.** If they are kicked while falling in, as K1 says, the forest ratio at z 2 is 0.80 and it fails.
- Hand estimates: K1 near 500 to 560 with 1e11 or more: wrong at 1e11 on rule E, right at 1e12. K2 below z about 1: too strict, z 2 also passes. K3 above about 15 Gyr: wrong, only 50 Gyr and slow.

## 4. Limits

- **There is no kept share for any mass or radius, and no density for the thrown-out part.** Both were to come from the grid.
- The survivor list uses only the three frozen lines. A late kick everywhere removes most linear power at k 1 h/Mpc and above today; no frozen line tests that (cosmic shear and galaxy clustering would). Passing here is not passing cosmology.
- Linear theory with a fluid for the escaped bits, and a linear stand-in for the forest line, as in CK4; K1 1e12 at 800 passes at 0.902 against 0.900.
- The upper speeds at z_k 0.3 and 0.5 are set by growth rising 0.1 per cent just before the kick, an artefact of a sudden kick; do not lean on them.
- The kick itself is a postulate (CK2).

## 5. Not done

The grid, the kept-share file, the thrown-out profile, the small-lump brackets in the shell code, a blind review. Lean: nothing exact is claimed.

## 6. Files

`CANDIDATES.md`, `DEPARTURES.md`; `shell34.c`, `lib34.py` (code); `cal34.py`, `cal34.json` (no-kick settings); `checks34.py/.out`; `l388.py`, `l388_both.out`, `l388_rep1.out`, `l388_MUTATE.out`; `cosmo34.py`, `cosmo34.json`; `run34.py`, `run34.out`, `run34_MUTATE.out` (word); `grid34.py` (runner, used for C4 only). Order to rerun: cal34 per mass and merge, checks34, l388, cosmo34 KA/K1/K2/K3, run34. `run34.py` reads stage files in `cache/`, which is not committed; its printed output is.
