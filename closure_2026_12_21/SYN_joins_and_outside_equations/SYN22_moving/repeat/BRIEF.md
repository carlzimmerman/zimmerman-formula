# SYN22 blind repeat: brief

Read `../../FROZEN_CRITERIA_SYN22.md` (the questions) and `../../SYN20_peaks/syn20_lib.py` (the law for one body; you may import E_n, law, xlaw from it). Do NOT open any other file in `SYN22_moving/`
(`syn22_*.py`, `*.out`, `parts/`, RESULT, DEPARTURES), nor its git history: your value is that you have not seen them.

The law: U = U_Newton + U_extra, U_extra = - Int ds Sum over maxima p of the matter blurred by a Gaussian of variance s of  F(rho_p, s) D_p,  F = G rho_p^2 s^1.5 E(u), u = G rho_p sqrt(s)/a0,
D_p = det(-s Hess rho_s/rho_s) at the maximum. Matter alone has inertia. The force on matter is minus the gradient of the full variation dU/d rho (density, curvatures, and shift of the maximum).
Near the size where a maximum dies D goes as the square root of the distance to it: split the integral there.

Write your own programs, in this folder only (`rp_*.py`, `rp_*.out`), and answer:

1. **A.** Two balls (Gaussian, width 0.2, masses 1 and 0.5, G = 1, a0 = 1) falling from 10 apart to a pass at about one width: is energy kept, do forces sum to zero, is the force free of jumps? One case is enough, plus masses 1 and 0.1.
2. **D.** The forecast drift of the Milky Way's disc against halo stars at 40 to 120 kpc, both footings, main row: rigid round bodies (Milky Way 6.67e10 Msun, inventory in `closure_2026_11_12/RFX1_lmc_reflex_momentum_bound/rfx1.py`, whose inputs for the
   Clouds' place and speed you use; Clouds 4.07e9 Msun), path run back to the last farthest point under this law's force, forward with massless stars settled in the Milky Way's own field, density r^-4, equal random speeds in all directions.
   Give: speed and direction, the far point, the momentum bound mu |v_now - v_far|, the number at 40-50, 50-60, 60-80, 80-120 kpc, and z against 32 +- 4 and 24.0 +- 3.8. Then the control with ordinary gravity and textbook halos (Clouds 1.5e11, Milky Way 1e12 Msun).
   Explain in two sentences why the number is lower or higher than the bound.
3. **Attack.** What is wrong or unfair in test D as frozen? Try at least two things that could change its word (for example another start, stars that are not settled, a different mass profile, the measured number being taken over another range).

Machine: shared and very busy. At most 2 processes at once, one thread each (set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, VECLIB_MAXIMUM_THREADS=1), `nice -n 5`; keep each command under 9 minutes, run longer ones in the background. Stop only processes you started.
No downloads, no commits, no git writes, no web. No home paths, user names or e-mail in any file. kappa = 1/2 is FITTED; canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) are never pooled.
Write `REPEAT.md` in plain words: numbers first, then what you did, then the attack. Say plainly what you could not do.
