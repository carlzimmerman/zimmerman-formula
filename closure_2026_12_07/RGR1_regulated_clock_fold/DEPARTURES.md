# RGR1 departures (each committed alone before the number it governs)

## D1 (PRE-RESULT, before any RGR1 script exists): magnitudes for A-UV background (iii)

The frozen A-UV line compares band rates with max(H0, baseline) "at P9 with l at the ISL bound" but does not fix the
charge magnitude or M_theta of background (iii). Fixed now: |rho0| = 0.26 rho_crit (the same cold-dust scale as (ii)),
both signs, M_theta - 1 in {1e-6, 1e-3, 1, 10} (GDS1's far-field rows plus a strong-field row), mu_K = P9, l = 38.6 um.
The (iii) word is read per sign; a FAILS on rho0 < 0 is printed beside DOF1's statement that negative charge
(Qbar < 1) is excluded by I0 >= 0, which does not change the word.

Not blind: while copying KA3's target I read X14's printed C2 omega^2 (`classes.C2.omega2_Theta0`), whose large-k limit
is K rho0 M_theta (baseline K rho0 (M_theta - 1)); so for rho0 < 0 C2 raises the bounded band rate by
sqrt(M / (M - 1)). The rate is bounded in k either way. Expectation stated: (iii) rho0 < 0 may read FAILS under the
frozen line for small M - 1 or large M; rho0 > 0 POSITIVE UV.

## D2 (code defect, after the first (b) run and before any (b) word is read or written up)

First run of `rgr1_fold.py` (kept verbatim as `rgr1_fold_run1_defect.out`; stopped by SIGTERM during the info C2 rungs)
had `acc = U(y) - y` (the law's term WITH the clock's Newton part, X14 F1c's U(K P) - K P) followed by a second
`acc = acc - K P`: the clock's Newtonian self-force was counted twice (U(KP) - 2 K P). The zero-charge controls and the
graded Z rows are unaffected while P = 0, but every charged (Ch) row and every C1 row that generates charge is wrong;
the early SATURATION of the C1 information rungs (t ~ 0.001-0.3) is that defect (with -2KP the C1 coupling is
S_tt = -B K S_zz, an anti-wave). Fix: the second subtraction is removed; nothing else changes (criteria, rungs,
tolerances and words as frozen). The re-run is the graded run.

## D3 (method, after the (c) Dirac rows finished and before any R3 number)

`rgr1_dof.py` finished every known answer, graded row, spectrum, the twin and the static identification in 228 s. It
then sat in `sp.simplify(det A + det(M_full) S')` for the R3 extension (symbolic 4x4 with W', W'', F', F'' and k) and
was stopped by SIGTERM at 2017 s; its handler wrote every finished row to `rgr1_dof.json` / `.out` (no R3 number, no
(c) word). R3 now runs in `rgr1_r3.py`: the same block and the same S', the identity checked EXACTLY at 200 random
rational points (sympy Rational arithmetic, residual must be 0 at every point) instead of one symbolic simplify,
then the frozen 20,000-point sweep for e2 = +1 and -1. (c)'s word is then formed exactly as frozen.

D2 note (POST RESULT, changes no word): D2's sentence that the early C1 information-rung saturation "is that defect" was
half right. After the fix B = 1e-2 saturates at t = 0.56 (was 0.32), but B = 1 still saturates at t = 0.0046: the C1
flux (B/K) v_zz is driven at the slab's edges, where v_zz ~ 1/h (README, information rungs). Graded words unchanged.
