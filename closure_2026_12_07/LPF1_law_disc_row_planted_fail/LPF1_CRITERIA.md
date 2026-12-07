# LPF1: does the law's own SPARC disc row fail a planted fail? (criteria, frozen before the outcome)

Swing ("swing another one", 2026-12-07). Adopts nothing. PA10 and PA13 could not trust their halo grader because its
planted fail (+0.5 dex halo mass) still PASSED: the per-galaxy Upsilon absorbed it. The same grader (PA3 / PA5 fit_mean +
pool: per galaxy the Upsilon on the 91-value grid 0.30-1.20 that minimises the weighted log residual; gate pooled rms
<= 0.0660 AND median U in [0.50, 0.80]) gives the law its disc PASS (half A: 0.050746 / U 0.57 canonical, 0.051658 / U
0.52 alt, exact field). Question: does a wrong a0 pass that gate too, and what a0 window does the row itself allow?

## By-hand expectation (before any script)
Deep-MOND, star-dominated: g ~ sqrt(a0 Upsilon g_N1), so a0 x s trades against Upsilon / s; gas-rich galaxies break it.
So the rms should stay near the line over a wide s range while median U moves as ~ 1/s; the U window should be what fails:
pass for s in about [0.71, 1.14] (canonical) and [0.65, 1.04] (alt). A wrong a0 by 2x should FAIL on U, not on rms.

## Set-up
- Grader imported read-only from particle_path_a/PA5_pauli_limited_fermion_medium/pa5.py (fit_mean, pool, half), data and
  exact-field corrections T from its imports (QX8 parts). Law = the standing law, nu = 1/2 + sqrt(1/4 + 1/y) (Q8.nu).
- Half A (89 galaxies, PA5's hash split) is PRIMARY (the gate's own sample); the full 175 is information.
- Scan s = a0 / a0_footing on 61 log-spaced values in [1/4, 4] plus the exact values 1/4, 1/2, 1, 2, 4.
- The exact-field correction T exists only at s = 1 (solved per footing). Planted runs use the ALGEBRAIC law (T = 0) at
  every s, including s = 1, so the scan is like for like; the s = 1 exact-field value is the control.

## Controls (must pass)
- K1: s = 1 with T reproduces the record: 0.050746 / 0.051658 (half A) to 1e-6, U 0.57 / 0.52.
- K2: s = 1 algebraic (T = 0) printed; must still PASS the gate on both footings (else the algebraic scan is not a fair
  stand-in and every word is NOT EVALUABLE).
- K3: Newtonian baryons alone (nu = 1) give 0.2418 on half A (PA7's printed value) to 1e-3, canonical.

## Words (per footing, half A, algebraic)
- At s = 2 and s = 1/2 (the planted fails): PLANTED FAIL CAUGHT if the gate fails, with the cause printed (RMS / U / BOTH);
  PLANTED FAIL NOT CAUGHT if the gate passes.
- Pass window: the contiguous s interval around 1 where the gate passes, its ends by linear interpolation in log s, turned
  into a kappa window (kappa_footing x s; canonical kappa 1/2 at s = 1; alt kappa 0.4137 x s on rho_Lambda... printed on
  each footing's own definition: kappa_can = 0.5 s, kappa_alt = 0.5 s on rho_crit). Information: whether it contains
  s = 1, and the rms-only window (U gate ignored).
- Information: CFG493 kappa 0.417 +- 0.095 beside the window.

## Mutation
U gate removed (gate = rms only): the window must change (if the U window is what fails the planted fails, it widens).
If it does not change, the U gate played no role and that is stated.

## Lean
decide on integers: the printed planted-fail facts (e.g. U at s = 2 below 0.50, in hundredths); MUTATE file must fail.

## Not covered
The exact field at s != 1, half B for anything new, distance / inclination freedom, other graders.
