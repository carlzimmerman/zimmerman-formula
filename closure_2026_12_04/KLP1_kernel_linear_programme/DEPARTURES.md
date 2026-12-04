# KLP1 departures (append-only)

## D1 -- K2 read per footing (written after the calibration numbers, before any optimum was computed)

Numbers seen when this was written: klp1_calibration.out only (K1, tool checks T1 / T2, K2 map and residuals). No linear
programme had been solved.

FROZEN_CRITERIA section 5 says "If K2 fails, B and C have NO WORD" without saying whether K2 is one test over both footings or
one test per footing. The map is fitted per footing and the words are per footing, and footings are never pooled, so K2 is read
per footing: on a footing where K2 fails, B and C have NO WORD there.

Calibration result that triggers this: canonical K2 PASSES (four TEST kernels within 0.015, rank order kept); alt K2 FAILS on
rank order alone (engine gamma_v nu_RAR 1.2044 > simple 1.1956, a gap of 0.0088 > 0.005; the map puts simple 1.2068 above
nu_RAR 1.2049; every TEST kernel is within 0.015). Under the stricter pooled reading K2 FAILS and B and C have NO WORD on both
footings; RESULT.md prints that reading beside the per-footing one. The alt numbers of B and C are printed as information
with NO WORD.

Also recorded: K1 passes with mu_10 outside 2 % on both footings (+4.5 % / +4.1 %; the sharpest kernel, its y_e within
0.1 % of eta, where 16 nodes per dex under-resolve it); K1 asks for nu_RAR and four of six, which it has (nu_RAR and five).

## D2 -- solver tolerance: variable scaling and an exact post-solve check (written after the first full run and its audit)

Numbers seen when this was written: every line of the first run (klp1_lp.out, first version) and of its audit
(klp1_audit.out, first version). Neither is kept as a result; both are overwritten by the rerun and kept in git history only
if committed (they are not).

Finding: HiGHS accepts row violations up to its default primal feasibility tolerance 1e-7 in the rows as posed. The G3 and
Q2 rows weigh nu - 1 at y = 1e5 to 1e8 by factors up to about 1e12 (in units of their lines), so a monotonicity violation
of a few 1e-10 at large y (nu - 1 rising from 0 at y = 1e4 to 2.6e-10 at y = 1e6 in the first-run C optimum) changes Q2 and
the planetary monopoles by order one. The first-run optima of Questions B and C were therefore not kernels of class B1 / B2.

Change (numerical only; classes, grids, lines, words unchanged): (i) variables are rescaled column by column,
v_j = sigma_j w_j with sigma_j = 1 / max(1, |coefficient of node j in the Q2 and G3 rows|), and HiGHS is run with primal and
dual feasibility tolerances 1e-10; (ii) every reported optimum is projected onto exact monotonicity (running minimum of the
node values, which only lowers nu - 1 and keeps it >= 0) and every constraint and the objective are re-evaluated on the
projected kernel; an optimum whose projected kernel violates any row by more than 1e-6 of its line is reported as
NOT VERIFIED and carries no word. The same applies to the second path. The Lean certificates use only row duals and the
unscaled rows, so they are unaffected in form; they are regenerated from the rerun.

## D3 -- response coefficients by exact integration over |g_N| (written after the D2 rerun, its audit and the second path)

Numbers seen when this was written: the D2 rerun (klp1_lp.out), its audit (klp1_audit.out) and the second path
(second_run.log), plus a convergence test of the Sun's Q2 of the optimum kernels by an independent brute quadrature at
160 / 320 / 640 panels x 8 in ln r and 256 / 512 / 1024 nodes in mu.

Finding: the LP optima are artefacts of the response quadrature. The engine's KT7 quadrature (200 Gauss-Legendre nodes in M)
is accurate for smooth kernels (K1) but not for single hat functions at y >> yNe, where |g_N| sweeps a band of relative
width ~ 2 yNe / g as M runs over [-1, 1]; a hat at y = 1e3 to 1e8 is sampled by a handful of M nodes, and its coefficient is
quadrature noise many times larger than its true value (which falls like y^-1/2 at large y). The linear programme combines
these coefficients to cancel Q2. Examples: the Question C optimum (canonical, t = 0.05) has |Q2| = 1.000 x Park on the
LP's quadrature and 2.27 x Park on the converged brute quadrature (2.37 alt); the Question A optimum (canonical, t = 0.05)
has 0.12 x Park on the LP's quadrature and 0.6 / 2.8 / 4.7 x Park on the brute quadrature (not converged). The second path,
with its own brute quadrature, disagreed with the first by 6 % to 440 %.

Change: every response coefficient (the Sun's q, the planetary monopoles, the binary proxy) is computed by changing the inner
variable from M to s = |g_N| (M is affine in s^2, so dM = 2 s ds / (2 yNe g)) and integrating each hat function exactly over
its own segment in ln s intersected with the band [|g - yNe|, g + yNe] (Gauss-Legendre, 8 nodes per segment piece, which is
exact to machine precision for the smooth integrand within a segment). The outer integrals are unchanged (the engine's ln r
grid for the Sun; the pipeline pairs for the binaries). K1 and K2 are re-run with these coefficients before any new optimum is
computed; the first-generation results are superseded. The second path gets its own independently written band integration
(integration in M with breakpoints at the node values of |g_N|). The audit gains a row: Q2 by this band integration of the
tabulated kernel, which is an exact evaluation of the KT7 integral for a piecewise-linear kernel.
