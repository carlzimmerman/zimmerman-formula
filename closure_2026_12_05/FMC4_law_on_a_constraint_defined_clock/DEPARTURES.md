# FMC4 departures (append-only; each entry committed alone before it is used)

POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

## D1 (2026-12-05): the second route is read in a pure matter era; one implementation fix in the spherical code

**What the frozen criteria say.** Section 5: "the D_lin of Q1b from the ODE is compared with the analytic matter-era
result from D3, to 1e-3".

**What a development run showed** (`fmc4_numbers.py --quick`, output in `work/`, not graded, not kept in git):
- The analytic matter-era result is A / g_N = eps exactly (D3 integrated by hand: pi-dot = Phi_N, pi = Phi_N t,
  K M = eps |H-dot| = (2/3) eps / t^2).
- The ODE on the real background (radiation 9.15e-5, Lambda), seeded at z = 1100 with the analytic value, reads 0.06428
  at z = 30 against eps = 0.06279: relative difference 2.4e-2, over the 1e-3 line. The real background is not a pure
  matter era (radiation is 25 % of matter at z = 1100, and Lambda acts late), so the comparison as worded tests the
  background, not the code.

**The departure.** The second route is read on a pure matter background (Omega_m = 1, no radiation, no Lambda; the same
code path with `matter_only=True`), unseeded from a = 1e-4 to 1, against eps to 1e-3. The real-background number is
printed beside it. If the pure-matter comparison misses 1e-3, the check FAILS and the frozen rule (NO VERDICT) applies.

**Implementation fix found in the same development run (before any graded run).** In the spherical code the leaf
shells' enclosed matter mass was interpolated from the full cumulative sum, while the matter shells used the
half-own-mass convention. At eps = 0 the leaves then drifted from the matter shells and the known answer KA-f read
t_fold / t_sc = 1.045 (line: within 0.02 of 1). The leaves now use the same convention, so at eps = 0 they are the
matter shells exactly. The criteria's KA-f line is unchanged and is graded on the corrected code.

## D2 (2026-12-05, after the graded run's second-route line and before RESULT.md): diagnosing the second-route miss

**What the graded run printed** (`fmc4_numbers.out`, line 16): on the pure matter background of D1, unseeded from
a = 1e-4, the ODE reads A / g_N = 0.063026 against the analytic eps = 0.062793: relative difference 3.72e-3, over the
1e-3 line. **The check FAILS as frozen and as amended by D1. By the frozen rule the lane's word is NO VERDICT, and the
would-be words are printed beside it in RESULT.md.**

**Diagnosis to be run (information only; it does not change the frozen word).** The analytic result keeps only the
k^2 pi term of the clock equation. The ODE also keeps the cuscuton's H terms, a^2 (3 H Phi + 3 H-dot pi). Relative to
k^2 pi these are of order (a H / k)^2, and in a matter era their integrand goes as 1/t, so they add a term of order
(a H / k)^2 ln(t / t_i), large at a = 1e-4 where (a H / k)^2 is about 0.1 at k = 0.1 h/Mpc. The diagnostic
`fmc4_second_route_D2.py` runs the same equations (a copy of `clock_linear`, matter only) (i) with the H terms
switched off, where the analytic result is exact and the line 1e-3 must be met; (ii) with the H terms on at
k = 0.1, 1, 10 h/Mpc, where the difference must fall as (a H / k)^2. If (i) misses 1e-3 the code is wrong and the
NO VERDICT stands for that reason too.
