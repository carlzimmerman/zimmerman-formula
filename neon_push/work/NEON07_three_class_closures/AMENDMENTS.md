# NEON07 AMENDMENTS

Criteria `CRITERIA.md`, sha256 9a08c8d15b18a25ef4c14e5f0d61b34e5ca1cd7a666786585463e418833dacbf, frozen
2026-11-30T01:24:05Z, committed alone (679780d269) before any script or number.

## A0 (implementation, written with the script and before any number of this lane)

Choices the criteria left open, fixed here before the first run:

1. **The key of A7.** ln mu_eff^2(s) = ln mu_K^2 + (ln mu_lo^2 - ln mu_K^2) sigma(s), with
   sigma = (1/2)[1 + tanh(4 (s - s1 - Delta_s/2)/Delta_s)]: centred on the ramp's middle, 10-90 % width about
   0.55 Delta_s. Its slope and curvature are analytic. "psi at Neon's line" is read as psi_s = 0.9 (a0/mu_eff) sqrt(F'(s)),
   that is 0.9 of the UV line with Phi eliminated, which is the stricter of the two lines (A3), so the member is healthy
   on N_d = 0 by construction; psi_ss is taken by finite differences on the s grid (20,000 points, log in [1e-4, 0.1],
   linear in [0.1, 0.99]). On a dust-filled background the UV health line at Z_a = 0 reduces (derived in the script,
   A2ii) to D > 1, i.e. F'(s) > Kc_pp(key) with Kc_pp = (mu^2)'' w~^2/2 - 2 (mu^2)' w~ psi' - mu^2 w~ psi'' + mu^2 psi'^2,
   w~ = K rho_d/mu_eff^2, derivatives in p = a0 s. The background's own s is not tied to rho_d (each frozen density is
   tested at every s), which reads the closure generously.
2. **"Lifts the cap"** is evaluated for the point mass of log M_b 10.45 at 10 kpc, F_bar/g = 0.9 sqrt(s(2-s))
   |d ln s/dr| / mu_eff(s).
3. **B7 strongest allowed point.** eta and zeta are set to 0.99 (alpha_B^2 = q_B^2 = 0.99 K), cleared halo (M_d = 0),
   point-mass baryons, the law's phantom X(x). The twin MT2b uses alpha_B^2 = 2K, q_B^2 = 0.9K.
4. **C t_dyn.** Per cell t_dyn = R_k/v_k (so the wall mu_K <= 1/R_k is independent of t_dyn), and Neon's 1 Gyr for
   Neon's own estimates.
5. **A-rho shell.** A uniform shell of width delta R at R = 5 r_M, evaluated at its middle, where M(<r) = M_b/2;
   delta = 0.1 and 0.01.

## A1 (POST HOC as to timing: made after development runs had printed numbers, before the graded run)

Implementation faults found in the development runs and fixed. None is a choice; each makes the code follow the
derivation or the frozen text. No frozen word was set from a faulty run.

1. **Solar mass.** 1.98892e30 kg gave r_M(10.45, canonical) = 6.4791 kpc against KA-C2's 6.4783. The record uses the
   nominal GM_sun/G, 1.98847e30 kg; with it r_M = 6.4784 kpc (KA-C2 passes at 2e-4 kpc).
2. **sympy square roots.** sympy cannot reduce sqrt((2-s)/(s-1)^2)(1-s) or sqrt((1 + A zeta c_d^2)^2) without the
   sign of the base. The A4 check now writes sqrt(F') = sqrt(s(2-s))/(1-s) and checks its square; the C3 and C7b UV
   limits are compared by exact rational substitution.
3. **Poisson check sign.** The B1 Poisson check compared EL(Phi) K + (Poisson) instead of EL(Phi) K - (Poisson); the
   equation itself was right.
4. **KA-B1.** Setting q_B = 0 also changes N_d (which contains q_B B_0); the comparison now uses N_d at q_B = 0.
5. **B9 phases.** The first longitudinal reduction used a real form whose phases did not respect the gauge symmetry
   (its determinant was 0 identically). It now uses the gauge-respecting real form (gauge check added, residual 0) and
   unitary gauge.
6. **A7 grid.** The s grid had the point s = 0.1 twice; np.gradient then divided by zero and every health margin was NaN,
   which the first development run read as "fails health" for every key (a spurious CLOSED). The grid is now unique and
   the script stops on any non-finite margin. The graded word (CLOSED ON DUST-FILLED BACKGROUNDS) comes from finite
   margins only.
7. **MT1 grading.** A block that checks the twin's "no cap" requirement (criteria 6) was added before the twin runs; it
   runs only under MT1.
