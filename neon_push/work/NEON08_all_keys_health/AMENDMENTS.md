# NEON08 AMENDMENTS

Criteria `CRITERIA.md`, sha256 5b70c3ce907ac278b2cda84fdc551943ca7a1b44b9feeeb0d4e4798dfd575773, frozen
2026-11-30T02:12:49Z, committed alone (bcbdbf7564) before any script or number.

## A0 (implementation, written with the script before its first run)

Choices the criteria left open:

1. **Solar mass.** The reference layout comes from SRH1's `halo()`, which uses its own Msun = 1.989e30 kg for r_M. The
   lift point, KA4 and the s-to-radius map of the lift use NEON07's 1.98847e30 kg. The two r_M differ by 1e-4.
2. **Beyond turnaround** the reference layout's cold density is 0 (RRG1's CR is flat there), so rho_hi is floored at
   rho_bg. Only the cells' outskirts at s near 0.01 are affected.
3. **KA2** uses this lane's analytic (u, chi) form with analytic derivatives of NEON07's tanh key and of chi = 0.9 sqrt(F'),
   not NEON07's finite-difference psi''. NEON07's single frozen densities are tested one at a time, as NEON07 did.
4. **Family margins** are taken on s >= 0.01 (below it the key is the BBN constant and chi = 0, so f = 0).
5. KA3's "every density" is the interval [0, K x 1e-18 kg/m^3].

## A1 (POST HOC as to timing: after development runs had printed numbers, before the graded run)

1. **KA3's literal.** The criteria define KA3 as "0.9 x NEON07's UV cap" and then quote "5.95e-6 canonical, to 3 digits".
   The quoted number was my rounding of NEON07's printed 6.61e-6: neon07.json holds 6.6048e-6, so 0.9 x it = 5.944e-6.
   This lane's value is 5.944e-6 canonical / 6.020e-6 alt, equal to 0.9 x neon07.json to 4 digits. The comparison is now
   with 0.9 x neon07.json (the criteria's definition). No other known answer, and no word, changes.
2. **numpy.** `np.trapezoid` does not exist in the installed numpy; `np.trapz` is used. The failing run had printed only
   KA1 and rho_bg.
3. Reporting only: the margin where each member's key drops (barrier off) is printed beside the overall minimum, and a
   dead expression in the rho table was removed. Neither enters a word.

## A2 (POST HOC analyses, decided after the graded numbers; reported, not graded; `neon08_posthoc.py`)

1. **PH1.** For each passing member of family C, the largest constant dust density at which it stays healthy where its
   key drops, as a fraction of the reference density at the lift point. It measures what P1 presupposes.
2. **PH2, bound T2.** From the constant-n identity of the criteria (section 0), Cauchy-Schwarz on [s1, s_b], the vacuum
   line |chi| < sqrt(F'), the BBN-flat start (u'(s1) = 0) and a landing hypothesis (u'(s_b) <= 0 with u' > 0 on
   [s_g, s_b), so u(s_b) >= u(s_g)): (2N(u_b - u_K) - I1)^2 < L (I2 + N u_b sqrt(F'_b) + N u_K sqrt(F'_1)). Evaluated for
   constant densities (P3core, the lift point's own reference density, the 9.4 cell's at s_g). Its algebraic step is in
   `NEON08_POSTHOC.lean` (exit 0); Cauchy-Schwarz for integrals is cited, not certified.
