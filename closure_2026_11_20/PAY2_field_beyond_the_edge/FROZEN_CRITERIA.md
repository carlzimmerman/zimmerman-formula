# PAY2 frozen criteria: does the action fix the support field beyond the halo's edge?

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A theory lane, not a data test. Untracked (commit freeze);
nothing committed. Cold dark energy is a gravitating field component, never a particle.
Written 2026-11-20 by the lead, before any script of this lane exists. Owner, 2026-11-20: "swing it bro", on the
lead's proposal to settle PAY1's open caveat.

**Not blind on the expected sign.** The lead expects GAUSS FORCED from an argument made before this file (below);
no number of this lane has been computed.

## 0. The question

PAY1 (closure_2026_11_20/PAY1_conversion_energy_ledger) priced the conversion with the support field taken as
K P = g_h at all radii, g_h the Newtonian field of the held charge. Beyond the edge x_t no held charge sits, and
54 per cent of D_vir(59.5) (14.86 of 27.27 M_b v_f^2) comes from there. The balance equation (E2), g = A(K P), is
not imposed there (A / g = 0.991 at 1.5 x_t). Is that field a choice, or does the action fix it?

## 1. The lead's argument (to be checked, not assumed)

Action (A)'s static law sector, L = Int [ -|grad Phi|^2/(8 pi G) - rho_b Phi + P . grad Phi - W(K|P|) ], with the
held charge density -div P (the charge counted once). Two readings of "P beyond the edge":

- (R1) The held charge is conserved matter (the record's Gauss neutrality and flux advection, SMF1 / LFS1 / SWT1):
  P is varied at FIXED div P. Then P = P_G + P_T with P_G the radial Gauss field of the charge and P_T any
  divergence-free field. The P . grad Phi term does not see P_T (integrate by parts). W(K|P|) is convex in the
  vector P, and K W'(K|P_G|) P_G-hat is a radial function times r-hat, a gradient, whose integral against a
  divergence-free P_T vanishes. So E_W[P_G + P_T] >= E_W[P_G], with equality only at P_T = 0: the Gauss field is
  the unique minimum and a stationary point under every allowed variation. PAY1's field is then forced.
- (R2) P is free beyond the edge (E2 imposed there). Then g = A(K P) outside requires charge there: the law's halo
  continues, M_h(<x) = X(x), and the held charge is no longer X_s. That is a different end state (more charge),
  not a different field for the same charge.

## 2. What is computed (frozen)

At X_s = 5.41 and 59.5, the capped profile of PAY1 (point-mass baryons, M_h(<x) = X(x) to x_t, X_s beyond).
Units: lengths r_M, accelerations a0, energies eps0 = G M_b^2 / r_M; e_W = [-w - ln(1 - w)] / (4 pi) per unit
volume, w = K|P| / a0, so that the spherical case is PAY1's Int [-w - ln(1-w)] x^2 dx.

- Q1 (primary). For divergence-free axisymmetric perturbations P_T = curl of a stream function,
  P_r = (1/(x^2 sin t)) dS/dt, P_t = -(1/(x sin t)) dS/dx, with S = eps B(x) sin^2 t (dipole, D) and
  S = eps B(x) sin^2 t cos t (quadrupole, Q), B a smooth bump: B = (x - x1)^3 (x2 - x)^3 normalised to max 1 on
  [x1, x2] and 0 outside, with windows (x1, x2) = (0.5 x_t, 1.0 x_t), (0.8 x_t, 1.5 x_t), (1.0 x_t, 3.0 x_t);
  amplitude eps such that max |P_T| / |P_G| = 0.01, 0.03, 0.1, 0.3 on the window, and both signs.
  Report dE_W = E_W[P_G + P_T] - E_W[P_G] on a 2-D (x, t) quadrature.
- Q2. Stationarity: d dE_W / d eps at eps = 0 (central difference from +-0.01), relative to the quadratic term.
- Q3. The (R2) alternative: the extra charge the law's continued halo puts between x_t and 60 r_M at X_s = 5.41,
  X(60) - 5.41, and at X_s = 59.5 (x_t = 60: zero by construction; report X(100) - 59.5 for the halo to 100 r_M).

## 3. Labels (frozen)

- **GAUSS FORCED** if dE_W > 0 in every case of Q1 (2 charges x 2 shapes x 3 windows x 4 amplitudes x 2 signs
  = 96 cases) and |Q2| / (quadratic term at eps 0.01 amplitude) < 1e-3 in every case.
- **NOT FORCED** if dE_W < 0 in any case that passes the known answers.
- **NO VERDICT** if a known answer fails or a mutation arm does not bite.

GAUSS FORCED would mean: under (R1), the reading the record already uses for the charge, PAY1's field beyond the
edge is not a choice, and its 54 per cent stands. It would not settle (R1) against (R2); (R2) changes the amount of
charge, which is what PAY1 prices, not the field for a given amount.

## 4. Known answers (all must pass first)

- KA1 the perturbation is divergence-free on the grid: max |div P_T| / max |P_T| / (grid step) small, below 1e-3
  (relative to 1/(window width)), by finite differences independent of the construction.
- KA2 eps = 0 reproduces PAY1's E_W: 4.939972987 at 5.41 and 58.6422562 at 59.5, to 1e-6 relative (the 2-D
  quadrature must reach the spherical value).
- KA3 small-amplitude scaling: dE_W(0.02) / dE_W(0.01) within 5 per cent of 4 (quadratic).
- KA4 the P . grad Phi term: Int P_T . grad Phi dV / (eps0 scale) below 1e-8 for every perturbation.

## 5. Mutation arms (each must change the label and be caught)

- M1 a concave support energy in place of W: e_W -> -[-w - ln(1-w)] / (4 pi) (the sign of the support energy
  reversed). Expected: dE_W < 0, NOT FORCED.
- M2 a perturbation that is not divergence-free: drop the 1/sin t in P_r. Expected: Q2 fails (a linear term).

## 6. Stages and outputs

- Stage A (lead): `pay2_field.py` -> `pay2_field.json`, `.out`; `PAY2_MUTATE=M1|M2` runs to separate outputs.
- Stage B (blind twin, an Opus agent): given only the energy functional and the profile, tests by its own method
  (its own perturbations and quadrature) whether any divergence-free perturbation lowers E_W; does not read this
  folder.
- Lean `PAY2.lean`: the convexity (tangent-line) inequality of the support energy, W(n) >= W(p) + W'(p)(n - p) on
  [0, 1), the step |v| >= v . a-hat, and the radial-gradient identity it needs; with a mutation twin.
- Lead re-run from a copy; RESULT.md; audits.

## 7. What this lane cannot say

Whether the held charge is conserved (R1) or created (R2); whether any conversion happens; anything about
non-spherical end states beyond small perturbations of this one.
