# D0PN1: alpha_1 and alpha_2 of the pasted "Form D0" with a matter source (criteria, frozen before the outcome)

Owner go: OWNER_DECISION_2026-12-06c_D0PN1_OPEN.md. Form D0 is NOT a record form (zero-condensate AeST, as
pasted in this chat). The relativistic programme stays closed (12-05, G0 FAILS). Adopts nothing.

## Theory graded (as pasted; signature -+++, unit timelike A, A.A = -1, 16 pi G = 1)
L = R - (K_B/2) F_ab F^ab + 2(2 - K_B) J^mu d_mu phi - (2 - K_B + lam_s) Y + K2 Q^2 - c2 (nabla.A)^2,
J^mu = A^nu nabla_nu A^mu, Q = A^mu d_mu phi, Y = (g^mn + A^m A^n) d_m phi d_n phi; zero condensate (phi
background 0). Matter minimally coupled to g, T^mn = rho u^m u^n, u = (1, v_x, 0, v_z). The Maxwell term is
Einstein-aether with c1 = K_B, c3 = -K_B, c4 = 0.

## Method
- Linear theory about flat space, A = (1,0,0,0), phi = 0; one Fourier mode exp(i(k z - w t)), the source moving
  at v in the aether frame, w = k v_z (conserved source). Fields of the y-even sector: h00, h0x, h0z, hxx, hyy,
  hzz, hxz, dA^x, dA^z, phi (dA^0 from the unit norm). Quadratic action computed symbolically from the full
  covariant terms (sqrt(-g) R to second order; aether and scalar terms from their first-order pieces); field
  equations by variation; matter term (1/2) h_mn T^mn.
- Gauge: hxz = 0, hzz = hyy (isotropic g_ij), h0z = 0; then the PPN time gauge: xi_0 chosen to remove the
  anisotropic (v_z^2 - v_x^2) part of h00 at O(v^2) (standard PPN g00 has no chi_,00 term), which moves h0z.
- Readout: h00 static = 2U defines G_N; hyy = 2 gamma U; g0x = -(1/2)(4 gamma + 4 + alpha_1) V_x (transverse);
  g0z = -(1/2)(4 gamma + 2 + alpha_1 - 2 alpha_2) V_z (longitudinal, W^L = -V^L), ASSUMING zeta_1 = xi = 0
  (Lagrangian theory, no Whitehead term), as Foster & Jacobson 2006.

## Controls (must pass before any Form D0 number is read)
- C1 GR (all aether and scalar terms off): G_N / G = 1, gamma = 1, alpha_1 = alpha_2 = 0, exactly.
- C2 Einstein-aether (scalar off, general c1..c4): G_N / G = 1/(1 - c14/2), alpha_1 and alpha_2 equal Foster &
  Jacobson's closed forms exactly (symbolically, or at three generic rational points):
  alpha_1 = -8(c3^2 + c1 c4)/(2 c1 - c1^2 + c3^2),
  alpha_2 = alpha_1/2 - (c1 + 2 c3 - c4)(1 - c1 - 2 c3 - c4)/(c123 (2 - c14)).
  Convention for the c4 term: K^ab_mn = c1 g^ab g_mn + c2 d^a_m d^b_n + c3 d^a_n d^b_m + s4 c4 A^a A^b g_mn,
  L_ae = -K nabla A nabla A, with s4 = +1 declared; if C2 fails ONLY on c4-dependence, s4 = -1 is the one allowed
  alternative (c4 = 0 in Form D0, so this cannot touch its grade). Any other C2 failure: GRADER FAILED.

## Words for Form D0 (symbols K_B, lam_s, K2, c2)
- H1 (c2 = 0): the linear system for a moving source is UNIQUE (alpha_2 printed, FINITE), INCONSISTENT (no
  solution) or UNDETERMINED (a free mode reaches g0i or g00).
- H2 (c2 -> 0): c2 * alpha_2 -> nonzero: DIVERGES AS 1/c2; -> 0: FINITE LIMIT.
- H3 (information, not graded): alpha_1 and alpha_2 printed in closed form; the region allowed by the
  commonly quoted bounds |alpha_1| < 4e-5, |alpha_2| < 2e-9 (Will 2014 Living Reviews, Table 4; from memory,
  not re-checked) described.
- Does the scalar sector change alpha_1 or alpha_2 from the Einstein-aether values at c1 = K_B, c3 = -K_B? Printed.

## Mutation (MUTATE=1): c3 = +K_B instead of -K_B (not a Maxwell term). Form D0's alpha_1 must move off -4 K_B.
## Lean: the words re-derived from the printed rational numbers; a MUTATE Lean file must fail.
