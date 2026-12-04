# H2N2 route (i): a lower bound on the gradient operator of G8b step 2

Criteria `FROZEN_CRITERIA.md` (87be9cbf08). Every algebraic step below carries the id of its check in
`h2n2_derivation.py` (sympy, exact rationals; output `h2n2_derivation.out` / `.json`). The pointwise core is
certified in Lean under the stated hypotheses (`H2N2.lean`). kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a gravitating field component, never a particle.

## 0. Setting (H2N1's, unchanged)

V3X's PN quadratic action with the adopted stiffness, units K = 4 pi G = 1 kept explicit as K:

  L2 = -|grad dphi|^2/2K - dXi1 div dP - rho_tau |grad dsig|^2/2 - dP.H.dP/2 - (1/2) G (div dP)^2 + mu_K^2 dXi1^2/2K,

dXi1 = dphi - d_t dsig, G(x) = gamma_L Theta(x), Theta = f''(q-bar) (H2N1 S1: in flat PN the blend enters L2 only
through Theta), H(x) the Hessian of W (eigenvalues K M_T, K M_L). Background inequalities: I1 K > 0; I2 gamma_L > 0;
I3 Theta >= 0, > 0 where q > 0 (H2N1 S4, exact); I4 H >= K (M >= 1); I5 rho_tau > 0; I6 mu_K^2 >= 0. Domain Omega
bounded (the graded domains of H2N1), boundary conditions as H2N1's discretisation: regular / Neumann at the inner
face, Dirichlet at the outer face, so that D = div and its adjoint D* = -grad have no boundary terms between them and
L = D D* = -Laplacian is positive definite and has a compact inverse on L2(Omega).

## 1. Elimination of dP (D1)

The dP-sector, at fixed Xi = dXi1, is  -(1/2)<dP, H dP> - (1/2)<D dP, G D dP> - <Xi, D dP>. It is strictly concave
in dP (H > 0, G >= 0), with stationary point dP* = -(H + D* G D)^-1 D* Xi and stationary value

  + (1/2) <Xi, T Xi>,   T = D (H + D* G D)^-1 D*                                   [D1c]

For G > 0 the Woodbury identity gives

  T^-1 = A_H^-1 + G,   A_H = D H^-1 D*  (= -div H^-1 grad)                          [D1b]

In Fourier with frozen coefficients this is Sherman-Morrison: xi.(H + G xi xi^T)^-1.xi = qH / (1 + G qH),
qH = xi.H^-1.xi [D1a]; H2N1 S2's root is Omega^2 = rho (k^2/chi - K), chi = qH/(1 + G qH) + mu^2/K.

## 2. The gradient operator (D2)

H2N1's per-l gradient operator at mu_K = 0 is V = Y^-1 - K L^-1 with Y^-1 = K M L^-1 + G; with A_H = L/(K M) this is
exactly T^-1 - K L^-1, and

  V = K (M - 1) L^-1 + G                                                           [D2]

In general (H(x) anisotropic and position dependent) V = A_H^-1 - K L^-1 + G. In Fourier (mu = 0)

  V(xi) = 1/chi0 - K/k^2 = G + 1/qH - K/k^2,   Omega^2 = rho_tau k^2 V(xi)          [D4a, D4c]

so V is the gradient energy per unit rho_tau |xi|^2: the quantity H2's wording asks to be positive.

## 3. The bound (D3, D4)

- **Step a (pointwise, I4).** H >= K pointwise means H^-1 <= 1/K pointwise, so for every admissible psi
  <psi, A_H psi> = int grad psi . H^-1 grad psi <= (1/K) int |grad psi|^2 = (1/K) <psi, L psi>:  A_H <= L/K.  [D3a]
  In Fourier: k^2 - K qH = sum xi_i^2 (1 - K/h_i) >= 0 [D4b].
- **Step b (operator monotonicity).** For positive definite A, B with A <= B, B^-1 <= A^-1. With A = A_H, B = L/K:
  A_H^-1 >= K L^-1.  [D3b; checked on exact instances, the theorem is standard; not certified in Lean]
- **Step c.** V - G = A_H^-1 - K L^-1 >= 0 [D3c], hence for every admissible u

    <u, V u> >= <u, G u> = int gamma_L Theta(x) u^2 dV.                              (C-w)

  In the Theta-weighted norm <u, u>_w = int gamma_L Theta u^2 dV this is <u, V u> >= c_w <u, u>_w with **c_w = 1**.
  Since Theta >= inf_Omega Theta,

    <u, V u> >= c <u, u>,   c = gamma_L inf_Omega Theta.                              (C-2)

  V commutes with rotations on spherical backgrounds (B4, B5), so both hold for each angular order l separately,
  l >= 1 included; on the axisymmetric B3 they hold for the full operator, and H2N1's per-l bracket operator is the
  case H = K M with constant M.
- **Twin.** If an eigenvalue of H falls below K, Step a fails and a counter-instance exists [D3_twin]; if G < 0
  (wrong-sign Pi^6, H2N1's TW2) Step c gives no lower bound and the symbol G + 1/qH - K/k^2 is negative at large k
  (Lean `TW_wrong_sign`).

## 4. Sharpness (D7)

V - G = A_H^-1 - K L^-1 is compact on L2(Omega) (both inverses are compact on the bounded domain with the stated
boundary conditions). By Weyl's theorem the essential spectrum of V equals that of the multiplication operator G,
the closure of the range of gamma_L Theta on Omega; its bottom is c. With (C-2) the bottom of the whole spectrum is
therefore exactly c: **c is the infimum of the L2 spectrum of V_l and is not, in general, an eigenvalue.** A Weyl
sequence: u_n supported in shells [R_e - 1/n, R_e] at the radius R_e where Theta is smallest, normalised, converges
weakly to 0, so <u_n, (V - G) u_n> -> 0 and <u_n, V u_n> -> gamma_L Theta(R_e) = c. Likewise, in the weighted norm,
G^-1/2 V G^-1/2 = 1 + compact (G >= c > 0 on Omega), so c_w = 1 is the infimum of the weighted spectrum.
On a grid the eigenvector can localise no finer than one cell, so the discrete L2 eigenvalue reaches c only when
(M - 1) K h_edge^2 is small against gamma_L Theta at the edge; this is why H2N1's ladder (and any cells-per-decade
ladder) is pre-asymptotic on B4 / B5 for the L2 eigenvalue, while the weighted eigenvalue localises where cells are
smallest and Theta = 1 and converges at second order.

## 5. Consequences

- **omega^2 > 0 (D9).** With A-hat_l > 0 (I5) and (C-2), every eigenvalue of V x = omega^2 A^-1 x is
  omega^2 = <x, V x> / <x, A^-1 x> >= c <x, x> / <x, A^-1 x> > 0.
- **P9, information (D5).** At mu_K > 0, chi9 = qH/(1 + G qH) + mu^2/K <= 1/G + mu^2/K with gap 1/(G (1 + G qH)) > 0
  [D5a], so 1/chi9 >= G K/(K + G mu^2) [D5b]. In operator form the same steps (Y^-1 = A_H^-1 + G >= G, so
  Y <= G^-1, so (Y + mu^2/K)^-1 >= (G^-1 + mu^2/K)^-1) give V9 + K L^-1 >= G K/(K + G mu^2): the gradient part is
  bounded below by c9 = inf_Omega G K/(K + G mu^2) > 0, while -K L^-1 (bounded, the Jeans / mass term) is what makes
  the long-wavelength branch negative. That branch stays ungraded.
- **Discrete congruence (D6).** L (V - s W) L = K (M - 1) L + L (G - s W) L (W = 1 or G), a banded matrix, so
  Sylvester's law of inertia counts the eigenvalues below s; the band formulas used by the code are checked [D6b].
- **Blend (D8).** Theta = A q^4 on (0, 1/2], A = 734183424/8922115; on the outer parts of B4 and B5 this is the piece in
  force, so c = gamma_L A q_edge^4 there.

## 6. Boundary behaviour

- On B4 and B5, q -> 0 at large radius, so Theta = A q^4 -> 0 and inf over an unbounded domain is 0: (C-2) degenerates
  to V >= 0 at infinity, while (C-w) keeps c_w = 1 (the weight carries the fall). The lane states c on the bounded
  graded domains and reports c(R) for several outer radii R.
- Minkowski (B1): Theta = 0 and M = 1, so V = 0 identically: no gradient energy of either sign (degenerate, as the raw
  v3s form); not graded.
- FRW (B2): q = 2, Theta = 1, V(xi) >= G = 1/2 (K = 1 units).

## 7. What is and is not certified

Lean (`H2N2.lean`) certifies, under the stated hypotheses: the finite-sum / pointwise implication T1 (plain norm), T2
(weighted norm), the symbol bound T3, the P9 gradient-part bounds T4, the omega^2 step T5, and exact-rational instances
at the outer edge of B4 and B5 on each footing. It does not certify: the elimination D1 (Woodbury, no boundary terms),
the operator monotonicity D3b, the compactness and Weyl argument D7, I3 on pieces 2-4 (H2N1's exact Sturm counts), or
that I4 / I5 hold on the backgrounds (route (ii) and H2N1's pointwise route).
