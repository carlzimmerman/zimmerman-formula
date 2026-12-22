# SYN11A CANDIDATES (committed alone, before any script or number of this lane)

Spec: `../FROZEN_CRITERIA_SYN11.md` (c9908d479a), `../FROZEN_CRITERIA.md` section 3. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. SYN11B's folder is not opened. SYN4's estimates were read, so nothing here is blind.

## 1. The action (one, written in Hamiltonian form; units 16 pi G = c = 1)

Leaves of cosmic time, lapse N, shift N^i, metric h_ij, momentum pi^ij, p = pi/sqrt(h) its trace per volume, pi^T its traceless part.

S = Int dt d^3x { pi^ij h_ij' + p_b sigma_b' + p_c sigma_c' - N H - N^i H_i - L_c (pi - q(t) sqrt(h)) }

N H = N sqrt(h) [ pi^T.pi^T / h + T(p, eta) - R3 + 2 Lambda ] - N sqrt(h) [ 4 D ln N . D eta - 2 |D eta|^2 - 4 D eta . D phi + 2 W_Q(|D F phi|) ]
      + N sqrt(p_b^2 (1 + |D sigma_b|^2)) + N exp(-eta) sqrt(p_c^2 (1 + |D sigma_c|^2))

- T is the range term together with GR's trace part, Legendre transformed: T = (2/3) p K + (2/3) K^2 + xi K0^2 (K/K0)^n eta^2, with K solving
  p = -2 K - (3/2) n xi K0 (K/K0)^(n-1) eta^2. With xi = 0: T = -p^2/6, plain GR.
- W_Q'(s) = 2 W(s/a0) s, W(y) = sqrt(1/4 + 1/y) - 1/2 (the law, an input). F: model A's filter (screen); its scales (kAU to 30 pc) are far below everything computed here. F = 1 in the count, plus one run with a smoothing matrix.
- Baryons b (dust with a velocity potential; also light and neutrinos) on g. Cold c on lapse N exp(-eta), same h, same shift (this is NWT9's g_c).
- **The condition is E4's, unchanged: it acts on the FULL trace of the momentum, pi = q(t) sqrt(h).** So the K that the range term reads is not the geometric expansion but the function K(p, eta) above: uniform up to a shift of order n e eta^2,
  e = xi (K/K0)^(n-2). The geometric expansion is K + (3/2) L_c / N.
- Second form, only counted, for information: the condition on the metric part, K(p, eta) = k(t). It contains eta. It would be the one allowed change if the first form fails to close.
- q(t): a monotone function that only labels the leaves. Claim to check: homogeneous L_c = 0 follows from keeping the Hamiltonian constraint, so Friedmann's equation is the ordinary one and no free function is left.

Variables: h (6), pi (6), N, eta, phi and their momenta, sigma_b, p_b, sigma_c, p_c. Expected constraints: 3 first class (space), 8 second class (p_N, p_eta, p_phi, H_N, E_eta, E_phi, C, chi = {C, H} - q' sqrt(h)).

## 2. Plan

| test | how | tolerance |
|---|---|---|
| T1 | bracket matrix of the 8 constraints from exact second derivatives (automatic differentiation) on a 2-D periodic lattice, 3x3 and 5x5, galaxy gradient plus a second at an angle; backgrounds both off and ON the constraint surface; with and without baryons and cold; 2 deepened variants (cold dominated, large eta). Count = (phase space - 6 - rank)/2 | singular values above 1e-7 of the largest count; a gap of 1e3 to anything dropped. phi -> phi + const is a global symmetry: one zero pair for the whole lattice is allowed and named. Repeated with finite differences at three steps, and in single precision |
| T1 sign | waves on a locally uniform background with streams at an angle to the field, all k, from the quadratic action: kinetic form of what is left, growth rate not rising with k | growth^2 at most 1.01 of full-law clumping |
| T2 | quadratic action on the expanding universe, all k from 0 up: determinant never zero. Wells: spherical static solution, how many solutions exist, lowest eigenvalue of the coupled operator for l = 0, 1, 2, and the sign of the lapse equation's zeroth-order term at every radius; scan of cold density up to 1e8 of critical and of heavier wells | one solution, eigenvalue > 0, one sign |
| T3 | H constraint, eta equation and the slicing equation with baryons, cold, radiation, Lambda, z 0 to 1100 | 0.5 per cent; lapse positive and finite |
| T4 | the full linear system from the action (sympy), k with horizon terms kept, start a = 1e-3, NWT9's web field; compared with the same system without law and range term | lines of the spec; NWT26's reduced equations returned to 5 per cent of the excess |
| cold part (asked by the coordinator after the freeze, no test) | growth of the cold part over standard at k 0.05, 0.2, 3 and z 3, 2, 0 | flag above 2 per cent |
| T5 | spherical static equations with K(p, eta) inside; law ratio at 0.5 and 1 Mpc at z 0 and 0.2; Psi - Phi from the action; K inside galaxy and cluster | 10 per cent |
| T6 | the linear response to a source moving at v, from the action | 10 per cent |
| T7 | tensor waves from the quadratic action; alpha1, alpha2 from the response to a slowly moving source; W at Saturn from model A's stored rows (CARRIED) | spec |
| T8 | the T5 code at z 2.5, 1e10 Msun, 10 kpc | 0.90 |
| T9 | positivity n(n+1)/2 e eta^2 < 2/3 with K(p, eta), at every radius of the T2 wells; lowest eigenvalue; growth with frozen wells | spec |

xi at NWT26's lens edge, taken from its printed table: n 6: 1.59e4 / 1.44e4; n 8: 1.29e4 / 1.17e4; n 10: 1.05e4 / 9.5e3. Wells: Hernquist baryons (galaxy 1e11 Msun, scale 2 kpc; cluster 1e14, scale 0.1 Mpc), and a cold halo 5.41 times heavier (it only enters where it does not cancel).

**Known answers:** condition dropped, the count must rise; law on all mass without range term, growth 4.76 / 5.40 at z 2 within 10 per cent (NWT3 used another web average); xi = 1e16, standard growth; xi = 0 and W = 0, GR (2 tensors).
**MUTATE:** the condition dropped: T1's count rises, the word changes, exit 1. A second one: cold put back on g.
**Word:** as in the spec. Basis printed per test: COMPUTED, CARRIED or HAND; anything whose deciding step is not computed here is treated as HAND.

## 3. Hand estimates and outside numbers known before freezing (disclosed)

- Coupled zeroth-order terms: the cold density cancels between the lapse and eta equations up to terms of relative size 1e-5. On a flat uniform background the leftover quadratic form in eta is
  x (3/2)/(1+x)^2 - 1/2 (units of the density, x = 4 k^2/(3 rho)), at most -1/8: one sign even without the range term. So T2 should hold on the universe.
- T9: SYN4's 2/3. At n = 10 the worst T2 well (cluster, z 2.5) is 3 times under.
- alpha2 without a screen would be over the line at Saturn, so T7 leans on the carried screen.
- NWT26R's final review, passed on by the coordinator: the member passes reach and growth at n 8 and 10 on both footings, n 6 on canonical only; with the free clock no growing wave in still round wells, K lowered there by 15 to 30 per cent.
  That is another clock, so T9 and K in wells are computed here and nothing is carried. Collapse and fast members were not run there.
- Expected: HEALTHY EXCEPT HAND (T7) 0.55; FAILS 0.25 (T1 on the constraint surface or T2 most likely); NOT EVALUABLE 0.2.

Termination line: SYN; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
