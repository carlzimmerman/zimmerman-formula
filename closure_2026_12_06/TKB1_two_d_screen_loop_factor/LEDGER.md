# TKB1 LEDGER (one entry per item, in commit order)

X = a0^2 / (c^4 Lambda) = kappa^2 / (8 pi); kappa = 1/2 needs X = 1/(32 pi), pi-weight -1. Criteria:
`FROZEN_CRITERIA.md` (426d7128b4).

## O1: the coordinating session's observation (spherical screen cancels the 2-D 1/(4 pi))

Script `scripts/verify_o1_sphere.py` (out: `verify_o1_sphere.out`; twin `verify_o1_sphere_MUTATE.out`, exit 1: the
planted degeneracy 2l and the planted pi in the hemisphere count both bit). Known answers K1-K4 reproduced first
(S^2 heat trace 1000.3334 vs R^2/t + 1/3 + t/15 at t = 1e-3; Weyl N = 160000 = R^2 k^2 at kR = 400; 8 pi X = 0.25 at
both footings separately; EQN1 menu sqrt(2/(3n)); flat Dirichlet and periodic Weyl to 2e-3). About 60 MB resident.

Ledger rows checked first: K083, K356 (heat kernels: filter-blind, regulator-dependent), K078 (L4: horizon routes give
G rho r^2 / c^2 = q pi^(+-1), i.e. X even weight), K495 (CFG263), K747 (pi bookkeeping).

Result (net pi-weight of X; kappa = 1/2 needs -1):

| screen | count rule | X | weight |
|---|---|---|---|
| horizon sphere radius R | N modes below k = a0/c^2 (Weyl, and exact: count to level l is (l+1)^2) | N/3; l(l+1)/3 | 0 |
| horizon sphere | k = 2 pi a0 / c^2 | N/(12 pi^2) | -2 |
| sphere of radius L0 | k^2 = alpha Lambda | alpha/N | 0 |
| square of side L0 | Weyl area term, k^2 = alpha Lambda | alpha/(4 pi N) | **-1** |
| square / torus of side L0 | exact Dirichlet / periodic threshold m^2 + n^2 = r | alpha/(pi^2 r); alpha/(4 pi^2 r) | -2 |
| hemisphere radius R | Weyl (exact count l(l+1)/2) | 2N/3 | 0 |
| disc radius L0 / disc radius R | Weyl | alpha/(4N); 4N/3 | 0 |
| square of side R | Weyl, k = a0/c^2 | 4 pi N / 3 | +1 |
| area n A_dS | Weyl, k = a0/c^2 | N/(3n) | 0 |
| area rule L0^2 = n A_dS (no counting; EQN1's area form) | - | 1/(12 pi n) | **-1** |

**O1: SURVIVES WITH AMENDMENT.** On the spherical horizon (and the hemisphere, and any disc) the screen's own pi
cancels the 2-D 1/(4 pi) exactly: weight 0, the wrong parity, checked on the exact spectrum, not only the Weyl term.
Amendment: the single 1/pi survives only when the screen's area is a pi-free multiple of L0^2 (a square or other
polygon of side c^2 / a0), and then only in the Weyl (asymptotic) term: the exact square and torus spectra put pi^2
into every threshold (weight -2). The one other weight -1 row is EQN1's area rule itself, where the pi is the horizon
area's, not a loop's. So the parity is set by a shape choice (polygon vs round), not by the 2-D measure.

## B1: mode count on a planar screen of side L0 = c^2 / a0

Principle (frozen before the number): the screen holds exactly N two-dimensional modes with k^2 <= alpha Lambda,
alpha = 1 or 1/3. Script `scripts/verify_b1_mode_count.py` (out `verify_b1_mode_count.out`; twin
`verify_b1_mode_count_MUTATE.out`, exit 1: a wrong Dirichlet eigenvalue scale bit). Classical wave modes: no hbar.

Ledger rows checked: GB family (15 rows; K408 RV-40 "mode counting spans 161x"; K521, K563, K568, K573: channel /
polarisation counts, a retracted class), K165 (DOF counting: free O(1)), K376 (equipartition on screens: MENU), K389
(factor 8 cube: numerology).

Result:
- Weyl area term: X = alpha / (4 pi N), weight -1, kappa = sqrt(2 alpha / N). kappa = 1/2 needs N = 8 (alpha = 1) or
  N = 8/3 (alpha = 1/3, not an integer). Nothing in the construction fixes N: the pasted "1/8" is the mode number.
- Menu: alpha = 1 gives 15 integers N = 5..19 inside 0.32 to 0.68 (0.632, 0.577, 0.535, 0.500, 0.471, ..., 0.324);
  alpha = 1/3 gives N = 2..6 (0.577, 0.471, 0.408, 0.365, 0.333), none equal to 1/2.
- The Weyl term is not the count: with the boundary term (perimeter 4 L0) the count at kappa = 1/2 is
  8 - sqrt(32/pi) = 4.81 (Dirichlet) or 11.19 (Neumann), not an integer. The exact staircases at kappa = 1/2 hold 6
  (Dirichlet), 13 (Neumann) or 9 (periodic) modes for alpha = 1, each over a plateau of kappa (Dirichlet / Neumann
  (0.4426, 0.5046], periodic (0.3989, 0.5642]); 1/2 is inside a plateau, not selected by it.
- Threshold variant ("a0 is where a level enters"): X = alpha / (pi^2 r) or alpha / (4 pi^2 r), weight -2; kappa =
  sqrt(8 / (pi r)) for alpha = 1, which reaches 1/2 for no integer r (needs r = 32/pi) and reaches the decoy 1/sqrt(pi)
  at r = 8; the periodic alpha = 1/3 lowest threshold is kappa^2 = 2/(3 pi), the decoy 0.4607.

**B1: KILLED: TRADE (the mode number N, and the shape: square vs disc, O1), MENU (15 / 5 in-range values), NUMEROLOGY
("8 modes" holds only for the Weyl term, which is not a count), PARITY (the exact threshold reading, weight -2),
LEDGER DUPLICATE (GB family, K408; K165; K376).**

## B2: Casimir energy of a free 2-D field on the screen

Principle (frozen): zeta-regularised Casimir energy of a massless scalar on a 1+1 worldsheet of length L0 (periodic,
Dirichlet) or a 2+1 square torus of side L0, equated to P1 the classical vacuum energy in L0^3, P2 the same field at
the de Sitter length R, or P3 a 3+1 parallel-plate Casimir energy. Script `scripts/verify_b2_casimir.py` (out
`verify_b2_casimir.out`; twin `verify_b2_casimir_MUTATE.out`, exit 1: the planted sign of zeta(-1) bit). About 62 MB.

Ledger rows checked: K335 (RR-13, zeta / Casimir horizon zero-point energy: double-count), K083 (spectral sums:
filter-blind), K204 / K429 (O(hbar) bath drifts), K460 / K498 (the hbar obstruction).

Result:
- Known values reproduced: -pi hbar c / (6 L) (periodic), -pi hbar c / (24 L) (Dirichlet), both weight +1 with hbar.
  The 2+1 torus gives -0.71887 hbar c / L = pi * 4 zeta(-1/2) beta(-1/2), not rational x pi^e (Epstein identity
  checked at s = 2 by a lattice sum).
- P1 (classical partner): a0 = sqrt(2) 3^(1/4) Lambda^(1/4) c^(11/4) / (2 sqrt(pi) G^(1/4) hbar^(1/4)): hbar stays;
  numerically 1.2e21 m/s^2 (canonical) and 1.3e21 (alt), 31 decades above a0. HBAR.
- P2 (same field at R): hbar and pi cancel, X = 1/3, weight 0, kappa = sqrt(8 pi / 3) = 2.894, a record decoy. PARITY.
- P3 (3+1 plates, hbar cancels): 28 geometry rows (2 boundary conditions x field count g in {1, 2} x 4 plate areas x
  2 gaps; area L0^2 with gap L0 has no solution, L0 drops out). Weights spread over 2/3, -1, -2, 2, 4. The weight -1
  rows (gap L0, plate area R^2) give kappa = 8.94, 12.65, 17.89, 25.30: none near 1/2, none in range. The two in-range
  rows (0.4761) have weight 4. No row gives 1/2.

**B2: KILLED: HBAR (P1), PARITY (P2; P3 except four rows), TRADE (P3: boundary condition, field count g, plate area,
gap all chosen), MENU (P3 weight -1 values 8.94 to 25.3, none in range), LEDGER DUPLICATE (K335).**

## B3: screen stiffness / induced coefficients

Principle (frozen): the screen's one-loop induced coefficients (proper-time heat kernel, free scalar, xi = 0) against
the 4-D ones; the 2-D/4-D measure ratio; the closed-screen value of the 2-D R-term; convergent 2-D integrals I_n.
Script `scripts/verify_b3_induced.py` (out `verify_b3_induced.out`; twin `verify_b3_induced_MUTATE.out`, exit 1: a
wrong power planted in I_3 bit). About 66 MB. Script fault fixed before grading: the first run expanded the
proper-time integrals with sympy series, which returned a spurious -i pi branch term and failed the "logarithmic" check;
replaced by closed forms (E1 and its s^-2 partner) checked against mpmath at m^2 delta = 1e-6; no grade had been read.

Ledger rows checked: K356 (RR-38, heat-kernel a0/a2 ratio on dS4: regulator-dependent), K083 (heat-kernel filtered
vacuum: filter-blind), K818 (KT4: kappa^2 = pi alpha needs alpha = 1/(4 pi); "fluctuating amplitude brings T or hbar"),
K224 (2-D fermion sheets: vacuum counterterm free), K843 (KC2: heat-kernel / Sakharov premise screened, no survivor).

Result:
- Measures: d = 1..6 give 1/(2 pi), 1/(4 pi), 1/(4 pi^2), 1/(16 pi^2), 1/(24 pi^3), 1/(128 pi^3), weight -ceil(d/2).
  The 2-D/4-D ratio is 4 pi (weight +1). The measure's weight is not the observable's: the integrand and the scale
  that carries the dimension decide that.
- Convergent 2-D integrals: I_n m^(2n-2) = 1/(4 pi (n - 1)), n = 2..9. The pasted "1/8" beside 1/(4 pi) is the n = 9
  integral (an eight-propagator loop): an index, with every other n equally available, times couplings and symmetry
  factors that the construction does not fix, and a coupling that carries hbar.
- Divergent ones: the 2-D tension (1/(8 pi))[1/delta + m^2(ln(m^2 delta) + gamma - 1)] and R-term
  (1/(48 pi))(ln(1/(m^2 delta)) - gamma); MS-bar gives -1 where proper time gives gamma - 1. The coefficient beside
  1/(4 pi) is a logarithm of a cutoff and scheme-dependent. The 4-D R-term is the quadratic-cutoff Sakharov term.
- Closed screen: the 2-D R-term integrates by Gauss-Bonnet to (1/(48 pi)) 4 pi chi = chi/12: weight 0 (O1's
  cancellation again, now as topology).
- Ratio rule (2-D tension at m^2 = a0^2/c^4 against 4-D vacuum at m^2 = Lambda, with the length 1/sqrt(Lambda) chosen to
  match dimensions): hbar cancels, X = l4 / (8 pi l2), weight -1; 1/2 needs the ratio of regulator logs l4/l2 = 1/4.

**B3: KILLED: TRADE (the diagram index n, or the cutoff / log ratio l4/l2, and the matching length), PARITY (closed
screen: weight 0), HBAR (the convergent-integral route: the coupling carries hbar), LEDGER DUPLICATE (K356, K083,
K818, K843).**

## B4: 2-D conformal data on a Rindler screen and on the horizon

Principle (frozen): a 2-D CFT of central charge c_c on a Rindler screen at acceleration a0 carries thermal energy per
length u2 = pi c_c (k_B T)^2 / (6 hbar c) at the Unruh temperature; partners Q1 (same CFT on the de Sitter horizon),
Q2 (classical vacuum energy times an area), Q3 (4-D bath at the same temperature over a stated length); plus the
trace anomaly on the horizon sphere and Cardy counting. Script `scripts/verify_b4_cft.py` (out `verify_b4_cft.out`;
twin `verify_b4_cft_MUTATE.out`, exit 1: a planted factor 2 in u2 bit). About 64 MB. Script fault fixed before
grading: sympy left the free-boson integral unevaluated on the first run; replaced by the Bose integral pi^2/6 checked
numerically with mpmath; no grade had been read.

Ledger rows checked: HT family (K078 L4, K495 CFG263: only-a-and-H mechanisms cannot give 1/2), HE family (K460 RT-18,
K498 CFG264: the hbar of the 1/4), K376 (equipartition on horizon screens: MENU), K740 (van Putten: pi-odd, out).

Result:
- u2(a) = c_c hbar a^2 / (24 pi c^3): exactly one 1/pi per a^2 (the 4-D bath gives g hbar a^4 / (480 pi^2 c^7), weight
  -2). This is the one place in the lane where a single 1/pi arises from the 2-D structure itself. It comes with hbar
  and with the free number c_c.
- Q1 (same CFT at the horizon's cH): hbar and pi cancel, X = c_H / (3 c_a), weight 0; equal charges give the decoy 2.894.
- Q2 (classical partner): a0 = 3^(1/4) Lambda^(1/4) c^(11/4) / (G c_c hbar)^(1/4), 3.0e21 / 3.3e21 m/s^2 at the two
  footings (c_c = 1), 31.5 decades high. HBAR.
- Q3 (4-D bath over a length): length L0 drops a0 entirely (the rule becomes the false identity 20 pi c_c / g = 1);
  lengths 1/sqrt(Lambda) and R give X = 20 pi c_c / g and 20 pi c_c / (3 g), weight +1.
- Trace anomaly over the horizon sphere: -c_c / 3, weight 0 and a0 absent. Cardy S = 2 pi sqrt(c_c L_0 / 6) carries
  one pi, and matching it to an area brings A / (4 hbar G).

**B4: KILLED: PARITY (Q1, Q3, the anomaly), HBAR (Q2, Cardy), TRADE (c_c, c_H, g and the matching length), LEDGER
DUPLICATE (HT family K078 / K495; HE family K460 / K498).**

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
