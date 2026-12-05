# DOF1 FROZEN CRITERIA: constraint structure and degrees of freedom of form B (committed alone, before any graded number)

Information only: this lane changes no gate word and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled
(canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating
field component, never a particle. INVENTORY.md (uncommitted at this point) shows that a Dirac analysis of v3 (raw
kink, P spatial, scalar sector) exists (`reviews/v3_constraint_algebra_2026_10_23/`): for that part this lane is its
INDEPENDENT REVIEW (own code; the review's script is not imported or copied). The rest is new.

## 0. The action graded

As in FORM_B_RELATIVISTIC_THEORY.md section 2, c = 1, K = 4 pi G:
L/sqrt(-g) = [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2]/(4K) + P^m A_m - W(K|P|) - gamma_L F(Pi) + lambda n^m P_m.
Two writings are carried, because the record varied one and prints the other (INVENTORY A5):
- form S (printed): P^m A_m with A projected, Pi = div P - P.A;
- form U (varied in QX17): - P^m d_m l, Pi = div P + P^m d_m l.
They differ by terms proportional to n.P. Expected (not assumed): identical counts and spectra, lambda shifted.
Gauge: unitary, tau = t (Q = 1/N); and, for E3, the Stueckelberg form with tau a field.

## 1. Cases

- (a) mu_K = 0, gamma_L = 0.
- (b) mu_K = 0, gamma_L > 0: soft side (F = 0, Pi <= 0); Pi^6 branch (F'' = 30 A q^4 >= 0, F''(0) = 0); quadratic branch
  (F'' = 1). The blend layer is covered by "F'' > 0".
- (c) P9: mu_K > 0 (1e9 per Mpc; the count uses only mu_K > 0).
- (d) the P = 0 sector (FRW dust branch, Q-bar >= 1).
Backgrounds: B1 Minkowski (P = 0, Q = 1); B2 frozen-coefficient point with P0 != 0, A0, Pi0, F'0, F''0, N0 (WKB, the
background need not be a solution there; stated as such); B3 FRW point with P = 0 and Q-bar >= 1 (frozen, sub-horizon).

## 2. Methods (sympy, exact rationals where possible)

- **R1 linear Dirac-Bergmann.** Quadratic Lagrangian per Fourier mode (k along z, real cos/sin doubling), the general
  linear algorithm: primaries from ker M, iterate consistency, classify by rank of the constraint bracket matrix.
  DOF = (2n - 2 FC - SC)/2, divided by 2 for the doubling. All helicities at once.
- **R2 determinant degree.** Gauge-fix the spatial diffeos (h_xz = h_yz = h_zz = 0), take
  det(-omega^2 M - i omega (C - C^T) + V); DOF = deg_omega(det)/2. Roots give the dispersion relations.
- **R3 nonlinear structure.** Exact symbolic Hamiltonian density in unitary gauge; the (N, P_i, P_perp, lambda) block of
  second-class constraints; its principal symbol determinant as a function of the background; zero sets = places where
  the rank (and possibly the count) can change.
- **ADM check (item 1).** Own ADM Lagrangian (Gauss-Codazzi + the unitary-gauge identities Q = 1/N, A_i = d_i ln N,
  Pi = D.P [+ n.P terms]) vs the printed E1-E5, evaluated exactly at points on three test configurations:
  T1 Minkowski + polynomial perturbation (fields of t, z), T2 FRW with P = 0 (a(t), N(t)), T3 static spherical weak
  field (Cartesian, fields of x, y, z). E3 by the Stueckelberg route (tau varied). E5 with a minimally coupled scalar.
- **QX17B row.** J_cov = -n^m h_a^n T_mn from the printed T vs QX17B's J_adm and vs -J_adm, on 3 own configurations,
  and against the momentum constraint of my ADM Lagrangian.

## 3. Known answers (must PASS before any graded count is quoted)

- KA1 GR on B1: 2.  KA2 GR + minimally coupled scalar: 3, omega^2 = k^2.
- KA3 khronometric (unitary gauge, (1/4K) N sqrt(h) [R3 + (1 - beta) K_ij K^ij - (1 + lambda_h) K^2 + alpha a^2]): 3;
  c_T^2 = 1/(1 - beta); c_s^2 = (beta + lambda_h)(2 - alpha) / [alpha (1 - beta)(2 + beta + 3 lambda_h)]
  (GENERAL KNOWLEDGE, UNVERIFIED HERE, Blas-Pujolas-Sibiryakov 2010; checked at >= 2 rational points).
- KA4 projectable limit (lapse N(t) only, no local Hamiltonian constraint): 3 per k != 0, the scalar a dust-like
  omega = 0 pair at lambda_h = 0 ("dust as an integration constant", GENERAL KNOWLEDGE, UNVERIFIED HERE).
- KA5 P(X) scalar in flat space about X = 1: 1, c_s^2 = P_X / (P_X + 2 P_XX) (GENERAL KNOWLEDGE, UNVERIFIED HERE).
- KA6 R1 and R2 agree on every row; form S and form U agree on every count.
A known answer that fails stops the graded rows built on it; they are then reported NOT EVALUATED.

## 4. Twins (each must bite; a twin that does not bite is reported as such and the row it guards is NOT CERTIFIED)

- TW1: add eta (d_t P)^2 / 2 (eta > 0): the count must change.
- TW2: flip the sign of the mu_K^2 term: a ghost or tachyon must appear in the B1 or B3 spectrum.
- TW3: drop lambda n.P: the constraint structure (number or class of constraints) must change.
- TW4 (ADM check): a planted sign error in one printed stress term must give a nonzero residual.

## 5. Words

- **ADM row (item 1):** REPRODUCED if every residual (ADM Euler-Lagrange minus the printed equation, in the stated
  combination) is <= 1e-25 relative on all three configurations; otherwise MISMATCH (component and size reported).
- **QX17B row:** CONVENTION if |J_cov + J_adm| <= 1e-25 relative on all configurations and J_cov agrees with my
  momentum constraint; REAL MISMATCH if J_cov differs from both +J_adm and -J_adm.
- **Count per case:** an integer per space point (or "per Fourier mode"), with the constraint list and the class of each.
- **Rank surfaces:** every background locus where R3's determinant vanishes is listed as COUNT MAY JUMP; R1 on that locus
  decides COUNT JUMPS (with the new number) or RANK CHANGES, COUNT HOLDS.
- **Spectrum:** per mode, omega^2(k), labelled hyperbolic (omega^2 = c^2 k^2 + ..., c > 0 finite), zero-speed (omega = 0
  for all k), instantaneous (elliptic, no time derivative), or unstable (omega^2 < 0, with its k-scaling).
- **Linear Cauchy word per case:** STRONGLY HYPERBOLIC (evolution part, diagonalizable real symbol), WEAKLY HYPERBOLIC
  (real but not diagonalizable, e.g. an omega = 0 Jordan pair), or NOT HYPERBOLIC (omega^2 < 0 growing with k). This is a
  counting and principal-symbol statement, not a well-posedness theorem.
- The PROPOSED paragraph for the specification's section 3 is a proposal only (at most 10 lines), not applied.

## 6. Lean (optional)

`DOF1_counts.lean`: the counting arithmetic of each case and the exact rank / determinant statements at rational points;
`DOF1_counts_MUTATE.lean` must fail. Compiled with `cd fable_independent_2026/lean_2026 && lake env lean <path>`.

## 7. Compute

One or two processes, caffeinate -i nice -n 17; memory_pressure gate >= 20 % free; disk floor as set by the coordinator
(logged in DEPARTURES.md); work/ git-ignored and small.
