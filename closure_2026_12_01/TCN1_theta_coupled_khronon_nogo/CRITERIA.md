# TCN1 CRITERIA (frozen before any script or number of this lane)

Lane: Neon's no-go claim for theta-coupled khronon actions. The owner said "Yes, swing it". Folder
closure_2026_12_01/TCN1_theta_coupled_khronon_nogo/. TEST lane. It adopts nothing. Rule 6 stays ADOPTED. kappa = 1/2
and 5.41 FITTED. Footings: canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, never pooled. The K(Q) sector is
cold dark energy, a gravitating field, never a particle. No Gaia DR4 seal, scorer or prereg file is read or touched.

Collision check made before writing: `ls closure_2026_12_01/` shows no TCN1; `git log --all --oneline --grep=TCN1`
is empty.

## 0. The class and the claim, as given (Neon; verified here, not assumed)

S = c^4/(16 pi G) ∫ sqrt(-g) [ R + alpha_a a_mu a^mu - (beta/2) theta^2 f(a/theta) + K(Q) ] + S_m, mostly plus,
f(0) = 1, f'(0) = 0, alpha_a = 2, u the khronon unit normal, theta = nabla.u, Q = sqrt(-(d tau)^2), K_2 = K''(Qbar)/2 > 0.

- Part A: pinning Pi_theta = -beta theta g(s), g = f - s f'/2; a/thetabar = s/g(s); mu = (beta/8) f'(s)/s;
  single-valued f needs beta >= (4/9) C[mu] (a0/(c H0))^2, C[mu] = sup_x [x^3 mu'(x) - ∫_0^x t^2 mu'(t) dt];
  C >= 1/12 for concave mu (mu(0)=0, mu'(0)=1, mu''<=0, mu(inf)=1), saturated by mu_ext; claimed C(standard) 0.2146,
  C(L3) = 1.
- Part B: Neon's L2 and omega^2 = beta/(4 - 3 beta) k^2 [(2 - alpha_a) k^2 - K_2]/(alpha_a k^2 + K_2); tachyon at
  alpha_a = 2; Gamma_max^2/H^2 = 3 beta/(4(4 - 3 beta)) Omega_DM/c_dust^2; table at z 1100 (c_dust^2 <= 1e-5):
  3.04 / 3.67 at the floor, 10.56 / 12.78 for L3; K_2 = 0 "matches BPS"; ghost-free for beta < 4/3; beta = 0 gives
  omega^2 = 0; no alpha_a < 2 rescue (needs 2 - alpha_a > 100).

Pre-read (to be tested, not assumed): in Newtonian gauge delta theta carries -3 Psidot besides the k^2 pi term, which
Neon's L2 drops; BPS's spin-0 speed then gives (4 + 3 beta) and no upper ghost bound. Before this file, BPS 2010
(arXiv:1007.3503v1) section 5.1, eqs. (5.1), (5.2), (5.5), (5.7), (5.8), (5.9), was read as text (pdftotext of the
arXiv PDF): eq. (5.7) omega^2 = ((lambda - 1)/(3 lambda - 1)) (2/alpha - 1) p^2, kinetic term 2(3 lambda - 1)/(lambda - 1)
in (5.2), lambda > 1 for a positive kinetic term, 0 < alpha < 2 (5.8), covariant form (5.9)
S = -(M_P^2/2) ∫ sqrt(-g) [R + (lambda - 1)(nabla.u)^2 + alpha u^mu u^nu nabla_mu u^rho nabla_nu u_rho + ...]
(mostly minus). Only section 5.1 was read; the rest of the paper is PROVISIONAL. The map used, as in L3K1:
lambda - 1 = beta/2 (BPS beta = 0), alpha_BPS = alpha_a.

## 1. Inputs, fixed now

- H0 = 67.4 km/s/Mpc, Omega_L = 0.685, Omega_m = 0.315 (the record's, HZN1). c = 299792458 m/s, Mpc = 3.0856776e22 m.
- PROVISIONAL (LCDM-processed, Planck-like, used only as Neon used them): Omega_c h^2 = 0.120, Omega_r h^2 = 4.15e-5,
  z = 1100, c_dust^2 <= 1e-5. Omega_DM(z) = Omega_c0 (1+z)^3 / E^2(z) with E^2 = Omega_m(1+z)^3 + Omega_r(1+z)^4 + Omega_L.
- beta values per footing: floor beta_A = (4/9) C[mu] (a0/(c H0))^2 with C = 1/12 (the floor), and L3K1's
  beta = (2 a0/(3 c H0))^2. Nothing is fitted.
- The record's dust normalisation: K_2 from the dust's own energy density, derived in Q2 from the action (not assumed).
  A second reading, the record's v3s convention K = mu_K^2 (Q - 1)^2 (bracket 2K, so K_2 = 2 mu_K^2 in this lane's
  bracket), is reported at mu_K = 0.1 /Mpc (isolated-lensing ceiling, PAPER68 table) and 14.8 h/Mpc (BS ceiling).

## 2. Questions, rules and words (footings never pooled)

### Q1 PART A FLOOR (script tcn1_partA.py, sympy + numerics; Lean)

- Re-derive, symbolically: Pi_theta, a/thetabar = s/g, mu = (beta/8) f'/s, and the single-valuedness condition
  (ds/dx > 0 for all x) in the form beta > (4/9) (a0/(c H))^2 [x^3 mu' - I(x)], I = ∫_0^x t^2 mu'.
- Prove C >= 1/12 for the stated class (pen proof written in RESULT.md; the algebraic steps in Lean).
- Check mu_ext: h(x) <= 1/12 for x <= 1/2 and h = 1/12 for x >= 1/2 (sympy exact, Lean).
- Compute C numerically (grid to x = 1e4 plus asymptotics) for: standard mu x/sqrt(1+x^2); simple mu x/(1+x); L3 mu.
  Report concavity of each.
- Floor numbers per footing: beta_floor, beta_L3.
- Words: **FLOOR HOLDS** if the derivation, the bound, the saturation and the numbers (C(standard) to 2e-3 of 0.2146,
  C(L3) to 1e-3 of 1, beta_L3 to 3 sig. fig. of 9.08e-3 / 1.326e-2) hold. **FLOOR HOLDS WITH A CORRECTED STEP** if
  the bound holds but a stated step or number is wrong. **FLOOR FAILS** if C >= 1/12 fails for some admissible mu.

### Q2 PART B DISPERSION (script tcn1_partB.py, sympy)

- From the covariant action, on a Minkowski background with K(1) = K'(1) = 0 (an exact solution), compute
  sqrt(-g) [R + alpha a^2 - (beta/2) theta^2 + K(Q)] to second order for scalar perturbations depending on (t, x),
  with the general metric (Phi, B, Psi, E) and tau = t + pi. f enters only through theta^2 at this order because
  a/theta -> 0 on FRW with f'(0) = 0 and mu(0) = 0 (f''(0) = 8 mu(0)/beta = 0); this step is checked symbolically.
- Newtonian gauge (B = E = 0): fields Phi, Psi, pi; plane waves; solve det = 0 for omega^2.
- Second gauge: unitary (pi = 0, E = 0): fields Phi, B, Psi. The omega^2 roots must equal Newtonian gauge's exactly
  (sympy simplify to 0). If they differ, the word is FAILS (derivation not gauge consistent) until fixed by amendment.
- The dust gradient term: on FRW, K'(Qbar) != 0 adds -(1/2) K' |grad pi|^2-type terms. It is added as a separately
  reported correction, with its coefficient fixed by the dust's own sound speed c_s^2 = K'/(Q K''); its normalisation
  and the K_2 <-> (Omega_DM, c_s^2) relation are derived from the FRW background of the same action (energy density
  from the variation with respect to the lapse). Other O(K' ~ K_2 c_s^2) non-gradient terms are dropped (stated).
- Report omega^2(k) exactly. Compare with Neon's: say which factor differs.
- Words: **DISPERSION AS CLAIMED** if Neon's omega^2 is reproduced exactly; **DISPERSION CORRECTED** if the structure
  (tachyon sign at alpha_a = 2) holds but a factor differs; **DISPERSION FAILS** if the sign structure differs.
- K_2 = 0 limit vs BPS (5.7) with lambda - 1 = beta/2: known answer KA-B1.

### Q3 TACHYON (script tcn1_frw.py)

- (a) Corrected dispersion at alpha_a = 2, beta > 0, K_2 > 0: sign of omega^2 for all k > 0, Gamma_max analytic.
- (b) Gamma_max/H at z = 1100 per footing for beta_floor and beta_L3, Omega_DM and c_dust^2 = 1e-5 (PROVISIONAL).
- (c) Reduced FRW ODE: the subhorizon single-field action a^3 [T(k/a) Psidot^2 + U(k/a) Psi^2] from Q2 (with the
  dust gradient term), K_2 constant (K'' fixed as Qbar -> 1; checked: K' ∝ a^-3), c_s^2(a) = its own background value,
  H(a) from section 1. Integrate ln Psi from z = 1100 to 0 (Riccati form) for comoving k = 0.1, 1, 10 h/Mpc, per
  footing, beta_floor and beta_L3. Report e-folds N. Stated limitation: this is a quasi-Minkowski reduction with
  Hubble friction and redshifting k, not the full FRW perturbation theory (terms O(H/k, H^2/Gamma^2) dropped).
- Words: **THETA-COUPLED BRANCH ELIMINATED (TACHYON)** if (a) is tachyonic for all k and (c) gives N > 10 for every k
  listed on both footings at beta_floor (the weakest beta); **STABLE** if (a) has no tachyon; **NOT EVALUABLE** if a
  known answer fails. If (a) is tachyonic but some N <= 10: **TACHYONIC, NOT ELIMINATED AT <k>**.
- Reported: the K_2 window. Gamma_max <= H0 today requires K_2 <= K_max; with K_2 constant, the implied c_s^2 at
  z = 1100 is reported (if > 1, no window).

### Q4 BETA = 0 (v3s structure)

- The same L2 at beta = 0, alpha_a = 2 (v3s's -2J(Y) gives a^2 coefficient 2 at Y -> 0, checked from J's expansion),
  K_2 > 0, with the dust gradient term. Compute omega^2(k) and the maximal growth rate.
- **V3S HIT** if there is a mode growing faster than sqrt(4 pi G rho_dust) (the dust's own Jeans rate) or a vanishing
  kinetic term (strong coupling) on FRW at linear order in this sector. **V3S UNTOUCHED** otherwise; any growth bounded
  by the Jeans rate is reported with its size and k range (e.g. loss of sub-Jeans pressure support), not graded as a hit.
- Scope stated: v3s's P covector and switched gamma_L term are not in this analysis.

### Q5 ALPHA_A < 2 RESCUE

- For alpha_a = 2 - delta: the tachyonic band k^2 < K_2/delta and its maximal rate. The rescue needs, at z = 1100,
  band rate <= H. Compute the delta needed per footing, beta_floor and beta_L3. The static floor becomes
  mu(0) = delta/2 (checked: G_N = G/(1 - alpha_a/2)).
- **RESCUE FAILS** if the needed delta gives mu(0) > 0.01 (no deep-MOND floor) or alpha_a < 0. **RESCUE POSSIBLE**
  otherwise. Neon's "> 100" is compared.

### Overall word for the class (per footing)

- **CLASS CLOSED (theta-coupled, beta > 0)** if Q1 holds (with or without a corrected step), Q3 ELIMINATED and Q5
  RESCUE FAILS. Otherwise **CLASS OPEN AT <question>**. The word applies to beta > 0 extensions; v3s's own word is Q4.

## 3. Known answers (before grading)

- KA-A1: mu_ext gives C = 1/12 exactly. KA-A2: L3's C = 1 reproduces L3K1's beta 9.08e-3 / 1.326e-2.
- KA-B1: K_2 = 0 gives BPS (5.7) with lambda - 1 = beta/2, i.e. c_s^2 = beta (2 - alpha_a)/(alpha_a (4 + 3 beta)) as
  read (stop Q2 if the derivation disagrees with the read formula).
- KA-B2: GR + dust (alpha_a = 0, beta = 0): omega^2 = c_s^2 k^2 - 4 pi G rho to leading order in c_s^2, and
  c_s -> 0 forces Psidot = 0 (Psi constant).
- KA-B3: Newtonian and unitary gauges give the same omega^2.

## 4. Twins that must bite

- TW1 decoupling limit Phi = Psi = 0 (Neon's own wrong twin): bites if it gives omega^2 > 0 (no tachyon).
- TW2 delta theta without -3 Psidot: bites if it returns Neon's (4 - 3 beta) and differs from the corrected result.
- TW3 sign of K_2 flipped: bites if the large-k tachyon disappears.
- Lean mutant TCN1_MUTATE.lean must exit 1.

## 5. Lean certificate

TCN1.lean in fable_independent_2026/lean_2026 (`lake env lean <path>`), exit 0, proves at least:
- the mu_ext identities: x^3 (1/(4x^2)) - (x/4 - 1/12) = 1/12 (x > 0); 2x^3/3 <= 1/12 for 0 <= x <= 1/2;
- the optimisation step: if 1 <= 4 x0/3 + C/x0^2 for x0 = 1/2 then C >= 1/12; and the integral bookkeeping identity
  2 (x0/3 + (x0^2/3 + C/x0)/x0 - C/(2 x0^2)) = 4 x0/3 + C/x0^2;
- the dispersion algebra: with pi eliminated, the kinetic coefficient 6 + 8/beta = 2(4 + 3 beta)/beta (corrected),
  Neon's -6 + 8/beta = 2(4 - 3 beta)/beta, the tachyon sign at alpha_a = 2 for beta, K_2, k > 0, and the K_2 = 0 BPS
  match; adapted to whatever Q2 derives (changes recorded in AMENDMENTS.md before any graded number).
TCN1_MUTATE.lean states wrong versions and must exit 1.

## 6. Change control

Changes after this commit go in AMENDMENTS.md, marked "before any graded number" or POST HOC; POST HOC readings are
kept apart in RESULT.md. Compute modest (nice, single thread). Explicit-path commits only. No register row unless the
record's register rules require one for this kind of lane (L3K1, a test lane of the same kind, added none).
