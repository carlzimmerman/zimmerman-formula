# CKC1 frozen criteria: a covariant carrier of the crossing count (H10 door)

Frozen 2026-11-29 UTC (2026-11-28 EST), after INVENTORY.md, before any script or graded number. Scratch lane,
untracked; writes only in closure_2026_11_28/CKC1_count_key_carrier/. Later changes go to AMENDMENTS.md, marked POST
HOC. Cold dark energy is a gravitating field component, never a particle; no particle and no kinetic (phase-space)
sector is added (CPF1 A11). Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, side by side, never averaged.
kappa = 1/2 FITTED; not theory closed. CANDIDATE is never a result.

Disclosed before freezing (hand estimates in conversation, no script): at log M_b 9.4, R_k 42 kpc, mu_in 1 per Mpc the
switch cost at fixed charge is ~3e2 v_f^2 per unit charge against an infall budget of ~2 v_f^2; a density-spike trigger
needs a stiff branch of ~5e11 per Mpc; a Press-Schechter collapsed fraction at z 20 of order 0.5. These motivated the
tests below; the lines were not tuned to them.

## 1. Setting and fixed inputs

- Newtonian reduction of the record: dust part of the charge rho_d = mu^2 h / (4 pi G) (h = clock offset, a potential;
  CPF1 cpf1_screen.py convention), c_s^2 = h, dust energy per unit charge h/2 at fixed charge.
- Cells: log M_b 9.4, 10.45, 10.7, 10.9 (KiDS masses), k = 2, 3, z = 0, R_k read from
  c21/CPF1_clock_past_the_fold/cpf1_screen.json key "b2" (record); C_law(r) = X(r/r_M) M_b,
  X(x) = (sqrt(1+4x^2) - 1)/2, r_M = sqrt(G M_b / a0), v_f^2 = sqrt(G M_b a0). SI: G = 6.67430e-11, Msun = 1.98847e30 kg,
  kpc = 3.0856775814913673e19 m.
- mu_in = the KiDS ceiling 1.00 (canonical) / 0.765 (alt) per Mpc (the softest-allowed is the cheapest; any smaller
  mu_in costs more). mu_out lines 198 (z 3400) and 8.89e6 (BBN) per Mpc.
- Infall budget per unit charge, generous: KE_max = G (60.5 M_b) / R_k (the whole turnaround patch, 1 + 59.5 M_b,
  concentrated inside R_k, infall from infinity).

## 2. Universal lemma U1 (applies to every carrier)

- U1-sym (sympy): with u_K(n, s) = K n / (2 mu(s)^2), K = 4 pi G, mu an ARBITRARY function of any carrier variable s:
  the change at fixed n from mu_out to mu_in equals (K n / 2)(mu_in^-2 - mu_out^-2), independent of mu's shape and of
  the path; T_K = du_K/ds = -K n mu'/mu^3; p_K = n^2 du_K/dn = K n^2/(2 mu^2). Residuals must be exactly 0.
- U1-PAY per cell and footing: c_in = h_in/2, h_in = 4 pi G rho_law(R_k) / mu_in^2, rho_law = (dC_law/dr)/(4 pi r^2).
  PAYABLE iff c_in <= KE_max. Reported: c_in / v_f^2, KE_max / v_f^2, their ratio.
- U1-TOL: the switch with a mismatch delta = N_d / N between the local charge and the law's slaved held charge costs
  c_in delta^2 and carries p = delta^2 rho_law h_in / 2. delta_pay = sqrt(KE_max / c_in); delta_T2 from the pressure
  share |dp/dr| / (rho_law g_law) <= 0.132 (SHK1's T2 line, 10^0.054 - 1) at R_k (constant delta, central difference).
  Reported against the record's layout errors of the entropy-latched runs (SHK1 0.081-0.260 dex).

## 3. Class (a): entropy of a two-constituent medium

Construct: clock phase tau (superfluid constituent) plus a normal constituent with entropy current s^m = s u^m
(Carter-Khalatnikov; Son 2001; Nicolis 2011 finite-temperature superfluid EFT), mu_K = mu_K(sigma), sigma = s/n. Past a
fold: the weak solution conserving T^mn and N^m with Delta sigma >= 0; no free function.
- A1 (sympy): Rankine-Hugoniot for a shock into cold upstream (p1 = 0, e1 = 0), general EOS, post-shock rest frame:
  e2 = u^2/2 and p2 / (rho2 e2) = 2/(r - 1), r = rho2/rho1. Residuals exactly 0.
- A2: U1-PAY and U1-TOL (switch at fixed dust charge).
- A3 (with S2 imposed by rule, the heat left): pressure-share proxy phi = Gamma e_res / (v_f^2/2), Gamma = p/(rho e).
  Gamma_max = 0.132 (v_f^2/2) / e_res at SHK1's e_res = 0.39 and 0.56 v_f^2; r_min = 1 + 2/Gamma_max (A1). Line:
  r_min <= 4 (what a gamma = 5/3 medium gives) would mean an ordinary EOS keeps the heat's pressure under the line.
- A4 (logic, written proof): shock-or-cross dichotomy. In a single-valued medium a gradient catastrophe continues
  either multi-valued (impossible for one field) or as a weak solution; entropy is produced only in the latter. So the
  medium is collisional at every fold, which is SLR2a K1(c)'s H11 failure, and the carrier reads "shocked", not "crossed
  k times".
- Word (a): **CARRIER CONSTRUCTED (CANDIDATE)** iff A1 holds AND (U1-PAY payable in >= 1 cell per footing OR
  delta_T2 >= 0.205, the smallest SHK1 layout mismatch) AND r_min <= 4 at both e_res values AND A4 does not hold.
  Otherwise **NO CARRIER IN THE CLASS** (class: advected entropy of a single-valued two-constituent medium; lemmas named).
  **NOT EVALUABLE** if A1's sympy residual is not 0 or KA1 fails.

## 4. Class (b): geometric / label carriers

- B1 (sympy + grid): 1D Zel'dovich map x = q + D f(q), f = -sin q. J = 1 - D cos q > 0 for D < 1; dv/dx = D' f'(q)/J
  diverges as D -> 1 at the J-minimum (gradient catastrophe): the regular single-valued domain ends there, and its Morse
  index is 0 at every point and time in it. Number of preimages of x: 1 for D < 1, 3 in a band for D > 1 (grid count).
- B2: labels phi(x) = q(x): d phi/dx = 1/J -> infinity at the fold; for D > 1 phi is triple-valued; any single-valued
  selection is discontinuous (a weak solution: class (a) or adhesion A12). smooth mu_K(J) = own density (R33);
  sign J = parity (NG-P); multi-valued labels = SLR2a K1(a2) / O1(e) (H8); kinetic = particle sector (A11).
- Word (b): **NO CARRIER IN THE CLASS** if B1 and B2 hold. **CANDIDATE** if a local functional of a regular single-valued
  clock or label field reads n >= 1. **NOT EVALUABLE** if the sympy or grid check fails.

## 5. Class (c): hysteresis (two-branch free function)

- C1 (sympy): F(phi; y) = phi^4/4 - phi^2/2 - y phi. Roots of dF/dphi = 0; spinodals y_s = +-2/(3 sqrt 3); energy jump
  Delta F at the spinodal != 0. (i) An algebraic phi has no time derivative in its equation, so switching roots at any
  instant is a solution: evolution not unique (H12 well-posedness) unless a continuity rule is added (a rule, not an
  action). (ii) Delta F needs a channel: DSW1 C4 (non-conservative) or class (a). A kinetic phi is DSW1 C1L (NG-L).
- C2: a two-branch function stores one bit; it can key k = 1 only (CSK1 k = 1: FAILS H7). k >= 2 needs k + 1 branches,
  a staircase = DSW1 C1L.
- C3 (spike trigger, y = own density): ordering conditions (i) rho_bg(t) < rho_up for all t >= t_init, t_init <= BBN;
  (ii) every element to switch reaches rho_up at its fold; (iii) rho >= rho_low in the held halo to the reach.
  rho_bg = 5.41 x Omega_b h^2 x 1.8785e-26 kg/m^3 (1+z)^3 with Omega_b h^2 = 0.0224 (PROVISIONAL measured input),
  z_BBN = 4.26e8 (T = 0.1 MeV), z 3400. Spike bound of a barotropic stiff clock (Bernoulli, enthalpy h = 4 pi G rho/mu^2):
  rho_max = mu_out^2 KE / (4 pi G), KE = (1000 km/s)^2/2 (generous). mu_req = sqrt(4 pi G rho_bg(BBN) / KE). Reported
  against 8.89e6 per Mpc (C*'s mu_out); PASS of C3 iff mu_req <= 8.89e6.
- C4: U1 applies to the branch jump at fixed charge.
- Word (c): **NO CARRIER IN THE CLASS** if C1 holds (ill-posed or non-conservative for an algebraic branch; NG-L for a
  kinetic one) or C2 holds, together with U1-PAY unpayable in every cell. **CANDIDATE** iff a two-branch construct is
  conservative, well-posed, keys k >= 2 and U1 is payable. **NOT EVALUABLE** if the sympy check fails.

## 6. Reported screen, all classes (not graded): G-micro

Any count carrier fires in every collapsed object above the stiff branch's Jeans mass. Press-Schechter fraction of the
charge in collapsed objects at z 20 and z 6 above M_J (physical Jeans length 2 pi / mu_out, constant), BBKS transfer,
A_s 2.1e-9, n_s 0.965, h 0.674, Omega_b h^2 0.0224, Omega_c = 5.41 Omega_b (all PROVISIONAL; CMB-fitted inputs used
only as a rough estimate). mu_out = 198 and 8.89e6 per Mpc. Reference line 0.01 (H13 analogue). sigma8 printed as a
sanity value.

## 7. Known answers (all must pass, else the lane is NOT EVALUABLE)

- KA1: CPF1 "b2" mu_star and held_frac_kids, 16 entries, independent code: max relative difference <= 1e-3.
- KA2: C_law(R_k) vs CPF1 json "b2" C_law: <= 1e-6 relative.
- KA3: X(60) = 59.5021 (RRG1 KA2) to 1e-4.
- KA4: SHK1 proxy (gamma - 1) e_res / (v_f^2/2) at e_res 0.39 / 0.56 equals the record's 0.52 / 0.74 within 0.01.
- KA5 (SI): v_f at log M_b 9.4 / 10.45 / 11.5 = 75 / 137 / 250 km/s canonical, 78 / 143 / 262 alt (SHK2 RESULT.md:62)
  within 1 km/s.

## 8. MUTATE twin (separate outputs ckc1_MUTATE.out / .json)

- M1: h with G in place of 4 pi G: KA1 must FAIL.
- M2: mu_in = 8.89e6 per Mpc (no switch): U1-PAY must turn PAYABLE in every cell.
- M3: RH with upstream pressure p1 = rho1 u^2 kept: the A1 identity e2 = u^2/2 must fail.
A twin that does not bite is reported as such.

## 9. Lane word and priors

Lane: **NO CARRIER IN THE CLASS** if all three classes are; **CARRIER CONSTRUCTED (CANDIDATE)** if any class is;
**NOT EVALUABLE** if a known answer fails or a class is NOT EVALUABLE and none is CANDIDATE.

| word | (a) | (b) | (c) | lane |
|---|---|---|---|---|
| NO CARRIER IN THE CLASS | 0.80 | 0.92 | 0.80 | 0.70 |
| CARRIER CONSTRUCTED (CANDIDATE) | 0.08 | 0.03 | 0.08 | 0.12 |
| NOT EVALUABLE | 0.12 | 0.05 | 0.12 | 0.18 |

Compute: one process, nice 19, < 1 GB, < 5 min. Adopts nothing.
