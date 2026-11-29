# DEX1 FROZEN CRITERIA: a dark-energy exchange term to pay the switch of candidate C* (scratch, 2026-11-21)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed. Written before any DEX1 script
exists and before any DEX1 number. Cold dark energy is a gravitating field component, never a particle. Footings
canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, graded separately, never pooled. Adopts nothing.

## 0. Disclosures (hand work done before this file was hashed)

- Read: ACT2 RESULT.md + act2_numbers.json (cell list, W_sw range), CBK1 criteria / script / cbk1.json (LCDM sigma and
  primary case), X54 README + FROZEN_CRITERIA (model family), R541A-E RESULT heads, census_A rows C26 / C38-C40 / R37,
  X6 README, EQUATIONS_IN_ORDER sections 0-1 and row 3.1, PAY1 RESULT line 105.
- Hand expectations (not graded, may be wrong): cosmic amount drawn Omega_drawn ~ 1e-10 to 1e-7 of critical; a pinned
  vacuum hole (form ii-a) pushes on the held field with a force equal to the held field's weight in the deep regime
  (ratio ~ 1, derived by hand on the law profile: e = (a0^2/K)(-s - ln(1-s)), s = G Q(<r)/(r^2 a0)); a rolling-scalar
  exchange (form ii-b) leaves a local dark-energy change ~ 1e-13 and needs 1 + w only above ~1e-6 to 1e-5.

## 1. Step 1: what the record closed (decided by reading, before numbers)

Pre-registered reading, to be confirmed with file:line in RESULT.md:
- R541A (clock-matter couplings -alpha rho_b f(Q), beta (Q-1) T): couplings to MATTER; closed on making the cold share
  (R_cold = 0, MICROSCOPE / Cassini). Not dark energy.
- R541B (a potential V(tau) on the clock): a decaying vacuum dumped into the clock's DUST, early, to MAKE the cosmic
  share; label TRADES (not an exclusion).
- R541C (Gauss-Bonnet source), R541D (baryon current), R541E (B - L current): sources of the cosmic amount; EXCLUDED.
- A.C26 = X54: a smooth background exchange Q = xi H rho_c (or xi H rho_DE) at ALL epochs, along the cold 4-velocity;
  EXCLUDED BEYOND xi in [-0.0035, +0.0011].
- A.C38 = X6 (a separate dust coupling), A.C39 = X57 (exclusion mechanisms coupling to matter), A.C40 = feedback
  energy couplings (ER1, PG1, DR9, OC1, X31).
- Expected decision: an exchange that is zero for n < k and acts only at an element's k-th crossing, drawing the
  switch's work W_sw (not making charge), is NOT the same class as any of these. Its cosmic average is a C26-type
  exchange and must sit inside the xi band; that is checked (K-DESI and the xi equivalent), not assumed closed.
- If reading the cited lines shows a localised-at-the-switch energy exchange IS one of these classes, the word is
  "ALREADY CLOSED (<lane>)" and the lane stops.

## 2. Candidate forms

Base: ACT2's L_ACT2 in reading (O) (count n a rule; mu_K(n) = mu_out for n < k, mu_in for n >= k). Its non-conservation
at a switch is the Noether term of the explicit n-dependence, d_mu T^mu_nu(clock) = -(dL/dn) d_nu n, whose energy
integral at an element is W_sw (ACT2 E2).

- (i) rho_DE enters W or mu_K. mu_K^2 -> mu_K^2(n, psi) or W -> W(P; b) with b = rho_DE (Pi^6-blend style), where
  rho_DE is either the constant (as in the action) or V(psi) of a dark-energy scalar psi.
- (ii-a) exchange with a pure vacuum (w = -1 exactly, interacting vacuum V(x)): d_mu T^mu_nu(vac) = -d_nu V = +j_nu,
  V drops by the switch's local energy where n crosses k.
- (ii-b) exchange with a rolling dark-energy scalar phi (canonical, V(phi), phidot != 0): the switch's energy density
  rate q (>= 0, nonzero only where n crosses k) enters as
      d_mu T^mu_nu(clock) = +q u_nu^(phi) ...(injection, ACT2's own),  d_mu T^mu_nu(phi) = -(that),
  i.e. Box phi - V'(phi) = q / phidot (in phi's rest frame, u^(phi) = -d phi / |d phi|). Equation level (no action:
  ACT2 showed reading V is ill-defined and reading M is a ghost).
- (iii) AC2q: the clock IS the dark-energy scalar (EQUATIONS_IN_ORDER section 1, AC2q).

## 3. Checks (each form)

- K-CONS: total energy conservation (dark energy + clock + matter) with sympy. Toy: one element, clock energy
  H_c(t) with a smooth coefficient step mu^2(t) at fixed momentum, plus the dark-energy sector with the form's exchange.
  PASS iff d/dt (H_c + E_DE) residual simplifies to 0 for arbitrary step profile. For (ii-a) also the covariant
  identity d_mu(-V g^mu nu) = -d^nu V (Bianchi). A structural nonzero residual => "NOT CONSTRUCTIBLE (conservation)".
- K-HEALTH: no ghost / gradient instability on both sides of the switch (clock: inherited from ACT2 C1-C4 unchanged
  iff the form does not alter the clock's equations); dark-energy sector stays healthy: (ii-b) needs phidot^2 > 0, so
  1 + w > 0 at the switch epochs. Report the minimum 1 + w_min needed so that the sourced perturbation stays linear,
  |grad dphi| <= 0.01 phidot / c at the switched region's edge R_k (flux condition). PASS iff 1 + w_min <= 1e-3
  (indistinguishable from Lambda for present surveys). Exact Lambda (1 + w = 0) is stated as excluded by the form,
  not as a failure of the check. The DESI CPL means' phantom range (w < -1) is reported, not graded.
- K-EARLY: n = 0 => exchange identically zero (W1 / BBN / CMB untouched). Structural.
- K-STATIC: after the exchange, the static law (row 2.5 / ACT2 A2) changes by at most 1e-3 relative (force on the held
  field relative to its weight N g, max over the law profile at x = r/r_M in [1, x_k], ACT2 cells, both footings).
  Failure phrase "BREAKS THE STATIC LAW".
- K-DESI: cosmic draw Omega_drawn(t) = W * (v_f/c)^2 * Omega_bgal * S(a), with
  W in [3.12 (min net), 10.22 (max gross W_sw)] M_b v_f^2 from ACT2's outputs, v_f in [50, 300] km/s (wide, baryon-weighted),
  Omega_bgal in [0.003, 0.006], timing S = CBK1's Madau shape and step at z = 1. The drawn energy is held with the
  galaxies (a^-3). Score with CBK1's machinery (rho_eff, CPL projection z 0-1.5, Mahalanobis on the three DESI DR2
  chains). PASS ("DESI-safe") iff |sigma - sigma_LCDM| <= 0.01 on all three SN sets at the upper corner. Also report:
  the direction (toward / away from the chain means), the xi equivalent against [-0.0035, +0.0011], and the
  dark-energy-only w0 shift.
- NEW: state any observable beyond form B (or "none measurable").

## 4. Words (per form, per footing)

- "EXCHANGE TERM EXISTS (healthy, DESI-safe)" iff K-CONS, K-HEALTH, K-EARLY, K-STATIC, K-DESI all PASS (for (ii-b),
  with the mandatory qualifier "for a rolling dark energy, 1 + w >= 1 + w_min; not for an exact cosmological constant").
- "EXISTS BUT <failure phrase of the first failing check in the order K-STATIC, K-HEALTH, K-DESI>".
- "ALREADY CLOSED (<lane>)" from step 1.
- "NOT CONSTRUCTIBLE (<obstruction>)" if the form cannot carry the switch's energy at all (e.g. the explicit n-step
  survives, the sector has nothing to draw, or K-CONS fails structurally).
- Lane word: the best form's word; if forms differ, all are listed.

## 5. Known answers (must PASS before any word is printed)

- KA1: ACT2 W_sw range from act2_numbers.json: canonical 3.30-9.63, alt 3.68-10.22; net 3.72-7.79 / 3.12-6.83
  M_b v_f^2 (to 0.01).
- KA2: CBK1 machinery copy: LCDM sigma 2.56 / 3.39 / 3.91 (PantheonPlus / Union3 / DESY5, to 0.01) and CBK1's primary
  case sigma 15.22 / 12.57 / 14.60 (to 0.01); zero draw gives (w0, wa) = (-1, 0) to 1e-6.
- KA3: row 3.1: a0 = kappa c sqrt(G rho_DE) at kappa = 1/2 with Planck 2018 (H0 67.4, Omega_L 0.6847) gives the
  canonical footing to 0.5 %. kappa_eff for the alt footing at the same rho_DE is reported.
- KA4: the law profile's held charge reproduces ACT2's s definition: s -> 1 at the point mass, s ~ 1/x deep.

## 6. MUTATE twin (must change a word)

MU1: flip the sign of the exchange in the dark-energy equation (dark energy GAINS what the clock gains). K-CONS for
(ii-b) must fail (residual != 0) and (ii-b)'s word must become "NOT CONSTRUCTIBLE (conservation)". If no word changes,
the twin is reported as NOT BITING and the lane says so.

## 7. Limits declared now

Newtonian order for the galaxy side; spherical; point-mass baryons (ACT2's cells). The spatial (momentum) part of the
explicit n-dependence, -(dL/dn) grad n at the switched region's boundary, is not graded here (only its existence is
noted). No download; light compute (nice 19, python3 -I -B).

kappa = 1/2 FITTED; not theory closed.
