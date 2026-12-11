# V4K1 FROZEN CRITERIA: v4-KDBI cold sector, UV-ghost claim and eps regulator, audited in Lean and on the record

Carl's decision (2026-12-10): work all lanes; frozen data tests decide; the answer is what is certified in Lean from
first principles. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. The cold
component is cold dark energy, a gravitating field component. Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2)
never pooled. Committed alone (with the input it audits) before any script, Lean file or graded number of this lane.

Input: `closure_2026_12_10/V4K_inputs/V4_KDBI_PROPOSAL_2026-12-10.md` (an outside proposal, read as data; its claims are
its own). Sibling lane V4K2 audits a0 / kappa_GHY / W(T) / G1-G2; this lane does not.

Notation (the proposal's): K = 4 pi G; q = Y - 1; P_DBI(q) = rho_* c^2 q_max (1 - sqrt(1 - q^2/q_max^2)); x = q/q_max;
cold density rho_P = rho_* x/sqrt(1 - x^2); mu_eps(x) = (eps + x)/(1 + x); W(T) = 1/(1 + T/T_V^2). Proposal's own
parameters: rho_* = 10 rhobar_c0, q_max = 1e-5, eps = 2e-3. DBI1 (origin 1ad4c6e6c9): s(w) = w/sqrt(1+w^2),
cs2B2 = c^2 q w/(1+w^2)^(3/2), depthB2 = c^2 q (s(w_F) - s(w_e)), theorem `depth_bound_B2`.

## Item 1: does DBI1's theorem cover P_DBI(q)?

Lean (file `V4K1.lean`, imports DBI1.lean compiled from the record unchanged):
- **L1 map.** With w = x/sqrt(1-x^2) (so w = rho_P/rho_*), s(w) = x, and the proposal's adiabatic speed
  c^2 q_max x (1 - x^2) (= P'/P'') equals DBI1's cs2B2 at q = q_max; the held static depth
  Q_e - Q_F = c^2 q_max (x_F - x_e) equals DBI1's depthB2. Hence `depth_bound_B2` applies verbatim to P_DBI
  (theorem `pdbi_depth_bound`).
- **L2 eps can only slow growth.** With m = mu_eff^2 > 0, u = k^2 >= 0, 0 <= eps < 1, the proposal's growth ratio
  (m - eps u)/(m + (1 - eps) u) <= m/(m + u) (the eps = 0 ratio). So eps cannot relax any forest cap that the
  eps = 0 member must meet.
- **Reading (not Lean).** In a static held zone the proposal's own Euler equation gives grad Phi = grad Q, and rho_P(Q)
  comes from P_DBI alone: the depth relation contains neither eps nor W(T). On FRW plus linear perturbations
  T = O(delta^2) and the AQUAL term's background value is 0, so W(T) enters the quadratic action at no order.

Numbers (`v4k1.py`, both footings; KD1 footing omega_b, omega_d, h; radiation from T_CMB 2.7255 K, N_eff 3.046):
- **Growth integrator (this lane's, frozen here).** Sub-horizon Newtonian two-component linear growth from z_i = 1000
  (delta_b = delta_c = a, delta' = H delta at z_i; pressureless baryons, disclosed as favourable to clustering), with the
  proposal's own linear equations about x0 = 0:
  delta_b'' + 2H delta_b' = K (rho_b delta_b + rho_c delta_c),
  delta_c'' + 2H delta_c' = K (rho_b delta_b + r rho_c delta_c), r = (mu^2 - eps k_p^2)/((1 - eps) k_p^2 + mu^2),
  k_p = k/a, mu^2 = K rho_c/c_s^2, c_s^2 = c^2 q_max w/(1+w^2)^(3/2), w = rho_c/rho_*.
  T(k, z) = delta_m(k, z)/delta_m(k_ref, z), k_ref = 1e-4 h/Mpc.
- **Rows.** R2 forest (COLD_SECTOR_SPEC R2, lambda_hm <= 0.42 Mpc/h): T(k_hm = 2 pi/0.42 h/Mpc) >= 0.5 at z = 2 and at
  z = 3. R7: T^2(z = 0, k = 1 h/Mpc) >= 0.835. Also the record's cap as stated (c_s <= 13 km/s at the z = 2 mean,
  OSP1/DBI1) for the proposal's own parameters.
- **Wells.** DBI1's well depths (dbi1.json, both footings), ASSUMPTION E (edge at today's mean, w_e = rhobar_c0/rho_*),
  n_F at R = 27 (and 20.3 beside). Depth a member holds before n_F: c^2 q_max (s(R w_e) - s(w_e)).
- **Member scan.** q_max in 10^[-9, -2] (29 log points), rho_*/rhobar_c0 in 10^[-2, 4] (25 log points),
  eps in {0, 2e-3}. A member PASSES THE FOREST if R2 holds at z = 2 and z = 3. For forest-passing members, report the
  largest held depth and which wells it holds.

Word, item 1:
- **COVERED** if L1 and L2 compile (standard axioms, 0 sorry) and their MUTATE twins fail; else NOT DECIDED.
- **Cold sector: EXCLUDED (rows)** if (a) the proposal's own parameters fail R2 (z = 2 or 3) or R7 on either footing,
  and (b) no scanned forest-passing member (either eps) holds the KiDS log M_b 10.45 / 10.7 / 10.9 and SPARC v 190 /
  300 wells at R = 27. The rows named are the own-parameter rows that fail plus the wells every forest-passing member
  crosses. **SURVIVES** if the own parameters pass R2 and R7 and hold every well. **NOT DECIDED** otherwise, or if a
  control fails.

## Item 2: the UV-ghost claim

sympy (`v4k1_sympy.py`): write the proposal's NR quadratic Lagrangian about a uniform background with x0 = 0,
L2 = (1/2K)[ -k^2 |Phi|^2 + ((1 - eps) k^2 + mu^2) |Phi - xi_t|^2 - K rho_0 k^2 |xi|^2 ] (+ -delta rho_b Phi), derived from
the proposal's terms (Einstein-Hilbert's -|grad Phi|^2/2K; the AQUAL term's small-s limit (1 - eps)|grad Q|^2/2K;
P_DBI''/2c^4 delta Q^2; P_DBI'/c^2 times the |grad xi|^2/2 part of delta q), integrate out Phi, and compare with the
claim's L2_eff and omega^2. Same procedure for two references: a plain self-gravitating barotropic fluid (no AQUAL term)
and pressureless dust (c_s -> 0).

Lean (`V4K1.lean`): (G1) the reduced coefficient identity B - B^2/a = k^2 B/(eps k^2 - mu^2), a = mu^2 - eps k^2,
B = (1 - eps) k^2 + mu^2; (G2) its sign is negative for k^2 < mu^2/eps at every eps in (0, 1) and at every k for eps = 0;
(G3) the time-derivative coefficient before Phi is eliminated, B/K, is > 0 for every k and every eps in [0, 1);
(G4) the plain fluid's reduced coefficient mu^2 k^2/(k^2 - mu^2) is negative for k < mu, and dust's is -k^2 < 0 at
every k; (G5) at eps = 0 the growth rate squared K rho_0 mu^2/(k^2 + mu^2) <= K rho_0 (bounded in k).

Word, item 2:
- **GHOST CONFIRMED** if the time-derivative Hessian before eliminating the constraint (G3) is negative somewhere at
  eps = 0, or if the eps = 0 mode's rate is unbounded in k.
- **NO GHOST (claim drops X)** if G1-G5 compile: the sign the claim reads is the reduced coefficient's, which is the Jeans
  sign; X names what is dropped. HLT1's HEALTHY row is then reconciled (different action) and unchanged.
- **NOT DECIDED** if the sympy L2_eff does not reproduce the claim's (then the claim is re-derived and graded as found).

## Item 3: the eps regulator on record data

Lean (`V4K1.lean`, `eps_lowers_g`): for y > 0 and eps > 0, the root x > 0 of x (eps + x)/(1 + x) = y is strictly below
the law's x_L > 0 (x_L^2/(1 + x_L) = y): mu_eps lowers g at every radius of a spherical lens; and x <= y (1 + x)/eps.

Rows (read-only on the record's harnesses; both footings):
- **G11a (record grader).** GLX1/G11R1's prefix of ISO1's KRR1 build (read-only exec, as G11R1 does). (i) Bare law +
  linear neighbours (EGA1 BLAWPT, the harness's `M3_blaw_factory`): eps = 0 must reproduce EGA1's chi2 (K0, rel 1e-9);
  then eps = 2e-3 with nu_eps (the root above). (ii) The record's W1 model (ISO1 R6cX CENTRAL, 199.1 / 195.8): each
  lens's enclosed mass multiplied by x_eps/x_L at its baryonic y (isolated-lens upper bound on the shift). Groups
  G100 G200 G300 G1M G3M, logA = log10 data/model, chi2.
- **Beyond 3 Mpc.** Any galaxy-galaxy lensing row on disk past 3 Mpc is graded the same way; if none, stated.
- **Cluster outskirts.** The proposal puts groups and clusters on the wall (AQUAL off), so eps has no static effect there
  by its own field equations: graded DOES NOT APPLY; beside, the shift eps would make if AQUAL held at X-COP's
  accelerations is reported.
- **SPARC (information).** The shift Delta log g at each galaxy's outermost point (record RAR file), median and worst.
- **Cosmology.** Background: A = 0 on FRW, eps absent (stated). Growth: R2 and R7 rows above at eps = 2e-3 vs eps = 0
  for the proposal's own (rho_*, q_max).

Word, item 3:
- **EPS EXCLUDED (rows)** if, on the record's G11a grader (reading i or ii), eps = 2e-3 turns a group that passes at
  eps = 0 into a fail, or moves a failing group's logA away from 0 by >= 1 of that group's sigma; or if R2 / R7 passes at
  eps = 0 and fails at eps = 2e-3 for the proposal's own parameters.
- **EPS SURVIVES** if no graded row moves that way (the absolute G11a FAIL is the law's, not eps's).
- NOT DECIDED if K0 fails.

## Item 4: the proposal's numbers in SI (`v4k1_si.py`, separate script)

BBN w ~ 1e-31; CMB c_s ~ 7.3e-6 km/s; Ly-alpha k_J = mu_eff/sqrt(eps) = 41.7 h/Mpc at z = 4 (and mu_eff itself);
SPARC headroom 9.0e-6 and rho_P = 2.16 rhobar_c0; a0 = sqrt(2/(3 pi)) c sqrt(G rho_Lambda) ~ 8.65e-11 and the -7.87 %
shift; c_s at the z = 2 mean vs 13 km/s. Each: REPRODUCED (within 3 %) / DIFFERS (value and why).

## Controls

- K0 (growth): eps = 0, q_max = 1e-15 (dust): T(k_hm, z = 2) and T^2(1 h/Mpc, 0) within 1e-3 of 1.
- K1 (growth): H = 0 static background, constant rho_c, c_s: the integrator's late growth rate equals the 2x2 analytic
  eigenvalue within 1e-4.
- K0 (G11a): eps = 0 reproduces EGA1 BLAWPT and ISO1 R6cX chi2 at rel <= 1e-9.
- MUTATE numeric (`v4k1.py mutate`, separate output name): q_max x 1e-6 for the own parameters: R2 must flip to PASS.
- MUTATE Lean twins (`mutate/`): L2 reversed (eps raises the ratio) and G3 reversed (B < 0) must fail to compile.
- Every Lean file: `#print axioms` shows only propext, Classical.choice, Quot.sound; 0 sorry; LEAN_NUM_THREADS = 2;
  never imports ChainCert or bare Mathlib; edits no lakefile.
- Peak RSS <= 6 GB; outputs never share a name differing only by case.

## Overall words

`V4K1 COLD SECTOR SURVIVES / EXCLUDED (rows) / NOT DECIDED` and `EPS SURVIVES / EXCLUDED (rows) / NOT DECIDED`, both
footings, plus the item-2 word. Words are information; no gate word, card count or record word changes.
