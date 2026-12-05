# FMC4 frozen criteria: the law on a constraint-defined clock

- **POST HOC, information only.** Committed alone, before any script of this lane and before any number it forms.
  INVENTORY.md (uncommitted at this commit) was written first.
- **The ask.** The lead session's brief for lane FMC4 under the owner's form C programme
  (`closure_2026_12_05/OWNER_DECISION_2026-12-05_BUILD_FORM_C.md`). A second carrier is allowed for FMC lanes only.
  Form B stays adopted; form C adopts nothing; a candidate is never a result.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Rule 6 and P9
  stay ADOPTED for form B. The cold field sigma is a field, never a particle. Adopts nothing. No download.
- Statements quoted from the literature from memory are labelled GENERAL KNOWLEDGE, UNVERIFIED HERE.

## 1. The family (fixed here)

Fields: the metric g; the law-clock tau with form B's law sector on it,
`P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P` (PAPER70 eq. (A), RTS1 section 2), with no cosmic charge (I0 = 0) and no
K(Q) term; the cold field sigma as FMC1 (Q_s, K_s = mu_s^2 (Q_s - 1)^2, mu_s = 1e9 per Mpc, charge = the 5.41 share);
baryons; Lambda. The keep-out coupling (FMC5's) is set to zero here. Units c = 1, K = 4 pi G, M_p^2 = 1 / (8 pi G).
The law-clock carries one of three constraint terms:

| member | term added to the Lagrangian density | parameters |
|---|---|---|
| **C1, cuscuton (primary)** | sqrt(-g) [ M_c Q - V(tau) ] | M_c > 0 (an energy density, since tau is a time); V with V'' > 0. Primary V: quadratic, V = V0 + m^2 tau^2 / 2. The background combination is eps = 3 K M_c^2 / V'' (derived in D1) |
| C2, CMC multiplier | sqrt(-g) lambda_c [ nabla.n - Theta(tau) ] | lambda_c a field; Theta(tau) = 3 H at the leaf tau |
| C3, large (div n)^2 | -(beta / 2) M_p^2 sqrt(-g) [ nabla.n - Theta(tau) ]^2 | beta > 0 |

C2 and C3 are graded as information beside C1. The lane's words are C1's. Where C2 or C3 repeats a record member
(INVENTORY R4, R5), the record's word is quoted and this lane's check is stated beside it.

## 2. Derivations required (sympy, from the action; `fmc4_derive.py`)

| id | what | PASS needs |
|---|---|---|
| D1 | C1 on FRW, law sector off: tau's equation, rho_c, p_c, and the Friedmann change | KA-c1: rho_c = V(tau), rho_c + p_c = M_c Q-bar, 3 H M_c = -V'(tau) (the record's L236 form, sign as derived), continuity holds identically; for quadratic V, H^2 (1 - eps) = (2K/3) rho_rest with eps constant, i.e. G_cos / G = 1 / (1 - eps) |
| D2 | C1 quadratic action on Minkowski, law sector off | KA-c2: no pi-dot^2 term (no propagating mode), gradient term -(M_c Q-bar / 2) (grad pi)^2 (R1's B1) |
| D3 | the clock equation with the law sector (C1), linear about FRW, Newtonian gauge, sub-horizon kept and H terms kept | the law-sector part reproduces FMC2's L1 operator when the cuscuton is replaced by K(Q) (twin T1, below); the cuscuton adds a term with no time derivative of the charge. That term is named |
| D4 | dispersion relation (det of the quadratic form in Fourier space) for C1, C2, C3 and twins, with GR's scalar sector, at a background law response chi = K dP/dA in (0, 1] | mode count = degree in omega^2 of the determinant after constraints; signs of kinetic and gradient coefficients |
| D5 | a mass moving at w through the clock (C1): A / grad Phi at linear order, exact in w k | |
| D6 | static spherical C1 solution about a point mass and a Hernquist galaxy (b = r_M): the leaves' flow and the correction to the law | |

## 3. Questions, words and lines

**Q1, N1 switch-on.**
- (a) "Zero charge stays zero" is BROKEN iff the linear clock equation (D3) contains a term not proportional to the law's
  charge or its time derivative. Otherwise NOT BROKEN.
- (b) Strength on linear scales: integrate the D3 system in the matter + Lambda era from z = 1100 to 0 at
  k = 0.03, 0.1, 0.3 h/Mpc (Planck-like background: Omega_m 0.315, h 0.674, Omega_b / Omega_m = 1 / 6.41). Report
  D_lin = A / A_stand, where A_stand = |grad Phi| with the law fully on (the clock standing).
- (c) Strength in a galaxy: the spherical Newtonian reduction (section 4) for log M_b = 9, 10, 10.5, 11, 11.5 from z = 100
  to 0. Report D_gal = M_ph delivered / M_ph demanded by the law at R = 10 r_M (demand: r^2 p / G with p from the law
  for the baryons inside R).
- **Word.** N1 MET iff, for some eps inside the Q4 window, |log10 D| <= 0.10 (CSD1's line, as JSS1) for D_lin at
  k = 0.1 h/Mpc, z = 0 AND for D_gal in every mass bin; otherwise NOT MET. Per footing. "What sources the law" is stated.
- Expected (stated before any number): A -> grad Phi of all matter if the cuscuton's stiffness dominates; INVENTORY R1
  suggests it does not.

**Q2, the fold.** The spherical run of section 4 (leaf shells and matter shells, shells allowed to cross) and a 2-D
axisymmetric run (`fmc4_fold2d.py`: rings with the exact ring-ring force, softened; matter rings plus leaf rings).
- Known answer KA-f: with the cuscuton off (eps = 0) the leaves follow the dust and fold at the matter's first shell
  (ring) crossing, t_fold / t_sc within 0.02 of 1.
- **Word** NO FOLD iff, at eps = eps_max, the leaf map stays single-valued (spherical: leaf radii monotone in the label;
  2-D: the leaf map's Jacobian on the label grid stays > 0) to t = 2 t_sc or z = 0, whichever first; FOLDS otherwise,
  with t_fold / t_sc. For C2 the leaves are the CMC slices; their word is read from D4/D6 (elliptic or not) and stated.

**Q3, mode count and health.** From D4, for C1 at three backgrounds: FRW (chi -> 1), a static galaxy (chi = 1/4, i.e.
u = |A|/a0 = 1), the Solar System (chi -> 0).
- Words: NO NEW MODE (degree 0 in omega^2 beyond GR) / ADDS A MODE (degree 1); then GHOST (kinetic coefficient < 0),
  UNSTABLE (omega^2 < 0 at some real k), STRONGLY COUPLED (kinetic coefficient diverges), else HEALTHY.
- The law's pole: report the kinetic coefficient as chi -> 1 (AEK1's c14 = 2).

**Q4, background and early universe.** From D1, eps <= eps_max with eps / (1 - eps) <= 0.067: STF1's BBN line
(`closure_2026_12_03/STF1_stiffness_point_repair/FROZEN_CRITERIA.md:33`, an extra energy fraction at 0.1 MeV; its
Delta N_eff 0.5 is GENERAL KNOWLEDGE there, PROVISIONAL). Beside it: AEK1's |G_cos / G - 1| <= 1/8
(`closure_2026_11_28/AEK1_aether_kinetic_law_frame/FROZEN_CRITERIA.md:35`, from memory there, PROVISIONAL) and L171's 6 %
(`fable_independent_2026/FINDINGS.md:5129`). The physical stiffness (rho_c + p_c) in units of the matter's
(rho + p) is stated. **Window:** the set of eps <= eps_max where Q1 is MET, Q2 reads NO FOLD and Q3 HEALTHY at the galaxy
background. Word: WINDOW (with its range) or NO WINDOW.

**Q5, the law on the web.** With no keep-out and no switch-off, |A| / a0 on linear scales at k = 0.03, 0.1, 0.3 h/Mpc from
z = 1100 to 0, and the change of the linear growth factor at z = 0, both for (i) C1 at eps_max (what C1 actually does)
and (ii) the clock standing, A = grad Phi with the law fully on (what a stiff constraint clock would do; the brief's
expectation). The field amplitude per mode: the single-mode Newtonian acceleration from the linear spectrum's
Delta^2(k) per ln k (no-wiggle Eisenstein-Hu transfer, n_s 0.965, sigma8 0.81, GENERAL KNOWLEDGE inputs), and beside it
the rms over all k <= 0.3 h/Mpc. Growth with nu_eff = nu(g_N / a0) of the law (simple mu) at the rms field.
- **Word** per footing: WEB HARMLESS iff |D(z=0) / D_GR - 1| <= 0.01 at all three k; otherwise WEB NEEDS A SWITCH-OFF with
  the factor D / D_GR. Read for (i); (ii) reported beside it.

**Q6, the Sun's motion.** From D5: A / grad Phi for a mass moving at w through the clock, at w = 370 km/s (the Sun
against the CMB, GENERAL KNOWLEDGE) and w = 600 km/s (the Local Group, GENERAL KNOWLEDGE), at r = 1 AU, r_M(Sun), and
r_M of a 6e10 Msun galaxy. Word: SWEPT iff |A / grad Phi| < 0.5 at the galaxy's r_M; STANDS iff within 0.10 dex of 1;
PARTLY otherwise. The order-w and order-w^2 terms are stated. Gates G1, G3, G9: bounds only, against the lines in
`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md:40, 42, 51`.

## 4. The spherical reduction (Q1c, Q2)

Newtonian, physical radius, background matter + Lambda with Hubble flow. Matter shells (baryons and sigma together, the
cosmic mix; sigma's pressure neglected, P9 dust) and leaf shells (the normal congruence of the clock), each with a
Lagrangian label. Gauss: d_r Phi = g_N(r) + p(r) - (Lambda/3) r, g_N from matter inside r. Phantom inside a leaf shell:
d M_ph / dt = (rho_c + p_c)(t) [3 H V - dV/dt] (V the leaf shell's volume), the integral form of the C1 clock equation
derived in D3 with the lambda P flux (order (v/c)^2) dropped; p = G M_ph / r^2. The leaves' acceleration
A = a0 p / (a0 - p) (the Legendre map inverted; capped at p -> a0). Leaf shells: r'' = -d_r Phi + A. Matter shells:
r'' = -d_r Phi. Initial: z = 100, Hubble flow plus the linear growing mode of a Gaussian overdensity whose mass is the
bin's (1 + X) M_b, leaves = matter shells. The law's footing enters through a0 in A.

## 5. Checks and twins

| id | check |
|---|---|
| KA-c1, KA-c2 | as D1, D2 |
| KA-f | as Q2 |
| KA-lin | at eps = 0 the linear system gives A = 0 to 1e-10 (FMC2's L1) |
| T1 (must bite) | C1's cuscuton replaced by K(Q) = M_p^2 mu_K^2 (Q - 1)^2 with I0 = 0: the linear clock equation must become d_t(charge) = 0 (FMC2 L1) and A stays 0 from a zero start: N1 NOT MET for every mu_K |
| T2 (must bite) | M_c -> -M_c: Q3 must read UNSTABLE or GHOST at the galaxy background, and eps < 0 |
| second route | the D_lin of Q1b from the ODE is compared with the analytic matter-era result from D3, to 1e-3 |

Any failed check: NO VERDICT, with the would-be words printed.

## 6. Overall word (C1)

CANDIDATE iff Q1 MET, Q2 NO FOLD, Q3 HEALTHY (galaxy) and Q4 WINDOW; then what remains is named (Q5's switch-off, Q6).
EMPTY otherwise, naming the first question that fails, in the order Q1, Q4, Q2, Q3.

## 7. Outputs and limits

- `fmc4_derive.py` -> `.out/.json`; `fmc4_numbers.py` -> `.out/.json`; `fmc4_fold2d.py` -> `.out/.json`; twins in the same
  scripts; `RESULT.md` with the words per footing, "what version 1 of form C would be" (at most 12 lines) and the two or
  three deciding calculations.
- Limits stated now: Newtonian / quasi-static sub-horizon reductions; the screen gamma_L off in the dynamics (it acts
  inside L* = 25 pc only); the 2-D run is Newtonian with the cuscuton's phantom carried as in section 4 locally; no
  relativistic numerical evolution.
- Compute: one process, `caffeinate -i nice -n 17`; memory and disk gates as the brief.
