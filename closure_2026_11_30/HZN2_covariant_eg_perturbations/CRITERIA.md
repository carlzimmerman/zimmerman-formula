# HZN2 frozen criteria: covariant emergent gravity with baryons, background, perturbations, health, static limit

Written and hashed before any script or graded number. A test lane on the one open door HZN1 named (its RESULT, H2:
"The FRW solution has no baryons, and perturbation theory is named as the next step"). kappa = 1/2 and 5.41 FITTED.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing. This lane
grades a published theory on the record's lines; it does not propose it for the record.

## 0. Sources read (text extracted with pdftotext from the arXiv PDFs fetched in this lane)

- S17: S. Hossenfelder, "A Covariant Version of Verlinde's Emergent Gravity", arXiv:1703.01415v3 (read in full).
- HM18: S. Hossenfelder and T. Mistele, "The Redshift-Dependence of Radial Acceleration: Modified Gravity versus
  Particle Dark Matter", arXiv:1803.08683v1 (read in full).
- DS17: D.-C. Dai and D. Stojkovic, "A note on a covariant version of Verlinde's emergent gravity", arXiv:1706.07854v2
  (read in full; S17's footnote 2 sends the reader there for "correct factors").
- Anything below not read from these texts is marked PROVISIONAL.

## 1. The Lagrangian as printed (S17, units c = hbar = 1, signature (-,+,+,+); S17 writes "G = m_p^2")

- Eq. (1) strain: eps_mn = nabla_m u_n + nabla_n u_m. Eq. (2): phi := sqrt(-u_a u^a) / L, "identified with the
  gravitational potential associated with the imposter field". Eq. (3): u := sqrt(-u_n u^n), eps := eps^k_k.
  n is "the normalized u", n || u, n_a n^a = -1.
- Eq. (4): chi = alpha (nabla_n u^n)(nabla_k u^k) + beta (nabla_n u_k)(nabla^n u^k) + gamma (nabla_n u_k)(nabla^k u^n).
  S17 takes alpha = 4/3, beta = gamma = -1/2, so eq. (8): chi = -(1/4) eps_mn eps^mn + (1/3) eps^2.
- Eq. (6): L_tot = m_p^2 R + L_M + L_int + L_theta, with
  L_int = -(1/L) u_m n_n T^mn = -(u_m u_n / (L u)) T^mn, and
  L_theta = (m_p^2 / L^2) chi^(3/2) - (lambda^2 m_p^2 / L^4) u_k u^k.
  T^mn is "the stress-energy tensor of the normal matter". Four dimensionless parameters alpha, beta, gamma, lambda.
- DS17 eq. (9) replaces the mass term: L_s = (m_p^2 / L^2) chi^(3/2) + (lambda^2 m_p^2 / L^4) (u_k u^k)^2, to recover de
  Sitter; DS17 also finds that de Sitter "is not stable" (homogeneous growth exp(10 t / L*), eq. 34).
- Static limit (S17 eq. 10; HM18 eq. 5): div(|grad phi| grad phi) = 2 pi G rho / (3L); total acceleration on baryons
  g_tot = g_B + g_phi (HM18 eq. 7); spherical: g_phi = sqrt(g_B / (6L)), g_tot = g_B (1 + sqrt(a0~ / g_B)),
  a0~ := 1/(6L) (HM18 eqs. 10-11; in SI a0~ = c^2 / (6 L)). Verlinde-matching: 1/L ~ 1.05 sqrt(Lambda/3) at
  Omega_Lambda 0.7 (HM18 sec. 3; "this argument lacks rigor"); a0~ = (0.96 +- 0.01) 1e-10 m/s^2.
- S17 sec. 5: the imposter's own stress-energy is negligible in galaxies (eq. 12); the extra force "stems from the
  direct interaction of the imposter with normal matter". S17 sec. 5.2: FRW with T = 0 only; u constant acts as a
  cosmological constant for tuned lambda (eq. 32); corrections to g_00 "of order one". S17 sec. 6: "include a baryonic
  source in the FRW-case ... then move towards cosmological perturbation theory" (not done).

## 2. Readings fixed now (signs and normalisation the printed text leaves open)

- **Normalisation N1 (operative):** the coefficient of chi^(3/2) is written A, with |A| fixed so the static,
  chi_background = 0 limit reproduces HM18 eq. 5 exactly (the authors fix their prefactor the same way, S17 after
  eq. 20). Then a0~ = c^2 / (6L) and, per footing, L is set so a0~ equals the footing's a0 (canonical 9.3603e-11, alt
  1.1312e-10 m/s^2). A second L reading, Verlinde-matching (1/L = 1.05 H_Lambda), is reported beside it.
  **N2 (reported):** the printed coefficient m_p^2/L^2 with m_p^2 read as 1/(16 pi G) (PROVISIONAL reading of "G =
  m_p^2"); used only where the background energy density depends on |A|.
- **Sign readings.** n || u leaves the sign of L_int open (n = +u/u or -u/u). Matter must be attracted (HM18).
  Reading P: printed sign A > 0, coupling sign chosen attractive. Reading N: printed coupling n = +u/u, A < 0 chosen
  attractive. Both are graded; a word that differs between them is reported per reading.
- **Coupled matter.** Reading C-all: L_int couples to all normal matter, photons included (as printed, "normal matter").
  Reading C-b: baryons only (PROVISIONAL alternative). Graded where it matters (Q2).
- **Mass terms.** M-H17 (printed) and M-DS17 (DS17 eq. 9). Graded where it matters (Q1).
- The record's cosmology: B2 background of F1A (canonical h 0.674078, Omega_b 0.049203; alt h 0.673998, Omega_b
  0.049171; CMB2 d1_khronon.out lines 9 and 25), radiation from T 2.7255 K with N_eff 3.046, flat, Lambda the remainder
  (no cold component in the vector-theory runs; the cold dust R 5.41 appears only as the reference well).

## 3. Questions, gates, words

**Q1 background with baryons and Lambda.** Derive (sympy) the minisuperspace equations with lapse for
ds^2 = -N_l^2 dt^2 + a^2 dx^2, u_m = (-N_l U(t), 0, 0, 0): the U equation, the vector's energy density rho_u (from the
lapse variation) and the Friedmann constraint, with rho_b (and radiation) coupled per reading. Check analytically
whether U = const (S17's branch) still solves the U equation once rho_b != 0 or dH/dt != 0. Integrate numerically
backwards from z = 0 (U'(0) = 0, phi_0 = U(0)/L in {1e-6, 1e-4, 1e-2, 0.1, S17's (1/3) 6^(1/3) = 0.606, 1}; mass
term tuned so U = const solves the pure de Sitter equation at H_Lambda, and mass term zero) with the vector's energy
in the Friedmann constraint, to z = 3400.
- Words: **HOMOGENEOUS SOLUTION EXISTS** if at least one datum reaches z = 3400 with chi_b > 0 throughout and
  |rho_u| / rho_tot <= 0.1 at every z >= 1100 (so the record's radiation-matter background is not spoiled), per
  footing and reading; reported with rho_u / rho_tot (z) at z 0, 1, 10, 1100, 3400 (what it contributes to H(z)).
  **NO HOMOGENEOUS SOLUTION** if every datum hits chi_b = 0 (the chi^(3/2) term turns singular) or exceeds the 0.1
  line. **NOT EVALUABLE** if the integrator cannot settle a datum (step failure that is not chi_b -> 0).
- **a0(z).** The theory's own scale is a0~ = c^2 / (6L) with L a constant of the Lagrangian: a0(z) is flat unless L
  runs, which nothing in the Lagrangian does. G2 exactly as HZN1: CSA1's MUSE weights (bins z 0.502 / 0.824 / 1.046 /
  1.274, the weighted ln-slope against 0.4262 +- 0.0806), PASSES if |pull| <= 2, every word carrying
  "[FRAGILE: MDZ1's brackets span both words]". The Verlinde-matching-per-epoch reading (HM18 Fig. 2; no formula
  printed) is NOT EVALUABLE, reported with HZN1's brackets (flat +5.29, event horizon +2.76, c H(z) -2.11).

**Q2 linear scalar perturbations at z ~ 1100, k = 0.01-0.2 per Mpc.** Derive (sympy) the quadratic action of the
vector's scalar perturbations (delta u_0, longitudinal v with delta u_i = d_i v) about a homogeneous background with
chi_b > 0, in the sub-horizon (k >> aH) local frame, plus the source -delta rho_c delta phi. Solve numerically
(conformal Newtonian gauge, 8 pi G = 1, Mpc) on a tight-coupling photon-baryon fluid, neutrinos as a w = c_s^2 = 1/3
fluid without anisotropic stress, metric Phi = Psi sourced by the fluids only (the vector's gravitating perturbation
neglected, S17 eq. 12, checked by the Q1 rho_u share), and the vector's direct force entering the fluid's Euler
equation as k^2 delta phi. Approximations are stated in RESULT.
- The record's need (neon_push/04_OTHER_OPEN_PROBLEMS.md sec. 10, CSA1 X 5.214 +- 0.058; CMB1 Block C "CLUSTERING
  PINNED"; CMB2 pre-screen, CMB2 FROZEN_CRITERIA lines 42-46): a **still** potential of at least 0.5 of the dust's
  Weyl potential at R 5.41, at some k (here k in 0.03-0.2, inside both the asked 0.01-0.2 and CMB2's 0.03-0.3).
  "Still" and "follows" exactly as CMB2 D1 (d1_khronon.py: quadratic-detrended oscillation index O against the photon
  delta's over z 700-3000, still if O < 0.1, follows if O >= 0.5 and |corr| >= 0.5).
- Dynamical reading: if Q3 finds a growing mode whose e-folds int Gamma d eta by z 1100 exceed 1 at any k in
  0.01-0.2 on every admissible background, the word is **NO STILL WELLS (FAILS CMB) [UNSTABLE]**.
  Quasi-static reading (time derivatives of the vector perturbation dropped, as in the authors' static limit):
  graded by the pre-screen, delta phi's amplitude set by the background (Q1) and also forced to the most favourable
  amplitude beta = 5.41 (a best case, reported). **HOLDS STILL WELLS (CANDIDATE)** if still and >= 0.5 of the dust's;
  **NO STILL WELLS (FAILS CMB)** otherwise; **NOT EVALUABLE** if Q1 gives no admissible background at z 1100 and the
  quasi-static amplitude cannot be set. Lane Q2 word: the dynamical reading's word if it is UNSTABLE, else the
  quasi-static word. Per footing.

**Q3 health of the vector perturbations on that background.** From the quadratic action of Q2 (scalar) and the
transverse vector sector, in the sub-horizon limit as a function of x = dU/dt / (H U) over every x with chi_b > 0:
- **GHOST** if a kinetic eigenvalue has the wrong sign (energy unbounded below) for the reading's overall sign;
  **GRADIENT INSTABILITY** if a dispersion root has omega^2 / k^2 < 0; **TACHYON** if the k -> 0 mass term has the
  wrong sign; **STRONGLY COUPLED** where chi_b = 0; **HEALTHY** if none. Per sector (scalar, transverse vector), per
  sign reading (P, N). The growth rate Gamma = sqrt(-c_s^2) k and its e-folds by z 1100 are reported.

**Q4 static limit.** Words: **SAME AS THE RECORD'S LAW** (g^2/(a0 + g) = g_N) or **DIFFERENT INTERPOLATION**.
Numbers reported, not graded beyond the word, not fitted: the transition (the a0~ where g_phi = g_B), the largest
|delta log10 g| between g_B + sqrt(a0 g_B) and the law over g_N in [1e-12, 1e-8] m/s^2 at the same a0, and the SPARC
rms through PD1's P2-SPARC statistic (PD1/XJ1's sparc(): QX8's loader, the per-galaxy mass-to-light grid profiled as
the record does, nothing else fitted) with a0~ = the footing a0 and with a0~ = Verlinde-matching, beside the law's
0.0560 / 0.0558 and the record's line 0.0660 / 0.0658. The exact-field term (QX8's T) belongs to the record's law; the
comparison is made with it off for both (law and CEG), and the law with it on is the known answer. A second reading,
"embedding": the static equation linearised about the cosmological chi_b (Q1's phi_0); the crossover g_x and the
linear-regime ratio g_phi / g_B are reported, not graded.

## 4. Known answers (must reproduce, or the lane stops)

- KA1 HZN1's kappa for 1.05 c H_Lambda / 6: 0.5065 / 0.4192 (to 1e-3).
- KA2 HM18's a0~ = 0.96e-10: within 10 % on the record's H0 (HZN1 KA6 gave 0.948e-10).
- KA3 S17 eq. (25) / DS17 eq. (16): the covariant chi on FRW with u^t = N L e^(2 mu) equals
  N^2 L^2 e^(4 mu) ((4/3) mu'^2 + 16 mu' nu' + 9 nu'^2) (sympy, exact).
- KA4 S17 eq. (15) at M = 0 and HM18 eqs. (9)-(12): static flat chi = (1/2)(d_r u)^2; chi_b = 0 gives
  g_phi = sqrt(g_B/(6L)) and mu~(x) = (1 + 2x - sqrt(1 + 4x))/(2x) inverts g_tot = g_B + sqrt(a0 g_B) (sympy).
- KA5 vanishing coupling: with the vector's force switched off (coupling -> 0) the Q2 solver reproduces the
  baryons-only (GR + baryons) run of CMB2's Model class (d1_khronon.py) to 1e-4 in Phi at z 1100, and the static limit
  gives g = g_B.
- KA6 the reference well: dust R 5.41 in this lane's solver reads "still" and agrees with CMB2's Model to 1e-3 in the
  dust Weyl potential at k 0.03, 0.1 (F1A convention initial conditions).
- KA7 the law through the SPARC pipeline with the exact-field term on reproduces PD1's stored 0.056046 / 0.055826.
- KA8 (reported, does not stop the lane) DS17 eq. (33): homogeneous growth 10/L* about de Sitter with DS17's mass term.

## 5. Wrong twins (must bite)

- MT1 (Q1/Q4) flip the vector kinetic sign (A -> -A at fixed coupling): the static force must turn repulsive and
  rho_u must change sign.
- MT2 (Q2) a planted still well (pressureless, photon-decoupled, R 5.41 dust amplitude) through the same grading must
  pass the pre-screen; a planted source phase-locked to the photon delta must read "follows" and fail (CMB2's
  MUTATE-phase).
- MT3 (Q3) the gauge-vector kinetic combination (alpha = 0, beta = -1/2, gamma = +1/2, Maxwell) in place of S17's:
  the scalar-sector verdict must differ from S17's (u_0 non-dynamical, no gradient-unstable root).
- MT4 (Q4) the deep form g = sqrt(a0 g_B) alone (Verlinde's deep-MOND form, no g_B term): its SPARC rms must exceed the
  law's by more than 0.010 on both footings.
- Lean: a MUTATE file with one load-bearing identity altered must fail to compile.

## 6. Priors and what had been seen before freezing

- Read: S17, HM18, DS17 in full (section 0); HZN1 CRITERIA, RESULT, hzn1.py; neon_push START_HERE, 01_THEORY,
  04 sec. 10; CMB1/CMB2/CMB3 RESULT heads, CMB2 FROZEN_CRITERIA and d1_khronon.py (its Model class and still/follows
  index); XJ1 xj1_sparc.py and PD1's sparc() and pd1.json L0 numbers (0.056046 / 0.055826).
- Mental algebra done before freezing (stated so that the lines are seen to precede the numbers; none graded):
  (a) on FRW, chi = (1/3) U'^2 + 8 H U U' + 9 H^2 U^2 = (1/3)(U' + 12 H U)^2 - 39 H^2 U^2, zero at
  x = -12 +- sqrt(117); (b) for the temporal perturbation alone, chi contains (1/3) du0'^2 and +(1/2)(grad du0)^2 with
  the same sign, so omega^2 = -(3/2) k^2 before mixing with v: expected GRADIENT INSTABILITY in both sign readings, the
  sign reading deciding GHOST; the transverse vector has the healthy relative sign; (c) the static equation linearised
  about chi_b > 0 gives g_phi / g_B = a0 / g_x with g_x = 3 sqrt(2) phi_0 c H, so galaxies with phi_0 ~ 0.6 would sit in
  the linear regime (no flat curves) in the embedding reading; (d) at z 1100 the quasi-static ratio is about
  1.5e-6 / phi(1100), negligible unless phi is tiny, and in any case sourced by the oscillating fluid ("follows");
  (e) rho_u / rho_crit about -237 phi_0^3 at z = 0 for U' = 0 in N1 with reading N (negative). (f) CEG at g_N = a0 gives
  2 a0 against the law's 1.618 a0, 0.092 dex. Expectation: Q1 uncertain, Q2 NO STILL WELLS [UNSTABLE], Q3 GRADIENT
  INSTABILITY, Q4 DIFFERENT INTERPOLATION. These priors could be wrong once v and the (delta_1 chi)^2 term are kept;
  the sympy derivation decides.
- Not read: Verlinde-matching's derivation for Omega_Lambda != 1 (HM18 cites [12]); its z-dependence formula is not
  printed (PROVISIONAL); the Maple worksheet of S17 (not fetched).
- Compute: sympy + numpy/scipy, one process, nice 10, a few minutes. Lean 4 for the chi identity and its roots, the
  linearised-static continuity a0 = beta g_x, and the law-versus-CEG value at g_N = a0, with a MUTATE twin
  (compiled as SSG1 does, `lake env lean` in fable_independent_2026/lean_2026).
