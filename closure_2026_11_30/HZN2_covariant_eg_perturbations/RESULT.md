# HZN2 RESULT: covariant emergent gravity with baryons (background, perturbations, health, static limit)

**Words (operative reading N, the only attractive one; canonical / alt; never pooled)**

| question | canonical | alt |
|---|---|---|
| Q1 homogeneous background with baryons and Lambda | NOT EVALUABLE (0 of 36 data admissible: 31 reach chi_b = 0 or bounce before z 177; 5 unsettled on the wall-time guard) | NOT EVALUABLE (0 of 36 data admissible: 31 reach chi_b = 0 or bounce before z 177; 5 unsettled on the wall-time guard) |
| Q1 a0(z) (theory's own scale, L constant) | FAILS, pull +5.29 [FRAGILE: MDZ1's brackets span both words] | FAILS, pull +5.29 [FRAGILE: MDZ1's brackets span both words] |
| Q2 still wells at z ~ 1100 | NOT EVALUABLE (no admissible background) | NOT EVALUABLE (no admissible background) |
| Q3 scalar sector | GHOST and GRADIENT INSTABILITY (complex omega^2, growth proportional to k; A2) | the same |
| Q3 transverse vector sector | GHOST (c = 1) | GHOST (c = 1) |
| Q3 at chi_b = 0 (x = -12 +- 3 sqrt 13) | STRONGLY COUPLED | STRONGLY COUPLED |
| Q4 static limit | DIFFERENT INTERPOLATION | DIFFERENT INTERPOLATION |

Both readings of Q2 that the frozen rule does not grade point the same way. On any homogeneous background with chi_b > 0
and x != 1 the vector's scalar perturbations grow at a rate proportional to k. On S17's own branch (U constant, x = 0)
that is 2.9 / 5.8 e-folds by z 1100 at k 0.1 / 0.2 per Mpc. The quasi-static well never reads "still", even at the
most favourable amplitude beta = 5.41: it follows the fluid or is mixed at every k, on both footings. Neither reading
gives a still well. The frozen word stays NOT EVALUABLE because Q1 gives no background at z 1100 to put them on.

Criteria: CRITERIA.md, frozen and committed alone (8639145fbf) before any script. Its sha256 is in
CRITERIA_SHA256.txt (2026-11-30T02:52:25Z). Amendments A1-A6 and the POST HOC notes are in AMENDMENTS.md. kappa = 1/2
and 5.41 FITTED. Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts
nothing.

## The Lagrangian as printed (S17 = arXiv:1703.01415v3, read in full)

Units c = hbar = 1, signature (-,+,+,+). S17 writes "G = m_p^2"; this lane reads it as m_p^2 = 1/(16 pi G), and that
reading is PROVISIONAL.

- strain eps_mn = nabla_m u_n + nabla_n u_m (eq. 1)
- phi := sqrt(-u_a u^a) / L, "the gravitational potential associated with the imposter field" (eq. 2)
- u := sqrt(-u_n u^n), eps := eps^k_k, n the normalised u (eq. 3)
- chi = alpha (nabla.u)^2 + beta (nabla_n u_k)(nabla^n u^k) + gamma (nabla_n u_k)(nabla^k u^n) (eq. 4), with
  alpha = 4/3 and beta = gamma = -1/2, so chi = -(1/4) eps_mn eps^mn + (1/3) eps^2 (eq. 8)
- L_tot = m_p^2 R + L_M + L_int + L_theta (eq. 6), with
  - L_int = -(1/L) u_m n_n T^mn = -(u_m u_n / (L u)) T^mn
  - L_theta = (m_p^2/L^2) chi^(3/2) - (lambda^2 m_p^2 / L^4) u_k u^k
- DS17 (arXiv:1706.07854v2, read in full; S17's footnote 2 sends the reader there) replaces the mass term by
  + (lambda^2 m_p^2/L^4)(u_k u^k)^2 to recover de Sitter.
- HM18 (arXiv:1803.08683v1, read in full):
  - static limit div(|grad phi| grad phi) = 2 pi G rho/(3L), g_tot = g_B + g_phi, g_tot = g_B (1 + sqrt(a0~ / g_B)),
    with a0~ = 1/(6L);
  - Verlinde-matching 1/L ~ 1.05 sqrt(Lambda/3) ("this argument lacks rigor"), giving 0.96e-10 m/s^2.

## Derivations (hzn2_sym.py, hzn2_sym.out; sympy, exit 0)

**Background.**
- On FRW with lapse and u_m = (-N_l U, 0, 0, 0):
  chi = [(1/3) U'^2 + 8 H U U' + 9 H^2 U^2] / N_l^2 = (1/3)(U' + 12 H U)^2 - 39 H^2 U^2.
- This reproduces S17 eq. 25 and DS17 eq. 16 exactly (KA3).
- chi vanishes at x = U'/(H U) = -12 +- 3 sqrt 13 = -22.82 and -1.18, and is negative between them, where chi^(3/2) is
  not real.
- The vector's energy density, from the lapse variation: rho_u = 2 A chi^(3/2) - m_H U^2 - m_D U^4.
- U = constant (S17's branch) solves the U equation only in pure de Sitter with a tuned mass,
  m_H = (27/2) A H^3 U, or m_D = (27/4) A H^3 / U. With baryons or dH/dt != 0 the residual is nonzero, for example
  108 A H^3 U^2 L - s_c rho_b0 in the matter era. So S17's branch is not a solution once baryons are present.

**The sign of the force (A1).**
- The static equation is A (3/(2 sqrt 2)) L^3 r^2 |p'| p' = -s_c M(r)/(4 pi), and the force on matter is -s_c p'.
  The coupling sign cancels, so the force has the sign of A.
- Attraction therefore needs A < 0 (reading N). The printed sign A > 0 (reading P) gives a repulsive static force.
- Reading N's homogeneous energy density 2 A chi^(3/2) is negative: about -237 phi_0^3 rho_crit at z = 0 for U' = 0
  (N1, canonical).
- So the attractive theory cannot be the dark energy that S17 sec. 5.2 says the vector mimics. That claim used the
  printed sign, which repels.

**Normalisation.**
- N1 fixes |A| = 8 sqrt 2 / L^2 (8 pi G = 1) so that the static chi_b = 0 limit is HM18 eq. 5 (KA4). The printed
  m_p^2/L^2 is 22.6 times smaller (N2).
- a0~ = c^2/(6L). Per footing L = c^2/(6 a0): H0 L / c = 1.166 / 0.965.

**Perturbations (sub-horizon local frame, background eps fixed).**
- Fields: u_0 = -(U + w), u_1 = d_1 v, u_2 = T. The quadratic Lagrangian is
  A [ (3/2) chi_b^(1/2) delta_2 chi + (3/8) chi_b^(-1/2) (delta_1 chi)^2 ].
- Scalar sector (w, v):
  - Hermitian 2x2 matrix with an imaginary off-diagonal omega k^2 coupling.
  - Its determinant is proportional to
    (2x^2 + 48x + 171) c^4 - (4x^2 + 174x + 264) c^2 + (17x^2 + 96x + 108), with c^2 = omega^2/k^2.
  - The discriminant is -24 (x - 1)^2 (5x^2 + 120x + 174), and 5x^2 + 120x + 174 = 5 (x^2 + 24x + 27) + 39 > 0
    wherever chi_b > 0 (Lean, disc_neg).
  - So c_s^2 is complex for every admissible x except x = 1, where it is the double root c_s^2 = 1.
  - Growth rate Gamma/k = 0.107 at x = 0, 0.051 at x = 0.5, 0.087 at x = 2, 0.27 at x = 5, 1.4 to 2.2 on the branch
    x < -22.8.
  - Per A, the kinetic matrix is diagonal and positive, and the omega = 0 block is positive, which in L means the
    gradient energy has the wrong sign. Reading P therefore has a wrong-sign gradient energy and reading N a
    wrong-sign kinetic energy (a ghost). Both have the complex roots.
- Transverse vector: A (omega^2 - k^2) chi_b^(1/2) sqrt3 / 4, so c = 1. It is healthy for A > 0 and a ghost for
  A < 0 (reading N).
- Static response: w decouples from v at omega = 0. The linear-regime ratio is phi/Phi_N = beta = 1/(6 sqrt 2 chi_b^(1/2)).
  The crossover where the galaxy's own gradient term equals chi_b is g_x = sqrt 2 chi_b^(1/2) c^2/L, which is
  3 sqrt 2 phi_bg c H at x = 0. So beta g_x = a0~ (Lean, beta_times_gx): below g_x the field is linear, a rescaled
  G rather than the a0 law.

**Twin MT3 (Maxwell combination).** chi_b = 0 identically on FRW (F = 0), so the term is strongly coupled. Even with a
positive placeholder, the scalar determinant vanishes identically: w is non-dynamical and there is no root. The
verdict differs from S17's, so the twin bites.

## Numbers (hzn2_num.py per footing: hzn2_num_canonical.out/.json, hzn2_num_alt.out/.json; exit 0)

**Q1.**
- 36 data per footing in reading N / N1: phi_0 in {1e-6, 1e-4, 1e-2, 0.1, 0.606, 1} x mass {S17 tuned, DS17 tuned,
  none} x coupling sign. Integrated backwards from z = 0 with the vector's energy in the Friedmann constraint.
- Endings, the same pattern on both footings:
  - 21 reach chi_b = 0 (x -> -1.18 or -22.82), 15 of them crossing between two steps. The smallest phi_0 do so at
    z ~ 0: the baryon source drives a small U hard. phi_0 = 0.01 gets to z 0.3-0.8, phi_0 = 0.1 to z 1.1-16.
  - 8 bounce (H -> 0 at z 4-176). These are the large-phi_0 data, whose negative rho_u is 45-240 x rho_crit today.
  - 2 stop as the integrator approaches chi_b = 0 (chi_b/(H U)^2 below 0.011).
  - 5 hit the 60 s wall-time guard (A6 rerun below).
- None reaches z 3400; none reaches z 1100.
- The reported readings behave the same: N2 at phi_0 0.01 / 0.606 gives chi_b = 0 at z 0.4 or a bounce at z 4.3, and
  P at the same phi_0 gives chi_b = 0 or a bounce at z 44. No reading has an admissible datum.
- A6: the 5 wall-time data were re-run with a 900 s guard (hzn2_rerun.py). The first, phi_0 = 1 with S17's mass and
  s_c = -1, was still unsettled at 900 s on both footings, and the rerun was stopped there (run_rerun_*.log). The
  frozen rule then gives NOT EVALUABLE on both footings, not NO HOMOGENEOUS SOLUTION. The 5 unsettled data are
  phi_0 = 1 (S17 mass; no mass) and DS17's mass with s_c = -1 at phi_0 1e-4, 1e-2, 0.1. Not one datum reached z 177.
- a0(z): L is a constant of the Lagrangian, so a0~ = c^2/(6L) is flat. Slope 0 and MUSE pull +5.29, which FAILS
  [FRAGILE: MDZ1's brackets span both words].
- The Verlinde-matching-per-epoch reading (HM18 Fig. 2) has no printed formula and is NOT EVALUABLE. HZN1's brackets:
  flat +5.29, event horizon +2.76, c H(z) -2.11 (recomputed here).
- KA8, reported: about the tuned de Sitter point with no matter, the homogeneous phi'/phi grows at +0.96 H_Lambda
  with DS17's mass term in reading N, and at +0.003 with S17's. DS17 quote +10/L* in their own normalisation. Not
  reproduced, and not graded.

**Q2.**

| k (per Mpc) | dust R 5.41 Weyl potential (still?) | forced beta = 5.41, all normal matter coupled: ratio, label, O | baryons only: ratio, label | pre-screen |
|---|---|---|---|---|
| 0.01 | 0.377 (follows, O 2.58) | 5.68, follows, O 12.3 | 2.35, follows | FAIL |
| 0.03 | 0.351 (still, O 0.035) | 11.2, mixed, O 1.42 | 0.28, follows | FAIL |
| 0.1 | 0.102 (still, O 0.003) | 1.22, follows, O 0.67 | 0.084, mixed | FAIL |
| 0.2 | 0.041 (still, O 0.001) | 0.90, mixed, O 1.05 | 0.030, mixed | FAIL |

- These are canonical values; alt agrees to 3 digits.
- The direct force is sourced by the oscillating fluid's own density. Even at five times the dust's strength it never
  sits still: O is 0.67-12 against the still line 0.1. That is CMB2 D4's "follows", now for this theory's force.
- Its quasi-static amplitude on a real background would be beta = a0 / g_x, about 1.5e-6 / phi(1100) at z 1100. That
  is negligible unless phi is tiny, and no background reaches z 1100 to set it.
- Conditional e-folds by z 1100 (eta(1100) = 278.1 Mpc, from horizon entry), on a background held at constant x:

  | x | k 0.01 | k 0.03 | k 0.1 | k 0.2 |
  |---|---|---|---|---|
  | 0 | 0.19 | 0.78 | 2.86 | 5.83 |
  | 0.5 | 0.09 | 0.37 | 1.36 | 2.76 |
  | 0.9 | 0.02 | 0.07 | 0.26 | 0.53 |
  | 2 | 0.15 | 0.64 | 2.32 | 4.73 |
  | -30 | 3.1 | 12.9 | 47 | 96 |

- Only a background held within about 0.15 of x = 1 stays below 1 e-fold at k = 0.2.

**Q4 (hzn2_sparc.py, hzn2_sparc.out; exit 0).**
- HM18's relation g = g_B + sqrt(a0~ g_B) against the law at the same a0:
  - the transition (g_phi = g_B) is at g_B = a0~;
  - at g_N = a0 the relation gives 2 a0 against the law's 1.618 a0, +0.092 dex (Lean);
  - the largest difference is 0.097 dex at g_N = 2.25 a0;
  - +0.020 / +0.019 dex at 1e-12, because the deep tail differs by the g_B term;
  - +0.036 / +0.039 dex at 1e-8 m/s^2, because sqrt(a0 g_B) does not die like the law's a0.
- SPARC rms through PD1's P2-SPARC statistic (mass-to-light profiled as the record does; nothing fitted):

  | model | canonical | alt |
  |---|---|---|
  | law with the exact-field term (KA7; PD1's L0) | 0.0560 | 0.0558 |
  | law, algebraic (exact-field term off) | 0.0541 | 0.0537 |
  | CEG, a0~ = the footing's a0 | 0.0556 (+0.0015) | 0.0583 (+0.0046) |
  | CEG, Verlinde-matching a0~ = 9.48e-11 | 0.0556 | 0.0556 |
  | MT4 deep form alone | 0.1439 | 0.1241 |
  | record's line | 0.0660 | 0.0658 |

- CEG sits inside the record's line on both footings. That is reported, not graded: the statistic's mass-to-light
  grid absorbs much of the knee (median 0.39 / 0.34 against the law's 0.52 / 0.44; A5).
- Embedding reading: about S17's own background (phi_0 = 0.606, x = 0, z = 0) the crossover is
  g_x = 3 sqrt 2 phi_0 c H0 = 1.68e-9 m/s^2. A galaxy at g_phi < g_x is then in the linear regime,
  g_phi / g_B = a0 / g_x = 0.056 / 0.067, which is a 6-7 % change of G, not a flat curve. That background is not a
  solution once baryons are present (Q1). So this reading is reported only, as the reason the authors' static limit
  assumes chi_b = 0.

## Known answers and twins

| item | result |
|---|---|
| KA1 HZN1 kappa 0.5065 / 0.4192 | PASS (0.5065 / 0.4192) |
| KA2 0.96e-10 within 10 % | PASS (0.948e-10) |
| KA3 S17 eq. 25 / DS17 eq. 16 | PASS (sympy, exact) |
| KA4 static chi = (1/2) u'^2; HM18 mu~ inverts eq. 11 | PASS |
| KA5 vanishing coupling = GR + baryons (CMB2's Model) | PASS (dev 0; the same code path with beta = 0) |
| KA6 dust R 5.41 reference agrees with Model and reads still (k 0.03, 0.1) | PASS |
| KA7 PD1 L0 0.056046 / 0.055826 | PASS (to 1e-9) |
| KA8 DS17 de Sitter growth 10/L* | reported, not reproduced (0.96 H_Lambda in this normalisation) |
| MT1 kinetic sign flip: force and rho_u flip | bites (A1: force sign = sign A; rho_u proportional to A) |
| MT2 planted still well passes; phase-locked source follows and fails | bites, both footings |
| MT3 Maxwell combination | bites (chi_b = 0 on FRW; det identically 0, no root) |
| MT4 deep form alone more than 0.010 above the law | bites (0.144 / 0.124 against 0.054 / 0.054) |
| Lean HZN2.lean (9 theorems) / HZN2_MUTATE.lean | exit 0 / exit 1 (2 errors), compile.txt, compile_MUTATE.txt |

## Said plainly

Hossenfelder's covariant emergent gravity has a Lagrangian, and the Lagrangian can be tested. Tested here, it fails
three times before the CMB question can even be asked.

1. Read as printed, its force on matter is repulsive. With the sign flipped to make it attractive, the vector's
   energy is negative and its modes are ghosts.
2. With baryons present, the homogeneous solution never reaches recombination. Every history tried runs into the
   point where its kinetic term vanishes (strong coupling), or bounces.
3. On any expanding background the vector's density perturbations grow at a rate proportional to their wavenumber.

Its static limit is a different interpolation from the record's law: 0.09 dex higher at the knee, though in SPARC's
statistic the mass-to-light ratios absorb most of that. Its a0 is a Lagrangian constant, so it does not evolve. As
the door HZN1 named, a perturbation calculation of covariant emergent gravity with baryons, it is closed for this
Lagrangian: no still wells can come from it. That is a statement about the printed theory and DS17's mass-term
variant, not about every possible covariant completion of Verlinde's idea.

## Approximations and limits

- The perturbations are treated in a sub-horizon local frame with the background strain held fixed. Terms of order
  H/k and the mass terms are dropped from the dispersion, so k -> 0 (tachyon) is not evaluated beyond KA8.
- The minisuperspace couples every normal fluid to the vector as -N a^3 rho_i(a)(1 + s_c phi), exact for dust and an
  approximation for radiation. Lambda is geometric and uncoupled.
- In Q2, the fluid is tight-coupled photon-baryon with neutrinos as a w = 1/3 fluid without anisotropic stress. The
  metric is sourced by the fluids only, and the vector's gravitating perturbation is neglected, as S17 eq. 12 does.
  The direct force enters the Euler equation quasi-statically.
- The data scan of Q1 is the frozen one (U'(0) = 0). Other initial data were not tried.
- S17's own normalisation and signs contain known errors (its footnote 2; DS17). This lane fixes |A| by HM18's static
  equation and grades the sign that attracts.
- Not read: Verlinde-matching's derivation away from Omega_Lambda = 1, and S17's Maple worksheet.

## Files

- CRITERIA.md, CRITERIA_SHA256.txt (8639145fbf); AMENDMENTS.md
- hzn2_sym.py, hzn2_sym.out, hzn2_sym.json
- hzn2_num.py, hzn2_num_canonical.out/.json, hzn2_num_alt.out/.json (the .out files hold the run logs; *.log files are git-ignored and stay local), run_num_*_time.txt
- hzn2_rerun.py (A6; its two log lines are quoted in RESULT and AMENDMENTS; stopped after the first datum, so no json)
- hzn2_sparc.py, hzn2_sparc.out, hzn2_sparc.json
- HZN2.lean, HZN2_MUTATE.lean, compile.txt, compile_MUTATE.txt

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
