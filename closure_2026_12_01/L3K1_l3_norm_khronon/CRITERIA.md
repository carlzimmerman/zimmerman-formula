# L3K1 CRITERIA (frozen before any script or number of this lane)

Lane: Neon's round-4 proposal, the "L3-norm khronon" term. The owner said "swing it". Folder
closure_2026_12_01/L3K1_l3_norm_khronon/. TEST lane. It adopts nothing. Rule 6 stays ADOPTED. kappa = 1/2 and 5.41
FITTED. The footings are canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, and they are never pooled. Cold dark
energy is a gravitating field component, never a particle. Do not touch any Gaia DR4 seal, scorer or prereg file.

Collision check made before writing: `ls closure_2026_12_01/` shows no L3K1, and `git log --oneline origin/main
--grep=L3K1` (and `--all`) is empty.

## 0. The term, as given (Neon, round 4)

S = c^4/(16 pi G) ∫ sqrt(-g) [ R + 2 a_mu a^mu - (beta/2) F ] + S_m, with F = ( |theta|^3 + lambda^3 |a|^3 )^{2/3},
lambda = 2/sqrt(beta), u_mu the khronon unit vector, a_mu its acceleration, theta = nabla.u. Mostly-plus signature.

Neon's claims, each tested here and none assumed:
- (C1) the static pi equation is nabla^2 Pi_theta = 0;
- (C2) Pi_theta = -beta theta^2 (theta^3 + lambda^3 a^3)^{-1/3};
- (C3) the cosmic boundary value is Pi_theta = -3 beta H/c;
- (C4) w^2 - w - x^3 = 0, with w = (theta/theta_c)^3, theta_c = 3H/c, x = |grad Phi|/a0(t);
- (C5) div[mu(x) grad Phi] = 4 pi G rho with mu = x / w^{2/3};
- (C6) mu(1) = phi^{-2/3} = 0.7256, high x mu = 1 - 1/(3 x^{3/2}), and the deep limit g = sqrt(a0 g_N);
- (C7) beta lambda^2 = 4, so the a^2 terms cancel at high acceleration;
- (C8) Psi = Phi;
- (C9) G_cosmo = G/(1 + 3 beta/4);
- (C10) a0(t) = (3 sqrt(beta)/2) c H(t), so beta = 9.08e-3 / 1.326e-2 at H0 67.4.

Pre-read notes from the brief. They are tested here, not assumed:
- the elimination of theta may need a Legendre (Routhian) step, because Pi_theta is a nonzero constant;
- this mu is sharper than simple-mu;
- a0 proportional to H(z) was graded in HZN1 G2;
- with alpha = 2 and no screening, the BPS formulas give alpha1 = -8.

## 1. Inputs, fixed now

- H0 = 67.4 km/s/Mpc and Omega_L = 0.685, the record's cosmology (HZN1).
- beta per footing is derived, never fitted: beta = (2 a0 / (3 c H0))^2.
- The khronon convention for the PPN step is BPS: Blas, Pujolas and Sibiryakov 2011, arXiv:1007.3503, JHEP 1104:018.
  - Section 5.4 (eqs. 5.27, 5.30, 5.32, 5.34) was read from the arXiv PDF text. The rest of the paper, including
    appendix E's derivation, was not read in full, so these formulas are **PROVISIONAL**.
  - Action (5.27): S = -(M'^2/2) ∫ sqrt(-g) [R + beta_B ∇_mu u_nu ∇^nu u^mu + lambda' (∇.u)^2 + alpha_B a^2], in BPS's
    signature. The flip from this lane's mostly-plus form (R -> -R, a^2 -> -a^2, theta^2 unchanged) maps the term to
    alpha_B = 2 - (beta/2) dF/d|a|^2 and lambda' = (beta/4) d^2F/dtheta^2, with beta_B = 0.
  - Small-parameter results (5.34): alpha1 = -4 (alpha_B - 2 beta_B), and
    alpha2 = (alpha_B - 2 beta_B)(alpha_B - lambda' - 3 beta_B) / (2 (lambda' + beta_B)).
  - G_N = G/(1 - alpha_B/2) (5.30); G_cosm = G/(1 + 3 lambda'/2 + beta_B/2) (5.32).
  - Bounds: |alpha1| <= 1e-4 and |alpha2| <= 2.4e-7, the bounds AX1 used. BPS quote |alpha2| <~ 1e-7, which is reported
    alongside.
- Solar System inputs are AX1's (rebuild_2026_10_22/AX1_action_for_law/common/ax1_engine.py):
  - GM_sun 1.32712440018e20; r_Saturn 9.5826 AU;
  - Saturn bound 7.0e-15 m/s^2 (Earth 8.7e-15 and Mars 1.4e-15 are reported only);
  - Hees 2 sigma interval for Q2: [-3.0e-27, 9.0e-27] s^-2 (E2_field_equation);
  - fields: E0 Newtonian g_Ne = 6.913e-11; E1, E2, E3 total g_e = 1.9, 2.2, 2.6 x 9.36e-11, converted to Newtonian
    with the lane's own mu.

## 2. Questions, rules and words (each per footing; never pooled)

### Q1 ALGEBRA (sympy; script l3k1_sym.py)

Re-derive C1 to C10 from the action:
- in the static weak field, phi = t + pi(x), u_i = ∂_i pi to first order, theta = ∇^2 pi, a_i = ∂_i Phi;
- in FRW, for C9.

Checks:
- **C5 by the Euler-Lagrange route.** Vary Phi at fixed pi, then impose Pi_theta = const. The residual against
  mu = x/w^{2/3} must be exactly 0.
- **C5 by the Routhian.** The flux of R = L - Pi_theta theta at fixed Pi_theta must equal the Euler-Lagrange flux.
- **Envelope comparison, reported.** The naive "substitute theta(a) into L and vary" flux is computed. If it differs, the
  Routhian is the correct elimination.
- **C8, Psi = Phi.** The traceless ij source of the F term is computed to the order the static weak field allows, and the
  word is "Psi = Phi at linear order in the metric perturbation". Their size relative to the Newtonian source at r_M is
  reported.
- **C10.** Recompute beta per footing and compare with 9.08e-3 / 1.326e-2 to 3 significant figures.

Words:
- **ALGEBRA HOLDS** if every claim is confirmed.
- **ALGEBRA HOLDS WITH A CORRECTED STEP** if a claim holds only after a step is corrected, and the field equation C5 and
  the limits C6 survive.
- **ALGEBRA FAILS** if C4, C5 or C6 is wrong.

Footing independent, except C10.

### Q2 SPARC (script l3k1_sparc.py)

- The statistic is PD1's, exactly as HZN2 used it (closure_2026_11_30/HZN2_covariant_eg_perturbations/hzn2_sparc.py
  sparc(), algebraic mode, imported or copied unchanged):
  - QX8's loader;
  - the per-galaxy mass-to-light grid, profiled as the record does;
  - weighted log residual rms over all galaxies.
- The model is g = a0 x(y), where x solves x^2 / w(x)^{2/3} = y = g_N/a0, with a0 the footing value.
- **PASSES THE SPARC LINE** if rms(all) <= 0.0660 (canonical) / 0.0658 (alt). **FAILS** otherwise.
- The law's reference is 0.0560 / 0.0558, the exact-field term on simple-mu.
- Secondary check (it can add FRAGILE only): rms(L3K1, algebraic) - rms(law, algebraic) <= 0.010. If this disagrees
  with the primary word, the word carries "[FRAGILE: the algebraic-to-algebraic comparison disagrees]".
- Massive-galaxy rms, the mean residual and the median M/L are reported.

### Q3 a0(z) (script l3k1_q3.py)

- The predicted ln a0(z) = ln E(z) + const is put through HZN1's G2 weighted ln-slope, on CSA1's MUSE weights copied from
  hzn1.py.
- pull = (0.4262 - slope)/0.0806. **PASSES** if |pull| <= 2, **FAILS** otherwise.
- Every word carries "[FRAGILE: MDZ1's brackets span both words]".
- The word is footing independent, because a0 is proportional to H.
- Stated assumption: theta_cosmic = 3H/c (comoving khronon) on the record's E(z). The G_cosmo change is not refitted.

### Q4 SOLAR SYSTEM (script l3k1_solar.py; Q2 solver = E2's aqual_axi.py, imported unchanged)

**(a) Saturn radial delta g.**
- delta g = g - g_N at Saturn, from the exact mu. It is isolated: at x ~ 7e5 the MW field changes x by less than 1e-9.
- **PASSES** if delta g <= 7.0e-15. **FAILS** otherwise.
- Earth (1 AU) and Mars are reported.

**(b) Q2.**
- Use E2's Route A, the axisymmetric AQUAL solver (the action's equation C5 is AQUAL form), with this lane's mu.
- The Law object takes w(y) = x(y)/y - 1 and one_minus_mu(x) in closed form: 1 - mu = (w/(x^3 + w)) / (1 + mu + mu^2).
- Production grid: E2's RES_A (Nr_per_dec 60, Nt 96). Q2 is extrapolated as E2 does, at the four fields E0 to E3.
- **PASSES** if all four Q2 lie inside the Hees interval. **FAILS** if all four lie outside.
- **FAILS (E-DEPENDENT)** if some lie inside and some outside. The gate needs all four.
- The QUMOND Q2 from the AX1 engine's q_int with A = nu - 1 is reported, not graded.

**(c) alpha1 and alpha2 (PROVISIONAL, section 1).**
- Expand F about the screened static background: Pi_theta = -3 beta H/c, theta_b = theta_c w(x)^{1/3}, |a| = x a0/c^2.
- Take the effective couplings at background x:
  - alpha_B^T = 2 - (beta/2) ∂F/∂|a|^2 (transverse reading);
  - alpha_B^L = 2 - (beta/4) ∂^2F/∂|a|^2 (longitudinal, (1/2) f''-type reading; for |a|^2 polynomial reading
    f = F(|a|^2), (1/2) d^2 F / d(|a|)^2);
  - lambda' = (beta/4) ∂^2F/∂theta^2.
- Apply the BPS small-parameter formulas with the larger |alpha_B| of the two readings.
- **PASSES** if |alpha1| <= 1e-4 and |alpha2| <= 2.4e-7 at both Saturn and 1 AU. **FAILS** if either bound is
  exceeded at either radius.
- Reported:
  - the mixed ∂^2F/∂theta∂|a| coefficient;
  - the suppression factor needed (bound / unscreened value, with the unscreened alpha_B = 2, alpha1 = -8) against the
    one achieved (screened / unscreened), at Saturn and 1 AU;
  - for alpha2, the unscreened BPS value, which lies outside the formulas' small-parameter range and is marked so.
- Stated caveat: the BPS formulas assume a homogeneous background with a = 0. Applying them with local effective
  couplings on an a != 0 background is this lane's reading, not BPS's. The word is therefore
  "PASSES (PROVISIONAL)" / "FAILS (PROVISIONAL)".

The Q4 gate passes only if (a), (b) and (c) all pass.

### Q5 KiDS (script l3k1_ko2B.py, a copy of RGK1's rgk1_ko2B.py)

- Use RGK1's chain (KO2's stack harness through rgk1_ko2B.py).
- The plant on every lens and every pool neighbour is the own-field profile of this mu: phantom mass
  m3(x) = nu_L3K1(1/x^2) - 1 in r_M units, untruncated, with no cut and no cold component.
- The design columns, data, pool, window, shuffles, designs, normal matrix and jackknife are KO2's and unchanged (the
  KO2 cache).
- Code changes allowed in the copy:
  - the layout-A profile is replaced by the mu profile, with one scale-free table per footing;
  - the edge xe (units l) is chosen so that xe l > 10 Mpc for every lens;
  - the projected tail beyond xe is added analytically for m3 linear in x;
  - output names, and an env switch selecting the plant MU = L3K1 or LAW.
- **Known answer KA-K5.** The LAW plant (simple-mu phantom, the same machinery) reproduces ko2.json's floor (the law's
  own-field R_ext) to 0.01, primary design, both types, both footings. If it fails, there is no word.
- Grading, exactly as rgk1_ko2_grade.py: d = (R_data - R_pred)/s_tot, primary design decides.
  - **MU CONSISTENT** if |d| <= 2;
  - otherwise **MU MISSES (data above)** or **MU MISSES (data below)**;
  - the flag NOT SEPARATED FROM THE LAW if |R_pred - floor| < 2 s_tot;
  - the untied design B3 can add FRAGILE.
- Target: early types 0.487 +- 0.071 (s_tot 0.087); late types 0.277 +- 0.183.
- The Q5 gate passes only if both types read MU CONSISTENT in the primary design.

### Q6 COSMOLOGY (l3k1_sym.py)

- Analytic: expand F on FRW about a = 0 to second order in a. If the |a|^2 coefficient vanishes, alpha_B = 2 exactly at
  linear order, G_N -> infinity, and the linear Phi kinetic term vanishes (strong coupling).
- **BARE TERM FAILS COSMOLOGY** if strongly coupled, **PASSES** otherwise. No run.
- If a K(Q) dust sector is needed, KR1's GC-T applies (closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md
  section 4): any convex K(Q) that meets the forest line captures the dust in every galaxy turning around at
  z_c >= 1.259. This is stated, not re-run.

### Reported, not graded

- Wide-binary external-field factors at 10^4 AU in the MW field, from the linear AQUAL EFE (B_par = 1/mu_e,
  B_perp = 1/(mu_e sqrt(1 + L_e)), L_e = dln mu/dln x).
  - Computed for this mu and for simple-mu (form B's law inside its range), at E2's PREREG fields 1.778e-10 and
    2.078e-10.
  - No DR4 file is read or touched.

### Overall word (per footing)

- **CANDIDATE** if Q1 HOLDS (with or without a corrected step), and Q2, Q3, Q4 (a, b, c), Q5 and Q6 all pass.
- **FAILS AT <gates>** if any gate fails.
- **NOT EVALUABLE** if a known answer fails before a gate can be read.

## 3. Known answers (before grading; a failure stops the gate concerned)

- KA1: law (exact-field) reproduces PD1 L0 0.056046 / 0.055826 to 1e-9; law algebraic reproduces hzn2_sparc.json's
  0.0541 / 0.0537 to 1e-9.
- KA2: mu(1) = phi^{-2/3} = 0.72556 to 1e-5.
- KA3: HZN1's c H(z) pull -2.11 (to 0.01).
- KA4: E2's R1 canonical|none E0 Q2_AQUAL (simple-mu, a0 = 9.36e-11), reproduced by this lane's call of aqual_axi to 1%.
- KA5: KA-K5 above (law floor via the modified KiDS machinery).
- KA6: beta per footing equals 9.08e-3 / 1.326e-2 to 3 significant figures (C10).

## 4. Twins that must bite

- **T1, Neon's monomial.** 2a^2 - (beta/2) theta^2 - lambda_w a^3/theta, with lambda_w normalised so that mu -> 1
  (sympy derives its mu: s^3 - s^2 = x^3, mu = x/s).
  - Bites if the Saturn delta g is >= 100 x the L3K1 value; Neon's a0/3 is reported against it.
  - Its SPARC rms is reported.
- **T2, simple-mu swapped in.**
  - Bites if the SPARC rms equals the law's algebraic value, not L3K1's (difference > 1e-4).
  - Bites if Saturn delta g > 1e3 x the bound.
- **T3, beta lambda^2 = 4 broken** (lambda = 1.1 x 2/sqrt(beta)).
  - Bites if the sympy C7 residual is nonzero and the high-x delta g / g_N tends to a nonzero constant.
- **Lean.** L3K1_MUTATE.lean must fail (exit 1).

## 5. Lean certificate

L3K1.lean, compiled in fable_independent_2026/lean_2026 with `lake env lean <path>`, exit 0. It proves:
- w = (1 + sqrt(1 + 4x^3))/2 solves w^2 - w - x^3 = 0 (x >= 0);
- mu^3 = x^3/(x^3 + w), and from it 0 <= mu^3 < 1;
- 1 - mu^3 = w/(x^3 + w);
- at x = 1, w = phi and mu^3 = 1/phi^2;
- beta (2/sqrt beta)^2 = 4 (beta > 0);
- the a^2 cancellation 2a^2 - (beta/2) lambda^2 a^2 = 0;
- 6 + 9 beta/2 = 6 (1 + 3 beta/4);
- the monomial twin's s^3 - s^2 = x^3 normalisation algebra.

L3K1_MUTATE.lean states wrong versions of these and must exit 1.

## 6. Change control

- Any change after this file is committed goes in AMENDMENTS.md, marked "before any graded number" or POST HOC.
- POST HOC readings are kept apart in RESULT.md.
- Compute: nice, single thread, preemptible.
- Commit with explicit paths only.
