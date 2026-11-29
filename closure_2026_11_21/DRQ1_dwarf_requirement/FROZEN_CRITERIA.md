# DRQ1 frozen criteria: what the missing dwarf ingredient must be (2026-11-22)

Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing
file edited; other lanes' folders read only. Paper / light compute only (small CPU Python under nice 19, < 1 GB; no GPU,
no N-body, no forest build) while ESW1 part B runs. Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

**Not blind (disclosed).** Before freezing I read in full the RESULT.md files of CLA2, CLA3, CLA4, MBS1 (and
REQUIREMENTS.md), RTN1, XCF1, DEX1, ACT2, RRG1, HYF1, CPF1, JNC1, the grade outputs of CLA4 and ESW1 part A, CLA2's P1 output,
CLA3's fit lines, and lines 87-100 of deposit/ELM_halo_mechanism_elimination_2026.tex. So the quoted D values (CLA4
geometric means 0.949 / 0.959 at R0, 0.800 / 0.771 at R2, 0.804 / 0.776 at N2b, 0.627 / 0.573 at E3; CLA3 9.0 fits
0.703 / 0.719; CLA2 P1 10.45 fits 1.163 / 1.179) were known. No number of this lane (deficits, slopes, profiles,
concentrations, retentions, crossed charge outside R_k) was computed before this file was hashed.

Hand expectation (before any number): the deficit grows toward low mass about like the law's own X(x_k) (x_k = R_k / r_M
falls with M_b), so the missing piece behaves like "baryonic Tully-Fisher versus dust-halo scaling"; a mass-dependent
retention (fewer retained baryons per charge in dwarfs) can meet it arithmetically, everything that only moves energy
cannot. Confidence ~60 %.

## 0. Definitions (kept from CLA4 / RRG1)

- X(x) = (sqrt(1 + 4 x^2) - 1) / 2; r_M = sqrt(G M_b / a0); x = r / r_M.
- D_k = X_s F(R_k) / X(x_k), F(r) = C(< r) / C(< r_ta) (particles only), X_s = 59.49 (XS of the CLA setups), R_k and the
  demand X(x_k) from the RRG1 rows at the run's own log M_b (log-interpolated as in CLA4's rowval). Band [0.794, 1.26].
- Missing charge inside R_k, in units of the galaxy's own M_b: **dN_k = X(x_k) (1 - D_k)** (positive = short).
- R_zv from the same RRG1 rows (R_zv_kpc). Law demand inside R_zv: X(x_zv).
- Retention: X_s = 5.41 / F_b, so X_s = 59.49 is F_b = 0.0909 (the record's lower end, RTN1 FROZEN_CRITERIA.md:34-35).

## 1. Deficit sizing (part 1)

**Sources and flags.**
- PRIMARY: CLA4 exact-kernel runs (runs/ read only; CLA4's analyse copied): rungs R0, R2, N2b (6 seeds: 0, 8, 16, 19, 21,
  23), E3 (seeds 0, 8). Target T 9.4; own masses 9.35-9.56.
- FLAGGED (reported, used only where the primary has no data): CLA3 rung-0 fits at T 9.0 and 9.4 (old torch kernel;
  KA-K showed 4 of 6 seeds within 0.01 dex at rung 0; its rung-2 frequency-map defect does not touch rung 0) from
  cla3_grade.json "fits"; CLA2 P1 rung-0 fits at 9.4 and 10.45 (old kernel, 16 runs each) from cla2_posthoc_P1.json.
  The KA-S failure of CLA4 (smooth control also falls with softening) is carried as a stated caveat, not corrected.

**Resolution rule (frozen).** Per cell (footing, z in {0, 0.3}, k in {2, 3}):
- R_res = geometric mean over the six seeds of D(N2b) / D(R0) (finest complete rung over the coarsest, same seeds);
- r_E3 = geometric mean over seeds 0, 8 of D(E3) / D(R2) (the one finer softening step);
- D_gen = the rung-0 value at the exact mass (what D would be if the whole resolution fall were an artefact);
- D_best = D_gen x R_res (finest complete rung);
- D_ext = D_best x r_E3 (finest measured step applied);
- D_ext2 = D_best x r_E3^2 (one further equal step: the trend has not stopped, so this is the carried lower bound).
- The deficit is reported as dN at D_best with the bound [dN(D_gen), dN(D_ext2)]. The spec value is dN(D_ext), the
  middle of what has been measured.

**Exact-mass values.**
- 9.4: D_gen = CLA4 six-seed R0 geometric mean, moved from the seeds' mean own log M_b to 9.4 with the rung-0 slope beta_0
  of section 2 (D x 10^(beta_0 (9.4 - lbar))). Reported alongside: CLA3 rung-0 fit at 9.4, CLA2 P1 fit at 9.4.
- 9.0: D_gen = CLA3 rung-0 fit at 9.0 (flagged; no exact-kernel run exists at 9.0). The resolution factors are 9.4's
  (stated assumption).
- 10.45: D_gen = CLA2 P1 fit (flagged; no ladder at 10.45). Two brackets: A (resolution fall dwarf-only: 10.45 unchanged)
  and B (universal fall: 10.45 x R_res x r_E3).

**Radius range (frozen).** On every CLA4 N2b run (and, flagged, CLA3's eight T 9.0 rung-0 runs), z 0 and 0.3, k 2 and 3:
- D(r) = X_s F(r) / X(r / r_M) at r = R_k / 4, R_k / 2, R_k, R_zv (flag r < 2 r_conv, r_conv from CLA4's rule);
- delivered charge in the shell [R_k, R_zv]: A_zv = X_s (F(R_zv) - F(R_k)); and in [R_k, r_ta]: A_ta = X_s (1 - F(R_k));
- the k-crossed part of each: Q_x,zv and Q_x,ta (particles with nperi >= k), in M_b;
- phi_zv = dN_k / A_zv and chi_zv = dN_k / Q_x,zv (also with r_ta).
- Word per (footing, z, k), on the medians over runs, at dN(D_ext):
  - "IN THE SHELL, CROSSED" if chi_zv <= 1;
  - "IN THE SHELL, NOT CROSSED" if phi_zv <= 1 < chi_zv;
  - "NEEDS BEYOND R_zv" if phi_zv > 1 (then the same with r_ta reported).

**Spec word per dwarf cell (9.0 and 9.4, z, k, footing), at D_best:** "SHORT" if D < 0.794, "IN BAND" if 0.794 <= D <= 1.26,
"OVER" above. Lane spec word: **DWARF DEFICIT CONFIRMED** if every 9.0 cell is SHORT at D_best on both footings and every
9.4 cell is SHORT at D_ext; **DWARF DEFICIT PARTIAL** if at least one dwarf cell is SHORT at D_best; else **NO DWARF
DEFICIT**.

## 2. Scaling (part 2)

- Rung-0 points per cell: CLA3 fit 9.0, CLA3 fit 9.4, CLA4 R0 six-seed mean (at its mean own log M_b), CLA2 P1 fit 9.4,
  CLA2 P1 fit 10.45. OLS of log10 D on log M_b gives beta_0; uncertainty = the jackknife range (leave one point out).
- Resolved slope: dwarf points (all but 10.45) x R_res x r_E3 (D_ext level); beta_A with 10.45 unchanged, beta_B with 10.45
  also scaled (= beta_0 by construction; reported).
- The law's own dependence: F_k = D X(x_k) / X_s at each point; OLS slope beta_F of log10 F on log M_b. beta_law =
  -d log10 X(x_k) / d log M_b from the rows (finite difference 9.0 -> 10.45). Reading frozen: if |beta_F| <= 0.5 x |beta_0|
  the deficit is "CARRIED BY THE LAW'S X(x_k)" (the delivered dust fraction is close to mass-independent and the
  law's demand sets the trend); otherwise "DUST FRACTION ALSO SCALES".
- The missing piece's law: dN(M_b) / M_b = X(x_k(M_b)) - X_s F(M_b), F(M_b) = 10^(a_F + beta_F (log M_b - 10)), fitted at
  the D_ext level with bracket A; tabulated on log M_b 8.0, 9.0, 9.4, 10.0, 10.45 with the band from the jackknife and
  the [D_gen, D_ext2] resolution bracket; zero crossing log M_b* where dN = 0. Also the supply multiplier m_D = 1 / D
  and its power law in M_b.

## 3. Candidate screen (part 3)

Words: "CAN MEET THE SPEC" (paper arithmetic supplies dN at every dwarf cell at D_ext, within limits stated with the
word); "CANNOT" (it adds no charge inside R_k, has the wrong sign, or is smaller than dN at its maximum); "ALREADY CLOSED"
(a record line closes it; file:line cited); "NOT EVALUABLE ON PAPER" (then the simulation that would test it, sized for
about 3 h GPU from CLA4's timing: R2 about 280 s and N2b about 1,230 s per run).

- (a1) DEX1's exchange scaled up in small halos: CANNOT if it conserves N at the switch (ACT2 / DEX1 lines), since dN is
  charge. Reported: the energy that concentrating dN from the shell into R_k would have to remove,
  E_sink ~ dN v_f^2 ln(r_src / R_k), r_src = charge-weighted mean radius of A_zv, against ACT2's W_sw.
- (a2) the reversed exchange (an energy SINK at the k-th crossing, dark energy absorbing): CANNOT if the k-crossed charge
  outside R_k is below dN (chi_ta > 1 at D_ext, medians); otherwise NOT EVALUABLE ON PAPER (simulation: crossing-triggered
  energy loss in CLA4's code).
- (b1) extra supply from beyond r_ta / the environment: ALREADY CLOSED if the record's counted-once rule and its closed
  supply routes cover it (cite), and also CANNOT-as-needed if A_ta >= dN (the amount is already inside r_ta).
- (b2) local draw from [R_k, R_zv] (HYF1's hybrid): graded by the radius word: NEEDS BEYOND R_zv -> CANNOT (the hybrid
  stops at R_zv); IN THE SHELL, CROSSED -> NOT EVALUABLE ON PAPER (JNC1: the action does not decide the junction;
  needs post-switch dynamics); IN THE SHELL, NOT CROSSED -> CANNOT under C* (uncrossed charge has not converted).
- (c) earlier formation for dwarfs: per N2b run, the NFW concentration c_ta = r_ta / r_s that reproduces F(R_k), and c_req
  for D = 1 and D = 0.794 (at D_ext's factor); q = c_req / c_ta. EdS proxy: (1 + z_f) and sigma(M) at the dwarf scale
  must rise by q. Word: NOT EVALUABLE ON PAPER if the median q(D = 0.794) <= 3 (the forest decides; HYF1-type build sized);
  CANNOT if > 3 (an amplitude change of order 3 in sigma at k ~ 1 / Mpc is outside any CMB-fixed spectrum). Stated with the
  word: the dust phase's spectrum is fixed by the CMB fit (KA3 sigma_8 0.835), so any q > 1 is a new primordial ingredient.
- (d) mass-dependent retention (supply per retained baryon): halo rescaled at fixed M_b by m (C'(< r) = m C(< r m^(-1/3))):
  primary bracket R_k tied to the halo (R_k m^(1/3), x_k m^(1/3)): D' = X_s m F(R_k) / X(x_k m^(1/3)); bracket R_k tied to
  M_b (rows): D' = X_s m F(R_k m^(-1/3)) / X(x_k). Solve m for D' = 1 and 0.794 per N2b run, apply r_E3 as a fixed factor
  (D_ext level); F_b,req = 0.0909 / m. Word: CAN MEET THE SPEC (BELOW THE RECORD'S F_b FLOOR) if every median F_b,req
  < 0.0909 and >= 0.01; CAN MEET THE SPEC if within [0.0909, 1]; CANNOT if no m <= 20 solves. Reported: the tightness
  requirement sigma(log F_b) <= 0.054 / (d log g(R_k) / d log m).
- (e1) mass-dependent switch count k in {1, 2, 3}: CANNOT if max over k of D_k at D_best (ESW1 part A k = 1 values for the
  same runs) stays below 0.794 at 9.0 and 9.4 z 0. (e2) mass-dependent stiffness mu_in: CANNOT if the record shows that
  stiffness at fixed N moves no charge (ACT2), and ALREADY CLOSED as a host-property key if SLR1 lists it (cite).
- (f) anything else the record suggests, each with one of the four words and its reason: f1 the switched core's own
  gravity pulling more charge in (Gauss at R_k); f2 baryonic contraction (the runs already carry the baryon point); f3 the
  resolution fall being an artefact (graded on D_gen at 9.0); f4 later epoch (z 0 vs 0.3 at D_best); f5 tides.

## 4. Falsification reading (part 4)

If no candidate reads CAN MEET THE SPEC inside the record's ranges, the lane states what form B with C* then predicts for
dwarfs: Delta log g(R_k) = log10[(1 + D X(x_k)) / (1 + X(x_k))] at D_best / D_ext, and D(r) at R_k / 4 and R_k / 2, against
the law's 0.054 dex tightness. The reading is stated in plain words (what is refuted, what is not).

## 5. Known answers (must pass, else NO VERDICT)

- KA1: CLA4 geometric means reproduced to the printed 3 decimals (canonical D_2 / D_3: R0 0.949 / 0.959, R2 0.800 / 0.771,
  N2b 0.804 / 0.776, E3 0.627 / 0.573; alt R0 0.861 / 0.870, R2 0.726 / 0.699, N2b 0.730 / 0.704) and per-seed N2b
  canonical D_2 0.601, 0.660, 1.055, 0.777, 0.967, 0.859.
- KA2: RRG1 row canonical z 0 k 2 at 9.4: X(x_k) = demand = 21.408 (3 decimals) and D_k(row) = demand - C_R_k = 4.716.
- KA3: CLA3 fits 9.0 z 0 canonical 0.703 / 0.719 and CLA2 P1 10.45 z 0 canonical 1.163 / 1.179 read back.

## 6. MUTATE (must change a word)

MU1: the law's demand x 0.6 everywhere (as if the law needed 40 % less charge). Expected: the lane spec word leaves DWARF
DEFICIT CONFIRMED (or PARTIAL). If it does not change, the lane reads NO VERDICT. Run with `--mutate`, separate outputs
(`drq1_*_MUTATE.*`).

## 7. Lean (optional)

If time allows: DRQ1.lean certifying the deficit algebra (dN = X (1 - D) > 0 iff D < 1; D' monotone in m for the
retention form; Delta log g sign), with a MUTATE twin that must fail to compile. Certifies algebra only, no number or word.

## 8. Ending

RESULT.md ends with "Adopts nothing. kappa = 1/2 FITTED; not theory closed."
