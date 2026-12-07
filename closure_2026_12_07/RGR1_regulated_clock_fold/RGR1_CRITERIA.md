# RGR1 criteria (FROZEN, committed alone with RECORD_CHECK.md, before any RGR1 script or number)

**Lane.** RGR1: the outside model's closure-plan steps 13-15. (a) Re-grade X14's C2 / the Horava-type
+(alpha/2)(div a)^2 regulator inside GDS1's pipeline; (b) GDS1's missing stage 3, a 1+1D fold / saturation run with
C1, C2 and both; (c) the unitary-gauge (ADM / Dirac) constraint count of form B plus the regulator. A TEST lane: it
adopts nothing. kappa = 1/2 and 5.41 FITTED. Form B (RTS1), rule 6 and P9 (mu_K = 1e9 per Mpc) stay ADOPTED. Footings
never pooled: every word below is scale-free in a0 unless a number is printed as canonical / alt. Cold dark energy is a
gravitating field component, never a particle. Pin for record reads: e8c64595a2.

**Not blind.** Before freezing I read GDS1, X14, X14B, DOF1 and RTS1 (RECORD_CHECK.md) and fetched the ISL abstracts.
By-hand expectation, stated before any script:
- (a) C2 adds no time derivative, so 3 DOF; s = +1 has no Poisson zero (no ghost / pole). The C2 Poisson factor only
  enters the second factor of omega^2 = rho0 x (...), so on Minkowski (rho0 = 0) omega^2 = 0 at every k (MARGINAL: no
  dispersion), on FRW-like P9 the large-k limit becomes +rho0 K (a constant: positive UV sign, zero group speed) with an
  IR band k < (mu_K^2/alpha)^(1/4) at the Jeans-like rate, and inside the law's field the large-k limit is positive for
  rho0 > 0. The static branch is untouched except a Yukawa (alpha_Y = -1, lambda = l) inside r ~ l. Expected word:
  HEALTHY-WITH-BOUND, but no dispersion on Minkowski. With GDS's D added (information), the band becomes bounded.
- (b) Neither regulator removes the fold at its bound: C1's support is c_A^2 = B (M_theta - 1), 0 on a zero-charge
  stream and ~1e-17 w^2 at the P9 bound; C2 at 38.6 um is ~1e-23 of the fold length and does not change the sheet kick.
  Expected: FOLDS for (i), (ii), (iii); cap not reached.
- (c) DOF1's linear Dirac engine takes the regulators as extra quadratic terms with no new velocities: count 3 holds;
  doing it at DOF1's level is tractable; a fully nonlinear constraint algebra on arbitrary backgrounds is not.

## (a) `rgr1_symbolic.py` (sympy; X14's `disp` copied from GDS1 / X14B with provenance)

Representative: X14's C2 row, Poisson -k^2 (1 + s l^2 k^2) dphi = K drho, with alpha = l^2 (the outside model's
normalisation, checked by A-CLAIM), graded sign s = +1.

Known answers (must hold before any graded line is read):
- KA1 X3 B1-S: omega^2 = rho0 [k^2/chi - K], residual 0 (Theta 0 and 1).
- KA2 X14 C1 row: omega^2 = (rho0 + B k^2/K)(k^2/chi - K), residual 0.
- KA3 X14 C2 row: the omega^2 (Theta 0, s = +1 and -1) equals X14's JSON `classes.C2.omega2_Theta0` (sympify, residual 0).
- KA4 GDS1's product form (rho0 + D k^4/K)(k^2/chi - K), residual 0.

Graded items:
- A-DOF: number of omega^2 roots of the PN determinant + 2 tensor = 3, and the term carries no time derivative.
  Word 3 DOF / NOT 3.
- A-GHOST: the Poisson symbol k^2 (1 + s l^2 k^2) has no zero at real k > 0. NO GHOST / POLE (s = -1 must give POLE).
- A-CLAIM: at M_theta = 1, omega^2 / rho0 - K (alpha k^4 - mu_K^2) / [(k^2 + mu_K^2)(1 + alpha k^2)] = 0.
  CLAIM HOLDS / CLAIM WRONG; and lim_{k->oo} omega^2 = rho0 K checked separately.
- A-UV, three backgrounds (Theta 0; Theta 1 printed): (i) Minkowski rho0 = 0, M_theta = 1, at mu_K = 0 and P9;
  (ii) FRW-like rho0 = 0.26 rho_crit > 0, M_theta = 1, P9; (iii) static MOND M_theta = 1 + dM, both charge signs, at
  mu_K = 0 and P9. Per background the word is POSITIVE UV (lim omega^2 >= 0, or +oo), MARGINAL (omega^2 = 0 identically)
  or NEGATIVE UV. Line (X14 P6(c), as GDS1 S2d): C2 FAILS A-UV only if, against the alpha = 0 baseline on the same
  background, it makes the growth rate unbounded in k, or raises the largest band rate above max(H0, the baseline's
  largest rate). Numbers at P9 with l at the ISL bound (H0 = 67.2 km/s/Mpc, X14's).
- A-STATIC: C2 does not enter the clock's static EL (sigma = -C t) and changes only Poisson; the point-mass field ratio
  g / g_N = 1 - (1 + r/l) e^{-r/l} (from the C2 Green function, sympy). LAW EXACT ABOVE l iff the deviation is that
  factor and it is < 1e-12 for r >= 30 l; the SPARC shift is then 0 dex to e^{-r/l} (r / l printed at 0.1 kpc).
- A-ISL: l <= 38.6 um (Lee et al. 2020, 95 %), Kapner 56 um beside it; alpha = l^2 <= 1.49e-9 m^2.
- Information (not graded): C2 + GDS's D together (the outside chain): omega^2, its large-k exponent, the band edge and
  the D that keeps the band rate <= H0 at the ISL l.

(a) word: **C2 HEALTHY-WITH-BOUND** iff A-DOF 3, A-GHOST NO GHOST, A-UV not FAILS on any background and A-STATIC LAW
EXACT ABOVE l; otherwise **C2 FAILS (item)**. Printed beside it: DISPERSION ON MINKOWSKI YES / NONE.
MUTATE (`--mutate`): s -> -1. A-GHOST must read POLE, the word must change, exit 1.

## (b) `rgr1_fold.py` (numpy; a minimal solver of X14's F1c planar label system, since the record has none: RECORD_CHECK)

**Equations (X14 F1c / F1d, Theta = 0, mu_K = 0), Lagrangian labels q, positions x_j(t):**
- x_tt = U(K P_j) - K P_j - K [Sigma_b(<x_j) - Sigma_b/2]_l - K [clock column correction]_l, with P_j = S_j - S_N/2,
  S_j the clock column left of label j, U(y) = a0 y / (a0 - |y|) (X14 F1a; flux cap |K P| < a0).
- C1 (X14's C1, PN term -(B/2K) sigma_zz^2): the continuity flux gains -(B/K) v_zz, so D_t S_j = (B/K) v_zz(x_j)
  (three-point non-uniform second difference; S_0, S_N fixed: total charge conserved). B = beta c^2 / (2 + 3 beta).
- C2: the Newtonian parts (baryons and clock charge) use the C2 planar kernel E_l(u) = (1/2) sign(u) (1 - e^{-|u|/l})
  (O(N) two-pass recursion for the label sheets, closed form for the slab); l = 0 is the exact step.
- mu_K = 0 only. Stated by hand (checked symbolically in (a)): C1's support factor at P9,
  K [(M_theta - 1) k^2 - M_theta mu_K^2] / (k^2 + M_theta mu_K^2), is <= its mu_K = 0 value K (M_theta - 1) at every k,
  so mu_K = 0 is the case MOST favourable to regularisation; a fold at mu_K = 0 is a fold at P9 in linear theory.
  A P9 1+1D run is NOT RUN (it needs the screened hold solve at mu_K L_fold ~ 1e4); stated as open.

**Setup (fold units: K = 1, sheet field g = K Sigma_b / 2 = 1, stream speed w = 1, a0 = 1).** Labels uniform on
q in [-3, 3], x = q, v = -1 at t = 0; baryon slab top-hat, thickness h = 2e-3, at 0. Two streams:
- Z (zero charge, X14 F2 exactly): S = 0. Analytic fold time tau_f = w / (K Sigma_b) = 0.5.
- Ch (charged, the law's field on): uniform rho_tau0 = 1/6 (max |K P| = 0.5 a0, M_L up to 4); X14's charged criterion
  omega_p tau_f <= 0.354 < 1/sqrt 2 predicts a fold.
RK4, dt = 2.5e-4, t_end = 1.5 (3 tau_f). Events: CROSSING = min_j (x_{j+1} - x_j) <= 0 (time by linear interpolation);
SATURATION = max |K P| >= a0 (1 - 1e-6) before any crossing; else neither by t_end.

**Physical regulator values in fold units** (w = 68.75 km/s, X14B's slower fold speed, the most favourable to C1;
L_f = w^2 / g with g = a0, canonical / alt):
- (i) C1 at beta_max(P9) = 2 H0^2 / (c^2 mu_P9^2 - 3 H0^2) (X14B: 1.005e-25): B_fold = B / w^2.
- (ii) C2 at l = 38.6 um: l_fold = l / L_f.
- (iii) both.
Information rungs (not graded): C1 at X14's pre-P9 beta_max(0.1 per Mpc) = 1.0e-5; B_fold in {1e-2, 1, 1e2};
l_fold in {1e-3, 1e-2, 1e-1}.

**Words per run and stream:** FOLDS (crossing with |t / t_control - 1| <= 1e-3, t_control the same stream's
no-regulator run on the same rung); CROSSES LATE (> 1e-3 later; a shock or delayed fold); CROSSES EARLY;
REGULARISED (no crossing, no saturation through t_end); SATURATES (cap first). (b) word per (i), (ii), (iii): SATURATES
if either stream saturates; else FOLDS if either stream FOLDS; else CROSSES LATE / EARLY if either crosses; else
REGULARISES.

**Controls (any failure -> (b) NOT EVALUABLE):**
- K0: no-regulator Z run crosses within 2 % of X14's tau_f = 0.5 (the slab and label spacing shift it by O(h, dq)).
- K0c: no-regulator Ch run crosses (X14's charged criterion).
- K1: total clock charge S_N conserved to 1e-12 relative in every run.
- K2: ladder N in {1500, 3000, 6000} (dt fixed) plus N = 6000 at dt/2: graded crossing times change by < 1e-2
  relative between the top two N rungs and between the dt rungs; words identical on the top two rungs. Graded numbers
  from N = 6000.
- PC (positive control, the solver can see regularisation): the Ch stream with a planted isothermal pressure
  p = c_p^2 rho_tau, c_p = 2 w (force -c_p^2 d_z ln rho_tau), no regulator: must NOT cross before t_end.
MUTATE (`--mutate`): PC's pressure sign flipped (c_p^2 -> -c_p^2); PC must cross, the control fails, exit 1.

## (c) `rgr1_dof.py` (sympy; DOF1's `dof1_lib.build_L`, `matrices`, `dirac`, `det_route` copied with provenance)

Added options: c2 coefficient e2: L += sqrt(-g) e2 (d_i a_i)^2 / (4K), a_i = d_i ln N (quadratic order); c1
coefficient e1: L += -sqrt(-g) e1 K^2 / (4K) (the lambda shift, X14's C1 in unitary gauge); a twin with a time
derivative of the lapse, L += sqrt(-g) e_t (d_t ln N)^2 / (4K) (must change the count).
- Known answers first: DOF1's KA1 GR = 2, KA3 khronometric (1/3, 1/5, 1/7) = 3 with the BPS c_s^2, and form B
  (a) mu_K = 0 and (c) P9 = 3 (R1 Dirac = R2 determinant degree), reproduced.
- Graded rows (form U, F'' = 0 and F'' = 1, mu_K = 0 and mu2 = 1, k in {1, 2/3, 5/2}): +c2 with e2 = +1 and -1; +c1
  with e1 = 1/3; +c2 +c1. Word: **COUNT 3 HOLDS** iff R1 = R2 = 3 on every graded row of the healthy sign; else
  **COUNT CHANGES (row)**. Spectra (factorised determinants) printed. The e2 sign that reproduces C2 s = +1 is
  identified from the static sector (Schur complement of the potential matrix onto the lapse), information; if singular,
  stated NOT IDENTIFIED.
- R3 extended: DOF1's nonlinear frozen-coefficient (N, P) block with the c2 term in the N-N entry; S' > 0 for the
  healthy sign at 20,000 random points (DOF1's ranges): NO RANK CHANGE / RANK CHANGE.
- Twin: e_t = 1 must change the count (expected 4); if it does not, the engine cannot see the regulator: (c) NOT
  EVALUABLE.
(c) word: **DONE AT DOF1's LEVEL** (linear Minkowski Dirac count + nonlinear (N, P) block symbol) with the count word,
and **NOT DONE** for the fully nonlinear constraint algebra on general backgrounds, with what it would take written out.
If the build or the Dirac rows do not finish within 40 min CPU (niced), (c) is SCOPED, NOT DONE.
MUTATE (`--mutate`): DOF1's planted known answer (GR expected 3) must fail, exit 1.

## Lean

`RGR1.lean` certifies, by `decide` / `norm_num` on printed rational instances: the s = +1 Poisson symbol is positive and
the s = -1 symbol vanishes at k = 1 (l = 1); the claimed factor's sign below and above the band edge
(alpha = mu = 1: k = 1/2 negative, k = 2 positive); the count arithmetic (30 - 2 * 6 - 12) / 2 = 3 and the twin's;
X14's zero-charge fold time w / (K Sigma_b) = 1/2 at w = 1, K Sigma_b = 2; the charged criterion instance
omega_p tau_f squared < 1/2 for the Ch stream's largest omega_p^2 = 1/2. `RGR1_MUTATE.lean` plants the opposite sign
of one fact and must fail (exit 1).

## Compute

`nice -n 19`, OMP_NUM_THREADS = 1, SIGTERM -> write what is done and exit (preemptible). Another lane's heavy jobs are
running; RGR1's jobs are single-core and small.

## Out of scope (open)

A P9 1+1D run with the screened hold; spherical F4 shells; PPN, GW speed and lensing with the regulators; the fully
nonlinear constraint algebra; anything adopted.

kappa = 1/2 FITTED. Adopts nothing.
