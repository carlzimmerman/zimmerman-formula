# GDS1 criteria (FROZEN, committed alone before any GDS1 script or graded number)

**Lane.** GDS1: an outside model's (Neon's) proposed higher-spatial-derivative term for form B's clock sector,
L_disp = -xi^2 h^{ab} nabla_a Theta nabla_b Theta (Theta the clock's expansion, the record's theta = nabla_m n^m).
Opened on the owner's "Both" (this lane and a Cassini Q2 lane). A TEST lane: it adopts nothing. kappa = 1/2 and
5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled (canonical a0 = 9.3603e-11, alt
1.1312e-10 m/s^2). Cold dark energy is a gravitating field component, never a particle.

**Not blind.** Before freezing I read X14 (`rebuild_2026_10_22/X14_caustic_completion/`) and X14B
(`closure_2026_12_05/X14B_fold_completions_clebsch_solid_vector/`). Hand guess, stated before any script: the term
is X14's class C1 with one more k^2 (theta^2 -> (grad theta)^2), so it enters X3's linear system as
rho_tau -> rho_tau + D k^4 / K; on the zero-charge, M_theta = 1 background at P9 that gives
omega^2 = -D mu_K^2 k^4 / (k^2 + mu_K^2), negative with a rate growing like k (worse than C1's bounded IR band).
If that holds, stage 2 is fatal at S2d and stages 3-4 numerics are not run.

Pin: origin commit 79a559306e for every quote. Stop at the first fatal fail.

## Stage 1: record check (words, no numbers of this lane)

S1 quotes the record verbatim (checked by script against `git show 79a559306e:<file>`), and grades the task's
premises:
- P-a "G0 failed: 1+1D spherical collapse folds or saturates": compare with ARA3's G0 / G0a / G0b rows and X14's
  F2 / F4. Word per premise: CONFIRMED / OVERSTATED / NOT FOUND.
- P-b "the failed R_Phi^2 amplitude multiplier on L_kh": grep the record. Same words.
- P-c "with J'(u) = u/(1+u), |P| < 4 a0 still exists": compare with RTS1's W(p) and X14's flux cap F1a. Same words.
- The form-B clock equations the term is added to are written in the record's notation: RTS1 E1-E5 (covariant) and
  X3 / X14's planar PN Lagrangian L1 (the linear system actually graded below).

## Stage 2: symbolic (sympy; `gds1_symbolic.py`)

**Representative.** In X3's L1 (fields phi, sigma, P; Xi = phi - sigma_t + sigma_z^2 / 2), theta = -sigma_zz at first
order (X14B's line "theta = -sigma_zz at first order"). The PN representative of L_disp is
L_GDS = -(D / (2K)) sigma_zzz^2, with D = 2 K xi^2 > 0 for real xi (Neon's sign: h^{ab} positive definite, so the
term is -(positive)). xi = 0 is D = 0.

**Known answers (must hold before any graded line is read).**
- KA1: X14's `disp` rebuilds X3's B1-S, omega^2 = rho0 [k^2/chi - K], residual 0 (Theta 0 and 1).
- KA2: X14's C1 row: the EL contribution of -(B/2K) sigma_zz^2 is -(B/K) sigma_zzzz and omega^2 = (rho0 + B k^2/K)
  (k^2/chi - K), residual 0; at zero charge and M_theta = 1, omega^2 = -B k^2 mu_K^2 / (k^2 + mu_K^2) (X14B C1-DOF).
- KA3: D = 0 returns the adopted action's omega^2 exactly.

**S2a modified equations.** Euler-Lagrange contribution of L_GDS in L1 (sympy euler_equations), and the continuity
flux it implies. Printed; no word.

**S2b dispersion.** omega^2(k) of X3's system with the GDS term, through X14's `disp` with cont_extra = D k^4 / K,
checked against the EL contribution of S2a. Word:
- DISPERSION AS CLAIMED: on the Minkowski / zero-charge background (rho0 = 0, M_theta = 1) omega^2 is
  a k^2 + b k^4 with a >= 0, b > 0 for some identification of Neon's lambda_kh with record quantities;
- DISPERSION CORRECTED: a positive k^4 branch exists on that background but the form differs;
- DISPERSION FAILS: on that background there is no positive k^4 branch (e.g. omega^2 = 0 or negative at large k).
Reported beside it, not graded: the large-k exponent table on a nonzero-charge, M_theta > 1 background (X14's
`exponent_table`, both charge signs).

**S2c ghost.** NO GHOST HOLDS iff (i) the added term has no time derivative (no Ostrogradsky partner), (ii) the
number of omega^2 roots + 2 tensor modes = 3 (DOF1's count, X14B C1-DOF), and (iii) the added energy density
+ (D / (2K)) sigma_zzz^2 is >= 0 for D > 0. Otherwise GHOST. Scope: the PN system only; the covariant Hamiltonian
analysis in unitary gauge is not done here (stated as open).

**S2d gradient stability (FATAL line).** Backgrounds, all at P9 (mu_K = 1e9 per Mpc, ADOPTED):
- (i) Minkowski: rho0 = 0, M_theta = 1;
- (ii) FRW-like: rho0 = Omega_c rho_crit-like > 0 (the cold dust, sign +), M_theta = 1 (expansion dropped for
  k >> aH, as in X14 / X14B);
- (iii) static MOND background (BMX1-style): M_theta > 1, both charge signs.
Line (X14's P6(c), the record's IR-band line): STABLE if, for some D > 0, omega^2 >= 0 at every k except a band whose
largest growth rate sqrt(-omega^2) is <= H0, AND the rate added by the GDS term relative to D = 0 is bounded in k.
FATAL (GRADIENT UNSTABLE) if on (i) or (ii) the GDS term's growth rate is unbounded in k (Hadamard ill-posed) or its
band rate exceeds H0 for every D > 0 that changes anything (D k^4 / K comparable to rho0 at any k below the
cut-off 1 / (1 AU), stated). (iii) is graded with the same line; reported per sign.
Also printed, not graded: the same at mu_K = 0 (pre-P9).

**S2e static limit and the SPARC bound.** On the record's static branch sigma = -C t (+ const) (X14 P1), compute the
GDS term's EL contribution. LAW EXACT iff it is identically 0: then xi is unbounded by SPARC (the SPARC shift is 0 dex
exactly; no number needed). If nonzero, bound xi so that the SPARC rms moves by < 0.005 dex (method then frozen in an
amendment before any SPARC number).

Stage-2 word: PASSES iff S2c NO GHOST HOLDS, S2d STABLE on (i) and (ii), and S2e LAW EXACT or a non-empty xi bound.
S2b's word is reported; DISPERSION FAILS alone is not fatal (the claim is Neon's, the fatal line is health).

## Stage 3 (only if stage 2 PASSES; frozen now so it cannot move)

Re-run the record's 1+1D fold problems (X14 F2 sheet and F4 spherical shells, Lagrangian, mu_K = 0 and P9) with the
GDS term at the stage-2-allowed xi: FOLD REMOVED / NOT REMOVED (J > 0 through the X14 fold time on every rung), and,
separately, SATURATION REMAINS / LIFTED (whether |K P| reaches the flux cap a0). Controls: xi = 0 reproduces X14's
fold time tau_f = w / (K Sigma_b) and the cap; a 3-rung convergence ladder (relative change < 1e-3 between top rungs);
a planted-fold MUTATE twin (repulsive sign) must fold. Any departure goes in DEPARTURES.md before its number.

## Stage 4: Lean

`GDS1.lean` certifies, by `decide` / `norm_num` on printed rational instances, the graded sign facts (e.g. the GDS
omega^2 at k = 2, mu_K = 1, D = 1 is negative and its ratio to k grows between two printed k values) and the
identity behind S2e; `GDS1_MUTATE.lean` plants the opposite sign and must fail (exit 1).

## Controls and twins

- `gds1_symbolic.py --mutate` flips the sign of D (D -> -D): S2c (iii) must fail, and the graded words must change.
- The quote check: every quote in RECORD_CHECK.md is found verbatim at 79a559306e; a planted altered quote must fail.

## Out of scope (listed as open)

PPN (alpha_1, alpha_2 with the term), the GW speed, lensing, strong coupling, the covariant (unitary-gauge)
Hamiltonian count, l >= 1 modes, nonlinear evolution beyond stage 3.

kappa = 1/2 FITTED. Adopts nothing.
