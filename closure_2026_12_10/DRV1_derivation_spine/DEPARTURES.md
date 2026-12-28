# DRV1 departures from FROZEN_CRITERIA.md (criteria origin ad4a23c102)

Each entry says what had been built or seen when it was made.

- **D1. Build parallelism.**
  - The criteria say "built with `-j 2`". This `lake` (Lean v4.34.0-rc2) has no `-j` option ("unknown short
    option").
  - Instead, the build used `LEAN_NUM_THREADS=2`, and the DRV1 modules form a linear import chain (Law -> Field ->
    Scale -> Phantom -> Lensing -> Solar -> Cosmo -> Spine), so lake compiles them one at a time.
  - Measured on a clean rebuild of the DRV1 modules: peak RSS 2.50 GB, 37.6 s (`drv1_build.out`). The cap is 6 GB.
  - Made before any DRV1 module existed.
- **D2. ChainCert re-proved, not imported.**
  - The criteria allow importing `ChainCert`. ChainCert imports all of Mathlib.
  - The first compile of `DRV1/Law.lean` with `import ChainCert.Action` peaked at 5.85 GB RSS. A test file with
    targeted Mathlib imports peaked at 0.70 GB.
  - So DRV1 re-proves the ChainCert steps it needs in the DRV1 namespace: `aqual_momentum`, `gauss_flux_deriv`,
    `gauss_form`, `spherical_kernel`, `C2_deep_mond_flat_speed`, `C1_a0_form_iff`, `footing_Z_factor` and `a0_flat`.
  - Each re-proof names its source file. This option is the criteria's own ("re-proved inside the DRV1 namespace").
  - The deep limit is proved directly for form B's nu (nu sqrt y = sqrt y/2 + sqrt(y/4 + 1)), not through ChainCert's
    general `AqualMu.nu_deep`.
  - Made after that one compile. No DRV1 result existed then.
- **D3. Grid for PD1's `Mph`.**
  - The 1e-12 test of `pd1.py:Mph` against the theorem's closed form uses y in [1e-8, 1e3] (max rel err 6.1e-14).
  - For y in [1e3, 1e8], the code's `sqrt(0.25 + 1/y) - 0.5` loses digits to float cancellation: max rel err 4.8e-9.
    This is printed as information in `drv1_regress.out`.
  - The formula is the theorem's; the precision loss is the code's. At y > 1e3 the phantom is below 1e-3 of the
    baryons, so PD1's rows are not affected at any level it reports.
  - Made after the first full run of `drv1_regress.py`. That run stopped at T4 on a missing module constant (`G`,
    supplied from pd1.py line 24), so no T4 number had been seen.
- **D4. A second MUTATE twin.**
  - The criteria ask for one twin (kappa = 1/3). DRV1 also runs X = 541/100 -> 6, and a K0 control (namespace
    renamed, nothing changed).
  - The predicted failure sets were written in `drv1_mutate.py` before its first run.
- **D5. `footing_ratio` generalised before the MUTATE run.**
  - The first version proved canonical/alt = sqrt(Omega_L) through the kappa = 1/2 lemmas. The ratio needs only
    kappa > 0.
  - It was re-proved for any kappa > 0 (`Scale.a0_canonical_general`), so the twin measures the true dependence.
  - Made before the first MUTATE run.
- **D6. `Solar.cT_clock` added for G4** after the gate table was drafted and after the first MUTATE run. All
  hygiene checks were re-run after it: build, axiom audit, MUTATE (still MATCH on all three twins).
- **D7. Consistency witnesses use placeholder numbers.** `FormB.consistent` sets G = c = H0 = 1 and Omega_L = 0.7;
  these are not data. The de Sitter background witness has no matter (n = 0). A matter-filled FRW solution on all of
  the real line does not exist: a -> 0 at the big bang.
- **D8. What the axiom audit counts.** It prints one line per Lean theorem constant in the library: 127 lines.
  - 91 are written theorems.
  - 34 are the Prop-valued fields of `FormB`, `StaticSphere` and `Background` (the postulates themselves).
  - 2 are auto-generated `sizeOf_spec` lemmas, which use no axioms.

## A1

Departures of addendum A1 from `FROZEN_CRITERIA_A1.md` (origin eb88293e48).

- **A1-D1. S14b MUTATE is a MISMATCH by one theorem.**
  - The frozen prediction: the twin fails exactly the theorems that use the sign of K''. Before the run the script
    listed `KQ2_nonneg`, `kin_entries`, `sigma_eliminated`.
  - The twin flipped the K(Q) sign, as the criteria say: K = -mu^2 (Q - 1)^2 and K'' = -2 mu^2.
  - It also fails `KQ_taylor`. That theorem writes K'(Q) = 2 mu^2 (Q - 1) as a literal, so flipping K(Q) makes its
    first-order term wrong. The failure comes from K', not from the sign of K''.
  - The predicted three fail as predicted: `KQ2_nonneg` by an error, and the other two through it.
  - The Lean file and the prediction were not changed after the run. The mismatch stands.
- **A1-D2. What "fails" means in the A1 twins.** Lean admits a theorem whose proof fails, with `sorryAx`, so its
  dependents still compile.
  - DRV1's own twins counted only errors inside a theorem.
  - The A1 script counts errors and also every theorem whose `#print axioms` lists `sorryAx`. It prints the two
    lists separately.
  - The rule was written into the script before its first run.
- **A1-D3. Controls added.** One control twin per A1 module (renamed only). They are not in the criteria; all four
  fail none.
- **A1-D4. S14b: G8b re-proved only in its one-cell (diagonal) case** (`g8b_one_cell`). H2N5's multi-cell chain
  (matrix congruence, inverse antitonicity) is cited, not re-proved on this spine. The word says so.
- **A1-D5. S10c-disc (c): slices.** The 3-D identity is proved as the one-variable product rule along each axis
  slice through the point, summed. The divergence as the sum of the slice derivatives is how the statement is
  posed, not a theorem about `fderiv` on R^3.
- **A1-D6. S10c-disc (d): an abstract Hilbert space.** K is any subspace with an orthogonal projection. Identifying
  K with the L^2 gradient fields of R^3 is the residual.
- **A1-D7. Row naming.** The criteria's "S10c" (the disc field equation) is row **S10c-disc** in `SPINE.md`. The
  spine's S10c row was already the spherical phantom sign.
- **A1-D8. S12d regressions are formula-on-formula.**
  - KM3's stored alpha_1, alpha_2, eta_N rows were computed by KM3 from the same closed forms, so they agree to 0.
  - The independent content is the symbolic match of KM3's printed O(e^2) equations and of its P1/P2 strings.
- **A1-D9. R5 profiles.** The slab check uses g_N = -3 a0 tanh z and the cylinder check g_N = -2 a0 R/(1 + R^2).
  These are smooth test profiles that satisfy the hypotheses, not a fitted disc. The integrals are mpmath at 30
  digits; the largest error is 6.5e-18.
- **A1-D10. Build time.** The clean rebuild of all 12 modules took 62.1 s (DRV1's 8 alone: 37.6 s); the
  per-module times are in `drv1_build.out`. Peak RSS was 2.63 GB, under the 6 GB cap.

## A2

- **A2-D1. S14b MUTATE.** The criteria's twin (eps > 0 -> eps < 0 in the health hypothesis, predicted:
  `scalar_healthy` fails) was added after the first run of `drv1_a2_mutate.py`, which had a different S14b twin
  (matrix entry M11 sign; predicted `km1_rows`, `reduced_scalar`). Both predictions were written before each twin's
  own run; both MATCH.
- **A2-D2. Predicted sets wider than the criteria's sentence.** For S12d, S16 and S13d the criteria name one theorem
  ("the curvature theorem", "the continuity theorem", "the reduction theorem"); the script lists the full predicted
  set (every theorem that uses the mutated definition) before the run. The named theorem is in each set.
- **A2-D3. A second S12d twin.** S12d-L (L1's cross term 4 -> 3) was added beside the criteria's R3 twin, to test the
  integration by parts and Euler-Lagrange chain.
- **A2-D4. G8b chain: control only.** `G8bChain.lean` is H2N5.lean lines 33-328 copied verbatim into
  `DRV1.G8b` with targeted imports; its MUTATE twins are H2N5's own. Here only a control twin is run.
- **A2-D5. S10c-disc not attempted in Lean.** After checking Mathlib (no Newtonian potential, no harmonic
  mean-value / Liouville on R^n), a self-contained Newtonian-potential proof was judged beyond the lane; the row is
  unchanged.
- **A2-D6. ELV1 patch 3 applied in this push.** `ELV1_SPINE_PATCH_3.md` (origin 0ba55c950a) was on disk, not yet
  applied; A2 applied it to S2b, gap (i) and P2 because the recount needs it. S2b's word does not change.
- **A2-D7. S12b, S16 recounted.** A1's counts listed them as PROVED although their physics content was NOT
  FORMALIZED; A2 gives them the criteria's word POSTULATE (physics not derived by the action). PROVED falls 28 -> 26.
- **A2-D8. S12d linear system.** `linear_symbols` checks KM1's static rows against the plane-wave Euler-Lagrange
  expressions of the quadratic density whose fluxes are written in the docstring; the flux derivation itself is not
  a Lean variation (named in the residual).

## A3

- **A3-D1. ELV1 patch 3.** The request to apply it arrived after A2 had already applied it (origin d2fc0220ee, A2-D6);
  A3 re-checked the cited ELV1 constants (38 of 38 clean in `drv1_elv1_axioms.out`) and made no separate commit.
- **A3-D2. The Laplacian.** `lap3` is the sum of second derivatives along the three axis lines (equal to the sum of
  D_v D_v with Frechet derivatives, `lap3_eq`), not Mathlib's `InnerProductSpace.laplacian`; the two are not linked
  in Lean.
- **A3-D3. A second MUTATE twin (N5).** Added in the script with its prediction before the first run, as section 4
  allows.
- **A3-D4. Script docstring.** The first run of `drv1_a3_mutate.py` carried a leftover copy of A2's docstring
  (harness code unchanged); it was removed and the script re-run; both runs MATCH.

## A4

- **A4-D1. Q3's constant.** The criteria asked for an explicit C; the proof gives 603 (the regression's observed
  maximum is 7.6). The bound needs R > 0 and is stated for rho continuous with `tsupport` in the closed R-ball.
- **A4-D2. Q1's form.** Q1(a) is `radial_grad` (HasFDerivAt of F(abs(x))); Q1(b) is `Phi0_hasDeriv` with
  `Phi0_slope` and `monopole_gradient` (fderiv against -inner V(g_pm)); Q1(c) is `Phi0_log_growth` with its limit
  stated.
- **A4-D3. Script docstring.** The first run of `drv1_a4_mutate.py` carried a leftover copy of A3's docstring
  (harness code unchanged); it was removed and the script re-run; both runs MATCH.
- **A4-D4. Regression R5** uses two point masses, outside Q3's continuity hypothesis; it illustrates the orders only.

## A5

- **A5-D1. The requested routes were not taken.** Correction C1, recorded in the criteria before any proof, shows
  that neither the sharpened r^-4 bound (route 1) nor the conditional limit over balls (route 2) is needed for
  existence. A5 instead proves the absolute convergence (Z3) and the weak equation (Z4) of the vector-form
  potential directly.
- **A5-D2. The criteria's Z1 line.** The first draft of Z1's sentence carried a garbled fragment, which was removed
  by a one-line edit before the criteria commit; the committed text is the scored one.
- **A5-D3. Test functions.** Z4 uses psi C^3 with compact support (C^3 so that lap psi is C^1 for the
  differentiation step); this is weaker than the C-infinity test functions of distribution theory, so it is a
  stronger statement.
- **A5-D4. Script docstring.** As A3-D4 and A4-D3: a leftover copy of A4's docstring was removed and the script
  re-run; both runs MATCH.

## A6

- **A6-D1. The requested route was not taken.** Corrections C1 and C2, recorded in the criteria before any proof,
  show that the L^1_loc generalization of A5's lemma and the isolated, non-degenerate null hypothesis are not
  needed. The regular monopole makes the remainder continuous. The requested MUTATE (a W with an |x|^-3 local
  singularity) belonged to that route; A6 uses M1 (the point-mass monopole, an |x|^-2 singularity at 0) instead.
- **A6-D2. Script assembly.** The first build of `drv1_a6_mutate.py` from the A5 script raised a Python syntax error
  (a spliced docstring) before any Lean run. The script was rebuilt from A5's harness body with A6's docstring and
  twins unchanged; that single run is the one recorded.
- **A6-D3. Centre of mass.** As in A4, the decay needs the centre of mass at 0; a translation covers any other
  centre (not formalized).

## A7

- **A7-D1. Step 2 done though step 1 read AQUAL.** The request made the S10c-disc closure conditional on the record
  being QUMOND. The record reads AQUAL, so P1 is unchanged and the bi-potential derivation is recorded as a
  carrier-alternative result, not as a spine row.
- **A7-D2. MUTATE M2 MISMATCH.** M2 flipped the source sign in `biL` and in varPsi's constant part. varPsi still
  failed: its continuity proof for that part is a `ContinuousOn.sub` term the twin did not edit (a proof-script
  artifact, not the identity). The pre-registered verdict stays MISMATCH. A post-hoc twin M2b (`.sub` -> `.add` there
  as well) matches: varPsi survives, as the physics says (the psi-variation does not see the source).
- **A7-D3. Predictions sharper than the criteria.** Criteria section 5 named B1 and B3 for M1; the script, written
  before the run, predicted B2 (the cross term is in the psi-variation too) and B4 as well.
- **A7-D4. Nulls.** The record's Q' is singular at z = 0, so B4 is stated on regions with no null of grad psi
  (through Q_eps); the null case is not formalized.

## A8

- **A8-D1. R1 misses its frozen line.** The pre-registered regression R1 reads 1.05e-12 against 1e-12: FAIL as frozen.
  A post-hoc diagnostic (`drv1_a8_regress_posthoc.py`, written after the run) shows the residual does not fall with
  more Picard steps or with Newton steps on the lattice EL (0.9e-12 to 2.0e-12) and estimates the rows' float64
  round-off floor at 2.9e-13. The 1e-12 line was set below what float64 can reach on this grid. The word is not
  changed: R1 FAILS as frozen; its reading is a round-off floor.
- **A8-D2. Convergence of the lattice minimisers to the continuum was not attempted in Lean.** The request asked for it
  "as far as possible"; the a-priori bound E(u) >= |u| - D is proved for each lattice, but its constant depends on the
  lattice's Poincare constant, which is not proved mesh-uniform.
- **A8-D3. Coarse test grid.** R3's 16 % difference between HLZ1's default and the variational lattice is on a 16 x 12
  stretched grid chosen for the complex-step gradient's cost, not on a production grid. It is reported, not graded.

## A9

- **A9-D1 (R1).** A8's R1 stays FAIL at its frozen 1e-12 line. Two new checks were added in A9's frozen criteria:
  R1n-a with a float64 conditioning tolerance 2.9e-12 (10 x the stated floor 2.87e-13); A8's value 1.05e-12 was
  known when it was set, so it is not blind. R1n-b (mpmath equation identity at 1e-12) was blind. Both pass.
- **A9-D2 (R3n).** R3n FAILED as frozen: `camb.symbolic.newtonian_gauge` returned Delta_c and v_c unchanged (the
  CDM / synchronous frame, v_c = 0). R3n2 was frozen after a diagnostic that printed raw variable values (not
  residuals); it uses `make_frame_invariant(..., 'Newtonian')` and FAILED at 2.0e-2. The post-hoc localisation in
  eta is labelled post-hoc and changes no word.
- **A9-D3 (S12c, S9 re-read).** S12c cites PNX1's sympy for alpha1, alpha2 and the literature formula for c_T; it is
  kept PROVED as graded before A9 (its Lean content is the PPN algebra; the sympy is a check). Flagged: under a strict
  reading of A9 section 1 it would be OPEN; the count would then be 25 / 6.

## A10

- **A10-D1 (V4 frozen FAIL).** With the functional as frozen, V4 FAILED (K0a 1.52e-2 unconverged in 60 steps,
  K0b 1.22e-1; K0c 1.18e-4), `drv1_a10_checks_v4_frozen.out`. Amendment V2F (boundary-layer faces, maxit 100) was
  frozen and committed (c065921872) before any graded row was run; no graded row used the frozen functional.
- **A10-D2 (solver change beyond V2F's text).** V2F froze "below E's rounding accept a step only if it lowers
  |grad E|_2". The code run uses the max scaled gradient as that merit, and takes full Newton steps once max r_c <= 1e-6
  (a near-converged HUD-size start stalled at ratio 972 otherwise). Changed after V2F was frozen and before the graded
  rerun; the functional, V1 line and grading are unchanged. `drv1_a10_var_frozen.py` keeps the frozen code.
- **A10-D3 (V1 on a control).** K0a under V2F stopped at 100 iterations with V1 ratio 1.12 (missed); its V4 error
  1.86e-4 is within 1e-3. V4 is graded on the error line; the V1 miss is reported. Not a graded row.
- **A10-D4 (V1 misses in the rerun; V2a).** 33 of 954 solves missed V1 (31 at ratio <= 2.2 at the 100-iteration cap,
  2 at 1.6e3 and 2.1e3); per the frozen rule they are listed and not used (`drv1_a10_used.out`); words over the used
  rows equal the words over all rows. V2a (face field equals HLZ1's to 10 x the rounding bound) is an added, unfrozen
  check; its first form (relative 1e-13) failed on rounding (`drv1_a10_checks_v2_first.out`).
- **A10-D5 (memory).** The rerun's HUD stage peaked at 7.9 GB RSS, above the 6 GB line in the criteria (one process,
  OMP 1); other stages 1.7-3.7 GB. No result depends on it; reported as a hygiene breach.
- **A10-D6 (S13d).** R3n and R3n2 (A9) stay FAILS and are counted as such; S13d's word rests on R3n3 alone.

## A11

- **A11-D1 (build flag).** `lake build` in this toolchain has no `-j`; the build ran with LEAN_NUM_THREADS=2.
- **A11-D2 (twin strength).** M1 and M2 fail at elaboration (the dropped name is unbound). This shows each postulate
  is named in the statement; it does not show logical indispensability for every conjunct (many conjuncts are
  universal mathematics that need no postulate).
- **A11-D3 (root module).** `DRV1.lean` does not import `DRV1.ChainClosure`, so `lake build DRV1` does not pull in
  SOB1 / BHS1; the closure theorem's axiom line is in `drv1_a11_axioms.out`, not in `drv1_axioms.out`.
- **A11-D4 (BHR1 copy).** `DRV1/BHR1.lean` is a byte copy of BHR1's file (cmp identical when copied), placed so the DRV1
  library can import it.
- **A11-D5 (S12b).** Carl's decision on SKY1's patch labels S12b PROVED (PARTIAL); A9's frozen rules grade it
  POSTULATE. Both are recorded; the counts use A9's words; flagged for Carl's decision. SKY1 and BHS1 disagree on
  where L* sits (SKY1: (A)'s gamma_L term; BHS1 D4/D17: gamma_L outside its reductions); not resolved here.
- **A11-D6 (consequence-row inputs).** C2 uses an isothermal King tracer and Eddington balance, C3 Schwarzschild's
  surface gravity; these are named, outside the spine's postulates. C4's Lean content is the bound 0 <= g - g_N <= a0;
  the 7a per-system numbers stay BHR1 A1 numerics.
- **A11-D7 (not imported).** SKY1 and HLT1 are cited by theorem name; they are single files outside the declared Lean
  libraries and are not imported by the closure theorem.

## A12

- **A12-D1 (A11 reason corrected).** A11's P14 restatement relied on BHS1 A2's free-radius weak shells; BHS1 A3 (after
  A11) restricts them to gamma_L = 0. The reason is corrected in SPINE.md (S12b row, P14, a bracketed note in the A11
  section); the word is unchanged.
- **A12-D2 (erratum output).** The script writes `drv1_a1_regress.out` itself; that file was restored from git after the
  rerun and the new output was renamed `drv1_a1_regress_erratum.out`, as frozen.
- **A12-D3 (ENTROPY1 rebuild).** Rebuilt with `lean -R ... -o` into a scratch directory (FPC1 compiled from the committed
  FPC1.lean), not with its `run_all.sh` (which writes oleans into the shared build directory and runs git). Python run
  with `python3 -I` from a scratch copy with its one input (`AGENTS_2026_12_09/KAPPA_HORIZON/numbers.json`) copied
  beside it. Peak RSS 3.0 GB. Nothing in the DeepSeek folder was changed or committed.

## A13

- **A13-D1 (closure conjunct).** `chain_closure_muK` carries `chain_closure`'s whole conclusion as one conjunct written
  `type_of% (chain_closure ...)` rather than restating its 20 groups; the first build restated only groups 1 and 2 and
  was changed before any result was read.
- **A13-D2 (name clash).** `DRV1.CC` already has a `Phi0`; the closure theorem names `DRV1.MS.Phi0` in full.
- **A13-D3 (physics rows).** The frozen text named the rows but not their masses and radii; the script fixes one
  representative per row (1 Msun to 50 AU; 1e11 Msun, 30 kpc; 1e9 Msun, 10 kpc; 1e13 Msun, 500 kpc; 1e15 Msun, 2 Mpc).
  No row is within a factor 10 of L_max at any mu_K on record, so another choice inside the graded ranges gives the
  same inside / outside words.

## A14

- **A14-D1 (T4 scope).** The frozen T4 named 0 < m < kappa_K lambda_min. The theorem `formB_mass_not_unique` holds for
  every m > 0 (above the window there is no minimiser at all, so it holds vacuously there). The stronger statement is
  reported as is.
- **A14-D2 (M2 twin form).** M2 builds the existence part from T2 and leaves the uniqueness clause to `assumption`,
  which fails. A twin cannot "prove the false statement", so the failing step is the uniqueness clause alone.
- **A14-D3 (S2b text).** SOB1 A3's patch also proposed adding its modules and theorems to the main-table S2b row. Only
  the A9 final-table residual text was replaced; the A3 theorems are cited there and in the A14 section.

## A15

- **A15-D1 (HCK1 rebuild path).** HCK1.lean was compiled from a scratch copy, so nothing was written into HCK1's
  folder. The scratch path in the outputs was replaced by the lane path.
- **A15-D2 (residual text placement).** HCK1's (e) and (f) wording is recorded in the A15 section, and the A9
  final-table S12d row cites it with a short parenthesis. The main-table S12d row was not rewritten.


## A16

- **A16-D1 (hash of BHS1 A5's criteria).** The message cites 1e682f331c, on origin/main. BHS1's result commit cites
  local 347bd931aa. The criteria file is byte-identical in both, so both are recorded.
- **A16-D2 (reading check result).** As frozen, the proof of `chain_modulo_formDomain` was read. It drops two of
  `FormDomain`'s three clauses. This adds a third reason, beside the two the criteria expected, why A14's word does not
  apply to S14b-bounded. No word changes on it.

## A17

- **A17-D1 (hash of BHS1 A6's criteria).** The message cites 8520736bfc. BHS1's result commit cites a8a2100725, a
  same-subject criteria commit; the two differ only by unrelated replay content. Both are recorded.

## A18

- **A18-D1 (hash of BHS1 A7's criteria).** The message cites 56ccf09764; BHS1's result commit cites 3792fd83ae. The
  criteria file is byte-identical in both.

## A19

- **A19-D1 (source not re-read by DRV1).** This lane has no network and no copy of gr-qc/9712019 is on disk. So
  DRV1's check of locator part (b) is a record check of BHS1's D52, not a reading of its own. Disclosed in the
  criteria before any check.
- **A19-D2 (hash of BHS1 A8's criteria).** The message cites 20a2845881; BHS1's result commit cites acc83bf6de. The
  criteria file is byte-identical in both.

## A20

- **A20-D1 (hashes).** The message's hashes are origin commits. BHS1's result text cites its local criteria twin
  563c67ca05. The lane files are byte-identical to 28f9fdf9a3 / 20a41732c4 (git diff, 0 lines). The SOB1 working-tree
  files equal b3f2aa58a2 byte for byte.
- **A20-D2 (watchdog).** The first K1/K2 run was stopped by DRV1's memory watchdog. It summed the RSS of every
  process named lean, reached 6.19 GB, and sent kill to every process named lean. The DRV1 lean process itself
  peaked at 5.73 GB (`time -l`), so another lean process was probably running at the time and may have been stopped
  by that kill. No lean process was running when this was checked afterwards. The re-run uses a watchdog limited to
  DRV1's own process tree: 5.75 GB, exit 0. No result rests on the stopped run.
- **A20-D3 (P2's phrase).** The criteria were frozen after finding that DRV1's P2 has no "decay at infinity" clause.
  The P2 grading records SOB1's note as information on S2b's R^3 statement, not on P2.

## A21

- **A21-D1 (hash of BHS1 A10's criteria).** The message cites f73eb5d6ac; BHS1's result cites 426bc1a8f8. The
  criteria file is identical in both (git diff, 0 lines).
- **A21-D2 (first K1 run stopped by DRV1's own watchdog).** The watchdog summed RSS over DRV1's own process tree only
  (lake, time, lean), reached 6.28 GB after every `#print axioms` and `#check` line had printed, and stopped its own
  tree (exit 143). No other process was touched. Because the run had exited 143, nothing was upgraded on it. The
  re-run gives the same 13/13 output at 5.73 GB (`time -l`), exit 0; it is the recorded check.

## A22

- **A22-D1 (V1 by source recompile).** `lake build SOB1.Exhaust` and `lake build ELV1.Morawetz4` replayed the
  modules (traces up to date), so they compiled nothing. As the build check, DRV1 recompiled each of the six module
  files from source with `lake env lean`: exit 0, 0 errors, peak 3.07 GB (`drv1_a22_build.out`).
- **A22-D2 (MorawetzIntegration).** ELV1 writes the integrated decay as PROVED MODULO `MorawetzIntegration`. The Prop
  states the decay bound itself (there is C with int_0^T int bulk <= C E(0)), and no theorem derives a further
  statement from it. DRV1 therefore records the integrated decay as OPEN, stated as that Prop, with the proved
  identity and bulk positivity as its ingredients. This wording was settled after the freeze, on reading
  `Morawetz4.lean`; the frozen text expected PROVED MODULO.
- **A22-D3 (mutant copies).** The SOB1 A7 / A8 mutants import all of SOB1; DRV1's copies import `SOB1.Renorm` /
  `SOB1.Exhaust` instead (lower memory). The failing lines are the lane's (unknown identifier `hm` / `hmono`).
- **A22-D4 (HIL1 flag).** The criteria put HIL1 outside the grading. While writing the checklist DRV1 read HIL1's
  disclosure (local commit 5f1ef9af0c, not on origin at A22): BHS1 A7's `VarOK` asks `ContDiff ℝ ⊤`, the analytic
  level in the pinned Mathlib, with compact support, so its class is the zero variation (`varOK_trivial`, a scratch
  file). DRV1 has not verified it. It is recorded as a flag on S18 and as checklist item S18-2; no word is moved on
  it.

## A24

- **A24-D1 (first build run).** The first run of `drv1_a24_checks.py build` said FAIL with 1 of 39 modules accepted. The loop that starts the
  compilations took "nothing is running" for "nothing is left" and stopped after the first file; the other 38 had not been tried, and Lean
  had refused none of them. The loop was mended and the whole check run again; the outputs kept are the second run's. After the first run of
  the record check, `DRV1.Variational` was added to the modules whose build is checked, because DRV1's axiom file imports it.
- **A24-D2 (a seventh point).** The criteria named six points outside the theorem. V6 found one more in the program (`hlz1_run.py`, `shifts`): a
  disc's graded shift is the law's field divided by nu(g_N/a0) g_N, and that Newtonian field is solved on the same grid by the linear
  scheme, which GRD1 does not treat. As the criteria ask, it is in the row, as point 7. The finer-grid runs repeat both solves, so they
  cover it by numbers. The lane's page got one dated line about it, which the criteria had not foreseen.

## A25

- **A25-D1 (V6, the matter models).** The criteria ask that the matter models be evaluated. The first version of the check did that for the
  Milky Way and for one exponential disc of scale length 1; for SPARC it only looked for three lines in the program's source. The reader
  noticed it. The check was rewritten: the program itself now hands over the matter of every graded galaxy, up to its first solve, and each
  model is evaluated: 91 HUD galaxies and AGC 114905 in five variants each, 12 SPARC galaxies with the program's own gas weights, five models
  of the Milky Way, 477 in all. For SPARC the density put together this way gives the program's cell masses back to 5e-16. Both versions said
  PASS; the output kept is the second's.
- **A25-D2 (first rebuild stopped).** DRV1 stopped the first rebuild after five and a half minutes, to take the reader's file into it. No
  module had been refused. The rebuild was then run whole, from an empty folder; its output is the one kept.
- **A25-D3 (more than the criteria ask).** A premise does not show in a list of axioms. So `drv1_a25_axioms.lean` also makes Lean confirm that
  eight theorems of the lanes have their frozen targets as types, with no premise left. The reader's file went through V1 to V3 with the rest,
  and the row cites three of its theorems.
- **A25-D4 (row S14b).** The script found that row S14b cites theorems of `ELV1.D3` too, which the reading before the freeze had not noted.
  They are about waves in a given medium, not about this row, so nothing follows from it for either word.
- **A25-D5 (one more page).** The closing page (`closure_2026_12_22/CLR1_closing_rule/RESULT.md`) says that S2b stays OPEN until DRV1 regrades it.
  It got a dated pointer to this addendum in the same line, which the criteria had not foreseen. Nothing else on that page is changed.

## A26

- **A26-D1 (the first sentence was false, and there is a second freeze).** The independent reader found that "the metric can be no other" fails
  for Lambda > 0, where a space of constant area radius is static, round and empty too. J0 to J3 were proved by then. `FROZEN_CRITERIA_A26B.md`
  replaced the sentence and added J4 to J7 and T3, committed alone before their proofs, and ruled out a third sentence.
- **A26-D2 (the second sentence was false too).** Its last clause, on light rays, fails for rays that start between the horizon and r = 3M. The
  old wording ("shadow edge 3 sqrt 3 M") had been changed to it because the reader had said, rightly, that Lean proves something about an
  impact parameter and not about a picture. Under the second freeze's rule the row stays OPEN.
- **A26-D3 (the rebuild and the proof checks in two runs).** `build` compiled the lanes' modules into an empty folder, `prove` compiled A26's own
  files on top of it, after checking by hash that no source had changed in between. `HIL1_Vacuity` and `BHS1.H.Bifurcation` were added to OPR2's
  import list, because the section and the row cite them.
- **A26-D4 (two forms of Pi on QX17's page).** The reader's first run of the comparison used the second of the two forms that QX17's section 1
  prints as equal, and the densities disagreed by up to 9e-5 where n.P is not 0. They are equal only where n.P = 0; elsewhere they differ by
  (n.P) n^m d_m ln Q (DRV1's own check, `drv1_a26_reader/two_forms.py`). The difference only shifts the multiplier lambda, so nothing follows for the field
  equations. The Lean files use the first form. QX17's page got a dated note, which the criteria had not foreseen. The reader's comparison
  took a minute (63 s at first). In the copy kept here the line with the path to the repository was made neutral and the programs were run
  again: same numbers.
- **A26-D5 (every point the reader raised).** First sentence:

| point | class | where it went |
|---|---|---|
| "no other" is false for Lambda > 0: a space of constant area radius | ERROR | second freeze, J4 to J6 |
| "static ... with the horizons" is wrong for 9 Lambda M^2 > 1, where there is no horizon | ERROR | second sentence; limit 4 |
| inside the hole a clock that reads only the radius has unit rate too | GAP | "while a clock runs"; limit 2 |
| for E < 1 the clock exists only where f < E^2 | GAP | in the row |
| other clocks, and "no other", are proved off the axis only | GAP | limit 3 |
| light circles: Lean has the equator and f < 1 | GAP | in the row |
| M may be zero or negative | WORDING | "of any sign" |
| the flow may go inward or outward | WORDING | in the row |
| for Lambda > 0 the clock falls inward through the outer horizon too | WORDING | limit 4 |
| "static" is wrong inside the hole | WORDING | "stays the same while the clock runs" |
| "shadow's edge": Lean has an impact parameter, not a picture | WORDING | second sentence, where the new clause was false |
| "no multiplier" could be dropped: the equation of P, contracted with n, gives lambda = 0 (by hand) | WORDING | kept as a condition |

  Second sentence:

| point | class | where it went |
|---|---|---|
| light from outside the hole, but inside r = 3M, falls in with a larger impact parameter | ERROR | the row stays OPEN |
| what rays from far away do is not in Lean, only where (dr/ds)^2 is positive | GAP | in the row, as what keeps it open |
| other clocks and "no other": off the axis, chart by chart | GAP | limit 3 |
| J5 gives the line element off the horizons only | GAP | limit 3 |
| that the space of constant radius is one space, and no hole, is not in Lean | GAP | limit 5 |
| J3 has only one direction of the flow; the other follows from J1 | GAP | the row cites J1 for it |
| the horizons: only the branches that this clock crosses | WORDING | in the row; limit 4 |
| M of any sign; "no matter" was missing | WORDING | in the row |
| where E^2 is the largest value of f, a clock can fall inward on one side and outward on the other | WORDING | here only |
| light also circles in the space of constant radius | WORDING | "in the hole's equator" |

## A27

- **A27-D1 (a wrong remark in the criteria).** Section 0 of the criteria says that A26 did not see the false clause on clocks. That is not right.
  A26's reader had named the clock that falls inward on one side and outward on the other, and A26 listed it as a point of wording, "here
  only" (last table of A26-D5). It should have been an ERROR: the clause leaves that clock out. The criteria are frozen and stay as
  they are; the row and section A27 say it as it was.
- **A27-D2 (order of the runs).** Rebuild and proof checks in two runs, as in A26-D3, with the check by hash in between. `record` and `prove` ran twice: before
  the second reader's report (all PASS) and again with their Lean file and `drv1_a27_corner.lean` added. The outputs kept are those of the
  second run.
- **A27-D3 (the second reader's points).** They got the sentence, the Lean files and the row as drafted for the case that it passes
  (`drv1_a27_reader/row_as_the_reader_got_it.md`; the row in `SPINE.md` is another text). DRV1 checked each point by hand and took them all.

| no. | where | point | class | done |
|---|---|---|---|---|
| 1 | sentence, clocks | "Painleve-Gullstrand time, which exists where f is at most 1": with M and Lambda of opposite signs f = 1 at one radius, and there is no smooth clock there | **ERROR** | **the row stays OPEN**; refuted in Lean (`pgCorner`), what holds instead proved (`pgExactly`), the row's text mended |
| 2 | sentence, clocks | "whatever M and Lambda are, the clock can be another" is false if read of the whole space: for M < 0 or Lambda < 0, f has no bound and no E covers all radii | WORDING | "on any connected range of radii where f stays below some bound" |
| 3 | clocks, what is cited | `everyClock` alone does not start from Schwarzschild-de Sitter with any round clock, but from a family of metric and clock together | GAP | `sameHole` cited with it; the step by hand is named |
| 4 | sentence, the hole | not said that Lambda is the action's own constant | WORDING | said |
| 5 | limit 4 | "for Lambda > 0 there are horizons only if 9 Lambda M^2 <= 1" is false for M < 0: there is always one | **ERROR** (not in the sentence) | "for M > 0 and Lambda > 0" |
| 6 | limit 4 | `no_limit_Tp`, `no_limit_Tm` say that the clock has no limit at the bifurcation sphere, and nothing of the second outside | GAP | `Tp_atBot`, `Tm_atTop` cited; what is by hand is named. A26's row had the same fault |
| 7 | limit 4 | "beyond the outer one the clock covers the side that contracts" holds for the clock that falls inward | WORDING | said |
| 8 | history | the clock that A26's clause left out needs 9 M^2 Lambda < 1 too; the clause also left out the resting clock of flat space | WORDING | said |

- **A27-D4 (written after the report).** `drv1_a27_corner.lean` and the last nine lines of `drv1_a27_axioms.lean`. They are no part of the frozen statements and
  change no word. The first run of the axioms file had 18 declarations, the second has 27.
