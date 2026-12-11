# FEQ1 — VERDICT: the field equations of action (A) in the P = 0 sector, from the action, in Lean

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (67b420c29e), with `FEQ1_Defs.lean` and the statements fixed
by SHA-256 before any proof (`FEQ1_STATEMENTS_FROZEN.txt`).

## Word

**FIELD EQUATIONS OF THE P = 0 SECTOR DERIVED ON THE CHART ; HOLE REPRODUCED ; FRW EQUATIONS DERIVED ; PREMISE LINK
PROVED.**

All 35 frozen declarations are in the lane with their statements unchanged (compared by script against the frozen
file); none needed a changed hypothesis.

## What is proved

For every smooth background of the P = 0 sector (inverse metric with det < 0, a timelike clock, a multiplier) on an
open set of R^4, and every smooth compactly supported variation of all four fields:

- **M** `matter_variation`: the matter action difference of the record's density (BHS1 A6) has derivative
  int [ sqrt(-g) Tm_mn dG^mn + E_tau dtau + E_P^c dP_c ], with E_tau = d_m V^m, V^m = sqrt(-g) (mu^2/K) ((Q-1)/Q)
  G^mn d_n tau, and E_P^c = sqrt(-g) [ (1 + gam F'(0)) G^cb A_b + lam n^c ]. Differentiation under the integral is
  proved (dominated, on a window where det < 0 and the clock stays timelike); the dropped divergence is proved to
  integrate to zero.
- **T** `total_variation`: with HIL1's gravity part, the total derivative is int [ E_mn dG^mn + E_tau dtau +
  E_P^c dP_c ], E_mn = sqrt(-g) ((G_mn + Lam g_mn)/(4K) + Tm_mn).
- **E** `field_equations`: the action is stationary for every admissible variation **iff** at every point of the
  chart E_mn + E_nm = 0, E_tau = 0 and E_P^c = 0. Both directions; the "only if" is the fundamental lemma with bump
  variations in each field.
- **N**: the variation class has an element non-zero in every field at any chosen point (`mvar_nontrivial`); on flat
  space with tau = 2 t (not a solution) the total derivative is a number different from zero
  (`total_value_ne_zero`), so T is not a statement about zero.
- **H**: the stealth hole is a background of this class; its three densities vanish; it is stationary through T
  (`hole_total_stationary`), without the record's defective variation class and without HIL1's separate proof.
- **F**: on flat FRW with a homogeneous clock the densities have closed forms, and stationarity holds iff, at every
  time of the interval,
  3 (a'/a)^2 = Lam + mu^2 (tau'^2 - 1),  2 a a'' + a'^2 = Lam a^2 - mu^2 a^2 (tau' - 1)^2,
  d/dt [ (mu^2/K) a^3 (tau' - 1) ] = 0 (`frw_field_equations`). The covariant densities reduce to FPC1 A10's
  reduced-action expressions: the clock density is A10's Euler-Lagrange expression (`frw_Etau_reduced`), and the
  clock's stress gives A10's energy density and pressure (`frw_eps_p`).
- **C** `premise_link`, with mu = mu_c and K = 4 pi G, on the background of `FPC1Full.FullPremises`:
  - the clock density of (A) is zero. The premise `clock_eq` **is** the action's clock equation on FRW.
  - the metric density of (A) is **not** zero. Its residual is
    tt: 8 pi G n_b - 8 pi G S + (8 pi G rho_L - Lam);  ii: a^2 (Lam - 8 pi G rho_L) - 8 pi G a^2 S;
    off-diagonal 0, with S = K (X B0)^2/(2 mu_c^2 a^6).
    So the premise `efe` is the action's metric equation **plus baryon dust, minus the clock's stiff remainder**.
  - the record's own model meets the smoothness asked (`premise_witness_smooth`) and on it the tt residual is not
    zero somewhere (`premise_witness_not_A`).

## What this changes for the certificate's trusted base

- The cited step "reduction of (A) to its cosmological (minisuperspace) form" is now a Lean theorem from the
  covariant action (block F), not a reduced Lagrangian taken on trust.
- `clock_eq` moves from assumed to derived from (A) on FRW.
- `efe` is shown to be what it is: Einstein's equation with baryon dust added by hand and the clock's stiff
  remainder left out. Both differences are explicit. The baryons are outside (A)'s Lean density; the stiff remainder
  falls as a^-6 against dust's a^-3. The certificate stays conditional on `efe` as a premise.
- Still cited: the static reduction of (A) to the law (the P != 0 sector), and the 1+1 reductions.

## Build (run of record)

`build_feq1.py`, run by the lead into an empty folder outside the repository, with the record's own build folder
taken off the search path (only Mathlib and its dependencies are pre-compiled). Lean 4.34.0-rc2, Mathlib
85e3a25e006c.

- 57 record modules of the import closure and the lane's 8 modules, each compiled from source, one Lean process at
  a time: every one exit 0 (`feq1_build.out`). Lane Lean: 2,220 lines.
- Axioms (`feq1_axioms.out`): all 169 theorems under the namespace `FEQ1`, listed by a Lean command that walks the
  environment: `[propext, Classical.choice, Quot.sound]` or fewer; none non-standard; no `sorryAx`.
- Source scan: 0 code lines with `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`.
- Wall time 244 s; peak resident memory 6.53 GB.

## Checks by the lead

- Statements: 35 of 35 identical to the frozen file; `FEQ1_Defs.lean` and the statements file match the SHA-256
  values in the criteria.
- Hand recomputation of the FRW closed forms, F4 and the residuals of C from the definitions, done before the
  proofs: agrees with what was proved.
- Classes: `MBg`, `MVar`, `FRWData` are at the smooth level; N1, F1 with C1, and H1 give non-trivial members.
- Twins T1 to T4 as frozen: 4 of 4 fail to compile (`feq1_twins.out`). T1, T3 and T4 fail with a type
  mismatch; T2 fails by a timeout of the definitional-equality check, not a reported mismatch. For each twin a
  control (the same file with the mutation undone, `twins/controls/`) compiles: 4 of 4. So each failure is due to
  the mutation.
- Anchors: the 57 record sources have the same SHA-256 before and after (`feq1_anchors.out`).

## Departures

- D1. Two helper modules were added (`FEQ1_MainAux.lean`, `FEQ1_FRWAux.lean`); they hold lemmas only and change no
  frozen statement.
- D2. The record's FRW curvature lemmas assume a > 0 and derivatives at every real time; they were re-derived on the
  interval in `FEQ1_FRWAux.lean`.
- D3. The record's lemma for the derivative of a smooth field (`BHS1.A7.pd_smooth`) and its off-support lemmas are
  stated at the analytic level or need the defective class; HIL1's smooth versions and new support lemmas were used.
- D4. The divergence theorem was needed for a C^1 flux; a C^1 version is proved in `FEQ1_MainAux.lean`.
- D5. The hypotheses W(0) = F(0) = 0 are kept as frozen; whether they can be dropped was not tested.
- D6. Twin controls were added after the first full build (which passed without them) and the build of record was
  run again with them.

## Limits

- A chart statement in dimension 4: no atlas, no boundary term, action differences only.
- The P = 0 sector only. The sector that carries the law (P != 0) is not covered; the static reduction of (A) to the
  law stays cited.
- (A)'s Lean density has no baryon term. What is said about baryons is said about a residual.
- C compares equations. It does not say which is right, and a Lean proof is not evidence about nature.
- No premise of the certificate is edited. Gate card (10 PASS, 4 FAIL, 2 NOT DECIDED, 1 NO-GO) and the spine's
  counts are untouched.
