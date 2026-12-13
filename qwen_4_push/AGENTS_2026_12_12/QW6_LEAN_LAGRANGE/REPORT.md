# QW6_LEAN_LAGRANGE · REPORT

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L1 + L3/B4). Frozen criteria:
`FROZEN_CRITERIA.md`, commit `9d9dd83f8f` (committed ALONE, before any Lean file, script, number or
build output existed in this folder). Branch main; pathspec commits only. Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. P14 and P16 remain postulates pending screen
selection.

## 0 · Verdict, item by item

| item | word | what stands |
|---|---|---|
| Q1 Lagrangian formulation | **PROVED (scope)** | `C(Icc u1 u2, R)^2` is a Banach space by `inferInstance`; the field is built on it; the derivative-loss theorem is proved; `M` and `Λ` are **proved** from printed bounded-data hypotheses (they were *measured* in QW5_SHORTTIME); `T* = min (1/(2M)) (1/(2Λ)) > 0` is a theorem; Picard–Lindeloef gives a solution on `[0,T*]`; the Grönwall estimate puts it in the unit ball |
| Q2 Lagrangian ↔ Eulerian equivalence | **PROVED (scope)** | E1 (charge transport), E2 (force, with the transport term cancelling identically) and E4 (the carrier constraint) are compiled chain-rule identities, plus the inverse-function step and the strict monotonicity of the label map |
| Q3 `ShortTimeCoupledSolution` | **OPEN (exact residual, named and printed)** | the residual is a Lean `structure` (`QW6Lag.Residual`) with two named analytic objects; three of the six `MovingFields` clauses are discharged from it, three require the reduction theorem this lane does not prove. **Neon L1's "zero bundle hypotheses" claim is refuted** on two precise counts — D1 and D2 |
| Q4 B4 tube lemma + `Wlaw` on `Ioo (-1) 1` | **REDUCED (named citation)** — `QW4_WLAW_LOCAL`, pin `d069450d3b` | the tube lemma (corrected hypothesis, D3), the open-domain transfer, `wlaw` continuity on `Ioo (-1) 1`, and the full hypothesis bundle of the four record stationarity theorems at `a0 = 1` are **PROVED (scope)**; the four theorems apply by citation (D6), which frozen T7 says must be reported REDUCED, never PASS |
| Q5 machine check | **PASS** | build exit 0; 188 axiom sets printed, 188 exactly `[propext, Classical.choice, Quot.sound]`, non-standard 0; 0 `sorry`; twins 5/5 FAIL on content; controls 5/5 COMPILE; 10 record anchors SHA-256 unchanged |

**The lane word, one line: OPEN on `ShortTimeCoupledSolution` (the exact residual named and printed),
REDUCED on B4's application (by citation), and PROVED in scope on Q1, Q2 and the B4 lemmas.** No gate
word changes; CHAIN5's status line is untouched.

## 1 · What was frozen, and what the blueprint asked for

The frozen question is items Q1–Q5 of `FROZEN_CRITERIA.md`. Blueprint L1 claims the Lagrangian route
closes `QW5Chain5.ShortTimeCoupledSolution` **unconditionally** in five steps: (1) the RHS has no
`lambda`-derivative, (2) `CompleteSpace E` is `inferInstance`, (3) genuine local Lipschitz from
`slope_lipschitz` + `green_integral_bound` + `slice_source_lipschitz`, (4) the inverse function
theorem for the `lambda <-> u` map, (5) all six `MethodOfLines` clauses discharged. Blueprint L3 asks
for a ~50-line `ContinuousOn` tube lemma for `Wlaw` stationarity on `Ioo (-1) 1`.

Two gaps were pre-registered in `FROZEN_CRITERIA.md` section 5 **before any Lean file existed**, and
both are confirmed below: P1 (the carrier is an implicit Volterra functional, not the explicit Green
operator L1 cites) and P2 (a C^0 slice space cannot produce the C^1-in-`lambda` label lift the decode
needs).

## 2 · Q1, proved: the slice space, the field, the constants, the existence

### 2.1 The space is a Banach space by `inferInstance` (blueprint step 2, first half)

`QW6Lag.Slice u1 u2 := C(Icc u1 u2, ℝ)` with the sup norm; `QW6Lag.Lag2 u1 u2 := Slice × Slice`.
`QW6Lag.lag2_complete : CompleteSpace (Lag2 u1 u2) := inferInstance` — **no construction, no new
instance**. This is exactly what QW5_SHORTTIME section 5.1 said was missing for `C¹`; for `C⁰` it is
present, and the whole field module runs on it.

### 2.2 The field, and the derivative-loss theorem (blueprint step 1)

The record's frozen M1–M4 along the labels `X' = V`,
`V' = -(1 + Q)/X² + W'(p)`, `p = (Q - C)/X²` is `QW6Lag.LagData.rhsV`, built from the record's own
carrier value `c(λ, X)` and `W'`. It is *defined everywhere* through three clamps
(`QW6LagOps.safeInvSq`, `safeClamp`, `safePos`), each of which is the record's expression on the
admissible region (`safeInvSq_eq`, `safeClamp_eq`, `safePos_eq`) and is globally continuous and
Lipschitz (`safeInvSq_lipschitz` with constant `2/xm³`, `safeClamp_lipschitz`, `safePos_lipschitz`
with constant 1).

* **`lagField_pointwise`** — the theorem the whole route exists for: two states that agree at the
  label `lam` have the same field value at `lam`. **No `lambda`-derivative of the state is consumed**;
  a formula containing `deriv` cannot satisfy this congruence (twin W1 and its control show the
  difference), so the map is `C⁰ -> C⁰` and Picard–Lindeloef applies in a Mathlib-complete space.
* **`continuous_rhsV`** — the field, read as a slice, is continuous in `lambda` (composition of the
  data continuity with the clamps). This is the step the Eulerian form cannot take: the Eulerian
  field needs `Q_u`.

### 2.3 `M` and `Λ` are proved, not measured (blueprint step 3, and frozen T3)

The record's bounded data are one printed structure (`QW6Lag.LagData`): the charge profile `q` with
bound `Qmax`; the position floor `xm > 0`; the cap `p0`; the carrier `c` on the compact square with
joint continuity, bound `Cmax` and `u`-Lipschitz constant `Lc`; and `W'` with cap continuity, cap
Lipschitz constant `LipW` and sup `MW`. From them:

    M  = (1 + Qmax) * (1/xm²) + MW
    Λ  = (1 + Qmax) * (2/xm³) + LipW * ( Lc * (1/xm²) + (Qmax + Cmax) * (2/xm³) )
    Λ_pair = max 1 Λ

and Lean proves `|V'| ≤ M` (`abs_rhsV_le`), `|V'(X) - V'(X')| ≤ Λ |X - X'|` (`abs_rhsV_sub_le`),
and `‖lagField y - lagField z‖ ≤ Λ_pair ‖y - z‖` (`lagField_lipschitz`). **These were *measured*
numbers in QW5_SHORTTIME (4.648085 / 3.866260 canonical); here they are formulas in the record's
bounded data and the estimates are theorems.** The frozen T3 is met in the strict sense: no measured
constant enters any Lean statement.

### 2.4 Picard–Lindeloef and `T* > 0` (blueprint steps 3–5, the existence half)

`picard_local'` is QW5_SHORTTIME's `picard_local` with the conclusion kept as `HasDerivWithinAt` (which
the Grönwall step consumes). `lag_picard_exists` gives, for every initial slice `y0`,

    ∃ y : ℝ → Lag2 u1 u2, y 0 = y0  ∧  ∀ t ∈ [0, T*], HasDerivWithinAt y (lagField (y t)) t

with `T* = min (1/(2 · MB y0)) (1/(2 · Λ_pair))`, `MB y0 = max (‖y0‖ + 1) M`; `Tstar_pos : 0 < T*`
is a theorem from `0 < MB` and `0 < Λ_pair`. `lag_solution_mem_ball` is the Grönwall estimate:

    ‖y t - y0‖ ≤ M₀ · t · exp(Λ_pair · t) ≤ ½ · e^{1/2} < 1 on [0, T*],

so the solution stays in the unit ball the constants were proved on. (`gronwallBound_zero_le` and
`exp_sub_one_le` are proved here; `norm_le_gronwallBound_of_norm_deriv_right_le` is Mathlib's.)

**This is the existence half of Q3, unconditional for the clamped field.** `rhsV_eq_true` proves the
clamped field **is** the record's field wherever `X ≥ xm` and `|p| ≤ p0`, which the ball supplies
given printed initial bounds — the bookkeeping that turns "a solution of the clamped field in the
ball" into "a solution of the record's field" is exactly the clause the residual carries.

## 3 · Q2, proved: the frame dictionary, and no derivative loss

Four theorems, each with the derivative data as hypotheses (never the Eulerian equations):

| Lean | content |
|---|---|
| `inverse_hasDerivAt` / `inverse_deriv_eq` | the inverse-function step: `HasStrictDerivAt X J lam`, `J ≠ 0`, `Λ` a left inverse ⟹ `HasDerivAt Λ J⁻¹ (X lam)` (Mathlib's `HasStrictDerivAt.to_local_left_inverse`), i.e. `Λ_u = 1/J` |
| `strictMonoOn_of_pos_deriv` | a positive label derivative makes `X` strictly monotone (Mathlib's `strictMonoOn_of_deriv_pos`): the inverse is single valued, so "no derivative loss" is not bought by losing the decode |
| `e1_of_lagrangian` | **E1**: with `Λ_τ = -V/J` and `Λ_u = 1/J`, `Q_tau + V Q_u = 0` for `Q = Qm ∘ Λ` — the charge is constant at the label and the Eulerian conservation law is a chain-rule identity |
| `e2_transport_cancels`, `e2_of_lagrangian` | **E2**: `(V_t + V_λ Λ_τ) + V (V_λ Λ_u) = V_t` identically; with the Lagrangian force law `V_τ = p/(1-\|p\|) - (1+q)/X²` the Eulerian combination equals the same right side |
| `e4_dictionary` / `e4_dictionary_back` | **E4**: with `u = X λ`, `C = c`, `C_u = c_λ/J`, `C_uu = c_λλ/J² - c_λ J_λ/J³`, the Eulerian form `C_uu - 2 C_u/u = f` and the Lagrangian form `c_λλ - c_λ J_λ/J - 2 c_λ J/X = f J²` are equivalent — the carrier constraint has no preferred frame |
| `polarization_frame_free` | the cap is a label condition: `p = (q-c)/u²` at `u = X` is `(q-c)/X²` |

The content is exactly the blueprint's step 4 claim, made precise: the decode consumes **no**
`u`-derivative of an Eulerian field; every derivative it needs is produced by the chain rule at the
label from data the Lagrangian frame carries.

## 4 · Q3 — the exact residual, printed, and why it is not closed

The frozen criteria (T6) require the residual to be named, printed, and free of conclusion-smuggling.
It is `QW6Lag.Residual` (`QW6LagResidual.lean`), a compiling `structure` with two named objects and
five bookkeeping fields:

**(R1) `QW6Lag.CarrierField u1 u2`** — `c : ℝ → ℝ → ℝ` (the carrier in label coordinates), `cl`,
`cll` its first and second `lambda`-derivatives, and the two differentiability clauses. The
`lambda`-form of the constraint sits in `Residual.hconstraint`, where the label map is also available.

**(R2) `QW6Lag.LabelLift u1 u2`** — `X` (the label map), `Lam` (its inverse on the annulus), `J` (the
strict `lambda`-derivative, `HasStrictDerivAt`, `0 < J`), `Jl` (`∂_λ J`), plus the two membership
clauses and the two inverse clauses.

**Plus** `Residual.eps > 0`, the velocity `V`, the record's own Lagrangian force law `hV_tau`, the
initial data (`hc0`, `hV0`), and the cap `hcap`. Flattened, **27 fields (11 data, 16 propositions) —
far above the frozen T6 threshold of 8 clauses.** That is part of the finding, not a presentational
choice: the residual is *not* small, and the blueprint's "zero bundle hypotheses" is not reachable by
this route.

**What is discharged from the residual** — `Residual.movingFields_init_cap`: three of the six
`MovingFields` clauses (`Q 0 = Qm`, `V 0 = 0`, and the cap `|p| < 1`) follow from the residual for
the decoded fields `Q = Qm ∘ Λ`, `V = V ∘ Λ`, `C = c ∘ Λ`, together with the
`ShortTimeCoupledSolution` clause `C 0 = Cm`. The residual is therefore wired to the decode exactly;
it is not the conclusion restated.

**What is not discharged** — the three remaining `MovingFields` clauses (E1, E2, E4 in the Eulerian
frame) *are* theorems (`QW6LagInverse` section 3 and 4), but their hypotheses are derivative data of
the decoded composites (`deriv (Q τ) u`, `deriv (deriv (C τ)) u`), and producing those from (R1) and
(R2) is the reduction theorem this lane does not prove. The reasons, in order of weight:

1. **(R1) is an implicit functional, not an operator.** `QW5ShortTimeGreen.greenField` solves the
   carrier *given a source* `f = -eta² (Q-C)/(1-|p|)`; the source depends on `C`. The carrier is a
   Volterra integral equation (kernel `G(u,s) = (u³-s³)/(3s²)`, vanishing on the diagonal), and
   solving it in the Lagrangian frame — a contraction on `C(Icc,ℝ)` with a weighted norm — is a
   record-level theorem that does not exist. Blueprint L1's step 3 sentence ("composed with the
   Green operator already proved in `QW5ShortTimeGreen.lean`") is inaccurate: that module proves the
   *representation*, not the *fixed point*. (DEPARTURES D1; pre-registered P1.)
2. **(R2) is not free in a C⁰ slice space.** Picard–Lindeloef in `C(Icc u1 u2, ℝ)^2` gives `X` only
   continuous in `lambda`; `J` is an independent ODE coordinate, and `J = deriv (X τ)` is an identity
   between a state component and a derivative. A Banach space of C¹ functions with the sup-C¹ norm
   would carry it; pinned Mathlib has none (QW5_SHORTTIME section 5.1). Blueprint L1's step 2
   ("`CompleteSpace E` is `inferInstance`") is *true and used*, but it is not sufficient for the
   decode. (DEPARTURES D2; pre-registered P2.)
3. **The `(J,K)` block does not repair it.** Blueprint L1 prints an ODE for
   `K = ∂_λ V`; adding it gives `K` as a state component, not as `deriv (V τ)`. The gap is the same
   identity, so the block cannot close it. (DEPARTURES D7.)

**The word on Q3 is therefore OPEN, and the exact residual is `QW6Lag.Residual`.** Anything stronger
would require either (a) a Volterra existence theorem for the carrier in the label frame, or (b) a
C¹ slice Banach space with the sup-C¹ norm and a Picard theorem in it — and after (b), a smoothness
theorem identifying the ODE's `J` with the genuine `λ`-derivative. The next wave should attack (a)
first: it is a self-contained contraction argument, and it makes (R1) a theorem.

## 5 · Q4: the B4 tube lemma and the law's potential on its open domain (PROVED in scope; REDUCED by citation)

* **`tube_exists`** — the blueprint's L3 lemma, with the hypothesis it needs: `p` continuous with
  `|p x| < 1` **everywhere**, `dp` continuous with compact support; then `∃ eps > 0` such that
  `|t| < eps` keeps `|p x + t dp x| < 1` for every `x`. The proof is the blueprint's own: on the
  compact `tsupport dp`, `1 - |p|` attains a minimum `m > 0`, `|dp|` a maximum, and
  `eps = m/(2(|dp y₀| + 1))`; off the support `dp` vanishes and the global hypothesis does the work.
  **The blueprint's printed version (margin on `tsupport` only) is FALSE** — `p ≡ 2`, `dp ≡ 0` is a
  counterexample; DEPARTURES D3. Twin W5 mutates the strict cap to a closed one and fails.
* **`continuousOn_Icc_of_Ioo`** — the drop-in replacement in the form the record consumes:
  `ContinuousOn W (Ioo (-1) 1) ⟹ ContinuousOn W (Icc (-r) r)` for every `r < 1`, and
  `continuousOn_half_of_Ioo` at the record's witness radius `r = 1/2`.
* **`wlaw_continuousOn_Ioo`** — the record's own potential (`SRA1_Defs.lean`'s `Wlaw`, copied at
  `a0 = 1`, with `wlaw_eq_SRA1` proving the identity to the record's formula) is continuous on
  `Ioo (-1) 1`: there `1 - s > 0`, so the log is continuous and the blow-up at `s = 1` is never
  evaluated.
* **`wlaw_bundle_on_Ioo`** — the full hypothesis bundle of the four stationarity theorems at
  `W = wlaw K`, `K ≠ 0`: `ContinuousOn` on `Ioo (-1) 1` **and** on `Icc (-(1/2)) (1/2)`,
  `W 0 = 0`, `HasDerivAt W 0 0` (the kink at `p = 0` absorbed, `SRA1.lg_W0` at `a0 = 1`).

The four record theorems (`FEQ1.frw_field_equations`, `HIL1.total_action_stationary`,
`FEQ1.hole_total_stationary`, `BHW1.wide_total_stationary`) then apply **by citation**
(`QW4_WLAW_LOCAL`'s `wlaw_*` at pin `d069450d3b`), and D6 says so. No variation calculus is re-proved;
what is machine-checked is exactly what they consume.

## 6 · Q5, the machine check

Run of record: `scripts/build_qw6lag.py` into an EMPTY folder outside the repository, the record's own
lake build folder OFF `LEAN_PATH`, one Lean process at a time, `nice -n 10`,
`-DwarningAsError=true`, `LEAN_NUM_THREADS=2`. Lean 4.34.0-rc2 (`leanprover/lean4:v4.34.0-rc2`),
Mathlib `85e3a25e006c35636f0e53b0e9296caca2685bc0`.

| module | exit | s | errors | warnings | sorry-warnings |
|---|---|---|---|---|---|
| QW5Chain5Core (record, READ-ONLY) | 0 | 8.4 | 0 | 0 | 0 |
| QW5Chain5Fields (record, READ-ONLY) | 0 | 7.7 | 0 | 0 | 0 |
| QW5ShortTimeType (record, READ-ONLY) | 0 | 22.0 | 0 | 0 | 0 |
| QW5ShortTimeGreen (record, READ-ONLY) | 0 | 31.2 | 0 | 0 | 0 |
| QW5ShortTimePicard (record, READ-ONLY) | 0 | 9.0 | 0 | 0 | 0 |
| QW6LagOps | 0 | 8.9 | 0 | 0 | 0 |
| QW6LagField | 0 | 15.5 | 0 | 0 | 0 |
| QW6LagInverse | 0 | 35.5 | 0 | 0 | 0 |
| QW6LagResidual | 0 | 41.6 | 0 | 0 | 0 |
| QW6B4Tube | 0 | 42.4 | 0 | 0 | 0 |
| QW6Lag_AxAll | 0 | 17.4 | 0 | — | — |
| QW6Lag_Statements | 0 | 11.5 | 0 | — | — |

* **Axioms:** the audit is a Lean command that walks the environment.
  **AUDIT QW6Lag: theorems 114, non-standard 0; AUDIT QW6B4: theorems 10, non-standard 0;
  AUDIT QW5ShortTime: theorems 41, non-standard 0; AUDIT QW5Chain5: theorems 23, non-standard 0.**
  Every printed set is `[propext, Classical.choice, Quot.sound]`: **188 of 188**. No `sorryAx`.
* **Lane source scan:** 0 code lines with `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`,
  `implemented_by` (the scan strips comments first; every occurrence of the word `sorry` in this lane
  is prose in a docstring).
* **Twins 5/5 FAIL on content**, each with an error inside the twin file: W1 the congruence with a
  `+1`; W2 the bound at `M - 1`; W3 the inverse derivative at `J` instead of `1/J`; W4 E1 with the
  label velocity dropped (`Q_tau = 0`); W5 the tube lemma on a closed cap. **Controls 5/5 COMPILE.**
  No twin compiled, so the criteria were not wrong on that count.
* **Anchors:** 10 record sources, SHA-256 before = after, **UNCHANGED**.
* **Peak RSS: driver 20.69 MB; max single Lean child 5768.61 MB** (the Mathlib import). Sum of module
  wall times 251.1 s (the wall clock of the whole run is dominated by the per-module Mathlib olean
  read; timings vary with the machine's page cache and a sibling lane compiling concurrently).
* **`QW6_LEAN_LAGRANGE BUILD OK`.**

## 7 · Numbers, and where each one comes from

| number | value | source file |
|---|---|---|
| theorems under the lane namespaces | 114 (QW6Lag) + 10 (QW6B4) | `qw6lag_axioms.out` |
| record theorems re-audited | 41 (QW5ShortTime) + 23 (QW5Chain5) | `qw6lag_axioms.out` |
| axiom sets printed / standard | 188 / 188 | `qw6lag_axioms.out` |
| non-standard axioms | 0 | `qw6lag_axioms.out` |
| twins failing / controls compiling | 5 / 5 | `qw6lag_twins.out` |
| record anchors unchanged | 10 / 10 | `qw6lag_anchors.out` |
| peak Lean child RSS | 5768.61 MB | `qw6lag_build.out` |
| lane Lean lines | 1328 (Ops 182, Field 613, Inverse 169, Residual 153, B4Tube 211) | the modules |
| `M` (formula) | `(1 + Qmax)/xm² + MW` | `QW6LagField.LagData.MV`, proved in `abs_rhsV_le` |
| `Λ` (formula) | `(1+Qmax)·2/xm³ + LipW·(Lc/xm² + (Qmax+Cmax)·2/xm³)` | `LagData.KV`, proved in `abs_rhsV_sub_le` |
| `T*` (formula) | `min (1/(2·max(‖y0‖+1, M))) (1/(2·max 1 Λ))` | `LagData.Tstar`, `Tstar_pos` |
| Grönwall bound | `‖y t - y0‖ ≤ M₀ t e^{Λt} ≤ ½e^{1/2} < 1` | `lag_solution_mem_ball` |
| `e^{1/2}` bound used | `exp (1/2) < 2` | `lag_solution_mem_ball`, from `Real.exp_one_lt_d9` |

No measured or fitted number enters any Lean statement. The lane's statements are dimensionless; no
`a0` appears in any theorem, and the two footings never meet.

## 8 · Hypotheses actually used

The frozen defs `QW5Chain5.MovingFields` / `ShortTimeCoupledSolution` and the constraint lemmas
(QW5_CHAIN5 `c0e4fda0f3`, READ-ONLY); QW5_SHORTTIME's `slope_lipschitz`, `characteristic_*`,
`green_*` (`5bd8e7fc43`, READ-ONLY); THEORY.md M1–M4 (`fbb4b0d5be`); the record's `Wlaw`
(`SRA1_Defs.lean` `f61d6e910c`, copied); QW4_WLAW_LOCAL's hypothesis replacement and its four
`wlaw_*` instantiations (`d069450d3b`, cited for B4). Every Lean statement prints its full hypothesis
list; nothing is assumed silently. `QW6Lag.LagData` prints the bounded-data bundle field by field.

## 9 · Findings (full text in `DEPARTURES.md`)

* **D1** neon L1's "composed with the Green operator already proved in `QW5ShortTimeGreen.lean`" is
  inaccurate: the carrier is an implicit Volterra functional. (P1 confirmed.)
* **D2** neon L1's "`CompleteSpace E` is `inferInstance`" is true but insufficient: the decode needs
  a C¹-in-`lambda` label lift, which no C⁰ slice space carries. (P2 confirmed.)
* **D3** the blueprint's printed tube lemma is FALSE as stated (margin on `tsupport` only); the
  corrected hypothesis is `|p| < 1` everywhere.
* **D4** the residual has 18 fields (9 equations/inequalities), above the frozen T6 threshold of 8:
  the residual is not small, and that is the finding.
* **D5** the record's `Wlaw` is one-sided; the blueprint's `Ioo (-1) 1` is its `a0 = 1` reading, and
  the lane follows the record.
* **D6** B4's application to the four record theorems is by citation, with the consumed bundle
  machine-checked here.
* **D7** the `(J,K)` variational block cannot certify `J = ∂_λ X`, so it does not close the label
  lift.
* **D8** dimensionless; no `a0` in any statement. **D9** the tube lemma's `eps` is not claimed
  optimal. **D10** no CHAIN5 word is claimed or changed.

## 10 · Open steps, named for the next wave

1. **(a) The carrier Volterra existence theorem in the label frame** — `c(λ)` solving
   `c_λλ - c_λ J_λ/J - 2 c_λ J/X = -eta² (q - c) J²/(1-|p|)` with `C(0) = Cm`, as a contraction on
   `C(Icc,ℝ)` with a weighted norm; this makes (R1) a theorem. **The highest-value next step.**
2. **(b) A C¹ slice Banach space** — the sup-C¹ norm as a closed subspace of
   `C(Icc,ℝ) × C(Icc,ℝ)` (closed graph of `deriv`), `CompleteSpace` by `IsClosed.isComplete`, then
   Picard in it. This makes (R2) a theorem if the ODE's `J` is identified with `deriv (X τ)`.
3. **(c) The reduction theorem** `Residual -> ShortTimeCoupledSolution`: the three remaining
   `MovingFields` clauses from `QW6LagInverse`'s identities plus the two composite derivative
   formulas (`deriv (Q τ) u`, `deriv (deriv (C τ)) u`) and the joint C¹ class.
4. **(d) B4's application** — import `QW4_WLAW_LOCAL` and replace the citation by a compiled
   composite (one line of `ContinuousOn.mono`, one build of ~70 modules).
5. **(e)** the record's own open items unchanged: data-row tracking in `tau`, inner matching below
   0.12 x_ta, the mu ladder, a carrier solver that resolves the stiff layer.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
