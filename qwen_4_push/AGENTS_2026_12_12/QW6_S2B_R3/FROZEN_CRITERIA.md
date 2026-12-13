# QW6_S2B_R3 — FROZEN CRITERIA

Lane QW6_S2B_R3 (Claude E2), folder `qwen_4_push/AGENTS_2026_12_12/QW6_S2B_R3/`, qwen_4_push wave
2026-12-12. This file is committed ALONE, before any Lean module, script, number or build output
exists in this folder. It freezes the question, the exact statements, the thresholds, the twins and
controls, the failure rules and the words. Information only; adopts nothing; changes no gate word.

kappa = 1/2, the share 5.41 and L* are FITTED, never derived. Footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. This lane is pure functional analysis on the
static AQUAL sector and prints no footing number at all.

## 0 · What this lane is built on (read-only; pinned)

- `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/` (commit `31250028f0`, 150 theorems, standard
  axioms): `QW5.S2bMulti.H`, `Qfun`, `Jfun`, `subgradFun`, `Qfun_subgrad`, `existsUniqueMin_of_bounded`,
  `existsUniqueMin_ball`, `poincareTest_of_three_le`, `weakSeqCompact`.
- `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` (untracked in the record; SHA-256
  pinned in the lane's anchors capture): `SOB1.Coef`, `SOB1.Coef.Pf`, `SOB1.Coef.Df`,
  `Pf_subgrad`, `formB_flux_lower`, `formB_bregman_lower`, `formB_bregman_two_sided`.
- `fable_independent_2026/lean_2026/SOB1/` (record SOB1, commits per SOURCES.md):
  `SOB1.RN.formB_lower`, `SOB1.formB_coco`, `SOB1.gB`, `SOB1.Df_eq`; `SOB1.EX.minty_trick`,
  `shift_coco`, `shift_strict`, `shift_coercive` (A8); `SOB1.GL.wt`, `bound3_pointwise`,
  `bound3`, `local_L2`, `flux_L2` (A9); `SOB1.R3U.unique_R3`, `InClass`, `ExistsR3`,
  `existsUnique_modulo`, `formB_unique_R3` (A6).

Never the deep-MOND cube space for form B (SOB1 A7: form B's flux is quadratic at high gradient);
the working space is the graph-norm completion (`ContDiff ℝ ∞` test class), never `⊤`.

## 1 · The frozen question

Close S2b on R^3 (`01_OPEN_QUESTIONS.md` E2) by exhaustion from the QW5_S2B_MULTID bounded-domain
minimiser. Five items, frozen as asked:

- **E1 (Euler–Lagrange link).** For a bounded measurable `Omega` of finite volume in a
  finite-dimensional real inner product space `E`, a coefficient `K : SOB1.Coef`, a continuous
  linear `ell : H Omega →L[ℝ] ℝ`, and the unique minimiser `u` of `Jfun K ell`, prove the weak
  equation: for every `v : H Omega`, `subgradFun K u v = ell v`; for every test function
  `φ : SmoothCC Omega`, `∫ ⟪K.Df (grad u), grd φ⟫ = ell (ofTest φ)`; with `ell = srcFun rho`
  (`srcFun rho v = ∫ rho * incl v`) the distributional form `∫ ⟪K.Df (grad u), grd φ⟫ = -∫ rho φ`;
  and with `K.c = K.a0^2 / (8 π G)` the physical form, in Lean exactly
  `∫ ⟪(muB (‖∇u‖/a0)) • ∇u, ∇φ⟫ = -4 π G ∫ ρ φ`, i.e. `div(mu(|∇u|/a0) ∇u) = 4 π G rho` weakly.
  The Gateaux derivative must be a theorem: `HasDerivAt (fun t => Qfun K (u + t • v)) (subgradFun K u v) 0`.
- **E2 (uniform bound).** On `Omega = Metric.ball 0 R`, with a source flux `R : Lp E 2 (μΩ Omega)`
  and `ell = -fluxFun R` (`fluxFun R v = ∫ ⟪R, grad v⟫`), prove for every constant background
  `a : E`, `a ≠ 0`:
  `∫ wt κ a0 a * ‖grad u‖^2 ≤ ∫ ‖R‖^2 / (wt κ a0 a)`, with `wt` form B's A7/A9 weight and
  `κ = 2 K.c / K.a0^2`; the right side does not contain `R` (the ball radius). Consequence proved:
  for every `r < R`, `∫_{ball 0 r} ‖grad u‖² ≤ C` with `C` a function of `(K, a0, a, r, ∫‖R‖²)`
  only. The l = 0 Hardy step is used in its record form (`SOB1.RN.hardy_1d`) wherever the scalar
  source needs the potential; the flux form needs none.
- **E3 (limit).** Weak compactness on each fixed ball plus a diagonal argument, and Minty's trick:
  prove that a sequence of bounded-domain minimisers, uniformly bounded by E2, has a subsequence
  whose gradients converge weakly on every fixed ball to a limit `G`, whose flux converges weakly
  to `chi`, and that `chi = SOB1.gB K.a0 G` (Minty); the limit satisfies the weak equation against
  every `C_c^∞` test.
- **E4 (uniqueness).** Show the limit lies in `SOB1.R3U.InClass` and conclude `exists_unique_R3`
  via `SOB1.R3U.unique_R3` / `existsUnique_modulo`; the pointwise deep-MOND decay may stay open and
  must then be named exactly.
- **E5 (machine check).** Build from source into an empty folder OUTSIDE the repository with the
  record's lake build folder off `LEAN_PATH`; `#print axioms` over every theorem under this lane's
  namespace; standard axioms only; zero `sorry`; every twin FAILS on content; every control
  COMPILES; peak child RSS printed; the run ends with `QW6_S2B_R3 BUILD OK` only if all hold.

## 2 · The words, and exactly what earns them

Only these words are used, in this order of precedence:

- **`S2B R3 CLOSED`** — `exists_unique_R3` is a Lean theorem for form B on R^3 (C^1 weak solutions,
  the InClass decay class against a reference potential), whose only hypotheses are named data
  (K, rho, uref, a flux F with div F = rho in the weak sense, a reference class membership), with
  no `def : Prop` residual between the proved machinery and the statement, and T1–T7 holding.
- **`PROVED MODULO <named residual>`** — every step that is not proved is exactly one named
  `def ... : Prop` (never an axiom, never a structure smuggling a conclusion), its Lean text is
  printed verbatim in REPORT.md, and every other statement of E1–E4 is a theorem. The residual must
  be the *weakest* missing statement: no proved step may be left inside it.
- **`OPEN (step)`** — otherwise; the failing step is named exactly.
- **`STATEMENT FALSE`** — a frozen statement is refuted with a proved counterexample.

A negative result is a deliverable. Claiming closure for a scope not established is the one fatal
error. The scope of every word is printed: dimension, domain class, source class, solution class.

## 3 · Frozen thresholds (mechanical; nothing is tuned)

- **T1 (hygiene).** Zero `sorry`/`admit`; no `axiom`, `native_decide`, `implemented_by`, `unsafe`
  code line in any lane module (source scan, code lines only).
- **T2 (axioms).** Every `#print axioms` set over every theorem under `QW6.S2bR3` is a subset of
  `{propext, Classical.choice, Quot.sound}`; non-standard count printed and must be 0.
- **T3 (build).** From source into an EMPTY folder outside the repository, one `lean` process at a
  time, record lake build folder off `LEAN_PATH`; SHA-256 anchors of every imported source printed
  before = after.
- **T4 (twins/controls).** Every twin FAILS to compile with an error inside the twin file; every
  control (same file, mutation undone) COMPILES. A twin that compiles means the criteria were wrong
  and forces the departure + downgrade rule K2.
- **T5 (no absolute paths).** No absolute repository path in any committed output; `_scratch`
  untracked and not committed.
- **T6 (peak RSS).** Peak child resident memory printed in the build capture.
- **T7 (witnesses).** Every hypothesis class used by a headline theorem has a non-zero witness
  proved in the lane (non-vacuity), or the report names the witness as a record theorem with pin.

## 4 · Twins and controls (frozen before the run)

Each twin is one of the lane's own theorems with one mathematical mutation that must break the
content; its control is the same file with the mutation undone. Six pairs:

- **W1** EL sign: a twin asserting `subgradFun K u v = -ell v` at a minimiser (only one direction
  of minimality is available); control: the true `el_of_min`.
- **W2** EL quantifier: a twin asserting the weak equation only against `v` with `grad v = 0`
  (i.e. dropping the test space to the kernel); control: the full statement.
- **W3** uniform bound constant: a twin asserting the pointwise coercivity with `2 * wt` on the
  left (`2 * wt κ a0 a * ‖b‖² ≤ ⟪Df(a+b) - Df(a), b⟫`, false); control: the record's exact modulus
  with `wt`.
- **W4** uniform bound shift: a twin asserting the shifted identity `∫⟨Df(a+b)-Df(a),b⟩ = ∫⟨Df(b),b⟩`
  with `a ≠ 0` and with the zero-flux hypothesis (`∫ b = 0`) dropped — false in general; control:
  the same identity with the zero-flux hypothesis supplied.
- **W5** Minty: a twin claiming `chi = -T a` (wrong sign) from `minty_trick`'s hypotheses; control:
  the true identification.
- **W6** uniqueness: a twin claiming `unique_R3` without its decay hypothesis (`hdec` dropped);
  control: the same call with the hypothesis supplied. The record's own witnesses (`mlim_witness`,
  `mstrict_witness`) certify the drop is not harmless.

## 5 · Failure rules (first kill)

- **K1** If any lane module uses `sorry`/`admit`/an axiom, T1 fails and no word above `OPEN` may be
  claimed.
- **K2** If a twin COMPILES, the criteria are wrong: the twin, its mutation and the departure are
  printed in DEPARTURES.md and the affected claim is downgraded to `OPEN (step)`.
- **K3** If a frozen statement is false (counterexample proved), the word is `STATEMENT FALSE` for
  that statement, not `PROVED MODULO`.
- **K4** If the residual named in REPORT.md contains, verbatim or by unfolding, the conclusion of
  `exists_unique_R3`, the word is `OPEN (step)` — conclusion-smuggling is not a residual.

## 6 · Deliverables frozen

FROZEN_CRITERIA.md (this file), REPORT.md, DEPARTURES.md, SOURCES.md, Lean modules, build script,
axiom/sorry captures, `QW6_S2B_R3_results.json`, `twins/` (each fails) and `twins/controls/` (each
compiles).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
