# QW8_WIRE_K12 — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12`, qwen_4_push wave 2026-12-12.
Criteria frozen and committed ALONE first (`FROZEN_CRITERIA.md`, `61cfe5cd23`), not edited after the run.
Information only: this lane adopts nothing and changes no gate word. kappa = 1/2, the share 5.41
and L* are FITTED; footings are never pooled.

## 0. The word

**WIRED (8 premises).** `TheoryOfGravity.certifiedV3` — the QW6 master with the `hSymmetriser`
premise replaced by the K12 theorem at the record's own witnesses — builds from source, carries
**8 premises** (the master's 9 minus `hSymmetriser`), **26 conjuncts** (the master's 25 verbatim,
plus the discharged premise as C26), all 29 axiom reports and both namespace audits at exactly
`[propext, Classical.choice, Quot.sound]`, 0 `sorry`, 3/3 twins rejected on content and 3/3
controls reproducing their frozen counts — including the old master at **9 premises and 26 axiom
lines**.

| quantity | before (`TheoryOfGravity.certified`, QW6) | after (`TheoryOfGravity.certifiedV3`) |
|---|---|---|
| premises (explicit binders) | **9** | **8** |
| — of which fitted parameters | 3 (`Lam kappa share`) | 3 |
| — of which propositions | 6 (`hLam hkappa hshare hC1Slice hSymmetriser hStationary`) | 5 (`hLam hkappa hshare hC1Slice hStationary`) |
| implicit data binders (not premises) | 5 (`Qm Cm eta u1 u2`) | 5 |
| top-level conjuncts | **25** | **26** (25 verbatim + C26 `SymmetriserExists`) |
| axiom reports | 26 lines, all standard | 29 lines, all standard |
| `sorry` (source and capture) | 0 | 0 |

## 1. What was wired, exactly

The master's third named premise was `hSymmetriser : TheoryOfGravity.SymmetriserExists`, and QW6's
own report records that it was **consumed by no conjunct**. `QW7D_K12_QSLOT` Part A then proved
the premise at the record's own magnitudes: `QW7D.symmetriser_record : SymmetriserExists` with
witnesses `k1Rec = 1`, `k2Rec = 1/8` (the record's S\* state, `e = 0`, `eta = 10`), hence
`H_red = diag(1, 8) != I`.

`QW8_K12_Wire.lean` (generated from QW6's source by `make_qw8_wire.py`, so the 25-conjunct block is
copied and never retyped):

- `TheoryOfGravity.k12_witnesses_pinned` — the witnesses named in the master's language:
  `exists k1 k2 H, k1 = 1 ∧ k2 = 1/8 ∧ H = diagonal ![1, 8] ∧ k1 != 0 ∧ k2 != 0 ∧ H != 1 ∧
  (forall x != 0, 0 < x ⬝ᵥ (H.mulVec x))`. Every conjunct is a theorem carried from
  `QW7D.k1Rec_value`, `QW7D.k2Rec_value`, `QW7D.Hrec_value`, `QW7D.Hrec_ne_one`,
  `QW7D.Hred_posDef` — the audit's (D1) objection ("the record's numbers occur in no code")
  answered inside the statement.
- `TheoryOfGravity.symmetriser_record_master : SymmetriserExists` — the K12 theorem under the
  master's own name.
- `TheoryOfGravity.certifiedV3` — the master variant. Its hypothesis list is
  `(Lam kappa share : ℝ) (hLam : 0 < Lam) (hkappa : kappa = 1/2) (hshare : share = 5.41)
  {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ} (hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)
  (hStationary : StationaryMember Qm Cm eta u1 u2)` — **`hSymmetriser` is gone**. Its conclusion
  is `(the master's 25 conjuncts, verbatim) ∧ SymmetriserExists`, proved by

      refine ⟨?_, ?_⟩
      · exact certified Lam kappa share hLam hkappa hshare hC1Slice QW7D.symmetriser_record hStationary
      · exact QW7D.symmetriser_record

  The 25 master conjuncts are **applied, not re-proved**: they cannot drift from QW6's, and the
  only new proof content is the K12 term in the `hSymmetriser` slot and C26.

`SymmetriserExists` and `StationaryMember` are **imported** from `MasterGravityCert.lean`, not
restated: a restatement could drift, an import cannot.

## 2. The two counts, as printed (`qw8_counts.out`)

Both counts are recomputed by Lean commands that walk the constant's type — `#premises` counts
explicit binders in the forall telescope (the premises; implicit data binders are printed
separately), `#conjuncts` counts the conjuncts of the conclusion.

```
MARK master_before
TheoryOfGravity.certified.{u, u_1, u_2} (Lam kappa share : ℝ) (hLam : 0 < Lam) (hkappa : kappa = 1 / 2)
  (hshare : share = 5.41) {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ} (hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)
  (hSymmetriser : TheoryOfGravity.SymmetriserExists) (hStationary : TheoryOfGravity.StationaryMember Qm Cm eta u1 u2) :
  <the 25-conjunct conclusion>
PREMISES TheoryOfGravity.certified explicit 9 implicit 5
CONJUNCTS TheoryOfGravity.certified top-level 25
MARK v3_after
TheoryOfGravity.certifiedV3.{u, u_1, u_2} (Lam kappa share : ℝ) (hLam : 0 < Lam) (hkappa : kappa = 1 / 2)
  (hshare : share = 5.41) {Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ} (hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)
  (hStationary : TheoryOfGravity.StationaryMember Qm Cm eta u1 u2) :
  ((∀ {E : Type u} ...) ∧ ... ∧ (∀ {W : ℝ → ℝ} ...)) ∧
    TheoryOfGravity.SymmetriserExists
PREMISES TheoryOfGravity.certifiedV3 explicit 8 implicit 5
CONJUNCTS TheoryOfGravity.certifiedV3 top-level 26
```

The build's signature gate prints `hSymmetriser absent from certifiedV3 and present in the
master: True`; the witnesses print

```
TheoryOfGravity.k12_witnesses_pinned : ∃ k1 k2 H, k1 = 1 ∧ k2 = 1 / 8 ∧
  H = Matrix.diagonal ![1, 8] ∧ k1 ≠ 0 ∧ k2 ≠ 0 ∧ H ≠ 1 ∧ ∀ (x : Fin 2 → ℚ), x ≠ 0 → 0 < x ⬝ᵥ H.mulVec x
QW7D.k1Rec_value : QW7D.k1Rec = 1
QW7D.k2Rec_value : QW7D.k2Rec = 1 / 8
QW7D.Hrec_value  : QW7D.Hrec = Matrix.diagonal ![1, 8]
QW7D.Hrec_ne_one: QW7D.Hrec ≠ 1
```

## 3. The 25 conjuncts are a verbatim prefix (`qw8_anchors.out`)

Normalised comparison of the two conclusion blocks (comments stripped, whitespace collapsed):

```
# QW6 normalised length 6147 chars; QW8 normalised length 6147 chars; identical: True
```

So every one of the 25 master conjuncts is present, none dropped, weakened or restated; the only
divergence is the appended `∧ SymmetriserExists`.

## 4. Axioms (`qw8_axioms.out`)

- `#print axioms` on `certifiedV3`, `k12_witnesses_pinned`, `symmetriser_record_master`,
  `certified` and all 25 conjunct theorems: **29 lines, 29 exactly
  `[propext, Classical.choice, Quot.sound]`**, no `sorryAx`.
- Environment walk `#audit_axioms TheoryOfGravity`: **4 theorems, non-standard 0** (the master,
  `certifiedV3` and the two K12 theorems of this lane).
- Environment walk `#audit_axioms QW7D`: **20 theorems, non-standard 0** — the whole imported K12
  module is standard in this rebuild (the QSLOT module is not imported by this lane and is not
  re-audited here).
- Comment-stripped scan of the 8 lane Lean files (module, counts, 3 twins, 3 controls): 0
  `sorry` / `admit` / `axiom` / `native_decide` / `implemented_by` / `unsafe` code lines.

## 5. Scope — what this does and does not claim

**It claims:** the master's dangling symmetriser premise is now a theorem at the record's own
numerical witnesses, the premise list drops 9 -> 8, and the certificate carries the discharged
statement as a proved conjunct. The 25 original conjuncts are unchanged and the old master is
reproduced as a control (9 premises, 25 conjuncts, 26 axiom lines).

**It does not claim:**

- that a *consumed* premise was discharged — `hSymmetriser` was consumed by no conjunct (QW6's
  own report; DEPARTURES D1). The strength gained is C26; the premise lost was dangling.
- that `StationaryMember` holds. `hStationary` remains the third named premise: `QW7D_K12_QSLOT`
  Part B proved `MemberBalance` unsatisfiable on the record's class, so it cannot be discharged
  and is not faked (DEPARTURES D8).
- any physics, any data fit, any footing value, any gate word. `k1 = 1`, `k2 = 1/8` are the
  record's own rationals from QW5_J_FORM S3 at S\*, not measurements; no footing enters.

## 6. Twins and controls (`qw8_twins.out`)

| id | mutation | outcome |
|---|---|---|
| T1 | K12 instantiation at `k1 = 0` (`symmetriser_exists_of_pos 0 (1/8) …`) | **REJECTED on content**: exit 1, error inside the twin (`unsolved goals`) |
| T2 | `certifiedV3` with `hSymmetriser` RETAINED | **REJECTED by G3**: compiles, prints premises **9** (frozen gate 8), conjuncts 26 |
| T3 | `certifiedV3` with C26 DROPPED | **REJECTED by G3**: compiles, prints conjuncts **25** (frozen gate 26), premises 8 |
| C1 | the OLD master, rebuilt from source | **COMPILES; OLD MASTER REPRODUCED**: premises **9**, conjuncts 25, axiom lines **26** (26 standard) |
| C2 | the K12 instantiation (T1's mutation undone) | **COMPILES**: `k1 = 1`, `k2 = 1/8`, `H = diag(1,8) != I`, 3 axiom lines all standard |
| C3 | the real `certifiedV3` (T3's mutation undone) | **COMPILES**: premises **8**, conjuncts **26**, 3 axiom lines all standard |

3/3 twins rejected on content, 3/3 controls compile with their frozen counts. No twin passed; no
criteria error.

## 7. The build (`qw8_build.out`)

- **Built from source: every module, no olean copied in** (`OLEANS COPIED: 0`). Import closure:
  **152 record modules + 2 lane modules** = **154 modules**, each compiled from its own `.lean`
  source in this run — QW6's master, QW7D's K12 module, `QW5_J_Form`, the 25 component lanes and
  every record module they reach. Every line: `exit 0 … errors 0 sorry-warnings 0` (154/154).
- One `LEAN_PATH = <out>:<Mathlib and its dependencies>`; the record's own
  `fable_independent_2026/lean_2026/.lake/build` folder is **off** the path; the output folder is
  empty, outside the repository. One Lean process at a time, `nice -n 10`,
  `LEAN_NUM_THREADS=2`.
- Toolchain Lean `4.34.0-rc2` (`6a10ac8c22beadecabdbb0919c2b50214762f91d`), Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0`.
- **Wall clock 1685.4 s; peak child RSS 6084.0 MiB.**
- Anchors: 152 closure sources + 9 cited record files, sha256 before = after (no record file
  touched).
- The lane modules: `QW8_Counts` 4.0 s, `QW8_K12_Wire` 11.2 s, both exit 0, 0 errors, 0
  sorry-warnings; the audit module `QW8_AxAll` 12.0 s, exit 0.

The run ends with **`QW8 BUILD OK`** (`qw8_build.out` last lines).

## 8. Files

`FROZEN_CRITERIA.md` (alone first, `61cfe5cd23`), `REPORT.md`, `DEPARTURES.md` (D1–D10),
`SOURCES.md`, `QW8_K12_Wire.lean`, `QW8_Counts.lean`, `make_qw8_wire.py`, `build_qw8.py`,
`qw8_build.out`, `qw8_axioms.out`, `qw8_counts.out`, `qw8_statements.out`, `qw8_twins.out`,
`qw8_anchors.out`, `QW8_WIRE_K12_results.json`, `twins/T1_k12_k1_zero.lean`,
`twins/T2_premise_retained.lean`, `twins/T3_drop_conjunct.lean`,
`twins/controls/C1_old_master_reproduced.lean`, `twins/controls/C2_k12_instantiation.lean`,
`twins/controls/C3_real_v3.lean`. No `_scratch/`, no `.olean`, nothing outside the lane folder
committed.

## 9. Remaining open steps (named, for the next wave)

1. **`hStationary`**: the remaining named premise. `QW7D_K12_QSLOT` Part B proved `MemberBalance`
   unsatisfiable on the record's class; either the member's class must change (the `C(0) = 0`
   Dirichlet origin vs identity 3's `1 + C = u^2 p|p|/(1-|p|)`) or the premise stays. A physics
   decision, not a proof step.
2. **The C1 slice** (`hC1Slice`, `QW5ShortTime.MethodOfLines`): still a premise; the slice
   construction of `ShortTimeCoupledSolution` is the open analytic step.
3. **A single master file**: `certifiedV3` lives in this lane and imports `MasterGravityCert` and
   `QW7D_K12`; folding the two into one master module (with the same 8/26 counts) is bookkeeping
   on a 154-module closure, not a new theorem.
4. **The `#conjuncts` wording**: the counter counts conjuncts (leaves); the frozen phrase
   "top-level `And` nodes" is clarified in DEPARTURES D3; a future criteria file should say
   "conjuncts" (no number changes).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
