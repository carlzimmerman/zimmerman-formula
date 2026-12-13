# QW8_WIRE_K12 · FROZEN CRITERIA (committed alone, before any script, number, Lean file or build output exists in this folder)

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12`, qwen_4_push wave 2026-12-12. This file is the
frozen question. It is committed ALONE, pathspec-only, before the lane contains anything else. No
threshold, target or word below may move after this commit; every deviation is a DEPARTURES entry.

**Information only: this lane adopts nothing and changes no gate word.** kappa = 1/2, the share
5.41 and L* are FITTED, never derived. Footings are never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2, reported separately, never averaged, never mixed. No network. No
fabricated number: every number printed with its source file and the exact hypothesis set it
depends on; an honest NEGATIVE is a deliverable.

## Why this lane exists

`QW6_MASTER_CERT` certified `TheoryOfGravity.certified`: 25 conjuncts, **9 premises**, one of them
the named hypothesis `hSymmetriser : SymmetriserExists` (consumed by no conjunct — QW6's own
report says so). `QW7_CERT_V2_AUDIT` then showed the V2 draft's (D1) "discharge" was VACUOUS: it
applied `symmetriser_exists_of_pos` at `k1 = k2 = 1`, so `H = diag(1,1) = I` and the record's own
magnitudes `k1 = 2a + e eta^2/(H_l Q0^2)`, `k2 = sigma_E/(8K)` occurred in no code. `QW7D_K12_QSLOT`
Part A repaired exactly that: `QW7D.symmetriser_record : SymmetriserExists` is a theorem at the
record's own rationals — `k1 = 1`, `k2 = 1/8`, hence `H_red = diag(1, 8) != I` proved.

**This lane's question.** Wire that theorem into the master: produce a master variant whose
conclusion is the master's 25-conjunct block **plus** the discharged premise as a proved conjunct,
and whose premise list no longer contains `hSymmetriser`. Print the premise count **before (9)**
and **after (8)**; all axioms standard; zero `sorry`.

## The frozen object

One Lean module in this folder, `QW8_K12_Wire.lean`, containing:

1. `TheoryOfGravity.k12_witnesses_pinned` — the record witnesses, named and pinned:
   `exists k1 k2 H, k1 = 1 ∧ k2 = 1/8 ∧ H = diagonal ![1, 8] ∧ k1 != 0 ∧ k2 != 0 ∧ H != 1 ∧
   (forall x != 0, 0 < sum i, x i * (H.mulVec x) i)`.
   The `H != 1` and the pinned numerals are the content the audit found missing; `k1 = 1`,
   `k2 = 1/8` are the record's own values, carried from `QW7D_K12.lean` (`QW7D.k1Rec_value`,
   `QW7D.k2Rec_value`, `QW7D.Hrec_value`, `QW7D.Hrec_ne_one`, `QW7D.Hrec_posDef`) and not retyped.
2. `TheoryOfGravity.certifiedV3` — the master variant. Its hypothesis list is the master's
   **minus** `hSymmetriser`, and its conclusion is

       (the master's 25-conjunct block, VERBATIM) ∧ SymmetriserExists

   proved by **applying** `TheoryOfGravity.certified` with the K12 theorem term as the
   `hSymmetriser` argument (the 25 conjuncts are not re-proved, so they cannot drift), and by the
   K12 theorem for the 26th conjunct.
3. `TheoryOfGravity.symmetriser_record_master` — `SymmetriserExists` proved as
   `QW7D.symmetriser_record`, so the master's own name carries the K12 content.

`SymmetriserExists` and `StationaryMember` are **imported** from `MasterGravityCert.lean`, never
restated in this lane: a restatement could drift, an import cannot.

## The two counts, and how they are measured (frozen)

- **Premise count.** Counted by a Lean command that walks the *type of the constant*: the forall
  telescope from the outermost binder down, counting binders with binder info **explicit**
  (`.default`). Implicit data binders (`{Qm Cm : ℝ → ℝ}`, `{eta u1 u2 : ℝ}`) are data, not
  premises, and are counted separately and printed. This reproduces QW6's own count for the
  master: `(Lam kappa share : ℝ)` = 3 + `hLam hkappa hshare hC1Slice hSymmetriser hStationary`
  = 6 → **9**. Target for `certifiedV3`: 3 + `hLam hkappa hshare hC1Slice hStationary` = 5 →
  **8**. The two printed numbers 9 and 8 are recomputed in the run, not asserted.
- **Conjunct count.** The same walk counts top-level `And` nodes in the conclusion: the master
  **25**, `certifiedV3` **26** (25 + the discharged `SymmetriserExists`).
- **Verbatim block.** The build normalises the text of QW6's `certified` conclusion and of
  `certifiedV3`'s first 25 conjuncts (comments stripped, whitespace collapsed) and requires the
  QW8 text to be a 100.00 % prefix of the QW6 text (the divergence must begin exactly at the
  26th conjunct). Any earlier divergence fails the gate.
- **No retained premise.** The printed signature of `certifiedV3` must contain `hLam`, `hkappa`,
  `hshare`, `hC1Slice`, `hStationary` and must **not** contain `hSymmetriser`.

## Frozen gates

- **G1 BUILD.** The import closure of `QW8_K12_Wire.lean` is compiled **from source**, every
  module, on one `LEAN_PATH = <out>:<Mathlib and its dependencies>` in an **empty folder outside
  the repository**; the record's own `fable_independent_2026/lean_2026/.lake/build` folder is
  **off** the path; **no olean is copied in** from any lane or previous build. One Lean process
  at a time, `nice -n 10`, `LEAN_NUM_THREADS=2`. Exit 0 for every module, 0 errors,
  0 sorry-warnings.
- **G2 AXIOMS.** `#print axioms` on `TheoryOfGravity.certifiedV3`, on
  `TheoryOfGravity.k12_witnesses_pinned`, on `TheoryOfGravity.certified` and on all 25 conjunct
  theorems: exactly `[propext, Classical.choice, Quot.sound]`. Any non-standard axiom, any
  `sorryAx`, fails the lane.
- **G3 COUNTS.** Master 9 premises / 25 conjuncts; `certifiedV3` 8 premises / 26 conjuncts;
  verbatim prefix TRUE; `hSymmetriser` absent from the V3 signature.
- **G4 WITNESSES.** `k1 = 1`, `k2 = 1/8`, `H = diag(1, 8)`, `H != 1`, `H` positive definite at
  those numbers — each a theorem, with the K12 terms as the only witnesses.
- **G5 ZERO SORRY.** Comment-stripped source scan of every lane Lean file: 0 `sorry`, `admit`,
  `axiom`, `native_decide`, `implemented_by`, `unsafe` code lines. No `sorryAx` in any capture.
- **G6 TWINS FAIL ON CONTENT** (see the table). A twin that PASSES means these criteria were
  wrong: say so in DEPARTURES.md and in REPORT.md, prominently.
- **G7 CONTROLS COMPILE.** The controls below must compile; the master control must reproduce
  the old master: **9 premises** and **26 axiom lines** (25 conjuncts + `certified`).

## Twins and controls (frozen expectations)

| id | what it attacks | must |
|---|---|---|
| T1 | the K12 instantiation at `k1 = 0` (`symmetriser_exists_of_pos 0 (1/8) ...`) | FAIL to compile, error inside the twin (the reduced symmetriser is not positive definite at `k1 = 0`) |
| T2 | `certifiedV3` with the `hSymmetriser` premise RETAINED (unused) | compile, but the premise counter must read **9**, not 8 → REJECTED by G3 |
| T3 | `certifiedV3` with the 26th conjunct (the discharged `SymmetriserExists`) DROPPED | compile, but the conjunct counter must read **25**, not 26 → REJECTED by G3 |
| C1 | the OLD master, `TheoryOfGravity.certified`, rebuilt from source | compile; 9 premises, 26 axiom lines, all standard |
| C2 | the K12 instantiation with the mutation of T1 undone: `symmetriser_exists_of_pos QW7D.k1Rec QW7D.k2Rec` | compile; witnesses `1`, `1/8`; `H = diag(1,8) != I` |
| C3 | the mutation of T3 undone: the real `certifiedV3` | compile; 8 premises, 26 conjuncts |

## Failure rules (frozen)

- If a needed module cannot be compiled from source, or the record lake folder cannot be kept off
  the path, the lane reports **NOT-WIRED** with the exact blocker; it does not fall back to a
  copied olean.
- If any of G1–G7 fails, the lane's word is **NOT-WIRED**, and the failing gate and exact
  message are printed in REPORT.md.
- If `hSymmetriser` cannot be removed without adding any other premise, the word is **NOT-WIRED**;
  no premise may be traded for another (that is the V2 draft's 9 → 13 error).
- A twin that passes is a criteria error, not a success: DEPARTURES entry, and the word stays
  **NOT-WIRED** until the twin fails on content for the stated reason.

## Words (frozen)

This lane's word, exactly: **WIRED (8 premises)** iff G1–G7 all hold; **NOT-WIRED** otherwise,
with the exact failing gate named. Lane words available where a piece is only partially
established: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / STATEMENT
FALSE. Claim closure only for the scope actually established.

The honest scope, stated in advance: the wiring replaces a premise that QW6's master consumed
nowhere, and in exchange the discharged statement appears as a proved conjunct, so the theorem is
strictly stronger in content and smaller in premises. It certifies no physics, no fit, no member
of the record satisfying `StationaryMember` (`hStationary` stays a premise: `QW7D_K12_QSLOT` Part B
proved the balance unsatisfiable on the record's class), and no gate word.

## Files this lane will commit

`FROZEN_CRITERIA.md` (this file, alone first), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`QW8_K12_Wire.lean`, `build_qw8.py`, `qw8_build.out`, `qw8_axioms.out`, `qw8_counts.out`,
`qw8_statements.out`, `qw8_twins.out`, `qw8_anchors.out`, `QW8_WIRE_K12_results.json`,
`twins/*.lean`, `twins/controls/*.lean`. `_scratch/` is untracked and never committed. Commits are
pathspec-only; `git diff --name-status HEAD~1 HEAD` after each commit must list only this folder's
files.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
