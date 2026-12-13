# QW7_CERT_V2_AUDIT — FROZEN CRITERIA (committed ALONE, before any script, capture, Lean file or number)

Lane `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT`, qwen_4_push wave 2026-12-12.
Subject: the DRAFT `qwen_4_push/glm_suggestions/QW7B_GLM_CERT_V2/MasterGravityCertV2.lean`
(GLM watcher lane QW7B_GLM_CERT_V2), audited against the baseline
`qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean`
(`TheoryOfGravity.certified`, 25 conjuncts, 9 premises).

Standing: kappa = 1/2, the share 5.41 and L* are **FITTED**, never derived. Footings are never
pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`; no number of this lane is
footing-valued. This lane **adopts nothing and changes no gate word**; the parent re-verifies.

This file is written and committed before the lane holds any script, Lean file, capture, JSON or
twin. It is not edited after the run; corrections and statement-time decisions go to
`DEPARTURES.md`, append-only.

---

## 0. The question, frozen

The draft claims to extend `TheoryOfGravity.certified` by **discharging two pending master
hypotheses** — (N2) `SymmetriserExists` and (N3) `StationaryMember` — by composition with the
record's own modules (`QW5_J_FORM.Hred_posDef`, `QW5CarrierStationary.residual_zero` /
`inv_lt_one` / `inv_ratio`), and to add the two discharged statements as conjuncts C26/C27.

Frozen question: **is `MasterGravityCertV2.lean` a certificate — does it build from source, audit at
exactly the three standard axioms, discharge both premises genuinely (not circular, not `True`, not
binder-laundered), and genuinely reduce the premise list?**

## 1. The word, frozen (exactly as the task states it)

- **V2 CERTIFIED** — only if ALL of: (i) the from-source build of the V2 module exits 0;
  (ii) every `#print axioms` report (`certifiedV2`, the 25 conjuncts, C26, C27 and both discharge
  lemmas) is exactly `[propext, Classical.choice, Quot.sound]` with non-standard 0 and 0 `sorry`;
  (iii) both discharges are genuine — not circular, not `True`, not binder-laundered;
  (iv) the premise count genuinely drops.
- **PARTIAL** — if it builds but a discharge carries an unproven binder, or the premise count does
  not drop, or a discharge is vacuous relative to the record.
- **FAIL** — otherwise (including: it does not build).

The word is about the DRAFT as pinned. A repaired copy, if this lane builds one, is a **control**,
never a substitute: a repair changes no word on the draft and is reported separately.

## 2. Check (a) — axioms, frozen

`#print axioms` is run, in a separate audit module on the same `LEAN_PATH`, for:
`TheoryOfGravity.certifiedV2`; the 25 conjunct theorems of `certified` (C1–C25, the QW6 register
verbatim); `TheoryOfGravity.symmetriser_exists_of_pos` and `TheoryOfGravity.symmetriser_exists`
(C26 vehicle); `TheoryOfGravity.stationaryMember_of_balance` (C27 vehicle); and
`TheoryOfGravity.certified` itself.

PASS iff every line is exactly `depends on axioms: [propext, Classical.choice, Quot.sound]`; any
`sorryAx` or any other name is a FAIL of this check and is printed. The check is `grep -cE 'error|sorryAx'`
on the unfiltered output as well — never a `grep -v` exclusion.

## 3. Check (b) — the SymmetriserExists discharge, frozen

Two separate facts, each printed:

1. **What is proved.** `#check TheoryOfGravity.symmetriser_exists` and
   `#check TheoryOfGravity.symmetriser_exists_of_pos`, verbatim. The discharge is **UNCONDITIONAL**
   iff the closed term `symmetriser_exists` carries no positivity binder (i.e. it is an instantiated
   application, not a function awaiting `0 < k1`, `0 < k2`). It **carries positivity binders** iff
   the audited conclusion is conditional on `0 < k1`, `0 < k2`.
2. **Whether the record's magnitudes are in the proof.** The record's magnitudes are
   `k1 = 2a + e eta^2/(H_l Q0^2)` and `k2 = sigma_E/(8K)` (QW5_J_FORM L3). The lane scans the
   comment-stripped source of the draft for every one of these symbols and for the numeric pair it
   instantiates. The discharge is **about the record** iff the record's magnitudes occur in the
   proof term / instantiation; it is **vacuous** iff the instantiation is at arbitrary rationals
   (in particular `1, 1`) and the record's expressions appear nowhere but a docstring.
3. **Whether the numeric positivity is data or assumption.** The lane reads `QW5CS_RES.out` and
   reports whether it contains `k1`, `k2` or any positivity of them at all, printing the actual
   residual numbers it does contain (thresholds and worst values). A docstring claim that
   `QW5CS_RES.out` carries the magnitudes' positivity is **unsupported** unless the capture holds
   those quantities. No number is invented: the lane quotes the capture's own lines.

The premise `SymmetriserExists` is existential (`∃ k1 k2 H, ...`); a witness at `k1 = k2 = 1`,
`H = I` proves it. The lane records whether the draft's own docstring claims a non-identity `H`
while the proof instantiates the identity — a **documentation/content mismatch** to be reported by
name, not smoothed over.

## 4. Check (c) — the StationaryMember reduction, frozen

1. **Identity 1 and 2.** The reduction must derive identity 1 from `residual_zero` (with the
   record's `B = (2C'/u - C'')/eta^2`) and identity 2 from `inv_lt_one`, unconditionally on the
   charge once `u ≠ 0`, `eta ≠ 0`. PASS iff both appear as the record's own theorems, not as
   restatements or assumptions.
2. **Identity 3 is exactly the balance.** The lane proves, in Lean on the same `LEAN_PATH`, the
   two-direction equivalence between the draft's pointwise `MemberBalance` and identity 3 of
   `TheoryOfGravity.StationaryMember` with `Qm := MemberCharge Cm eta` (using the record's
   `inv_ratio` and `inv_den`). "Leaves exactly MemberBalance" PASSES only if the converse holds as
   well; leaving a strictly stronger equation is a FAIL of this check.
3. **Not `True`, not a tautology.** `MemberBalance` is a `def : Prop`; the lane proves a
   **counterexample** (`¬ MemberBalance` for an explicit carrier) so that the equation is shown to
   have content. PASS iff the counterexample compiles.
4. **Consumed by the record's data?** The lane tests the draft's claim that "the record's numeric
   member satisfies the residual identities ... so the balance equation is a finite data-side
   check" against the record's own numbers: `QW5CS_RES.out` and the member's own coefficients in
   `QW5_CARRIER_STATIONARY_results.json` (`cells['c|canonical'].c`). The lane evaluates
   `B(u) - (1 + C(u) + u^2 B/(u^2+|B|))` on that member's own inner carrier at a frozen grid
   `u = 0.5, 1, 2, 5, 10, 15, 20, 22`, with `eta` from the same cell, in exact-float arithmetic.
   PASS iff the residual is at the capture's own gate scale (≤ 1e-9 relative); a residual at
   O(1) is a FAIL of the data-side claim and is printed. This is a **deficit check**: it can only
   downgrade the draft's claim, never upgrade it.
5. **Which capture checks which identity.** The lane prints, from `QW5CS_RES.out`, what S2/S3a/S7
   actually measure, and states whether identity 1, identity 2 or identity 3 is the object of any
   of them. A capture that checks identity 1 is not evidence for identity 3.

## 5. Check (d) — the 25 original conjuncts, frozen

The 25 conjuncts may not be dropped, weakened or restated. Because `certifiedV2`'s first conjunct
is the **application of `TheoryOfGravity.certified`** rather than a copy, the lane verifies:

1. the imported `MasterGravityCert.lean` has the same SHA-256 as the QW6_MASTER_CERT file of record
   (byte-identical, so C1–C25 cannot drift);
2. the `#check`-printed type of `certifiedV2` is `certified-conclusion ∧ SymmetriserExists ∧
   StationaryMember ...`, and the `certified`-conclusion portion is **textually identical** to the
   `#check`-printed conclusion of `certified` captured by QW6 (the lane re-captures both on the same
   path and diffs them in Python, normalising the pretty-printer's indentation only);
3. a Lean term `.1`-projection of `certifiedV2`'s conclusion into the `certified` type compiles
   (defeq check);
4. the conjunct count at the top level of `certifiedV2` is exactly **27** = 25 + C26 + C27, counted
   from the printed type, not from the source text.

Any difference is a FAIL of this check and is printed with its location.

## 6. Check (e) — the signature and the premise count, frozen

The lane prints the verbatim `#check TheoryOfGravity.certifiedV2` and `#check
TheoryOfGravity.certified`, and counts premises under the QW6 convention (its results JSON):
**3 fitted parameters** (`Lam kappa share`) + **the propositional binders** (named `h...` and any
anonymous `Prop` binder) = the premise count. The baseline is QW6's `3 + 6 = 9`
(`hLam, hkappa, hshare, hC1Slice, hSymmetriser, hStationary`).

Frozen test: the premise list must go from **9 to 7** — i.e. drop exactly `hSymmetriser` and
`hStationary` and add nothing. PASS iff (i) neither `hSymmetriser` nor `hStationary` occurs in the
elaborated signature, and (ii) the total is 7. Any new premise (`he`, `hu1`, `hC1`, `hC2`, `hbal`,
`hQm`, ...) is counted and named; the exact before/after lists are printed. A premise count that
rises, or stays, is a FAIL of this check.

## 7. Twins, frozen (each must be caught on CONTENT)

- **T1** — the symmetriser proof body replaced by a **new axiom**. The twin may compile (Lean
  admits `axiom`); it is caught iff the lane's non-standard-axiom audit rejects the twin's
  `#print axioms` line (a name outside the three-standard set), and the twin file contains no
  `sorry`. PASS iff the audit line for the twin's `certifiedV2` (or its symmetriser lemma) lists
  the new axiom and the harness returns "REJECTED".
- **T2** — `MemberBalance` replaced by `True` in the reduction. The reduction must then fail on
  content: the twin's `stationaryMember_of_balance` cannot prove identity 3 and the file must exit
  nonzero with the error inside the twin file. PASS iff exit ≠ 0 and the error is the twin's own
  proof failing, not an import error.
- **T3** — one conjunct deleted from the V2 conjunction. The conjunct-count/content check must
  reject it: the type no longer matches the 27-conjunct register (or the proof no longer
  elaborates). PASS iff the harness reports a count/content rejection (exit ≠ 0 or a count of 26).
- Each twin is paired with a **control** (the twin with the mutation undone) that must compile.

## 8. Controls, frozen

- **C0 — QW6 rebuilt.** `MasterGravityCert.lean` compiled from source on the same one `LEAN_PATH`;
  its `#check` must reproduce the **6 propositional premises + 3 fitted parameters = 9**, and its
  axiom audit must reproduce the 25-conjunct + master lines at the three standard axioms.
- **C1 — the V2 closure from source.** Every module of the V2 import closure compiled from its own
  source in one outside-repo output folder, one `LEAN_PATH`, `lake` build folder of the record
  removed from it, one lean process at a time, `nice -n 10`, no olean copied in. PASS iff every
  module exits 0 with `errors 0 sorry-warnings 0`, the V2 module exits 0 with **0 sorry and
  0 warnings**, and the audit module exits 0.
- **C2 — the repaired copy.** A copy of the draft with the **minimum** structural repair needed to
  compile (the `StationaryMember` unfolding/splitting and nothing else) is built as a control. It
  is labelled `MasterGravityCertV2_repaired.lean`, is **not** the draft, and no claim about the
  draft is read off it. Its purpose: to test whether the draft's content is salvageable and to
  measure the real premise count on a compiling term.
- Wall clock and peak child RSS are reported for the run of record.

## 9. Records and honesty, frozen

- No network. No fabricated number: every number printed is read from a run of this lane or from a
  named capture, with its path.
- Never delete files. No `git add -A`, no `git add .`; pathspec-only commits; the commit is verified
  to contain only this lane's files.
- The draft's own shipped capture (`qw7bv2_build.out`, `QW7B_GLM_CERT_V2_results.json`) is **input
  material, not evidence**: it is quoted only as the draft's self-report and is re-derived in this
  lane. Its `ok: false`, `exit 1` and `sorryAx` lines are checked against this lane's own build, not
  trusted.
- Every `.md`, `.py` and `.out` of this lane ends with the exact line:
  `qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.`
- The lane adopts nothing and changes no gate word; the parent re-verifies.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
