# QW7_CERT_V2_AUDIT — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT`, qwen_4_push wave 2026-12-12.
Criteria frozen and committed alone first (`FROZEN_CRITERIA.md`, `ded1c527b1`), not edited after the run.

## Word: PARTIAL — for the current draft (`5a665b3c`, 20735 bytes, 23:24); FAIL — for the audit object of record (`9191407a`, 10040 bytes, 23:15)

The draft **moved twice while this lane ran** (9503 bytes at 23:12 → 10040 at 23:15 → 20735 at
23:24). Both earlier states fail to build; the last one builds and audits clean but does **not**
genuinely discharge both premises and does **not** reduce the premise list:

| | pinned audit object `9191407a` (23:15) | current draft `5a665b3c` (23:24) |
|---|---|---|
| build | **exit 1, 7 errors, no olean** | exit 0, 0 errors |
| axioms | `certifiedV2` and `stationaryMember_of_balance` carry **`sorryAx`** | 30-line audit, **30/30 standard** |
| (D1) symmetriser | vacuous: `k1 = k2 = 1`, `H = I`; record magnitudes absent | same proof, same witnesses |
| (D2) stationary | reduction exists but **not used** (`hStat` is a premise) | reduction **used** for C27; still leaves `hbal` + 5 more premises |
| 25 conjuncts | **0/25** in the conclusion; the conclusion puts a proof term in type position (ill-typed) | **25/25 verbatim**, a 100.00 % textual prefix of QW6's conclusion; 27 top-level conjuncts |
| premises | 9 → **14** | 9 → **13** |

On the latest artifact: the build and axiom gates pass, the two "discharges" do not, and the count
does not drop — **PARTIAL**, exactly the task's PARTIAL branch. On the artifact this lane pinned at
23:18 (before the 23:24 version existed), the build gate fails — **FAIL**. `FROZEN_CRITERIA.md`
fixes the word to the pinned object; the currency check of the later file is reported beside it and
changes no claim about the pinned one.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

---

## 1. The audit objects

| version | bytes | sha256 | state |
|---|---|---|---|
| 23:12 (superseded, not on disk) | 9503 | — | 2 errors; `certifiedV2` fed the reduction into `certified` |
| **pinned audit object** (23:15) | 10040 | `9191407acb12674e3bde35f2dda7e8a6d1ad04eb7d120a474799841323446fef` | lane copy `MasterGravityCertV2.lean`, byte-identical; **7 errors** |
| **current draft** (23:24) | 20735 | `5a665b3c3664280d312f115c1a50360d7daab4dd10397dcf63939e270f78e2b5` | lane copy `MasterGravityCertV2_at2324.lean`, byte-identical; **builds** |

The draft is GLM's (`qwen_4_push/glm_suggestions/QW7B_GLM_CERT_V2/MasterGravityCertV2.lean`); this
lane adopts neither version. The movement is recorded in `DEPARTURES.md` D1/D13, and every number
below is from a from-source compile on the same one `LEAN_PATH` (record lake off the path).

## 2. The four gates

| gate | pinned `9191407a` | current `5a665b3c` |
|---|---|---|
| (i) build exits 0 | **FAIL** (exit 1, 7 errors, no olean) | **PASS** (exit 0) |
| (ii) every axiom report exactly `[propext, Classical.choice, Quot.sound]` | **FAIL** (`sorryAx` in `certifiedV2`, `stationaryMember_of_balance`) | **PASS** (30 lines, 30 standard) |
| (iii) both discharges genuine (not circular, not `True`, not binder-laundered) | **FAIL** (D1 vacuous; D2 unused) | **FAIL** (D1 vacuous; D2 a reduction with `hbal` + 5 new premises) |
| (iv) the premise count drops | **FAIL** (9 → 14) | **FAIL** (9 → 13, not 7) |

V2 CERTIFIED requires all four; the current draft satisfies (i) and (ii) only → **PARTIAL**. The
pinned draft satisfies none → **FAIL**.

## 3. (a) The axiom audit

**Pinned draft, from source** (`qw7cva_draft_fail.out`): exit 1, 7 errors, no olean, and its own
trailing prints:

```
'TheoryOfGravity.certifiedV2' depends on axioms: [propext, sorryAx, Classical.choice, Quot.sound]
'TheoryOfGravity.symmetriser_exists' depends on axioms: [propext, Classical.choice, Quot.sound]
'TheoryOfGravity.stationaryMember_of_balance' depends on axioms: [propext, sorryAx, Classical.choice, Quot.sound]
```

The 7 errors: `103:75 unsolved goals`; `112:17 Unknown identifier residual_zero`; `117:20 Unknown
identifier inv_lt_one`; `120:10 rewrite failed`; `123:6 linarith failed`; `126:18 Unknown identifier
hbal'`; `184:4 Application type mismatch … of sort Prop but is expected to have type Prop of sort
Type in the application And ⋯`. The last is the statement: the conclusion puts
`TheoryOfGravity.certified … hStat` — a *proof term* — where `And` needs a *proposition*.

**Current draft, from source** (`qw7cva_currency.out`): exit 0, 0 errors, a **30-line axiom audit,
30/30 standard** — `certifiedV2`, `certified`, all 25 conjunct theorems,
`symmetriser_exists_of_pos`, `symmetriser_exists`, `stationaryMember_of_balance`.

**Control C0** (QW6 rebuilt from source): 26 lines (25 conjuncts + `certified`), all standard
(`qw7cva_axioms.out`). The lane's content audit (C2) adds 7 more standard lines. No `sorryAx`
anywhere in the run of record except the pinned draft's own two prints.

## 4. (b) The SymmetriserExists discharge

**Same proof in both versions.** `symmetriser_exists_of_pos (k1 k2 : ℚ) (h1 : 0 < k1) (h2 : 0 < k2)`
is generic; the closed term is `symmetriser_exists_of_pos 1 1 one_pos one_pos`. It is
**UNCONDITIONAL as used** (no binder survives) and its witnesses are `k1 = k2 = 1`,
`H = diag(1,1) = I`. This lane proves the identity structurally:
`QW7CVA.symmetriser_exists_is_unit : symmetriser_exists = symmetriser_exists_of_pos 1 1 one_pos one_pos`
by `rfl` (`qw7cva_axioms.out`).

**The record's magnitudes are not in the code.** Comment-stripped scan of the pinned draft
(`qw7cva_d1_scan.out`): `H_l` 0, `Q0` 0, `sigma_E` 0, `sE` 0, `2 * a + e` 0; `k1`/`k2` 5/5, all of
them the generic binder names of `symmetriser_exists_of_pos`. The current draft is the same: `H_l`
0, `sigma_E` 0; its single `Q0` in code is C16's unrelated binder
`(hQ0 : ∀ τ ∈ Set.Ico 0 eps, Q τ x = T τ - 1)` at line 252. The record's magnitude expressions
appear only in docstrings.

**The numeric positivity is neither data nor assumption.** `QW5CS_RES.out` holds `k1` 0 times and
`k2` 0 times; it holds member residuals (S2 `max|R4| = 1.155e-14`, th 1e-09; S3a `2.842e-14`, th
1e-08). The docstring's "deviations <= 1e-16" is not the capture's number (its worst member residual
is `1.155e-14`), and no `k1`/`k2` value exists there to be positive.

**Verdict (b).** The discharge is unconditional and **vacuous**: `SymmetriserExists` is an `∃` over
`ℚ` magnitudes, discharged at `1, 1` with `H = I`, and the record's magnitudes are not statable in
its language. The docstring's "NOT the trivial `H = I` … H is the record's own reduced symbol" is
false at the proof. This is the finding of commit `912ff6c7d7` (`QW7_SYM_PREMISE_AUDIT`), re-derived
here for the draft's own term.

## 5. (c) The StationaryMember reduction

The lane's content audit (`QW7CVA_Content.lean`, control C2; the draft's three definitions restated
verbatim and diffed by the build) proves the reduction and its boundaries:

- **Identity 1** from `QW5CarrierStationary.residual_zero`; **identity 2** from `inv_lt_one`
  (unconditional in the charge for `u ≠ 0`); **identity 3** is **exactly** `MemberBalance`: the lane
  proves both directions (`QW7CVA.stationary_pointwise`, `QW7CVA.identity3_implies_balance`), so
  "leaves exactly `MemberBalance`" is TRUE — no hidden strengthening.
- **Not `True`**: `QW7CVA.balance_not_true : ¬ MemberBalance (fun _ => 0) 1 0 1` compiles (the zero
  carrier makes the balance read `0 = 1`).
- All at exactly `[propext, Classical.choice, Quot.sound]`.

**As a discharge it is a reduction, and the equation is false on the record's member.**

1. `MemberBalance` is a premise (`hbal`), not a theorem; the current draft also needs `he`, `hu1`,
   `hC1`, `hC2`, `hQm` to reach it. Three identities became one equation **plus five premises**.
2. The record's data does not satisfy it. `QW5CS_RES.out` checks identity **1** (S2/S3a are `R4`
   residuals), and S7 reports `max|W′| = 1.489777e-03` with the gate "the member is **NOT**
   stationary under a variation of Q" — identity 3's negation. Evaluated on the member's own
   coefficients (`cells['c|canonical'].c`; `qw7cva_balance_check.out`): the balance residual
   `B − (1+C+u²p)` is `−1.00` at `u = 0.5`, `−9.94` at `u = 10`, `−34.68` at `u = 22`; identity 3's
   `(LHS−RHS)/RHS ≈ −0.99` (LHS ≈ −RHS). All six member cells: max |residual| 29.2–35.0. The
   member's charge *is* the carrier-first inversion (`MemberCharge = 35.105378 = Q_um` at `u_m`), so
   this is the record's own construction — what fails is the balance equation.
3. The docstring's "the record's numeric member satisfies the residual identities at <= 1e-16 …
   so the balance equation is a finite data-side check" is therefore false: the capture checks
   identity 1, and identity 3 is wrong by ~99 % on the member's own carrier.

In the **pinned** draft the reduction is not even used: `certifiedV2` takes
`(hStat : StationaryMember Qm Cm eta u1 u2)` and passes it to `certified`. In the **current** draft
it is used for C27 — a real improvement — but it is still a reduction, not a discharge.

**Verdict (c).** Genuine algebra, honest reduction, no discharge: it leaves one equation the
record's member violates, and the draft's own claim that the data carries it is contradicted by the
data.

## 6. (d) The 25 original conjuncts

- The imported `MasterGravityCert.lean` is QW6's file of record, sha256
  `548773ee50601678b66c618a715d7ef1c95fa674475a065197657743cc123541` (byte-identical, checked in
  `qw7cva_anchors.out`); control C0 reproduces its 25 conjuncts and its 9 premises.
- **Current draft:** the 25-conjunct block is a **100.00 % verbatim prefix** of QW6's `certified`
  conclusion (7395 of 7395 normalised characters), diverging only where C26 begins
  (`qw7cva_currency.out`); the printed type has exactly **27** top-level conjuncts (25 + C26 + C27).
  Nothing dropped, weakened or restated. **PASS.**
- **Pinned draft:** 0 of the 25 conjunct type-strings occur in its V2 conclusion; the conclusion puts
  the proof term `certified …` where a proposition is required, so it is ill-typed and the 25
  conjuncts are not in the statement at all (`qw7cva_build.out`, check (d)). **FAIL** — not by a
  silent weakening but by the statement being unformable that way.

The pinned version's design claim ("`certified` is cited, never copied, so the two masters cannot
drift") is not expressible in Lean as written; the current version takes the copy route and this
lane's diff shows the copy is verbatim, so drift is detectable even though no longer impossible.

## 7. (e) The signature and the premise count

**Before** — `TheoryOfGravity.certified` (QW6; control C0 reproduces 9):

```
(Lam kappa share : ℝ)                                     -- 3 fitted parameters
(hLam : 0 < Lam) (hkappa : kappa = 1/2) (hshare : share = 5.41)            -- 3
{Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ}                            -- data binders, not premises
(hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)                     -- 1
(hSymmetriser : SymmetriserExists) (hStationary : StationaryMember Qm Cm eta u1 u2)  -- 2
```

**After — current draft** (`qw7cva_currency.out`, verbatim printed signature):

```
(Lam kappa share : ℝ)                                     -- 3 fitted parameters
(hLam : 0 < Lam) (hkappa : kappa = 1/2) (hshare : share = 5.41)            -- 3
{Qm Cm : ℝ → ℝ} {eta u1 u2 : ℝ}                            -- data binders, not premises
(he : eta ≠ 0) (hu1 : 0 < u1)                                              -- 2  NEW
(hC1 : Differentiable ℝ Cm) (hC2 : Differentiable ℝ (deriv Cm))             -- 2  NEW
(hbal : MemberBalance Cm eta u1 u2)                                        -- 1  NEW
(hQm : Qm = MemberCharge Cm eta)                                           -- 1  NEW
(hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2)                     -- 1
```

**13 premises** = 3 fitted parameters + 10 propositions. Dropped: `hSymmetriser`, `hStationary`
(both genuinely gone — the reduction is used for C27). Added: `he`, `hu1`, `hC1`, `hC2`, `hbal`,
`hQm` (6). 9 → **13**.

**After — pinned draft:** 3 + 11 = **14**, because it additionally carries
`(hStat : StationaryMember Qm Cm eta u1 u2)` and never uses the reduction. Dropped by content:
`hSymmetriser` only; six premises added; 9 → **14**.

So the answer to (e): the current draft drops **both** names, but only by **buying the reduction
with six new premises**; the pinned draft drops neither effectively (N3 renamed to `hStat`). Neither
reaches the expected **7**. A reduction to one equation cannot: at minimum `hbal` and the member's
regularity enter, so 9 − 2 + (≥1) is the floor, and with the regularity the reduction actually needs
it is 12–13.

## 8. Twins and controls

`qw7cva_twins.out`:

| twin | mutation | outcome | verdict |
|---|---|---|---|
| T1 | new `axiom cheat_symmetriser : SymmetriserExists` in place of the proof | exit 0; axioms `[propext, Classical.choice, cheat_symmetriser, Quot.sound]` | **REJECTED by the non-standard-axiom audit** |
| T2 | `MemberBalance := True`, identity 3 demanded from it | exit 1, error inside the twin (`hbal v hv : True`, not the balance) | **REJECTED on content** |
| T3 | one conjunct deleted from the 3-fold pointwise statement | exit 0, printed top-level conjuncts **2** (register 3) | **REJECTED by the conjunct-count check** |
| control T1 / T2 / T3 | the real proof / hypothesis / full 3-fold statement | exit 0, standard axioms, 3 conjuncts | compile |

3/3 twins rejected on content, 3/3 controls compile (frozen criteria §7).

## 9. The build

- **151 modules of the V2 import closure, every one compiled from its own source** in one
  outside-repo output folder; **no olean copied in**. All exit 0, `errors 0 sorry-warnings 0`
  (`qw7cva_build.out`, one line per module). **0 sorry-warnings in all 154 compiled modules.**
  Pre-existing linter warnings live in the record modules: 49 modules carry 258 warnings in total
  (max 24, `QW4EC_Form`), unchanged by this lane; the audit objects — the current draft, the
  content audit and QW6's master — compile with **0 warnings**. The pinned draft has 0 warnings
  and 7 errors.
- One `LEAN_PATH` = `<out>:<Mathlib + deps>`; the record's `fable_independent_2026/lean_2026/.lake/build`
  removed; one lean process at a time, `nice -n 10`, `LEAN_NUM_THREADS=2`.
- Control C0 `MasterGravityCert` exit 0, 0 errors, 0 sorry, 0 warnings; 9 premises and 26 axiom
  lines reproduced. Control C2 `QW7CVA_Content` exit 0, 0 errors, 0 sorry, **0 warnings**; audit
  module exit 0 (33 lines).
- Pinned draft: exit 1, **7 errors**, 4.3 s, no olean. Current draft (currency check, same path):
  exit 0, 0 errors, 19.0 s, 30 axiom lines all standard.
- Toolchain Lean `4.34.0-rc2` (`6a10ac8c22beadecabdbb0919c2b50214762f91d`), Mathlib `85e3a25e006c`.
- **Wall clock 732.7 s; peak child RSS 6221.6 MiB** (run of record).

## 10. What would be needed for CERTIFIED

1. Keep the current draft's statement (the 27-conjunct form is right) — the pinned version's
   proof-term-in-type-position is unfixable without it.
2. Make (D1) non-vacuous or stop claiming record content: `SymmetriserExists` is an existential over
   `ℚ`; the record's magnitudes cannot be stated in it. Either restate the premise over the record's
   real magnitudes and prove their positivity (QW5CS_RES.out carries no such number, so this needs
   real analysis, not a data read), or report (D1) as "the premise was empty".
3. Do not call the balance a data-side check: on the record's member the residual is O(1)–O(35), and
   S7 reports the member is not stationary under a Q variation. Prove `MemberBalance` for a member
   that satisfies it, or carry it as a named premise and count it.
4. Count honestly: 9 → 13 for the current draft; a 9 → 7 drop is unreachable while the reduction's
   equation and regularity are premises.

## 11. Scope

This lane audits a build, an axiom set, two implication chains, a statement's well-formedness and a
premise count. It certifies no physics, no data fit, no gate word. kappa = 1/2, the share 5.41 and
L* are FITTED; footings are never pooled; the lane adopts nothing and changes no gate word; the
parent re-verifies.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
