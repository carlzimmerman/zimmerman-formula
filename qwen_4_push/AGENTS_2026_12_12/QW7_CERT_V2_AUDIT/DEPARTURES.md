# QW7_CERT_V2_AUDIT — DEPARTURES (append-only; corrections and statement-time decisions)

Lane `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT`, qwen_4_push wave 2026-12-12.
`FROZEN_CRITERIA.md` was committed alone first (`ded1c527b1`) and is not edited after the run.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

---

**D1 — the draft is a moving target; the audit is pinned to one hash.** The file read at 23:12 was
9503 bytes (`intro u hu` then `refine ⟨?_, hcap, ?_⟩`; `certifiedV2` feeding
`stationaryMember_of_balance` into `certified`). The file at 23:15 — the one copied into this lane
and audited — is 10040 bytes (`stationaryMember_pointwise` + `And.intro` projections;
`certifiedV2` taking `hStat : StationaryMember ...` as a premise). It moved a third time at 23:24
(20735 bytes, D13). The 9503- and 10040-byte versions both fail to build (2 errors in the first,
7 in the second). The audit object is the 10040-byte file, sha256
`9191407acb…446fef`; the lane's copy is byte-identical (`cmp` clean). No claim in this lane is read
off the earlier version; it is named only so the supersession is not silent.

**D2 — `MasterGravityCertV2_repaired.lean` is a PROBE, not a control, and it is not in the build.**
It was produced to test whether the draft's content is salvageable. It does build the (D2)
reduction, but it does **not** build `certifiedV2`: the draft's V2 conclusion writes the *proof
term* `TheoryOfGravity.certified Lam … hStat` where a *proposition* is required (`A ∧ B` needs `A`
to be a Prop; a proof of a Prop is not one). That is a statement-level error no proof repair can
fix — the 25-conjunct type would have to be restated (a copy or a `def`). The probe is kept for the
record with its header corrected to say so; the lane's control C2 is `QW7CVA_Content.lean`.

**D3 — control C2 restates the draft's three definitions, because the draft cannot be imported.**
`Bsym`, `MemberCharge`, `MemberBalance` are copied into `QW7CVA_Content.lean` **verbatim**; the build
script extracts the same three definitions from the draft and diffs them byte-for-byte. This is the
only way to prove the content of a module that does not compile; the restatement is a control, not
an adoption, and it changes no statement of the draft.

**D4 — the closure is compiled entirely from source; no olean is copied in.** This is stronger than
QW6_MASTER_CERT's run of record (D4 there copies fresh oleans with mtime provenance). The lane pays
the wall clock for it; `qw7cva_build.out` records every module's exit, time, errors and
sorry-warnings. Record-module linter warnings are counted and printed but do not fail the closure
(the 0-warning requirement is applied to the audit objects: the V2 module, the content audit and
QW6's master).

**D5 — the (e) test fails before the arithmetic.** `certifiedV2` as received does **not** drop
`StationaryMember`: it takes `(hStat : StationaryMember Qm Cm eta u1 u2)` and hands it to
`certified`. So the premise list cannot go 9 → 7; it goes 9 → 14 (11 propositions + 3 fitted
parameters). The exact list is in `REPORT.md` §6 and in the results JSON. `hSymmetriser` is the one
premise genuinely removed.

**D6 — the (d) test fails on the statement, not on a dropped conjunct.** No conjunct of C1–C25 is
dropped, weakened or restated in QW6's file (its SHA-256 is checked). But the draft's V2 conclusion
does not contain the 25 conjunct *types* at all: it contains the application `certified …` (a proof
term) as the first member of a conjunction, which Lean rejects (`Application type mismatch … of
sort Prop but is expected to have type Prop of sort Type in the application And ⋯`). 0 of the 25
conjunct type-strings occur in the V2 conclusion; the "cited, never copied, so the two masters
cannot drift" design is not expressible in Lean as written.

**D7 — the draft's "`QW5CS_RES.out`, deviations <= 1e-16" claim is not what the capture says.**
`QW5CS_RES.out` S2 reads `max|R4| = 1.155e-14` (threshold 1e-09); S3(a) `2.842e-14` (threshold
1e-08). The smallest residuals in the capture are ~1e-16 (force-law slots), not the member
residuals. The number is quoted from the capture in `REPORT.md` §4; nothing is fabricated either
way.

**D8 — `QW5CS_RES.out` holds no `k1`, `k2`.** The draft's (D1) docstring says the record's
magnitudes "enter only through their positivity, which is the member's numeric fact
(`QW5CS_RES.out`)". The capture contains no reduced magnitude and no positivity of one; its S1–S8
gates are member residuals, shape coefficients and boundary slots. The magnitudes
`2a + e eta^2/(H_l Q0^2)` and `sigma_E/(8K)` occur in the draft only in docstrings, not in any
definition, binder or proof term (comment-stripped scan in `REPORT.md` §3).

**D9 — the balance test against the record's member is a diagnostic, not a gate.** It evaluates
`B(u) - (1 + C(u) + u^2 B/(u^2+|B|))` on the member's own inner carrier coefficients
(`cells['c|canonical'].c`, eight coefficients) at `u = 0.5, 1, 2, 5, 10, 15, 20, 22` with the same
cell's `eta`. It is reported because the draft claims the balance is a data-side check; it is not
used to grade the Lean, and it adopts nothing. Its numbers are in `REPORT.md` §4 and in
`qw7cva_balance_check.out`.

**D10 — twin T3 is rejected by the conjunct-count check, not by a compile error.** The mutation
compiles (a legitimate weakening: identities 1 and 3 without the cap) and prints a 2-member
conjunction where the register has 3; the harness's count rejects it, and the control prints 3.
T1 is likewise rejected by the axiom audit rather than by a compile error, exactly as
`FROZEN_CRITERIA.md` §7 froze. T2 is rejected by a compile error on content.

**D11 — `certifiedV2`'s own axiom print, from the draft's compile, is `[propext, sorryAx,
Classical.choice, Quot.sound]`.** It is not this lane's opinion: the line is in the draft's own
shipped capture and is reproduced from source in `qw7cva_draft_fail.out`. `sorryAx` is Lean's
error-recovery closing a failed proof; it is a non-standard axiom under the house gate.

**D12 — no absolute repo path in any committed output.** Captures are sanitised (`REPO/` stripped,
`<out>` and `<home>` substituted). The scratch output folder of the run is outside the repository.

**D13 — the draft moved a THIRD time, after the audit object was pinned.** At 23:24 (while this lane
was compiling the closure) the working-tree draft became 20735 bytes, sha256
`5a665b3c3664280d312f115c1a50360d7daab4dd10397dcf63939e270f78e2b5`. It is a materially different
file: it restates the 25 conjuncts in its own statement and drops `hStat`, feeding
`stationaryMember_of_balance` into `certified`. This lane copied it byte-identically
(`MasterGravityCertV2_at2324.lean`) and audited it as a **currency check** (`currency_check.py`,
`qw7cva_currency.out`), not as a replacement for the audit object of record: it builds (exit 0,
0 errors), its 30-line axiom audit is 30/30 standard, its 25-conjunct block is a 100.00 % verbatim
prefix of QW6's conclusion, its printed type has 27 top-level conjuncts, and its premise count is
13. It adopts nothing and changes no claim about the pinned file.

**D14 — the word is split between the two artifacts, and that is the honest reading.** On the pinned
audit object (`9191407a`, the file at the moment the lane began) the build gate fails: **FAIL**. On
the current draft (`5a665b3c`) the build and axiom gates pass but (D1) is still vacuous and the
premise count still rises (9 → 13): **PARTIAL**, which is the task's own PARTIAL branch. The frozen
criteria fix the word to the pinned object; the report leads with both so neither is hidden. No
later edit of the draft can change the pinned object's captured result without an append-only
correction here.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
