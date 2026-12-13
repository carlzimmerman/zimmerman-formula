# DEPARTURES — QW10_G15_SIGMA

Every departure from the frozen text, the prompt's framing, or the record's own presentation is listed
here with its effect on the word. **The word is `FLOOR-IRREDUCIBLE` and none of D1–D10 changes it.**

## D1 — the lane audits the committed budget; it does not re-fit the catalogue

`FROZEN_CRITERIA.md` §1 freezes the audit as an audit of the **committed** ladder object
(`sigma_sys_dr4.json`) and the **registered** fit (`pipeline_dr4.log`), not as a fresh pipeline run.
The reason is stated in the criteria: the task is the arithmetic of the systematic budget. QW9
(`1d81ca21df`) and QW6 (`ed1670c1bf`) reproduce the registered fit on the stored catalogue to
`0.00e+00`, and this lane's C3 reproduces the filed label through the record's own scorer to `0.0`.
Consequence: this lane cannot detect a defect in the pipeline or the catalogue; it can only detect a
defect in the budget's construction and arithmetic.

## D2 — a stronger exact consequence is printed beside the frozen tests (post-hoc, no word change)

The frozen tests A1–A9 do not include the **lone-law-first interval**. While running A9 the lane
observed that `LAW_FIRST_EXCLUDED` requires `(gamma_hat − 1)/3 < sigma_b <= (A − gamma_hat)/3`, an
interval that is **empty** at both filed central values because both lie above `(A + 1)/2`
(`1.0807 / 1.09585`). This is an exact algebraic consequence of the frozen row semantics, not a new
criterion. It is printed under A9b in `qw10_audit.out` and in `REPORT.md` §1 and §4 as a **beside**
result. It does **not** change the word: the word was already `FLOOR-IRREDUCIBLE` under A5/A6 alone.
It is disclosed here because it is the strongest statement in the report and a reader should know it
was not pre-registered as a test.

## D3 — the prompt's premise is not the record's mechanism at today's numbers

The dispatch frames `sigma_sys(b) >= 0.020` as the floor that makes the PASS branch unreachable at any
`N`. The committed object shows `(b) = 0.04124999999999912 / 0.02999999999999936` — both **above**
`0.020` — and removing the `max(0.020, ·)` changes `(b)` by **`0.0`** on both footings (A3, twin T2).
The active term is the `R_chance < 0.001` rung (`0.0825 / 0.0600` full, halved into `(b)`), not the
floor. The floor becomes active only if that rung is halved or removed (S1/S2). The prompt's arithmetic
target is unchanged and is still missed; the word is unchanged. Reported because the record's own
file `sigma_sys_dr4.json` contains the fields that show it (`b`, `spread`, `shifts`).

## D4 — the ladder is master-MC-dependent at the 0.0025 grid step; not repaired

Three committed or sibling numbers disagree at the sub-percent level and are disclosed:

- `V1` `R_chance < 0.001`: `1.222499999999993` canonical in the filed 1e6-master ladder
  (`sigma_sys_dr4.json`) versus `1.2175` from QW6's 3e6-master re-fit; that `0.005` is what makes
  QW6's canonical spread `0.0800` and `(b) = 0.0400` against the filed `0.0825` and `0.04125`.
- `V2` sep 3–20 kAU: `1.1674999999999942` canonical filed versus `1.1850` in the 3e6-master pipeline
  fit (`Δ = 0.0175`, QW6 `A8b`); alt `1.1849999999999938` filed versus `1.1900` in QW6's re-fit.
- The alt base `sigma_fit` is `0.046249999999999014` in the ladder object (1e6 master, its own RNG
  order) and `0.0487` in the registered pipeline (3e6 master); the label uses the latter.
- `O12r.out`'s alt `V1` line is `0.0562` versus `0.0575` in the filed object; the difference is the
  bootstrap RNG order when the stage-a `V6` rung is inserted. The filed object, not `O12r`, is used.

The audit uses the **filed** object throughout. None of these differences moves the word: `0.0400` and
`0.04125` are both above `0.020` and `5.02×/5.18×` above the canonical target.

## D5 — the floor's `0.015 + 0.005 = 0.020` reading

`PREREGISTRATION_DR4.md` §1.5 names `±0.015` (eccentricity-model mismatch) and `≤0.005`
(a0-footing spread) under a `0.02` allowance; it does not say "sum". The two named numbers sum to
`0.020` exactly, which is consistent with an additive allowance; as independent errors in quadrature
they give `0.015811388300841896`. Both readings are printed (A6); both are above the PASS targets.
The lane does **not** claim the record intended either combination; it claims only that neither
reaches `0.007966667 / 0.0114`.

## D6 — the `0.005` a0-footing term is read as a between-footing spread

`REPORT.md` §3.3 treats `a0-footing spread ≤ 0.005` as the difference between the two footings'
predictions. Because the standing rule is that footings are never pooled, the lane argues this term is
not an uncertainty of either footing's own measurement and strikes it as the one legitimate accounting
correction (floor `0.020 → 0.015`). If the owner intends `0.005` as a per-footing a0 uncertainty
instead, the strike is not legitimate and the floor stays `0.020`. **The word is identical either
way**: `0.015` and `0.020` are both above `t_c` and `t_a`, and neither is active today (`(b) > 0.020`).

## D7 — the alt `(e)` label is printed as information only

The record's own filed `(e)` jackknife (`0.013817913720360397` alt) puts the alt cell at
`sigma_b = 0.05062237390308088`, `z_N = 3.111`, which is `SCREENED_EXCLUDED` — the FAIL branch.
`(b)` is the primary definition per A3 and the filed label is `UNDECIDED`; this lane prints the `(e)`
label in A7/§3.5 as information only, issues no gate word, and adopts no definition. It is recorded
because it shows that reducing `sigma_sys` moves G15 toward FAILS, not PASSES, and because QW9's
"one live edge" on alt is crossed by the record's own `(e)`.

## D8 — scratch and the scorer cross-check

`qw10_audit.py controls` writes the scorer's `--json-out` to `_scratch/qw10_scorer.json` (untracked,
not committed). `_scratch/qw10.index` holds the private `GIT_INDEX_FILE` used for the two pathspec
commits. Neither is a deliverable and neither enters a number.

## D9 — commit attribution

The two commits are pathspec-only through a private index: `FROZEN_CRITERIA.md` alone as
`0175e8b9d5`; the result commit carries only the lane's own files. `git diff --cached --name-status`
was printed before each commit and listed only these files. The repository is shared with concurrent
sessions; if a sibling commit sweeps a lane file, the sweep is disclosed in the result commit and the
content is verified byte-identical in the worktree first, as the wave board requires.

## D10 — the word's sense: irreducibility *to the PASS target*, not immobility

The frozen word rule (`FROZEN_CRITERIA.md` §5) defines `FLOOR-IRREDUCIBLE` as "no correction admitted
by A5/A6 brings `sigma_sys(b)` to or below the PASS target on either footing". The audit finds partial
reductions (the nested de-noise removes `7.08 % / 17.79 %` of `(b)`; the cross-footing `0.005` is
strikable) but none reaches the target `0.007966667 / 0.0114`. So the word means **the floor cannot be
brought below the PASS requirement**, not that the budget is immovable. If the parent reads
"reducible" as "any component may move at all", the honest answer is "partially reducible, to
`0.0383 / 0.0247` (admissible) or `0.0168 / 0.0150` (maximal conceivable), still above the target";
that reading is printed in full in `REPORT.md` §1 and §3.2, and the grade stays `UNDECIDED` in every
case (`z_A <= 0.671`, never 3).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
