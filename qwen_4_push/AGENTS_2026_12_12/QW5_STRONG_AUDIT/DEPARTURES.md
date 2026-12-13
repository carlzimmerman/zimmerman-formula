# QW5_STRONG_AUDIT — DEPARTURES

Each departure is a statement about the record, the dispatch or this lane's own procedure.
None changes a gate word; none adopts anything.

## D1 — the frozen blurb rule is read as "no affirmative occurrence"

`FROZEN_CRITERIA.md` §4 V6 said the blurb sentence must occur "nowhere in the record outside
this lane's own files". The exact phrase does not occur; the shorter phrase "predicts the
nuclear strong force" occurs once, in a **denial**:
`qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md:85` — "Any public claim that the
framework 'predicts the nuclear strong force' is unsupported." The checker therefore
classifies line-level hits as affirmative or denial and requires zero affirmative hits. This
is an interpretation of the frozen rule, not a change to the frozen file or to the verdict.

## D2 — the dispatch's M√Λ = −4.87 is not the record's number

The lane brief quoted "a horizon at R* = √(8π) needs M√Λ = −4.87 (negative mass)". The
stored k05 output and the record's own HC011 give:

- `kappa_closure/k05_is_32pi_special.out:48` — "M(R*) sqrt(Lambda) = -18.493";
- `horizon_cluster_2026_11_05/records/HC011_MATH_ANSWER.md:39` — "requires μ=-18.49285".

The rerun gives **−18.492851652998887** (`k05_repro_results.json`,
`strong_audit_results.json`). The audit uses the record's number; −4.87 is flagged as a
dispatch error and is not printed as a result. The qualitative conclusion (negative mass)
is unchanged.

## D3 — six `fine_structure_puzzle` sources are untracked in the worktree

The dispatch named `fine_structure_puzzle/atomic_bridge/scalar_bridge/` as a read-only
source. At audit time these files are **not in HEAD** (`git cat-file -e HEAD:<path>` fails;
`git status` shows `??`). Six are pinned in the claim table:

- `fine_structure_puzzle/README.md`
- `fine_structure_puzzle/STATUS.md`
- `fine_structure_puzzle/atomic_bridge/scalar_bridge/REPORT.md`
- `fine_structure_puzzle/atomic_bridge/scalar_bridge/contract.json`
- `fine_structure_puzzle/atomic_bridge/qcd_mass/REPORT.md`
- `fine_structure_puzzle/qcd_prediction/REPORT.md`

Two more were read as context and are also untracked:
`fine_structure_puzzle/qcd_physical_matching/vacuum_response/REPORT.md` and
`fine_structure_puzzle/qcd_sea_curvature/coordinator/LATEST_QCD_DE_CHECK.md`.

The six pinned rows (S14–S17, S27–S29) are **CANDIDATE-WITH-NON-CLAIMS** with the scope
"worktree-only source (not in HEAD)", pinned by content only. `SOURCES.md` gives each sha256.
The checker's V6f enforces the declaration. No framework claim rests on them. If the owner
wants them in the record, they need a commit; until then they are not record claims, and the
strong-force sentence does not become supported by them.

## D4 — `FINAL_CLOSURE` says "32 pi^2 instanton/Euler"; 32π² is Euler, 8π² is the instanton action

`qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md:81-84` reads "The 32 pi^2
instanton/Euler reading is closed (k05)". Strictly:

- 32π² = 64π²/χ = the four-dimensional Euler-characteristic normalisation;
- the SU(2) Yang–Mills instanton action is 8π²|k|, so 32π² = 4 × 8π²;
- the parity argument uses the instanton number k times T(16) = 2, not 32π².

Wording only; no gate word changes. The audit's S02/S10/S11 rows carry the correct
separation.

## D5 — `WAVE5_STATUS.md` is stale on QW5_QCD_DE_JOIN

`WAVE5_STATUS.md:68-74` lists QW5_QCD_DE_JOIN as running. It has landed at commit
**e2cdbab8de** with word **PARTIAL (where)**: the join is real on scale
(c_H = 0.021167 / 0.025580 against the paper's 0.01–0.02), shape passes at z ≤ 2, and the
central fit misses z = 3 by 0.0912 dex (18.9%). The audit's S20 pins the landed
`QW5_QCD_DE_JOIN/REPORT.md`; the stale status line is a dispatch/bookkeeping matter, not a
claim change.

## D6 — S09 is FAILED because the record's own audit calls "one of 34" uninformative

`sonnet55_push/puzzle_32pi/README.md:139` says: "`p02`'s 'one of 34' is effectively one of two
admissible pairs (a decoy target is hit 9-18% of the time), so it is uninformative". S09 is
therefore listed with status FAILED as evidence for the 32π/3 matching, not as a wrong
arithmetic result. The underlying identity K_Σ = ρ_Λ (S07) stands.

## D7 — stale `.git/index.lock` removed after bounded polling

A zero-byte `.git/index.lock` dated 17:03 was present with no git process and no open handle
(`lsof` empty); it persisted through ~9 minutes of bounded polling. It was removed at ~17:12
so the FROZEN_CRITERIA commit could land. No live lock was deleted; no foreign file was
staged (`git diff --cached --name-status` showed only the lane's file).

## D8 — H2's combined sigma assumes independence

The H2 combination uses k03's two measurements (BTFR 0.465 ± 0.076; distance-free
0.551 ± 0.043) combined by inverse variance, exactly as k05 does. If they are correlated, the
combined σ and the 209/104 counts move. The audit repeats the record's assumption; it does
not test it. This does not affect the H2 verdict: even at the record's own σ, π^−1/2 is
within 2σ and complexity 5.

## D9 — k05's exit 1 is its declared negative result

k05 exits 1 because H1 and H2 are load-bearing FAILs. The reproduction control (C2) accepts
exit 1 as the expected result of the source and checks instead that the output and JSON are
reproduced. Calling this a control failure would invert the brief's rule that a negative
result is a deliverable.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
