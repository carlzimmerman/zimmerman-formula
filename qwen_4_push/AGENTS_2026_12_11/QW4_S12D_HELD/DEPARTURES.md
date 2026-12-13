# QW4_S12D_HELD — departures

D1..D10, each with what happened and why. Nothing here changes a word of REPORT.md; each departure is a deviation in
form or a disclosure, not in substance. Information only: adopts nothing, changes no gate word.

**D1 — the prior design script stays in `_scratch/`.** The dispatch's continuation note points at
`_scratch/design_check.py` and `design_run1..5.out`. The wave's brief says scratch is not committed. The prior script
was rerun unchanged (capture `s12d_design_prior_rerun.out`: 13 PASS, 0 FAIL), and **every number this lane cites is
re-derived independently in the committed `s12d_calc.py`** (19 checks, `s12d_calc.out`). No cited number depends on an
uncommitted file.

**D2 — three style linters are switched off inside `S12dCov.lean`.** `linter.unusedSimpArgs`,
`linter.unnecessarySeqFocus`, `linter.unusedTactic`. They fire on tactic-script detail (an unused `simp` argument, a
`<;>` where `;` would do). The module is still built with `-DwarningAsError=true`: no correctness warning, no
deprecation, no unused-variable warning is suppressed. The file states this at the point where the options are set.

**D3 — SPINE4's sector theorem is reproved in this namespace rather than imported.** The lane's Lean module imports
Mathlib only (no record module), so the sector half of the contrast is certified in the same file as the general
half. The statement matches SPINE4's `held_velocity_compatibility` (`S12d/MovingSource.lean`, read, not edited);
`no_sector_slow` is its slow-window corollary. This is a re-proof, not a re-run of SPINE4's build.

**D4 — neither pre-registered T2 outcome fired as worded, and the lane says so.** FROZEN_CRITERIA §2 requires
exactly this disclosure. The third outcome (sector-bound refutation) is reported in REPORT §2 with the antecedent
failure of (a) and the wording failure of (b). No word was softened to make an outcome fire.

**D5 — the witness family is Lean-certified for the frozen covector only.** `held_witness_general` is stated for
`waveCovector (k*vz) k = (−k v_z, 0, 0, k)`, the frozen direction, with arbitrary `vx`, `vz`. The oblique-direction
check (`p = (−3/4, 1, 0, 1)`) comes from the prior design pass and is **not** Lean-certified here; it is not cited as
a Lean result.

**D6 — the prior design's witness was normalized at `ρ = 1`.** The first symbolic solve fixed the dust amplitude at
one, so the solution it printed lacked the overall `ρ` factor. The lane's theorem carries it: every component of
`heldWitness` is linear in `ρ`, and `held_witness_general` is proved for symbolic `ρ`. The frozen-data instance
(`ρ = 1`, `m = 1`) coincides with the prior numbers, which is why the two agree at that point (Q7b).

**D7 — TW2 fails at a rewrite step, not at a `linarith`.** The mutated statement (SPINE4's sector relation claimed
for a general `h`) is false by the witness, but the Lean error surfaces where the sector component lemmas
(`sector_E00` etc.) are applied to the general tensor, before any arithmetic can be attempted. The twin still exits
non-zero with the error inside the twin file, which is the frozen requirement; the failure mode is recorded here so
the parent does not read it as an arithmetic failure.

**D8 — the clock-held statement is certified in the `Q²` jet, not as a formal gauge-invariance lemma.** Lean proves
`held_clock_norm` (the first-order jet of `Q²` is exactly 1 when `h00 = 0` and the displacement is zero) and
`witness_clock_equation` (the clock density's linear variation vanishes). The gauge invariance of
`δQ = h00/2 + u` is argued in REPORT §4.2/§10, not formalized: Mathlib has no Lorentzian perturbation theory here.

**D9 — the SPINE4 S12d files carry no commit pin.** `closure_2026_12_11/SPINE4_lean_foundations/` is **untracked in
the worktree** (`git status`: `??`). The lane read `README.md`, `S12d/RESULT.md` and `S12d/MovingSource.lean` from the
worktree and anchored them by SHA-256 (`s12d_anchors.out`, before = after). This is a record-state finding, not a lane
edit; nothing under `closure_2026_12_11/` was written.

**D10 — `.out` captures do not carry the termination line.** They are machine captures (`s12d_calc.out`,
`s12d_design_prior_rerun.out`, `s12d_build.out`, `s12d_axioms.out`, `s12d_twins.out`, `s12d_anchors.out`) and follow
the SLP1 precedent (its build .out ends at `SLP1 BUILD OK`). The termination line is on every prose deliverable and in
`QW4_S12D_HELD_results.json` as its `termination` field.

**Mid-run reconciliation.** No other lane's edit appeared in this folder during the run. The folder is
`qwen_4_push/AGENTS_2026_12_11/QW4_S12D_HELD/` only; nothing outside it was written; the record files read are
unchanged (SHA-256 before = after).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
