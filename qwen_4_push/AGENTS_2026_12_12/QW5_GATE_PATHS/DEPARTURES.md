# QW5_GATE_PATHS · DEPARTURES

Dated lines against `FROZEN_CRITERIA.md` (commit `7ef0a3ef9b`). The frozen file is not edited. No
gate word, threshold or word definition is changed by any line below.

**D1 · `passes_at_risk` counts key-level entries as well as row-level ones.** Frozen section 4 says
the field lists "the thirteen regression rows ... that the path's own ingredients threaten". Before
any path number was computed, the field was read as "every named pass the path threatens", with a
`level` tag: `row` for one of the 26 matrix rows, `key` for a named gate key inside a row (G-MID-b,
G-OUT-all, X-COP, G-MID-T1 are keys of G13a/G13b). The reason is that P_CLUSTER_U's real cost is
invisible at row level — it passes G13a while breaking four cluster keys — and a ranking that did
not see them would rank it wrongly. The rank uses the entry count, as frozen. No threshold moved.

**D2 · G3's numeric cell uses Mars's fraction of its bound.** The record prints the PPN line as a
bound (`gamma - 1 <= 9.8e-14` can / `1.3e-13` alt) and Mars as `0.173` of its own bound; a single
numeric gap is not printed for `gamma`. The cell uses `line = 1.0`, `measured = 0.173` (Mars), and
the gamma and beta lines are printed in the row's frozen-rule and requirement cells. The alternative
(a gap of 0 at the bound) would report a pass at the line, which is not what the record says.

**D3 · G11a's numeric cell is in sigma, not dex.** The frozen line is "every radius group within 2
sigma and chi^2 p >= 0.01", so the cell uses `line = 2.0`, `measured = 6.2` can / `6.0` alt. The dex
values (`+0.142` / `+0.139`) are in the measured cell, and the 2-sigma-equivalent deficit
(`0.0458` / `0.0463` dex) is printed by `gate_paths_numbers.py`. No averaging of the two units.

**D4 · G13a's numeric cell uses the h = 0.672 cell.** ZN4 reports two h cells per footing; the row
fails if either cell is over. The cell uses `+4.408` can / `+4.407` alt (h = 0.672) and prints the
h = 0.686 cells (`+4.074` / `+4.070`) and RTG13's red-team values (`+2.69` / `+2.65`, easiest cell
`+2.18` / `+2.15`) beside it. The word is unchanged either way.

**D5 · G11c's numeric cell is the offset in its own sigma.** The record gives `A = 1.129 +- 0.206`
(can) and `1.035 +- 0.187` (alt). The cell uses `0.626` / `0.187` sigma against a 2-sigma line; A and
its error are in the measured cell. `line = 1.0` with `measured = 1.129` would read as a 12.9%
overshoot of a "line" that is not a line.

**D6 · G15's numeric cell is the distance to the 3-sigma_b law-first line.** The record prints
`gamma-hat` and its distances from Newton (`+2.19` / `+2.75` sigma), which are not the gate quantity;
the gate quantity is `anchor - gamma_hat` in units of `sigma_b` (`0.380` can / `0.598` alt, computed
by `gate_paths_numbers.py` from `1.1614 - 1.1375` and `1.1917 - 1.1575` over `0.0629` / `0.0572`).
Both sets are printed.

**D7 · G0b has three delivery readings; the cell uses one and prints all three.** The matrix cell uses
`D_3 = 0.08570 / 0.07770` at the inherited fold surface (QW4_G0B_FLUX). QW5_G0B_PHASE's phase average
(`0.025495 / 0.023443`, 39.2x / 42.7x short) and QW5_FORMATION_NORM's whole-share `A5` (`0.603236 /
0.546476`, 1.66x / 1.83x short) are printed in the row's measured cell and beside notes. They are
three definitions of "the delivered fraction", not three estimates of one number; no average is taken
and none is preferred in the verdict.

**D8 · The checker's ruled-out-door scan is restricted to names.** Frozen twin T3 fires when a live
path "names a ruled-out door". The first implementation scanned every string in a path, which fired
on P_G2_DATA's risk note that mentions "Form B-G" while explaining what a replacement screen would
break — a mention, not a proposal. The scan now reads the path name, summary and ingredient names
only. The rule's intent (no path may PROPOSE a ruled-out door) is preserved, and T3 still fires on a
mutated ingredient name.

**D9 · QW5_Q2NEG is complete on disk but absent from WAVE5_STATUS's completed table.** The status
file lists it under the running batch; the lane's `REPORT.md` is committed at `2b36579c6f` with a
full witness and a pass battery. The matrix cites the REPORT, not the status file. No number in this
lane comes from the status file.

**D10 · The G8 row carries a health-domain sentence from QW5_HEALTH_SCREEN.** The frozen G8 criteria
are G8a/G8b (limits L1-L5)/G8c by criterion B. The extra sentence — any dynamical scalar must sit in
`H = {0 < alpha < 2 and (eps > 0 or eps < -2/3)}`, and the record's point `(0,0)` is on the
degenerate line — is a constraint on NEW ingredients from a wave-5 lane, printed in the measured cell
and labelled as such. It changes no G8 word; G8 stays PASSES by criterion B with criterion A failing
beside.

**D11 · G14's numbers are a fit, and QW5_BOLTZ2's C_l floor is printed beside, not gated.** The row
PASSES by construction (5.41 fitted to the CMB; `3732.7558` vs `3732.7550`). QW5_BOLTZ2's solver
numbers (`C1 134.1 vs 0.1`; `L3 corr 0.314 vs 0.98`; `K3 1.014e-2 vs 1e-3`; `K-ISW corr 0.709 vs
0.95`) are an OPEN solver step on the same row. If they were read as a gate line, G14's word would
move, and this lane does not move it.

**D12 · REPORT.md is assembled from a committed body and a committed table capture.** The prose body
is `gate_paths_report_body.txt` (committed); the tables are printed by `gate_paths_tables.py` into
`gate_paths_tables.out` (committed) and spliced by `gate_paths_report.py`. The body itself is not a
deliverable and carries no number that the JSON and captures do not; it exists so the report is
reproducible without retyping a table.

**D13 · The path ranking counts a retirement as zero coverage.** P_G2_DATA moves G2 `FAILS ->
RETIRED`, which is a record decision and not a pass. `coverage` counts only moves whose `to_word` is
`PASSES`, so P_G2_DATA's coverage is 1 (G15), not 2. The frozen rule already said "a retirement
dressed as a pass" does not count; this line records the arithmetic consequence (P_G2_DATA ranks
second, not first).

**D14 · Sibling reconciliation: QW5_G2_PATH landed after this lane's result commit.** The G2/G15
lane's `REPORT.md` was committed at `617d9d6c70` (result `50a1d683d5` fix-up) after my `800891f37d`.
Its results are absorbed without moving a word: G2's row now carries the two structural facts
(G2's line is a PREDICTED width, so no dataset can make it PASS — the only data-facing route is
retirement; and class C_M, pooled `gamma = 1 + S(gamma_PQ - 1)` with `0 <= S <= 1`, is PROVED
impossible on the canonical S4 leg: bare law `1.147` against `1.1614`, gap `0.0144`). P5 quotes the
DATA-SIDE word; P6's falsifiability rises 1 -> 2 and its falsifier gains the C_M/MUT1/FXG2 numbers.
The scope is kept exactly as that lane states it: class C_M only, canonical S4 only, not a statement
about filtered solutions (MUT1's redistribution reaches `1.171875` at a fitted `0.0583 pc` length
and breaks G8). G2 stays FAILS, G15 stays NOT DECIDED, the tally stays 10 / 4 / 2 / 1.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
