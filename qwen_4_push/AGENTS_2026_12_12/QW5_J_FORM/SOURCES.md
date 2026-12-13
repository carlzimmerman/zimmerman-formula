# QW5 J FORM — sources read (read-only; every record file with its commit pin)

Lane folder: `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/`. Read-only everywhere else. No network.

## The record this lane asks about

| File | Commit pin (read at) | What was taken |
|---|---|---|
| `closure_2026_12_10/HCK1_held_clock_p18/hck1_a5.py` | `3c9a137423` | The exterior `L2` (with the class-J repair `epsJ = er/Hl`, `H -> H/(1 - epsJ H)`, `+(epsJ/2)|dA|^2`), `L_int`, the four variational junction rows `Rext`, `rows_int`, the pencil `M0 + lam M1 + lam^2 M2`, `lop`, the frozen grid — re-instantiated in `qw5jf_pencil.py` |
| `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A5.md` | `4155a945ec` (criteria origin `77235b51da`) | Class J verbatim (§2 R): the repair, the Legendre compensation, the convexity bound, the grid `e in {0.05, 0.2}`, Row R-S3 (A4's S3 Lopatinskii with the repair, `eta in {100, 1000}`), the word rules |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md` | `3c9a137423` | The A5 words; the junction caveat; the Row-S `e = 1.96e-8`; the sentence that the KL check was not run at that `e`; the thinnest margin `1.06e-6` (float `lop`) |
| `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A4.md` | `a3a6afba96` (criteria origin `e9500a26b7`) | The S3 Lopatinskii definition, the scan `8 x 13`, the window `Re s-hat in [0.05,1]`, `Im in [-1.5,1.5]`, the zero rule `min abs(Delta) < 1e-6 x median` |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A4.md` | `d3ec8477c9` | The eta = 10 zeros (48 of 192 states, smallest `min abs(Delta)/median = 2.6e-14`, real `s = 0.53-0.70`), "KL HOLDS with a shift s0 of about 0.7", the junction data "all variational, from the switch" |
| `closure_2026_12_10/HCK1_held_clock_p18/hck1_a4.py` | `d3ec8477c9` | The A4 S3 evaluation and the 64 grid corners (`GRID`) |
| `closure_2026_12_10/HCK1_held_clock_p18/HCK1_A5.lean` | `3c9a137423` | `RJ_static`, `RJ_uncapped`, `RJ_bounded`, `RJ_convex`, `RJ_witness` — the whole Lean content of class J (quoted by QW5_J_DERIVE, not re-proved here) |

## The lanes this one continues (read for the method and the numbers)

| File | Commit pin | What was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md` | `47ce91afc4` | The named missing ingredient (§3, §8 item 1: "a definite boundary form (Kreiss symmetrizer) ... equivalently a uniform positive lower bound on `abs(Delta)`"); Q0's exact reduction; S4's kinetic diagonal; the thinnest certified A4-class margin `2.189e-05` and `3.591836e-06` at `(3/50, 0)`; the Q2 e-ladder |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/FROZEN_CRITERIA.md` | `063b555db8` | The frozen scan, the window, the zero rule, the precision rules, the twin/control pattern |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/qw5j_pencil.py` | `47ce91afc4` | The model re-instantiation pattern (this lane re-implements its own `qw5jf_pencil.py` from the record, and validates it against QW4's certified ratios by control M6) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/DEPARTURES.md` | `47ce91afc4` | D2 (the criteria's clause (iv) mis-specified: A4's eta = 10 zeros read as float artefacts), D3 (the five excluded scan points), D8 (the root finder and the adjugate null vector) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/REPORT.md` | `19fd6ec222` | The certified ratios `0.9982` (eta = 100) and `0.999982` (eta = 1000); the QZ-artefact finding above eta = 1000; the named OPEN step "certified determinant continuation in `s`" |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/FROZEN_CRITERIA.md` | `5bb5e36a80` | The 1e-6 zero rule and the coalescence handling |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/qw4_core.py`, `qw4_pencil.py`, `qw4_kl.py` | `19fd6ec222` | The certified-determinant protocol, read for the method; not imported (this lane's module is self-contained) |

## Context (not graded)

| File | Commit pin | What was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | The wave brief: house style, commit discipline, deliverables, the Lean build pattern |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `c39c2bfb66` | Wave-5 status; the open list; the J_DERIVE row |
| `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` | `d1ed594f3e` | S12d OPEN: "Not done: the junction Kreiss-Lopatinskii condition" |
| `astra_63_push/CLOSURE.md` | `6d19b7f2a9` | §3 S12d: "Require a preserved healthy sector or regrade the proposed new repair including its junction" |
| `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` | `5e1eaeef71` | The build-from-source-into-an-empty-folder pattern, copied and adjusted for this lane's depth (`LANE/../../..`) |

## Pins and the moving tree

The repository is shared and sibling lanes commit concurrently; every record file above was read at the pins listed.
No record file was modified by this lane: this lane adds only its own folder. The record's own lake build folder is NOT
on `LEAN_PATH` in this lane's build (0 entries; `qw5jf_build.out`), and the record's sources are not in the lane
module's import closure (the lane imports Mathlib only).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
