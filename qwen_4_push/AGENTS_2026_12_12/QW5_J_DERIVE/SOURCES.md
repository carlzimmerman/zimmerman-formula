# QW5 J DERIVE — sources read (read-only; every record file with its commit pin)

Lane folder: `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/`. Read-only everywhere else. No network.

## The record this lane asks about

| File | Commit pin | What was taken |
|---|---|---|
| `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A5.md` | `4155a945ec` (criteria origin `77235b51da` per `RESULT_A5`) | Class J verbatim (§2 R): the repair term, the Legendre compensation, the convexity bound `eps <= 1/(K(1+u_max)^2)`, the grid `e in {0.05, 0.2}`, Rows R-S1/R-S3/R-ghost/F/L/S/G, the word rules |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md` | `3c9a137423` | The A5 words; the junction caveat; the thinnest margin 1.06e-6 at eta = 1000; the Row-S `e = 1.96e-8`; the sentence that the KL check was not run at that `e`; the mutants |
| `closure_2026_12_10/HCK1_held_clock_p18/hck1_a5.py` | `3c9a137423` | The L2, `epsJ = er/Hl`, `Hle = Hl/(1 - epsJ*Hl)`, the pencil `M = M0 + lam M1 + lam^2 M2`, `Rext` / `rows_int`, `lop`, the frozen grid — the model re-instantiated in `qw5j_pencil.py` |
| `closure_2026_12_10/HCK1_held_clock_p18/HCK1_A5.lean` | `3c9a137423` | `RJ_static`, `RJ_uncapped`, `RJ_bounded`, `RJ_convex`, `RJ_witness` — the entire Lean content of class J (quoted in REPORT §1) |
| `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A4.md` | `a3a6afba96` (criteria origin `e9500a26b7` per `RESULT_A4`) | S3's Lopatinskii definition, the scan, the window, the zero rule |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A4.md` | `d3ec8477c9` | "junction data, all variational, from the switch" (B1-B4); the counts "2 + 1 for 3, 3 + 1 for 4"; the eta = 10 zeros (48 of 192 states, min ratio 2.6e-14, real s 0.53-0.70); "KL HOLDS with a shift s0 of about 0.7" |
| `closure_2026_12_10/HCK1_held_clock_p18/hck1_a4.py` | `d3ec8477c9` | The A4 S3 evaluation and grid (the F4 class scan's 64 corners) |
| `closure_2026_12_10/HCK1_held_clock_p18/DEPARTURES.md` | `3c9a137423` | A4-D2(i),(ii) (window escape; eigenvector-basis collapse at the clock/metric root crossing) |
| `closure_2026_12_10/HCK1_held_clock_p18/HCK1_A5_S12D_PATCH.md` | `3c9a137423` | The DRV1 patch text (written, not applied) — the sentence about the junction, quoted in the record, not applied here |

## The lane this continues (read for the method and the ladder)

| File | Commit pin | What was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/FROZEN_CRITERIA.md` | `5bb5e36a80` | The certified-determinant protocol, the 1e-6 zero rule, the coalescence handling, the F1/F2 scan |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/REPORT.md` | `19fd6ec222` | J SURVIVES on the graded rows; the ladder ratios `0.9982 ... 0.9999998`; Row S `e = 1.962e-8`; the named OPEN step "certified determinant continuation in s"; the QZ-artefact finding above eta = 1000 |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/DEPARTURES.md` | `19fd6ec222` | D3 (the `u_x, u_y` slots carry no time kinetic term: diagonal `s^2` coefficients `[-1, 0, 0, -0.125]`); D8 (basis independence) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/MUTATE.md` | `19fd6ec222` | The healthy reference values; M1t/M1l NO BITE, M1g/M2/M3 BITES |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HCK1_JUNCTION/qw4_pencil.py`, `qw4_core.py` | `19fd6ec222` | The pencil construction and the certified-determinant algorithm — read for the method; this lane re-implements its own (`qw5j_pencil.py`) and validates it against QW4's certified numbers (control M6) |

## Context (not graded)

| File | Commit pin | What was taken |
|---|---|---|
| `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` | `d1ed594f3e` | S12d OPEN; the P18M health list; "H3: NOT DECIDED ... Not done: the junction Kreiss-Lopatinskii condition" |
| `astra_63_push/CLOSURE.md` | `6d19b7f2a9` | §3 S12d: "Require a preserved healthy sector or regrade the proposed new repair including its junction." |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | The wave brief: house style, commit discipline, deliverables |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `28a211c376` | Wave-5 status read first; the open list |
| `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` | `5e1eaeef71` | The build-from-source-into-an-empty-folder pattern, copied and adjusted for this lane's depth (`LANE/../../..`) |

## Pins and the moving tree

The repository is shared and sibling lanes commit concurrently; every record file above was read at the pins listed.
No record file was modified by this lane: `git diff --name-only` over `closure_2026_*/**`, `astra_63_push/**` and the
other lanes' folders shows nothing from this lane (only this lane's own files are added). The record's own lake build
folder is NOT on `LEAN_PATH` in this lane's build (0 entries; `qw5j_build.out`).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
