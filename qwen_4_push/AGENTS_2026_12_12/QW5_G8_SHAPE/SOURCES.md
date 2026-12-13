# QW5_G8_SHAPE · SOURCES (every record file read, with its commit pin)

Lane QW5_G8_SHAPE, qwen_4_push wave 2026-12-12. Every file below was read **read-only**; nothing in
`closure_*/**`, in another lane's folder, or in any record file was edited, and nothing outside this lane's
folder was written. Commit pins are `git log -1 --format=%h` on the path at the time of reading.

## Dispatch and wave state

| file | pin | what this lane takes from it |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | the shared brief: house style, commit discipline, deliverables, the termination line, the lane words |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `f1c22c83f9` | the wave-5 state: 44 completed lanes, the open list, and this lane's dispatch line (G8_SHAPE = the in-band G8-healthy switch at `r_e`) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | (via WAVE5_STATUS) | the dispatch record |

## The two lane references named by the dispatch

| file | pin | what this lane takes from it |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_TWO_LENGTH/REPORT.md` | `6fd13ac270` | the two-scale table; C4's `r_e` lengths (`6.84313` / `7.07401` kAU; `11.05-28.78` / `10.74-27.48` pc); the graded `N-RE-*` S4 range `1.1969-1.2694` and the G8 break on all twelve; the statement that the only in-band shape is SFA1's Gaussian and it is SFR1-unstable; the open step this lane answers |
| `qwen_4_push/AGENTS_2026_12_12/QW5_TWO_LENGTH/two_length_common.py` | `6fd13ac270` | the record constants and the C4 arithmetic I reproduce in control C4c (`GE_WB_PRIMARY = 1.9e-10`, `GE_WB_G1 = 1.778e-10`, `XE_P4`, `P4_MASS`, the band and floor dictionaries) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/REPORT.md` | `617d9d6c70` | the frozen G2 band and the class-`C_M` impossibility; the retirement path (live, not triggered); the "0/5 dynamics witnesses" line that this lane supplies the missing shape for |

## The record's own gate and health definitions

| file | pin | what this lane takes from it |
|---|---|---|
| `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` | `5d43415f65` | rows G2 (band `1.1614-1.1814` / `1.1917-1.2267`), G6 (`L* >= 21.7` / `22.9`; D10 floor `21.68` / `22.85`), G8 (`G8a PASSES; G8b PASSES with limits L1-L5; G8c PASSES by criterion B with the light-cone FAILS printed beside`), and the note that G8c's criterion was chosen after the row was graded |
| `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md` | `42a4ac212d` | the G8 package decision verbatim: D1 (G8c by criterion B, light-cone A FAILS printed beside, chosen after grading), D2 (the Jeans branch not graded in G8), D3 (G8b PASSES with limits L1-L5); the sentence "Minkowski is degenerate (zero gradient energy); linear test only" |
| `doors_push_2026_10_22/D10_native_Lstar/README.md` | `3ac0573063` | the native `L*` floor `21.68` pc (P1 SPS Upsilon_V, E_mid, f_b 0.3) that G6 grades; `x_e = g_e/a0` for Pal 4 |

## FXG2 — the twelve graded field-switch members (the family's starting point)

| file | pin | what this lane takes from it |
|---|---|---|
| `closure_2026_12_10/FXG2_g2_fix/RESULT.md` | `d06318ebab` | section 3's twelve rows (chi2, S4, EXT, G1, G6, the word "BREAKS G8; FAILS G2"); the switch at `g* = a0`; K1 (MUT1), K2 (`r_M` in SI), K3 (RE with `g_e := a0` equals RM on 716,117 pairs); D1's health stop |
| `closure_2026_12_10/FXG2_g2_fix/fxg2.py` | `d06318ebab` | the three in-process patches (`ge` stash in `S_member`, the `RE` key, the `din` shape) and the `beside()` pattern (forced pooled fits for stopped members); `hi_factor`, `natural`, `STEP25` |
| `closure_2026_12_10/FXG2_g2_fix/DEPARTURES.md` | `d06318ebab` | D1 verbatim: "`switch_ok` requires the hi branch never to screen more than the lo branch for any test mass up to 1e11 Msun, and a hi-branch length growing as sqrt(M) passes 25 pc above about 4e5 Msun (RM) or at any mass whose `r_e` > 25 pc (RE). A stopped member has no card, so the frozen member word reads BREAKS G8" |

## The engine (the record's own grader, imported read-only)

| file | pin | what this lane takes from it |
|---|---|---|
| `closure_2026_12_09/MUT1_lagrangian_mutation_search/mut1_core.py` | `b36f99d5a4` | the registered reading R: `harness("bins")` / `harness("arm")`, `pair_S`, `g2_grade`, `band_dist`, `BAND`, `pal4`, `r99`, `sun_grade`, `bkey_kinetic_ok`, `switch_ok`, `health`, `GE`, `A0`, `LMAX`, `YG`, `nu_law`, `factor`/`member`/`single`/`switch`, `STEP25`'s form-B step at `L* = 25` pc |
| `closure_2026_12_09/MUT1_lagrangian_mutation_search/RESULT.md` | `29084ef1d5` | MUT1's best member: gk at `0.05832` pc (FITTED), step at `25` pc, chi2 `10.111`, `S4 = 1.1719`, `EXT = 1.1739`, park `0.4248`, 0/100 robust under +/-10%, breaks G8 — this lane's CONTROL C3, never a pass |
| the pins inside `mut1_core.py` | `CW1 = b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc` (asserted at import) | the wide-binary solver, the DR4 seven bins and the PQ/EXT populations are the record's committed code and data, not this lane's |

## The two shapes/health lanes at the family's ends

| file | pin | what this lane takes from it |
|---|---|---|
| `closure_2026_12_08/SFA1_symmetric_filter_action/SFA1_A1_RESULT.md` | `ee23af428e` | the Gaussian member's rows at `ell = 6.978` kAU (`1.1631` / `1.2250`; sixteen-pop `1.1670 +- 0.0049` / `1.2028 +- 0.0054`), the per-footing windows `[6.494, 6.978]` / `[6.978, 7.365]`, and the record's own caveats (post hoc grid, AT THE EDGE, `ell` FITTED, G6 not graded for that action) |
| `closure_2026_12_08/SFA1_symmetric_filter_action/sfa1.py` | `6e78d34af9` | the action `Phi = phi_N + K Phi_ph[K phi_N]` with `K^ = exp(-k^2 ell^2/2)`: the family member `sfa1` is that member with `ell := r_e` |
| `closure_2026_12_08/SFR1_filter_relativistic_lift/RESULT.md` | `cdabf32986` | the lift: `omega^2 = rho~/(w F^2)`, `rho~ < 0` in every external field (`-3.22e-28` can / `-2.35e-28` alt at `4.3 ell`), growth `sqrt(|rho~|/w)/F^(k)`, `exp(k^2 ell^2/2)` for the Gaussian, and the unfiltered 1.0 Myr bounded row |

## Cross-lane numbers quoted, not re-derived

| file | pin | what this lane quotes |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md` | `068e007289` | the G2-vs-G6 pair (iii) `6.978` kAU vs `21.7` pc = `641x`; the "no PASS without an unconstructed G8-healthy shape (`C_M` gap 0.0144, 0/5 dynamics witnesses)" line |
| `qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/REPORT.md` | `3d88449e48` | G2's only non-retirement route = this lane's object; the tally context (14/17 ceiling) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_TWO_LENGTH/REPORT.md` section 6 | `6fd13ac270` | the single-power-law lemma (the reason a shape, not a power law, is the object here) |

## Data the grader reads (committed, never modified)

| data | how it enters |
|---|---|
| ARA6's committed DR4 population (716,117 pair draws, seven bins) | through `mut1_core.harness("bins")` |
| CW1's four PQ populations and TWR1's sixteen `EXT` draws | through `mut1_core.harness("arm")` (`A.SAVED`, `A.EXT`) |
| the record's per-footing Pal-4 and SPARC external-field lists (`GE`) | through `mut1_core.pal4` / `r99` |
| `real_research/data/dsph/mcconnachie2012_dsph.csv` | not read by this lane (FXG2's dwarf loader only) |

**No network was used.** No file outside this lane's folder was written. Numbers quoted from the record are
marked "record" or "cited" wherever they appear; every number this lane computed comes from
`g8shape.py` / `g8shape_twins.py` and is captured in `g8shape.out` / `g8shape_twins.out` /
`QW5_G8_SHAPE_results.json`.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
