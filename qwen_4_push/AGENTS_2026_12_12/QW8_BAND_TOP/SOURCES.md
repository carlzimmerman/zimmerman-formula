# QW8_BAND_TOP — SOURCES

Lane `QW8_BAND_TOP`, qwen_4_push wave 2026-12-12. Every record file this lane read, with its
commit pin and what it supplied. All reads were read-only; the only writes are inside this lane
folder. Paths are repo-relative. `kappa = 1/2`, the share `5.41` and `L*` are FITTED; footings
never pooled; adopts nothing; changes no gate word.

## House rules

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` (latest; path scrub only) | deliverables, commit discipline, house style, lane words, termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | wave rules; the 2026-12-12 termination line |

## The immediate provenance

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW8_BAND_KAQUAL/REPORT.md` | `d9328aa353` | the K-AQUAL floor `1.161400 / 1.189200`; the PART C2 obstruction (`0.2908 / 0.1057`, `f_tm` sign flips, rel change `2.643`, the `1/r^2` phantom mechanism); the named open step this lane closes |
| `qwen_4_push/AGENTS_2026_12_12/QW8_BAND_KAQUAL/qw8bk_band.py` | `d9328aa353`, sha256 `a5d182ebe0ff9663dda2def682aee549ed804d3cc1612067f51cc50aa072f978` | the imported, byte-for-byte Amendment-10 harness: `Kernel`, `part_a`, `part_c`, `part_c2`, population, estimator, battery, `bands_of`, `FROZEN_ASYMPTOTE`, `REGISTERED_BAND`; only `part_c2` is replaced |
| `qwen_4_push/AGENTS_2026_12_12/QW8_BAND_KAQUAL/QW8_BAND_KAQUAL_results.json` | `d9328aa353` | cross-check of the four registered anchors, the record's K-AQUAL `f_tm` rows, and the original `part_c2` numbers re-run in this lane |
| `qwen_4_push/AGENTS_2026_12_12/QW8_BAND_KAQUAL/qw8bk.out` | `d9328aa353` | cross-check of the C2/C5 captured numbers and the floor values |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/REPORT.md` | `256539a056` (text), `a24efe8e8a` (capture refresh) | the five record statements that produce K-AQUAL (`mu = x/(1+x)`, `nu = (1+sqrt(1+4/y))/2`); §8 step 1 (the missing K-AQUAL band) and step 2 (the owner kernel decision) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_EFE_ASYMPTOTE/REPORT.md` | `ba4e369b3e` (text; `ce71ee22cc` is its DEPARTURES wording) | the frozen asymptote `1.177377079762465 / 1.2128001984655021` (W1, `w = 1/3`, `B_par = nu_e`, `B_perp = nu_e/sqrt(1+L0)` at `x_e = 1.9`); its §5 scope and §6 open steps |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | PRX1 §3: G2's line is "Arm A's band, the law's own forecast (anchor 1.1614 / 1.1917)"; G2's own word is unchanged |
| `STANDING.md` | `146b8ca2b9` (Revision 13) | form B, the law `g^2/(a0+g) = g_N`, the kernel the record closes on (quoted through QW8_KERNEL_ATTR §2) |

## The record's benchmark code

| file | pin | used for |
|---|---|---|
| `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py` | `cfadb658c0` (Amendment-10 evidence commit); working-tree sha256 `a8e865e30d8d7fdafaae18c9043f680a7332370c992d47084cf85c465cdf7f66` | PART C2's exact `S`, the cylindrical quadrature, `deep_factors`, `Y_BENCH`, the `q -> 0` bars, and PART D/E's three composition grades (`perstar` diagnostic, `totalmass` floor, `corrected` top); the printed Route A `f_tm` rows `1.595, 1.679, 1.739, 1.694, 1.409` and the docstring range `1.4-1.7` |
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | `2a18b570e8`; working-tree sha256 `7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9` (the same frozen hash CQ2 records) | the population/selection/error model, `EDGES`, `VTCAP`, `MINBIN`, `ANCHOR`, `GRID = np.arange(0.90, 1.5001, 0.0025)`, `bin_medians`, `model_medians`, `fit_gamma`, `A0_CAN/A0_ALT`, `y_extN`, `GEXT_PHYS`, `KAU`, `MSUN`, `G` |

## What this lane wrote (for the record, not sources)

`FROZEN_CRITERIA.md` (`8bd95e50bd`, committed alone first), `qw8bt_bench.py`, `qw8bt.out`,
`QW8_BAND_TOP_results.json`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `twins/twin_T1..T6.out`.
Numbers are reproduced by `python3 qw8bt_bench.py derive`; twins by
`python3 qw8bt_bench.py twin T1..T6`; control by `python3 qw8bt_bench.py control`.

## Pins read at the working tree, not imported

The two `prep_2026/gaia_dr4_prep` files are imported by the harness module, but this lane pins
their working-tree sha256 above; both are unmodified in `git status`. The `QW8_BAND_KAQUAL`
harness is imported with a run-start sha256 assertion. No network was used. No data file other
than the harness's own banked constants and the committed JSON/`.out` was read; the measured
`pairs_dr4.csv` catalogue was not consumed here (C10 is information only, DEPARTURES D3).

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
