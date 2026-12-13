# QW5_R5_SLIP · SOURCES

Lane QW5_R5_SLIP, qwen_4_push wave 2026-12-12. Every record file read, with the commit that pins it.
Read-only throughout; no record file was edited (SHA-256 anchors in `qw5r5_anchors.out`). Information only;
adopts nothing; changes no gate word.

## Wave and house rules

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (house rules; wave 5 applies it in full) | `393f0a9049` |

## The frozen question and the exhaustion map

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES/REPORT.md` (row R5 = the one untried class; the 21-row map; the frozen data lines) | `e4cbd3dcf3` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES/FROZEN_CRITERIA.md`, `FROZEN_CRITERIA_A1.md` | `e4cbd3dcf3` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES/a1_map.json` (fields `derivable`, `origin`, `params`; R5 row) | `e4cbd3dcf3` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES/a1_numbers.py`, `a1_numbers.json`, `DEPARTURES.md` | `e4cbd3dcf3` |

## The slip and the density (read-only physics)

| file | commit |
|---|---|
| `closure_2026_12_11/SLP1_radial_slip/SLP1_Defs.lean` (the density `Dbulk`, the residual `Erad`, the family `weak`, `E1` — IMPORTED UNEDITED by `QW5R5.lean`) | `5e1eaeef71` |
| `closure_2026_12_11/SLP1_radial_slip/VERDICT.md` (E1 = 2r(Psi'-Phi') - Lam r^2; c = 0 at first order; named open steps 1-4) | `5e1eaeef71` |
| `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` (the build pattern this lane's `build_qw5r5.py` follows) | `5e1eaeef71` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_SLIP_LIFT/REPORT.md` (zero-correction lift; the common ordering; EN1/ER1 and the sector table; the N-slot break) | `50a2a51327` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_SLIP_LIFT/qw4lift_sympy_check.py` (the pattern of the jet/abs-branch expansion reused here) | `50a2a51327` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_CHART_DENSITY/REPORT.md` (the unfixed-chart density; the A-slot sources: dust zero, `2K R^2 p_b`, layer stress radial part, the gamma term and `dPi/dA' = -p/A^3`) | `598f19aa23` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_SYMCRIT_P/REPORT.md` (every-slot first variation; the three metric equations; the isotropic-gauge conformal combination; `density_link` as the precedent for the named modulo) | `82e3ede6cf` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md` (lensing potential; `Phi_bg = -Lam r^2/6`, `Psi_bg = +Lam r^2/12`, slip `Lam r/2`; CANCELLATION PROVED: the Lambda column gives `DeltaSigma = 0` identically) | `1bf3e351ac` |
| `closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md` (the static reduction; `legH`; the Legendre value; lambda = 0 on shell) | `1897c6f44e` |
| `closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json` (the 258 points: `set`, `name`, `R`, `r_kpc`, `Mb_tot`, `yN` — the anchor inputs, read-only) | `6e95a92327` |
| `astra_63_push/CLOSURE.md` (the closure plan the lane's word is graded against) | `6d19b7f2a9` |

## The Lean closure

| file | commit |
|---|---|
| `fable_independent_2026/lean_2026/lake-manifest.json` (Mathlib `85e3a25e006c`), `lean-toolchain` (v4.34.0-rc2) | repo HEAD at run time |
| the 68 record modules of the import closure (listed module by module in `qw5r5_build.out`, SHA-256 in `qw5r5_anchors.out`) | repo HEAD at run time |

## This lane's own files

`FROZEN_CRITERIA.md` (`dad5e1ecf4`, alone, before anything else), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`qw5_slip_derive.py` + `qw5_slip_derive.out`, `qw5_slip_numbers.py` + `qw5_slip_numbers.out`,
`QW5_R5_SLIP_results.json`, `QW5R5.lean`, `build_qw5r5.py` + `qw5r5_build.out`, `qw5r5_run.out`,
`qw5r5_axioms.out`, `qw5r5_twins.out`, `qw5r5_anchors.out`, `twins/` (4) + `twins/controls/` (4).
Scratch: `_scratch/` (untracked, not committed).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
