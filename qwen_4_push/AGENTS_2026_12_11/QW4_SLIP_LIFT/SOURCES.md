# QW4_SLIP_LIFT — SOURCES

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED. All record files read here; none edited. Copies of the Lean/Markdown sources sit in
`record_copies/` with the SHA-256 of the record file preserved (checked: `SLP1_Defs.lean` =
`88e3a39148dc9783…`, the value frozen in SLP1's own FROZEN_CRITERIA).

| file | role | commit pin (last commit touching it) |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | the shared wave brief (house rules, words, commit discipline) | read at lane start |
| `closure_2026_12_11/SLP1_radial_slip/VERDICT.md` | SLP1's word and its four named open steps | 5e1eaeef71 |
| `closure_2026_12_11/SLP1_radial_slip/FROZEN_CRITERIA.md` | SLP1's frozen question and statements L1-L5 | 5e1eaeef71 |
| `closure_2026_12_11/SLP1_radial_slip/SLP1_Defs.lean` | `Dbulk`, `Erad`, `weak`, `E1`, witnesses (reused unchanged) | 5e1eaeef71 |
| `closure_2026_12_11/SLP1_radial_slip/SLP1_Main.lean` | `dbulk_dA`, `erad_eq_deriv`, `log_gap`, `weak_zero`, `weak_first_order`, `E1_slip`, `radial_fixes_c` | 5e1eaeef71 |
| `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` | the build pattern reproduced (REPO depth three levels) | 5e1eaeef71 |
| `closure_2026_12_11/SLP1_radial_slip/slp1_source_sympy_check.out` | SLP1's computer-algebra anchor (read for the K1 identity) | 5e1eaeef71 |
| `closure_2026_12_11/TPS1_two_potential_static/VERDICT.md` | TPS1's word (the slip constant `c` left free) | 1165c5e576 |
| `closure_2026_12_11/TPS1_two_potential_static/TPS1_Defs.lean` | `TVar`, `dS`, witness data | 1165c5e576 |
| `closure_2026_12_11/TPS1_two_potential_static/TPS1_Var.lean` | `tvar_weak`, `tvar_value`, `tvar_equations`, `tv_int`, `tv_off`, `tv_dint`, `tv_fund` (reused in the lift) | 1165c5e576 |
| `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Defs.lean` | `legH u = u - log(1+u)`, `lstar`, `lgrav`, `lmatstar` (the density's provenance) | 1897c6f44e |
| `fable_independent_2026/lean_2026/lake-manifest.json` | the Mathlib revision printed in the build log | repo HEAD at run time |

Repo HEAD at the start of the lane: `df14a818f8` (a sibling commit landed after SLP1's `5e1eaeef71`; the
record files above were unchanged between the two, verified by the build's anchor check).

No file of `closure_2026_*/**`, `astra_63_push/**`, `DRV1`, any lakefile, or any other lane's folder was
edited. The sibling lane `QW4_CHART_DENSITY` (SLP1's open step (ii)) was read only as `_scratch` presence;
nothing of it is used or claimed here.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
