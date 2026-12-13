# QW4_CHART_DENSITY — SOURCES

Lane QW4_CHART_DENSITY, qwen_4_push wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Every record file read for this lane, with the commit that last touched it on `main`. All read-only; no record
file was edited (the SHA-256 anchors in `qw4cd_anchors.out` confirm it for the import closure).

## Frozen statements and verdicts

| file | commit | what was taken |
|---|---|---|
| `closure_2026_12_11/SLP1_radial_slip/FROZEN_CRITERIA.md` | 569c877501 | the frozen question this lane answers |
| `closure_2026_12_11/SLP1_radial_slip/VERDICT.md` | 5e1eaeef71 | the word RADIAL EQUATION FIXES c = 0 (PROVED, scope) and its named open steps 1-4; verbatim quotes in FROZEN_CRITERIA.md §0 |
| `closure_2026_12_11/SLP1_radial_slip/SLP1_STATEMENTS_FROZEN.txt` | 5e1eaeef71 | the 12 frozen statements, read to avoid restating any of them |
| `closure_2026_12_11/TPS1_two_potential_static/VERDICT.md` | 1165c5e576 | the slip Lambda r/2 + c/r^2 and the free c |
| `closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md` | 1897c6f44e | the exact static density, the Legendre elimination, `lmatstar` |
| `closure_2026_12_11/HIL1_hilbert_variation/VERDICT.md` | ca4a122ffc | Hilbert's variation on the chart, the admissible classes |
| `closure_2026_12_10/BHS1_black_hole_solution/RESULT.md` | 5d86eb3910 | addendum A6 (the matter density `Ldens` and the stress `Tm`) |
| `astra_63_push/radial.py` | 24b957ae51 | the record's own sympy derivation of the radial equation; rerun unmodified as the control, not edited |

## Lean sources read and imported (read-only)

| file | commit | role |
|---|---|---|
| `closure_2026_12_11/SLP1_radial_slip/SLP1_Defs.lean` | 569c877501 | `SLP1.Dbulk`, `SLP1.Erad`, `SLP1.weak`, `SLP1.E1`, `SLP1.PhiS/PsiS` — the target of the chart-density identity |
| `closure_2026_12_11/SLP1_radial_slip/SLP1_Main.lean` | 5e1eaeef71 | `SLP1.dbulk_dA`, `SLP1.weak_first_order` (reused, not re-proved: DEPARTURES D2) |
| `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Defs.lean` | f61d6e910c | `SRA1.scf`, `SRA1.sGf`, `SRA1.legH`, `SRA1.lstar`, `SRA1.SData`, `D6` |
| `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Geom.lean` | 1897c6f44e | the proof pattern of the geometry tables (lowered metric, Christoffels, Ricci) that `QW4CD_Geom.lean` follows |
| `closure_2026_12_11/TPS1_two_potential_static/TPS1_Defs.lean` | 9bd403df99 | the two-potential density and the dust source added by hand |
| `closure_2026_12_11/TPS1_two_potential_static/TPS1_Equations.lean` | 9bd403df99 | imported through `SLP1_Defs` |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Defs.lean` | ca4a122ffc | `HIL1.LEH`, `HIL1.sq`, `HIL1.low`, `HIL1.GamG`, `HIL1.RicG`, `HIL1.RsG`, `HIL1.Field` |
| `fable_independent_2026/lean_2026/BHS1/Variations.lean` | 4f1eb516e7 | `BHS1.A6.det4`, `cof`, `gl`, `Sg`, `D6`, `isOpen_D6`, `Ldens`, `Tm`, `Jet` |
| `fable_independent_2026/lean_2026/BHS1/Covariant.lean` | 4252c0f0ea | `BHS1.A5.X`, `pd` and the `pd0/pd1/pd2/pd3` locality lemmas, the `hd_step`/`hd_close`/`fs_close` macros |
| `fable_independent_2026/lean_2026/FEQ1/…` (`FEQ1_Defs.lean`) | see `qw4cd_anchors.out` | imported through the closure |

## Inherited scratch (not committed, not a deliverable)

`_scratch/` holds the stopped session's reading copies (`SLP1_Defs/SLP1_Main`, `TPS1_Defs/TPS1_Equations`,
`SRA1_Defs/SRA1_Geom/SRA1_Legendre`, `HIL1_Defs`, `FEQ1_Defs`, `Covariant.lean`, `Variations.lean`,
`RADIAL.md`, `build_slp1.py`, `slp1_source_sympy_check.out`) plus two scratch probes
(`qw4_lead_tables.py/.out`, `probe_jets.py`). They were read as prior reading; nothing in them is a result of
this lane, and the planted values they suggested were re-derived here from scratch by
`cd_sympy_check.py` and re-proved in Lean.

## Off-record arithmetic

No network was used. Every number in REPORT.md comes from a committed script: `cd_sympy_check.py`
(`cd_sympy_check.out`, rational arithmetic), the Lean build (`qw4cd_build.out`, `qw4cd_axioms.out`,
`qw4cd_twins.out`) and `QW4_CHART_DENSITY_results.json`. The two footings (canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2) are not used anywhere in this lane: every statement is in the record's units
(a0, K, mu, Lam free); nothing is pooled.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
