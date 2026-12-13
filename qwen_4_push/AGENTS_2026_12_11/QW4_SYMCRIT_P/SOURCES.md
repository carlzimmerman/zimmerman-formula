# QW4_SYMCRIT_P — SOURCES (every record file read, with commit pin)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Pins are `git log -1 --format=%h -- <path>` at the time of the run (the shared branch `main` moves; the anchors of
the Lean import closure are in `qw4_symcrit_anchors.out`, before = after).

## Brief and wave

- `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` — 393f0a9049
- `qwen_4_push/AGENTS_2026_12_11/WAVE_STATUS.md` — read (row QW4_SYMCRIT_P: "no folder; fresh")

## SRA1 (the citation this lane removes)

- `closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md` — 1897c6f44e
- `closure_2026_12_11/SRA1_static_reduction_from_action/FROZEN_CRITERIA.md` — read
- `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_DESIGN.md` — read (numbered points 1 and 9)
- `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Defs.lean` — f61d6e910c (the definitions used:
  `sGf`, `sP`, `sj`, `lmat`, `lgrav`, `lred`, `Wlaw`, `legH`, `pstar`, `Rem`)
- `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_STATEMENTS_FROZEN.txt` — read (statement shapes
  `Ldens_static`, `LEH_static`, `total_static`, `pvar_value`, `pvar_equations`, `P_eq_iff`, `EPj_static`)
- `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Geom.lean` — read (the pattern for the closed-form
  Christoffel/Ricci tables; not modified)

## TPS1

- `closure_2026_12_11/TPS1_two_potential_static/VERDICT.md` — 1165c5e576 ("Symmetric criticality stays cited")

## HIL1 (the Hilbert density and the variation class)

- `closure_2026_12_11/HIL1_hilbert_variation/VERDICT.md` — ca4a122ffc
- `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Defs.lean` — ca4a122ffc (`sq`, `RsG`, `LEH`)

## FEQ1 (the field-equations pattern)

- `closure_2026_12_11/FEQ1_field_equations/FEQ1_Defs.lean` — 5d9e2a370b (`cj`, `Ldens` evaluation, `sq`, `pd`)
- `closure_2026_12_11/FEQ1_field_equations/FEQ1_Main.lean` — 5d9e2a370b (`total_variation`, `field_equations`,
  `mvar_nontrivial`; the pattern for a stationary-iff-densities theorem)
- `closure_2026_12_11/FEQ1_field_equations/FEQ1_STATEMENTS_FROZEN.txt` — read

## BHS1 (the record's chart densities and slot derivatives)

- `closure_2026_12_10/BHS1_black_hole_solution/BHS1_A6_S18_PATCH.md` — c5282d496c (the A6 inventory and the
  `HilbertVariation` premise)
- `fable_independent_2026/lean_2026/BHS1/Variations.lean` — 4f1eb516e7 (the record `Jet`, `Ldens`, `Tm`,
  `var_G`, `var_dG`, `var_T1`, `var_T2`, `var_P`, `var_dP`, `var_lam`, `ELg`, `ELT`, `ELP`, `ELlam`, `D6`, `pd`)
- `fable_independent_2026/lean_2026/BHS1/Covariant.lean` — read for the chart `X`, `Tc`, `pd`, `gi`, `g` (through
  the import closure; anchors in `qw4_symcrit_anchors.out`)

## QX17 / QX17B (the cited covariant form)

- `closure_2026_11_06/QX17_covariant_field_equations/RESULT.md` — 70bbb84f45 (section 2: E1-E4 and the T^Q, T^W,
  T^P stresses; section 5: the 2+1 method with n.P = 0 imposed by P = h.V)
- `closure_2026_11_06/QX17B_adm_lean_solutions/FROZEN_CRITERIA.md` — read (S-sph: "reduce the action (symmetric
  criticality)")
- `closure_2026_11_06/QX17B_adm_lean_solutions/RESULT.md` — 5be3a0d572
- `closure_2026_11_06/QX17B_adm_lean_solutions/sph_reduce.py` — c3cebe6cd6 (the areal-gauge reduction and the
  E_N/E_B/E_p projection identities; the template for the comparison)

## Build pattern

- `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` — 5e1eaeef71 (adapted to REPO depth three levels)

## Not read / not used

No other lane's folder was read for numbers; no sibling result was consumed. The record's lakefile, root ELV1.lean,
DRV1 files and every record file were left untouched (`qw4_symcrit_anchors.out`: 59 sources unchanged).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
