# OPR4 patch for the spine, row S12d (proposal, NOT APPLIED)

From OPR4 (criteria c281a266fa, see `RESULT.md`). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41
and L* are FITTED. The row's word belongs to the spine's owner lane. OPR4 proposes no change of word: **OPEN**.

## Checklist, row S12d: proposed text

1. (b) DONE for the row's sector (P = 0, one chart). FEQ1 proved the variation of gravity, clock, P and multiplier;
   OPR4 added ordinary matter (`OPR4.field_equations_matter`, `field_equations_screened`). With the clock in free fall
   the equations are Einstein's (`screened_is_einstein`). The static post-Newtonian expansion is in Lean
   (`ricci_static`, `static_held_iff`, `static_fall_iff`, `pn_00`, `pn_ij`, `ppn_static_iff`).
   **New item 1b, (b):** the linear moving-source expansion (PNX1's D2: alpha1 = alpha2 = 0 with a free clock) is still
   sympy.
2. (a) DONE: `OPR4.radial_stationary_iff`, `km3_stationary_iff`.
3. (a) DONE: `OPR4.quad3_stationary_iff`, `quad3_plane_wave`.
4. (c) unchanged: zeta1, alpha3, Nordtvedt, Mercury cited.
5. (d) unchanged: a clock held against a moving source needs a postulate (candidate P18M, not adopted). Add: with a
   free-falling clock (A) needs none (`screened_is_einstein`), so the deciding calculation is whether (A)'s clock
   relaxes to free fall around a moving body.
6. (a) DONE for sources at rest, with P14: `OPR4.static_held_iff`, `pn_00`, `held_superpotential`,
   `held_point_expansion`, `held_not_ppn`.

## Row S12d, theorem column: proposed change

Replace `PNDerive.coeff2_zero` by `OPR4.coeff2_zero_iff` and `OPR4.ansatz_order2_iff`. The old lemma's hypothesis is
false on the row's own trial solution (`OPR4.ansatz_meets_repaired_not_old`; found first by NVA1), and no result rests on it.

## What still blocks the row

Items 1b, 4 and 5. Only item 5 needs a postulate.
