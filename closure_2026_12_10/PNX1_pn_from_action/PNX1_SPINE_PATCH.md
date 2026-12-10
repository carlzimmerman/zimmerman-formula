# PNX1 spine patch for DRV1 (rows S12c, S12d, gap (iv), G3/G4/G9 link columns, P13)

Source: `RESULT.md`. Counts unchanged: 34 rows; 26 PROVED, 5 PROVED (PARTIAL), 2 POSTULATE, 1 POSTULATE-FITTED,
0 COMPLETE-WITH-NUMERICS, 0 NOT FORMALIZED. Words unchanged; residuals narrow. Information only.

## SPINE.md

**Row S12d.** Keep the word **PROVED (PARTIAL)**.
- Theorems column, append: "; (PNX1) `PNX1.TQ_zero_at_one`, `PNX1.charge_zero_at_one`, `PNX1.rhoQ_formula`,
  `PNX1.static_ppn_unique`, `PNX1.zetas_zero`, `PNX1.xx_consistent`".
- Statement column, append: "(PNX1) the PN field equations of form B's own covariant action (A) (QX17 RESULT.md:21),
  varied by sympy from sqrt(-g) R with the full 4-metric's Christoffel symbols (no ADM split assumed). Screened
  regime with a free clock: K(Q)'s stress vanishes at Q = 1, so the equations are Einstein's. Static 1PN gives
  gamma = beta = 1, xi = zeta2 = zeta3 = zeta4 = 0 (unique solution of the derived coefficient equations). The
  action has no alpha_c a^2 or c2 term, so A2's KM3 density is its alpha_c -> 0 khronometric neighbour (beta = 1 for
  every alpha_c)."
- Residual, replace (a) and (d) by:
  - "(a) the variation of the covariant action is sympy (PNX1), not Lean: Mathlib has no Lorentzian curvature of a
    general metric;
  - (d) zeta1 and alpha3 follow from 'the screened equations are Einstein's' plus GR's literature PPN; the Nordtvedt
    and Mercury combinations are literature;
  - (e) a clock held against a moving source is INCONSISTENT without a holding force (PNX1 S-hold / U-hold: NOT
    DERIVABLE; missing: the P-sector's khronon current / rule 6's standing clock);
  - (f) the static held clock adds a Helmholtz mu_K^2 term (not PPN form)."

**Row S12c.** Keep the word **PROVED**.
- Theorems column, append: "; (PNX1) `PNX1.khronon_alpha2_eq_closed`, `PNX1.khronon_vs_km3`,
  `PNX1.fj_undefined_at_action`, `PNX1.derived_zero_at_c14_zero`".
- Statement, append: "(PNX1) alpha1 = -4 c14 and alpha2 = alpha2closed are DERIVED for the khronon (sympy, moving
  source, Foster-Jacobson and GR controls; K_B drops out). KM3's BPS form differs at second order. At form B's
  constants (c14 = c2 = 0, screened) alpha1 = alpha2 = 0 directly; the FJ / closed / BPS denominators vanish there."
- Postulate column: "P13 (c_T only)".

**Link columns.**
- G3: residual becomes "the variation is sympy (PNX1), not Lean; V3W numerics".
- G9: add `PNX1.derived_zero_at_c14_zero`; residual "FJ formulas no longer needed for alpha1, alpha2 (PNX1); AX1
  leaf tilt number".
- G4: unchanged.

**Gap (iv).** Append: "PNX1 (`../PNX1_pn_from_action/RESULT.md`): the PN equations of action (A) itself are derived
by sympy to the PPN orders. In the screened regime they are Einstein's (gamma, beta MATCH KM3; alpha1 MATCH;
alpha2 MISMATCH in formula with KM3 and P13, whose constants form B's action does not contain; derived alpha2 = 0
passes). The held-clock moving case is NOT DERIVABLE."

## POSTULATES.md

**P13**, status column: replace with "POSTULATE for c_T^2 = 1/(1 - c13) only (literature). alpha1 and alpha2 are
DERIVED for the khronon by PNX1 (sympy, FJ control); their reduction under the map is PROVED."
