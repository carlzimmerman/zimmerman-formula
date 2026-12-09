# TVS1 criteria: the smooth two-variable screen (PRE-REGISTRATION, no number)

Written 2026-12-09, before any TVS1 script, fit or number. This file is committed alone.
It adopts nothing and changes no gate word. kappa = 1/2 and 5.41 are FITTED. Footings are
never pooled. Cold dark energy is the record's gravitating field component, never a particle.

## The question

The record names exactly one ungraded door: a **smooth two-variable screen**.

- `JGS1` (RESULT): "Open door named, not graded: a smooth two-variable screen."
- `ALT1` (RESULT): "Not covered: screens that switch on two variables, or on non-local
  quantities (environment, history)."

TVS1 asks: does a smooth two-variable function S(X, Y) exist that screens the Solar System
(Cassini/planets) and Pal 4 (G6's central reading) while leaving the wide binaries boosted
(G2) and the dwarfs/SPARC boosted (G10a), with 0 ≤ S ≤ 1 everywhere?

## Why it is not on record

Every one-variable key is closed: tide (C5 ghost, QUMOND instability, S' obstruction, G6
monotone squeeze), field value (17 AU cap), matter-only (screens UGC 4483), length (G2/G6
squeeze), acceleration and the rest (ALT1 alternates). The two-variable product and the
non-local/formation keys are the only classes ALT1 does not exclude. TVS1 grades the smooth
two-variable class.

## Stage A (feasibility, no data grade)

Basis: total-degree-d polynomial in (x, y) with x = log10(size / m) and y = log10(T / s^-2),
scaled to [-1, 1]; a second basis with y = log10(g_ext / m s^-2) is reported beside. d runs
1 to 6. The domain is the **per-object points**, not the rectangles of the band table:

- Solar System planets (Mercury-Saturn): `ALT1` table, screened, S ≤ 0.02.
- Wide binaries 2-30 kAU, 0.5-2.5 Msun: the DLC1/DR4 bin rows, boosted, S ≥ 0.98.
- Pal 4: `PAL1`/`P4R1` rows, screened (central reading), S ≤ 0.02.
- Dwarfs (24): `ALT1`'s list, boosted, S ≥ 0.98.
- SPARC outermost, g_bar < a0 (153): `QMD1`'s rows, boosted, S ≥ 0.98.
- Constraint 0 ≤ S ≤ 1 on a 60 × 60 grid over the full domain.

Words: **FEASIBLE IN THIS BASIS** / **INFEASIBLE IN THIS BASIS**. A feasible degree is
reported with its coefficient count.

## Stage B (only if Stage A is feasible)

Grade the screen on the record's own rows with the record's own graders: G1 (Cassini),
G2 (DR4 seven bins and Arm A's band), G3 (planets/PPN), G6 (Pal 4), G10a (SPARC), G12 (MW).
The polynomial's coefficient count is the fitted-parameter count. A screen with more than 6
coefficients, or one that needs a notch narrower than 0.2 dex, is **REJECTED AS THEATRE**
unless it has a physical parameter count ≤ 2.

## Kill conditions (frozen)

1. **Stage A infeasible at total degree ≤ 6 on the per-object points** → the word is
   **NO SMOOTH TWO-VARIABLE SCREEN IN THIS BASIS**. The door closes for polynomials; a
   different smooth basis is a new lane with its own criteria.
2. **A feasible fit with degree ≥ 10 or a notch < 0.2 dex** → **REJECTED AS THEATRE**.
3. **No action realization** → G8 is **NOT GRADED FOR THIS COMPLETION**; the screen is a
   phenomenological completion and every row it touches prints that beside its word.
4. **Any row graded by rewording** → the lane is void. A gate's word changes only by Carl's
   dated decision.

## The band-level probe already run (post hoc, NOT the grade)

`tools/probe_twovar_screen.py` asks the rectangle relaxation of Stage A: S ≤ 0.02 on the
screen bands, S ≥ 0.98 on the boost bands, 0 ≤ S ≤ 1. It is **INFEASIBLE** for a total-degree
1-6 polynomial in (log size, log T) and for a 1-D polynomial in log size up to degree 9.
The rectangles overstate the domain (a system's size and tide are correlated), so this says
only that the rectangle version is too strong for a low-degree polynomial. The per-object
test above is the grade.

## Files and provenance

- `closure_2026_12_08/JGS1_joint_gate_search/RESULT.md` (the open door named).
- `closure_2026_12_08/ALT1_screen_alternation_g2_g6/RESULT.md` (the bands and the switches).
- `closure_2026_11_xx/PAL1_outer_halo_globulars/`, `closure_2026_12_08/P4R1_pal4_robustness/`.
- `closure_2026_12_07/QMD1_qumond_sparc_exact_field/qmd1.out` (the 175 curves / RAR).
- `closure_2026_12_02` DR4 wide-binary bins; `DLC1` for the Devine catalogue.

No fetch. No new data. Information only. Adopts nothing. Changes no gate word.
