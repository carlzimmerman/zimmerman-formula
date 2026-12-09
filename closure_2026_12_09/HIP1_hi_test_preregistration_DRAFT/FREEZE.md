# HIP1 freeze (2026-12-09): the target subset for a resolved-HI test of gate G10c

This commit freezes, before any resolved HI data exist for these objects, the rule that picks the targets, the picked
subset, its reserves, the statistic and the per-object error model. It is written for a short public design note
(HIP1, built in this folder after this commit). Carl asked for the note on 2026-12-09.

## What is frozen

- `plan/hip1_plan.py` (no network; reads committed record files read-only, paths relative to itself) and its outputs
  `plan/plan_numbers.json` and `plan/targets_ranked_97.csv`. Re-running the script reproduces both files byte for byte.
- **Parent sample:** the 105 gas-rich ultra-diffuse galaxies (HUDs) of gate G10c, as listed in
  `deepseek_push/AGENTS_2026_12_09_WAVE8/RHI_MEASURE/targets_105.csv`. 8 already have resolved HI on record and are not
  targets; 97 remain.
- **Feasibility ranking:** beams per HI radius at the facility's kinematic beam (raw Wang+2016 size-mass radius from
  SMR1's `rows.csv`), integrated flux, optical inclination window and declination. The current residual is never used
  to order targets.
- **Stratification rule:** split the 105 at the quartiles of HCR1's canonical J-corner residual (`hcr1_table.csv`,
  column `D_B_can_J`); in each quartile take the four best-feasibility unresolved HUDs with optical inclination in
  [40, 80] deg. That gives 16 targets (`in_subset = 1`).
- **Reserves:** in each quartile, the next two best-feasibility HUDs meeting the same window (`reserve = 1`). A
  substitute must come from the same quartile as the target it replaces.
- **Footings:** the subset is chosen on the canonical footing. Alt-footing numbers (`D_B_alt_J`) are printed beside and
  never pooled.

## What is not decided here

- Whether resolved data for this subset count as PRX1's D10c. PRX1 (adopted by Carl's decision 2026-12-09b) names
  "resolved 2D HI ... for HUDs of the 105, at least 12 objects". Grading these objects under D10c's line, and so
  touching G10c's word, needs Carl's separate decision. Until then any result here is information.
- Every facility number in the script is nominal and TO CONFIRM with the official calculators. No fetch was made.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing; changes no gate word.
