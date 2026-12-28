# WCN1: corrected versions of the published wide-pair notes

2026-12-24. Prepared for Carl to check. **Nothing is deposited by this lane.** Information only: adopts nothing, moves no gate word. The registered label
stays UNDECIDED on both footings; kappa = 1/2, 5.41 and L* are FITTED; the footings (canonical / alt) are never pooled.

The audit of 23 December ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)) found eight published notes that need a word. This lane writes the corrected versions.

## Rules, fixed before the reruns

1. A corrected note is the published source with a box on page one and marks at the wrong sentences. Everything else stays word for word, and a program checks that. No new finding is added.
2. Every number in a box is read by program from an output file in the repository.
3. Two published sets of made-up skies lacked the catalogue's cut on pairs that move too fast: `dmu < 0.44428 plx^1.5 / sqrt(theta) + 2 sigma`, with the brighter star's parallax
   (`prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py`). They are made again with it, and with nothing else changed:
   - DR4TIA1's skies (WBN1, section 2): all populations and the planted boost of 1.10, on the lane's own seeds; and the populations once more on new seeds as a check;
   - DR4RVV1's forecast (WBN1, section 8): all hypotheses, on the lane's own seeds;
   - DR4TD1's second path (WBD1, section 3), on its own seeds.
4. The published words are read again by each lane's own frozen rule. If a rule gives another word, the note says both.
5. If a rerun disagrees with the audit's number by more than its own scatter allows, the rerun counts and `CORRECTIONS.md` is mended.
6. No kit is run with `--publish`. A new version goes up only on Carl's own yes, one dated decision file for each record.
