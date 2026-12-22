# PKW3 departures (after CANDIDATES.md, b31b112cf7)

1. **Controls repaired before any test ran.** The two-body control first subtracted each body's lone pull from the wrong side; the comparison with quick_look's e(u) first ran outside the range quick_look had fitted (there the two part, as they may). Inside it they agree within 0.9 per cent. The own basis for e(u) was changed once, so that the extra part alone is right to 0.7 per cent up to pulls of 1e8 a0 (needed for the Sun).
2. **An error in BLW3 found here.** BLW3's member S gave extended bodies too much pull when windows of ALL widths count: its grid was too coarse for windows narrower than about 0.15 scale lengths. At 4/3 scale lengths it said +8 per cent (its "-0.034" in the dwarf rows); right is 0.000. At 4 lengths +20; right +8. A 3-D sum confirms the new numbers. BLW3's ultra-faints with S cut at 24 pc move from +0.129 / +0.130 to +0.188 / +0.190 (median over the rows there, EFR1's boot median here). No BLW3 word changes, and its clusters, neighbours and Sun come back here within 1 per cent. BLW3's files are not touched.
3. **Third cut added:** the dwarfs were also run with the cut the clusters ask for (K). This is the candidates' own rule ("24 pc unless the clusters ask for another"), so K decides, not 24 pc.
4. **Clusters:** the Milky Way in the windows was left out (it moved BLW3's least L by 0.07 pc). On alt the margin to the line is smaller than 1 pc.
5. **Clouds, their sizes and the star layer** in part 7 are from memory, PROVISIONAL; all stars are taken as 1 Msun.
6. **Wide binaries among stars** use an even medium, not single stars.
7. `pkw3_extra.py` is post hoc: the width grid moved, to see how firm 90 pc is.
8. **MUTATE** is `pkw3_control.py` only (15 FAIL, exit 1).
