# SHO41: changes made before the rules were frozen, and departures after

## Before (practice group, simulated speeds and images only)
1. The first star model used SPARC's rule (mass-to-light falling 0.03 dex per disc length). In the practice group the curves then turned 5 to 11 per cent faster than every law at 0.5 to 1 disc length, also where the pull is strong and the laws agree. These discs redden inward by 0.14 mag in g-r from 1.5 to 0.5 lengths, so mass-to-light rises by about 0.14 dex. The star mass now follows each galaxy's own colours. SHO39's SPARC numbers use the 0.03 rule (0 and 0.055 were checked there): a possible follow-up.
2. The sample cuts were loosened once (disc length 6 to 4.5 arcsec, tilt 40-75 to 35-78 degrees, central light 20 to 25 per cent, 5 to 4 bins) to raise the power, after counting galaxies only.
3. The first version of the "round centre" variant lost mass outside 1.5 disc lengths. Found because its effect did not shrink in galaxies with little central light. Fixed and recomputed.
4. The test copies first left a flat speed in bins cut for seeing. Fixed.
5. The roundness and the extra mass of the central light and a second gradient of mass-to-light were made free numbers after the simulations showed that Q2 leans on them.

## After
Nothing was changed in the scripts or the rules after 8784d2619e, and the locked group was fitted for the result once (`parts/opened.txt`). What the rules did not say, or what was added later:
1. **Not in the rules:** `p41_fit.py` moves the published flow distances (CosmicFlows-3, Hubble constant about 75) to 67.4, which raises those galaxies' predicted speeds by 5.5 per cent. The script was committed before the run, but the rules should have said so. Found by the second fit. Without it A = -0.67 +- 0.31 (its word would be LIKE THE ROUND RELATION) and B = -0.40 +- 0.52.
2. **Badly named in the rules:** the "ripple factor" also bends smooth inner curves by 2 to 3 per cent. It is a freedom of the inner shape, not only of narrow features.
3. Looks at the opened galaxies that decide nothing: `s41_after.py` (leftovers by radius; own star numbers for groups by pull; simulated samples with such differences) and `s41_choices.py` (the frozen fit without the two steps above and with a shorter noise length, one by one and together; all five splits with own numbers; crossed splits). The idea that groups of galaxies need different star numbers came from the opened galaxies themselves.
4. The second agent was given a second task after its first result was written down (`I1_independent/RESULT_FIRST.md`): to test that idea with its own code (`I1_halves.out`).
5. A third look at the opened galaxies that decides nothing: `s41_colour.py` (star weight free by 0.1 dex, following colour and star light; speed against tilt; the release's tilts against mine; the second fit's code with the same freedom). RESULT.md section 8, written after the review in `REVIEW.md` and corrected after a second one (`REVIEW_SECTION8.md`).
