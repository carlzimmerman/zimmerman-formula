# A switch whose push does not bunch matter (27 December 2026)

**FOUND by the lines fixed beforehand, on both footings and in two programs, FRAGILE. There is a way to weigh matter without the push of the switch bunching it. No galaxy lost its steady pull in 84 runs, against about one in six before. Light, clusters, groups, ellipticals and discs inside clusters all come out right as well.**

**It is fragile in the very thing it was made for: with the step half as wide one program goes just over my bunching line (0.335 against 0.3), and so do waves longer than the ones I had fixed (up to 0.66). Below 1 the heat of the gas still wins, and nothing I tried reached 1. The old switch reaches about 8.**

**What it is:** the clock no longer looks at the matter on the spot. It weighs **all matter inside the closed surface of equal potential** through a place, as a body falling freely with it would. On below 10^12.32 Msun, off above 10^12.72.

**What it costs:** the rule is not local. A whole surface is weighed at once. I give an energy for it, and the push follows from that energy, but no local action. Without one it is a recipe, not a theory. (Since then: [a near one](../local/README.md).)

**How firm:** not a full three-dimensional run. The bunching test looks at waves on round lumps, the galaxies are round and alone. A third try after a failure, with known data. The rule was changed three times by hand before the runs it was graded on, each time because a by-hand check showed a new way to bunch matter ([LINE_SMOOTH.md](LINE_SMOOTH.md) says when and why). The third change came after I had read the bunching tests, before any run of a galaxy inside a cluster. Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## Why the old switch bunched matter, and why no switch of its kind can help it

The old clock read pull and tide at the place itself. Put a short wave of matter there: the pull does not notice, the tide does. The clock's energy must then nowhere bend downward as matter gets denser, or matter gains by parting into dense and thin. But the energy has a ceiling, and a curve with a ceiling that never bends downward can only fall or stay level. So a safely ON place stays ON whatever is added, and a safely OFF place stays OFF. Both reach the same state when enough is added. It would have to be ON and OFF.

**So every switch that reads pull and tide on the spot, and has a safe ON and a safe OFF at the same pull, bunches matter somewhere.** Shown by hand, not in Lean. Two ways out: read no tide, and then a galaxy inside a cluster cannot be told from the cluster. Or do not read on the spot.

## Three more traps, found by hand

1. **Only the tide across the pull** ([across_by_hand.out](across_by_hand.out)). Harmless in lone galaxies. But where a group turns from ON to OFF, matter would still part into columns, by 1 to 13 times its heat.
2. **The wall** ([wall_by_hand.out](wall_by_hand.out)). If the cold pull is switched first and the law after it, the price is highest half way. The push then points outward inside the turning shell and inward outside it, and drives matter into a wall. **Way out:** where the switch is on by h, take h parts of the law's action and 1 - h parts of ordinary gravity's. No new number.
3. **The neck** ([neck_by_hand.out](neck_by_hand.out)). A galaxy's surface inside a cluster opens at one point. The whole edge hangs on the potential there, so matter is drawn to it as if 1.5e12 to 1e13 Msun sat there. **Way out:** law and price, too, count only the pull less the mean pull on what is inside. No new number. A galaxy in a cluster then keeps the full law inside its surface.

## The graded row ([grade_smooth.out](grade_smooth.out))

| canonical / alt | program one | program two | word |
|---|---|---|---|
| **N, bunching:** energy the push gains over what heat costs (line 0.3) | 0.289 / 0.285 | 0.101 / 0.096 | PASS |
| the same, old switch (control, must fail) | 7.7 / 7.5 | 8.7 / 8.3 | FAILS, as it must |
| **W, wall** (line 0.3) | 0.10 / 0.15 | the same page | PASS |
| **R, lone galaxies lost,** three draws of spins | 0 of 21 / 0 of 21 | 0 of 21 / 0 of 21 | PASS |
| **H2, how late** galaxies form (line 10 per cent) | +11 / +11 | +10 / +10 | STRAINED, PASS |
| **H3, both pulls at once** | 0 of 7 / 0 of 7 | 0 of 7 / 0 of 7 | PASS |
| **C, push at the edge** | 0 km/s | 0 km/s | PASS |
| **L, light round lone galaxies:** chi-square for 7 (ordinary halo 6.9, law alone 38 to 45) | 3.9 / 4.7 | 5.1 / 5.2 | AGREES |
| **T, groups and clusters,** worst miss in errors | 0.5 / 0.8 | one reading | PASS |
| **E, ellipticals,** miss in errors | 1.3 / 1.2 | 0.7 / 0.5 | PASS |
| **Z1, share of its zone** a galaxy keeps in a cluster | 0.008 / 0.006 | 0.005 / 0.004 | SAFE |
| **Z2, Z3, how fast discs inside clusters turn,** miss in errors | 0.2, 0.2 / 0.2, 0.2 | 0.2, 0.3 / 0.2, 0.4 | PASS |
| **P, push on the gas of clusters** over its heat (line 0.3) | 0.11 / 0.13 | 0.11 / 0.12 | PASS |

**Rows** (all graded in both programs and on both footings):

| row | word | what moves |
|---|---|---|
| step 0.2 lower | FOUND | 1 of 7 lost, 10^11.5 Msun, whose zone the step then cuts |
| step 0.2 higher | FOUND | nothing |
| **step half as wide** | **NO: N** | program one 0.335 / 0.333, program two 0.158 / 0.152 |
| finer clock, finer cold matter | FOUND | nothing |
| light or heavy stars; clusters of 1e14 and 10^14.5 | FOUND | nothing |

The rows that move the step have their own N, W, E and T ([rows_rest.out](rows_rest.out)). My first grading had left them at the main row's numbers and said "no row changes it". That was wrong.

**No vote:**

- **Longer waves** ([long_waves.out](long_waves.out)). My line stops at one e-fold in radius, and program one's greatest number sits right at that end. At 1.5 e-folds it is 0.38, at 5 it is 0.66. Had I fixed longer waves beforehand, N would read STRAINED and the word NO. Single bumps wider still do not grow: at most 0.39, the old switch about 4 ([wide_waves.out](wide_waves.out)).
- **Without the free fall** (trap 3): the push at the neck is 1.8 to 2.3 times the heat of the gas, and discs in clusters miss by 1.4 to 1.9 errors.
- **Heavier galaxies:** at 10^11.75 Msun the pull at 100 kpc is 1.02 to 1.27 of the law's, at 1e12 1.7 to 1.9. The step stands inside their zone. Such lone galaxies should lose the law from about there on.
- **Light, one survey alone:** DECADE STRAINED (chi-square 16 to 17 for 7), KiDS AGREES.
- **Discs inside clusters** keep the law's pull to 20 kpc from 10^10.5 Msun on. At 1e10 Msun it is 13 to 39 per cent low at 20 kpc and 48 to 74 per cent low at 30. That can be looked for.

## Known answers ([known_smooth.out](known_smooth.out), [known_clusters.out](known_clusters.out))

- With the new options off `weigh.c` gives an old run back digit for digit. The push from the program against the energy added up again: within 0.3 per cent.
- A lone galaxy's pull in both cluster programs: within 0.03 per cent. Same bodies in both: neck and edge within 1.3 per cent, pulls within 0.9.
- The push at the neck, one program from a formula, the other from adding up the energy again with a small lump there: within 4 per cent in two of three cases. **In the third 18 per cent, over my line of 10,** on a grid of 400 cells. With 800 cells 0.080 and 0.080. The graded runs used 600.

## What it means

- **The weak point of the last page is gone in these runs.** There the push threw out about one galaxy in six.
- **The switch now has a shape that can be calculated further.** The next hard question is a local action whose switch does this, or a proof that there is none. **Looked for the same day: [found, at a price, fragile](../local/README.md).**
- **Then a full three-dimensional run.** Only that can say whether anything bunches.
- **No win for the law.** Ordinary halos fit the same light (chi-square 6.9 against 3.9 to 5.2, not a real difference). Two ends of the step, a mark, a kick and the cold share are set by hand.
- **Kappa is not derived.** Nothing here touches it.

## What I had expected

FOUND 0.25, FOUND STRAINED 0.4, NO 0.35: the least likely word came. N PASS 0.8: right. P PASS 0.35: came, after the free fall was put in. H2 STRAINED in program one 0.9: right.

## Slips and limits

- **Program two for lone galaxies first ran the OLD clock.** Its worker processes loaded the old file. I noticed because every number was the old page's, digit for digit. All its rows were thrown away and run again, with a check against it: 0 of 306 stored tables equal the old ones ([not_the_old_clock.out](not_the_old_clock.out)). No number here comes from them.
- **Round and alone.** Galaxies gather as round shells with no neighbours. By hand the neck towards an equal neighbour at 1 Mpc lies at 550 to 590 kpc, outside their zones, and a small companion inside a big galaxy's zone meets no edge, because both sides are on ([nested_by_hand.out](nested_by_hand.out)). Merging galaxies, filaments and groups that are still gathering were not looked at.
- **Near the neck** the push grows without end as one looks closer, like that of a point. It passes the heat of the gas only within 0.1 kpc (1e10 Msun) to 3 kpc (10^11.5 Msun) of that point.
- **N, l = 1:** program one's largest number comes from waves for which I had not taken off the mean pull, though the rule asks for it. With it taken off l = 1 gives 0.145 and the greatest is l = 2 with 0.21 ([bunch_free.out](bunch_free.out)); half as wide 0.19 and 0.26. That would pass, but it came afterwards and has no vote.
- Both ends of the step are set by hand between lone galaxies and the lightest measured group.
- As before: galaxies have today's sizes from the start, no stars blow gas out, seven ellipticals, one cluster mass at a time.

## Files

Lone galaxies: `../weigh.c` with `runs_smooth.py` ([out](runs_smooth.out)), `second_smooth.py` ([out](second_smooth.out)). Bunching: `bunch_one.py` ([out](bunch_one.out)), `bunch_two.py` ([out](bunch_two.out)). Galaxies in clusters: `clusters_one.py`, `clusters_two.py` ([out](clusters_smooth.out)). Ellipticals and groups: `heavies_smooth.py` ([out](heavies_smooth.out)). Light: `light_smooth.py` ([canonical](light_smooth_canonical.out), [alt](light_smooth_alt.out)), `../second_light_weigh.py` ([out](second_light_smooth.out)). Rows and waves beside: `rows_rest.py`, `long_waves.py`, `wide_waves.py`, `not_the_old_clock.py`. Grades: `grade_smooth.py`.
