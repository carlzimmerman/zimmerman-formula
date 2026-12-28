# A local action for the switch that weighs a whole surface (27 December 2026)

**FOUND, AT A PRICE, by the lines fixed beforehand, on both footings and in two programs, FRAGILE. There is an action, made only of fields and their slopes at one place, whose switch weighs all matter inside a closed surface.**

**The price:** a surface with a hole in it counts as heavy, two more lengths are set by hand, and small galaxies inside clusters lose the law much sooner than under the old rule.

**It is fragile where it matters.** With the reach twice as long (400 kpc) the word is NO on both footings, because discs inside clusters then turn too slowly. A smoothing twice as long gives NO on alt.

**How firm:** the action is written down by hand. Tested is what its switch weighs and what follows from that. Its own field equations were not solved, and nothing was run in motion.

Action, lines and by-hand checks first: [LINE_LOCAL.md](LINE_LOCAL.md) (committed before any program of this page). It follows on [the switch whose push does not bunch matter](../smooth/README.md). Not blind, not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## How a field at one place can weigh a whole surface

- **The matter inside is a flux.** Add up the pull through a closed surface and you have the mass inside. That is Gauss, and it is local.
- **The hard part is to know that it is one surface.** A field can be made constant along a surface, and then it reads the mean of anything on it. A mass is not a mean. One needs something that always adds up to the same number over one closed surface.
- **The turning of the surface's own normal does that.** Walk once over any closed surface and its normal turns through 4 pi, however bent the surface is. Its density is made of the first and second slopes of the potential.
- **So 1/M = (turning / 4 pi) / (flux / 4 pi G).** Both sides are made at one place and only averaged along the surface. The fields that do this have no time derivative, so they are not new waves. Written out in LINE_LOCAL.md, point 4.
- **The push comes with it.** It is the slope of the price with matter, handed back by the multipliers. Nothing in the action names a place, so momentum balances.

Tested with waves up to 50 per cent on galaxies, a group and a cluster: weight read from the surface against matter added up inside, **never off by as much as 0.005 per cent in about 20,000 waves** (7 parts in a million in five I looked at closely). This rests on two theorems of Gauss, so it checks my formulas and program, not nature.

## What is not the same as the old rule

1. **A surface with a hole counts as heavy,** because its normal turns by 0. Think of galaxies in a ring. In 320 made-up galaxies with companions and loose groups that happens in 4, and costs 0.02 per cent of the volume that should be lit, 2.4 at worst ([holes.out](holes.out)). Eight galaxies in a flat ring, the control: 7 per cent. With cells half as wide, 64 of the same cases: none with a hole ([holes_fine.out](holes_fine.out)).
2. **A smoothing length, 5 kpc here.** Without one, pairs of stars open tiny holes in a galaxy's surface: by hand about 0.2 per surface at 10 kpc ([turning_by_hand.out](turning_by_hand.out)). One is enough to turn it off.
3. **A reach, 200 kpc here.** The old rule weighed every surface in free fall. The surfaces of the galaxy and those of the cluster then cut through each other, and one field cannot have both as its level surfaces. **So that clause has no exact copy of this kind.** A potential with a finite reach feels the even pull of a far cluster less. It does the job, but only in part.
4. **Answers at once.** Like Newton's potential, within one slice of the clock's time. That needs the preferred slices the clock has anyway.

**So: not the same switch, a near one, with two more lengths set by hand.**

## Letters ([grade_local.out](grade_local.out))

| canonical / alt | program one | program two | word |
|---|---|---|---|
| **I, does it weigh** (line 2 per cent) | below 0.005 per cent | not asked | PASS |
| **N, bunching:** energy the push gains over what heat costs (line 0.3, FAIL above 1) | 0.656 / 0.634 | 0.682 / 0.653 | STRAINED |
| the same, waves up to one e-fold only, as on the last page | 0.265 / 0.261 | not told apart | would PASS |
| **Q, holes** (line 2 per cent) | 0.02 per cent | one reading | PASS |
| **Z1, share of its zone** a galaxy keeps in a cluster | 0.045 / 0.009 | 0.041 / 0.006 | SAFE |
| **Z2, discs inside clusters, middle,** miss in errors | 0.2 / 0.2 | 0.2 / 0.2 | PASS |
| **Z3, discs inside clusters, further out,** miss in errors (line 2, FAIL above 3) | 1.8 / 2.0 | 2.3 / 2.5 | PASS, STRAINED / STRAINED, STRAINED |
| **P, push on the gas of clusters** over its heat (line 0.3) | 0.07 / 0.11 | 0.07 / 0.10 | PASS |

Lone galaxies, their light, groups, clusters and ellipticals are not run again: in a round lump the weight is the mass inside r, the old one.

**Rows** (Z and P, both programs; cluster masses on this page are ordinary mass, all matter is 6.41 times that, so the main cluster of 10^14.25 is 1.1e15 Msun in all):

| row | canonical | alt | why |
|---|---|---|---|
| reach 100 kpc | YES, AT A PRICE | YES, AT A PRICE | |
| **reach 400 kpc** | **NO** | **NO** | Z3: 4.5 to 5.2 errors |
| smoothing 1 kpc | YES, AT A PRICE | YES, AT A PRICE | |
| **smoothing 10 kpc** | **YES, STRAINED** | **NO** | Z3: 2.7 and 3.1 / 3.1 and 3.5 |
| clusters of 1e14 Msun | YES, AT A PRICE | YES, AT A PRICE | |
| **clusters of 10^14.5 Msun** | **YES, STRAINED** | **YES, STRAINED** | Z3: 2.4 and 3.0 / 2.7 and 3.3 |
| no reach at all (no vote) | NO | NO | Z2 and Z3: 3.0 to 6.4 |

**Known answers** ([known_local.out](known_local.out)): with smoothing and reach switched off, bunching gives the last page's numbers back in both programs: 0.289 / 0.285 and 0.101 / 0.096. For P there is no such number (LINE_LOCAL.md, addendum 4).

## What it costs inside clusters

How far the pull of a disc lies under the law's, in per cent, mean over places 1 to 2 Mpc from the middle (the first number is program one on canonical, the last program two on alt; in brackets the last page, in free fall):

| galaxy | at 10 kpc | at 20 kpc | at 30 kpc |
|---|---|---|---|
| 1e10 Msun | 36 to 48 (0) | 64 to 73 (13 to 39) | 71 to 79 (48 to 74) |
| 10^10.5 | 7 to 13 (0) | 37 to 47 (0) | 60 to 67 (24 to 47) |
| 1e11 | 0 (0) | 8 to 14 (0) | 27 to 37 (0) |
| 10^11.5 | 0 (0) | 0 (0) | 3 to 7 (0) |

**So small discs inside clusters should turn too slowly for the law from about 10 kpc outward.** That can be looked for, and it can rule this version out. **Looked for on 28 December in 55 small discs of Virgo: [CANNOT TELL on canonical, HARD PRESSED on alt, FRAGILE; a reach of 400 kpc ruled out, 100 kpc or less untouched](virgo/README.md).** With 50 kpc the weighing check fails on canonical. **With 100 kpc everything was asked again: [YES, AT A PRICE](reach100/README.md), and discs inside clusters pass with room.** At 1 Mpc from the middle the smallest galaxy has almost no closed surface left, in program two none.

## What it means

- **The switch no longer has to be a recipe.** It can be written with fields and slopes at one place. The one clause that cannot be copied is named.
- **It is not a finished theory.** Not shown: that the whole action behaves in motion; what it does when surfaces join and the weight jumps; a full three-dimensional run. The clock's memory (settled, kick, mark) is taken over as it was.
- **More is set by hand than before:** both ends of the step, the smoothing, the reach, the kick, the mark, the cold share.
- **No win for the law, and kappa is not derived.**

## What I had expected

YES, AT A PRICE 0.6, STRAINED 0.25, NO 0.15: the likeliest word came. All single letters came as expected too (I PASS 0.9, N STRAINED 0.8, no failure in Z 0.85, P PASS 0.5, Q PASS 0.75).

## Slips and limits

- **By hand I had the surface with the whole pull end near 70 kpc** (1e11 Msun at 1.5 Mpc). It ends at 12 to 14. And with a reach of 200 kpc at 66 to 78, not 110. The reach was chosen on those wrong numbers and left as it was.
- **Program two found no pass on the far side** and made one up from the end of its box. Seen because its pulls were nonsense while program one's were not. Then three more faults in the cluster programs: too small a box round tiny surfaces, no word for "no closed surface", and a stop where the surface itself weighs more than the step. All cases these could touch were run again.
- **Twelve places are left out,** all for 10^11.5 Msun on canonical, 1.5 to 2 Mpc out, 8 with a reach of 100 kpc and 4 in clusters of 1e14 Msun. There the galaxy's own surface holds more than the step allows. None in the main row.
- **The mended programs and the addendum were not committed before the graded runs,** though I had meant to. The lines themselves were, and are unchanged.
- The bunching test has no free fall any more, since this action has none. Program one reads flux and turning, program two puts cells in order of W and adds up their matter.
- That the turning is the *only* density that counts closed surfaces is what I know from the books, not shown here.
- The push inside a galaxy ("with the push") still uses Newton's distance law for the edge and the neck; told beside, no vote.

## Files

`surfaces.py` (the potential W), `clusters_local.py` (both cluster programs of the last page with the new surfaces, [out](clusters_local.out)), `bunch_local.py` ([out](bunch_local.out)), `holes.py` ([out](holes.out), [finer](holes_fine.out)), `turning_by_hand.py` ([out](turning_by_hand.out)), `grade_local.py`.
