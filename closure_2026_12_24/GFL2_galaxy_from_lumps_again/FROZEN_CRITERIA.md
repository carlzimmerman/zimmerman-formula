# GFL2 frozen criteria: does a lone galaxy that grows out of lumps settle on the law, where ordinary halos do not?

2026-12-24, on Carl's request. Committed alone, before any galaxy of this lane has been run with a push. **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; K, q and w_b are set by hand. Footings canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) are graded apart, never pooled. Cold dark energy, never a particle. No download.

## 1. Why

Since this afternoon the calm-charge form is on record only as the law of a lone galaxy from one action ([decision](../FTC2_the_whole_theory/CARLS_DECISION_2026-12-24_LAW_OF_A_LONE_GALAXY_ONLY.md)). That galaxies *reach* the law was shown for round bodies ([GWP14](../../closure_2026_12_23/GWP14_drag_and_breaking/RESULT.md)). For galaxies that grow out of lumps [GFL1](../GFL1_galaxy_from_lumps/RESULT.md) could not say, for two reasons: one of its three starts was in the middle of a late merger, and with 20 times its ordinary mass in cold charge an ordinary halo stands near the law anyway, so a pass would have meant nothing. This lane mends both, and a third: GFL1's push was a stand-in that is exact for round bodies only.

**The step that makes it a test:** a supply of **60 times** the ordinary mass, the larger of GWP14's two. On paper an ordinary halo of that weight pulls 0.10 to 0.38 dex too hard between 10 and 155 kpc. If the push and the meetings do what the form says, the galaxy stands on the law all the same, and the rest of the charge stays outside.

## 2. The model

GFL1's program (`gfl1_lib.py`, sha256 in the output) with its section 2 and departures D1 to D3, changed at one line and in these ways only:

- **the push comes from the action's own field equation** ([FTC2](../FTC2_the_whole_theory/THE_WHOLE_THEORY.md), section 6): h = -grad y, h = a0 E(D) P/|P|, D = 4 pi G |P| / a0, div P = calm charge less its mean. Once in every common step (0.05 Gyr at most) it is solved on a grid of 128 points a side that holds the pushed charge (`gfl2_field.py`), and its difference from the stand-in, straight between nodes, is added to every calm point's push for that step. The pull on the nodes is a direct sum, softened by half a cell. This takes the place of GFL1's mend D3, since in the field equation the push of a body on itself adds up to nothing;
- supply 60 instead of 20 times 1e11 Msun; the box grows with the cube root of it (16 Mpc), points weigh 6.6e7 Msun (cold);
- the part with fine points: what ends within 650 kpc of the galaxy (GFL1: 450; the same share of the halo's size).

Law of meetings, push, threshold, gathering time, softening 1.5 kpc, steps: as in GFL1.

## 3. Starts: quiet and lone

Chosen **by runs without a push only.** Nobody looks at the law's pull for the choice. Fresh seeds, from 21 upward, at most 60 of them.

A coarse run may leave a seed out if its M200 lies outside 28 to 110 times the ordinary mass, or if the cold mass inside 60 or 155 kpc strays from today's by more than 0.35 of it at any stored time in the last 3 Gyr.

A seed is taken if, in the fine run without a push:

1. **Weight:** M200 today is 35 to 100 times the ordinary mass.
2. **Quiet:** over the last 3 Gyr the cold mass inside 60 kpc and inside 155 kpc is never more than 0.15 away from today's.
3. **Lumps:** at redshift 2 at least three lumps (friends of friends, 0.2) of 9e10 Msun of cold charge or more are apart that end inside the galaxy (median distance today under 225 kpc), and the heaviest holds less than half of M200.
4. **Lone:** no other lump of more than a quarter of M200 within 500 kpc today.
5. **In the middle:** the densest cold place is within 10 kpc of the ball of ordinary matter.
6. **Clean:** heavy points are under 2 per cent of the cold mass within 200 kpc (else the fine part is made larger and the run repeated).

The first three taken vote. Fewer than three: NOT EVALUABLE.

## 4. The vote

d(r) = log10 of (pull of ordinary matter plus cold charge inside r, mean of the last 1 Gyr, 21 readings) over the law's pull at r, read round the ball at **10, 15, 20, 30, 40, 50, 60 kpc, R/2 and R** (R = 155 / 141 kpc, where the law's pull falls to 0.08 a0). **On the law:** |d| is 0.10 or less at every one of these (GWP14's and GFL1's line, not moved). If not, its side is the sign of its worst miss.

Three starts on each footing with push and meetings, and the same three without either (the control, ordinary halos).

- **NO TEST:** the control is on the law in two or three of three.
- **LUMPS SETTLE ON THE LAW WHERE ORDINARY HALOS DO NOT:** at least two of three starts are on the law, the mean of d over the starts is within 0.10 at every read radius, and the control is off in at least two of three.
- **LUMPS DO NOT SETTLE, too heavy** or **too light:** at least two of three are off, on the same side.
- **CANNOT TELL:** the rest.
- **NOT EVALUABLE:** a known answer fails, or there are no three starts.

**Said beside, no vote: the same word for the radii up to R/2 only.** R is where the push ends, and GWP14's round galaxies with this supply stand 0.05 to 0.09 dex heavy there. A miss at R alone is a miss of the edge and will be called that, but it counts.

**FRAGILE,** with the name, if on the first voting start one of these rows changes on into off or back: (a) another draw of the meetings; (b) points of half the weight (160 a side); (c) the stand-in push with GFL1's mend, in place of the field equation; (d) softening 3 kpc. They are run in this order after the vote, both footings each. Rows that are not finished when the lane is closed are named; then FRAGILE has been tested only on the others.

**Said beside, no vote:**
- share of charge calm; breakings; when d last came inside the line; shape of the cold part; how large the field equation's correction to the push was.

## 5. Known answers, before any voting run

- (a) to (c) of GFL1 (gas at rest, drag, momentum) are this program's own ([sheet](../GFL1_galaxy_from_lumps/gfl1_check.out)); the law of meetings is imported unchanged.
- **The field equation.** (i) A push made up by hand from three flattened bells: the solver, given only the divergence, returns it to 0.002 of its size. (ii) A law halo with one half stretched by 15 per cent: the net push of the body on itself is under 0.002 of its mean push. (iii) A round law halo: the field equation changes the mean push by no more than 0.01 at the voting radii up to R/2.
- (d) **A halo laid on the law stays there,** with points of this lane's weight: d within 0.03 at every voting radius up to R/2 and within 0.06 at R, after 3 Gyr, both footings.
- (e) **A round start gives GWP14's round galaxy back:** its history 7 (supply 60, growth 0.5, gathering 3 / 1.5 Gyr), sideways motion 0.35 at the first turn, both footings: d within 0.06 of GWP14's at every voting radius up to R/2 and within 0.10 at R.
- (f) **Meetings lost:** no more than 0.03 in any run that votes or is a row.
- (g) **The radii can be read:** each of the three controls again with points of half the weight: pull within 0.05 dex at every voting radius. If one start fails, it is replaced by the next seed that is taken; if two fail, NOT EVALUABLE. If only the innermost radii fail, these are dropped for every run alike, but not 20 kpc.
- **Sabotages, each refused with exit 1:** the stand-in handed in as the solver's answer in (i); the push switched off in the halo laid on the law (d).

The vote is graded only when all of these are in.

## 6. What a word may say

- SETTLE: the law of a lone galaxy, as the form has it, does not hang on round bodies, for one mass and as far as such points can tell. **No evidence for the form over ordinary halos in nature:** whether real lone galaxies of this mass sit in halos this heavy is not asked here.
- DO NOT: the round programs stood on the law because they were round. The sentence that is on record then needs that limit. What to do about it is Carl's.
- Not covered: discs (the ordinary matter is a ball), gas as a fluid, other masses, neighbours, DHC2's change of the law of meetings.

## 7. Not blind to

All of GFL1, with a push at supply 20 (its starts 3 and 4 on the law, leaning light by up to 0.09 from 30 kpc to R/2); GWP14 and its twin (supply 60 at this mass: 6 of 6 on the law on both footings); LGR2 (heavier groups from lumps: too light with gas alone, too heavy with gas doubled). Of this lane: coarse runs without a push for seeds 21 to 32, weight and quietness only (`_external_data/gfl2/pilot`), used to set the numbers of section 3. The solver was tried on GFL1's stored last frames: inside 60 kpc the field equation's mean push is within 0.012 of the stand-in's, from 78 to 155 kpc it is 0.02 to 0.3 larger. So GFL1's outskirts were pushed too weakly. No run of this lane with a push exists.

**Expected, written now:** SETTLE 0.45 canonical, 0.50 alt; DO NOT, too heavy 0.17 / 0.15 (at R, most likely); too light 0.13 / 0.12; CANNOT TELL 0.15; NO TEST 0.02; NOT EVALUABLE 0.08 / 0.06. FRAGILE if it settles 0.4.

A second program may follow; if the words differ, both are said and the lower one counts.

Termination line: GFL2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 FITTED; footings never pooled.
