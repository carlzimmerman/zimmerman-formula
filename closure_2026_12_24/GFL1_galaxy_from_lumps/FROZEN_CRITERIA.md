# GFL1 frozen criteria: does a lone galaxy that forms out of lumps settle on the law?

2026-12-24, on Carl's request. Committed alone, before any program of this lane is in the repo and before any galaxy has been run with a push. **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; K, q and w_b are set by hand. Footings canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) are graded apart, never pooled. Cold dark energy, never a particle. No download.

## 1. Why

The calm-charge form ([FTC2](../FTC2_the_whole_theory/THE_WHOLE_THEORY.md), sections 3 to 7) says that the cold dark energy of a lone galaxy falls in, loses its motion in touches, and stops where its own pull obeys the galaxy law. That was shown for round bodies only ([GWP14](../../closure_2026_12_23/GWP14_drag_and_breaking/RESULT.md)). Real galaxies grow out of lumps that fall together from all sides with sideways motion. **The question: does the charge still settle on the law then?** A failure is as welcome as a pass.

## 2. The model

- **Body.** 1e11 Msun of ordinary matter. Its region brings 20 times that in cold charge (GWP14's X = 20; its histories have 20 or 60).
- **Start.** Redshift 30, a Gaussian field with the spectrum of cold matter ([TCL4](../../closure_2026_12_22/TCL4_lumpy_cluster_again/tcl4_lib.py), box 11.1 Mpc, 128 points a side). TCL4's two conditions, unchanged, put the galaxy in the middle: mean excess 1.686 in the ball of the whole region and 2.84 in an eighth of it. Points weigh 2.2e7 Msun (cold) in the part that ends in or near the galaxy, eight times that farther out.
- **Forces.** Every pull is a direct sum over all points. Softening 1.5 kpc (LGR1's 5 kpc in the size of the body). Each point has its own step.
- **Ordinary matter as in GWP14's round program:** it rides with the cold charge until the galaxy gathers (a smooth ramp round 3 Gyr, 1.5 Gyr long, GWP14's middle case); from then on 1e11 Msun of it is a ball with GWP14's profile, M r^2 / (r + a)^2 with half of it inside 8 kpc, and the rest is spread evenly. The ball starts at the densest place (most cold mass within 30 kpc) at 2.25 Gyr, is free to move, and pulls and is pulled. It does not feel the push.
- **The push:** on calm points only, from calm points only. g_c: their pull less that of the mean cold density. Push a0 E(g_c / a0) against g_c, with the threshold 0.0741 H/H0 and eps 0.003. This is LGR1's stand-in for the field equation, exact for a round body only.
- **The law of meetings, GWP14's:** K 500 cm^2/g at 200 km/s, odds that do not know the speed. Both calm and slower than 900 km/s against each other: w' = 0.85 w along the same line, the motion of the pair stays. At 900 km/s or faster: every calm one is free for good, no speed changes, nothing is thrown. Free charge neither pushes nor is pushed. A calm point meets a point drawn at random from its 32 nearest, with odds K x 200 km/s x (their density) x time, each pair counted once.
- **Charge meets only where the cold density is over 5.55 times the mean** (charge that only spreads with the universe is at rest against itself).
- **No meeting may be lost:** where the odds in one round pass a quarter the round is split until they do not.
- All charge is calm at the start.

## 3. Starts

Chosen **by runs without a push only.** Nobody looks at the law's pull for the choice. Seeds from 1 upward. Taken if, in the run without a push:
1. **Weight:** the cold mass M200 today is 14 to 34 times the ordinary matter (what the light of lone galaxies asks for, FTC2 section 7).
2. **Lumps:** at redshift 2 at least three lumps (friends of friends, 0.2 of the mean spacing) of 3e10 Msun of cold charge or more are apart that end inside the galaxy (median distance today under 155 kpc), and the heaviest of them holds less than half of M200.
3. **Lone:** today no other lump of more than a quarter of M200 lies within 500 kpc of the galaxy.
4. **In the middle:** the densest cold place is within 10 kpc of the ball.
5. **Clean:** heavy points are under 2 per cent of the cold mass within 200 kpc (else the fine part is made larger and the run repeated).

A coarse run may leave a seed out if its M200 lies outside 11 to 42. The first three taken vote. At most 14 seeds; fewer than three: NOT EVALUABLE.

## 4. The vote

Three starts on each footing. d(r) = log10 of (pull of ordinary matter plus cold charge inside r, mean of the last 1 Gyr, 21 readings) over the law's pull at r. Read round the ball at **10, 15, 20, 30, 40, 50, 60 kpc, R/2 and R**; R is where the law's pull falls to 0.08 a0 (155 / 141 kpc). 5 and 7 kpc, and 100 and 120 kpc, are printed and do not vote.

A start is **on the law** if |d| is 0.10 or less at every one of these (GWP14's line, not moved). If not, its side is the sign of its worst miss.

- **GALAXIES FROM LUMPS SETTLE ON THE LAW:** at least two of three starts are on the law, and the mean of d over the starts is within 0.10 at every read radius.
- **GALAXIES FROM LUMPS DO NOT SETTLE, too light** or **too heavy:** at least two of three are off, on the same side.
- **CANNOT TELL:** the rest.
- **NOT EVALUABLE:** a known answer fails, or there are no three starts.

**FRAGILE,** with the name, if on the first voting start one of these rows changes on into off or back: (a) another draw of the meetings; (b) points of half the weight (160 a side); (c) softening 3 kpc, and 0.75 kpc; (d) all charge meets, whatever the density.

**Control, printed beside at every radius:** the same starts without a push and without meetings, which are ordinary halos. How far are they from the law? **If the control is on the law by the same line in two of three starts, a SETTLE is no sign that the push or the meetings did it, and the page must say so in its first lines.** Since the ordinary matter is much of the pull inside 20 kpc, the miss of the cold charge alone is printed too (no vote).

**Said beside, no vote:** share of charge calm; when d last came inside the line at all read radii; whether lumps that fell in after redshift 1 still hold together, with and without a push; 1e10 Msun if time allows.

## 5. Known answers, before any voting run

- (a) **Gas at rest in a box:** meetings a charge against density x K x 200 km/s x time (0.03); warmth a touch 1.5 s^2 q (2 - q) (0.03); share of meetings at w_b or faster against erfc(x) + 2 x exp(-x^2) / root pi, x = w_b / 2s (0.01, absolute); half the charge free, only calm charge touches and only calm charge breaks (0.03). The same in a gas so dense that a charge meets ten times a round: no more than 0.03 of the meetings lost.
- (b) **Drag:** a thin cold stream through cold charge for q K x density x 200 km/s x time = 1 keeps exp(-1/2) of its speed (0.03).
- (c) **Momentum** is kept at every touch to rounding.
- (d) **A halo laid on the law stays there:** cold charge at rest round the ball, nothing expanding, 3 Gyr with push and meetings: d within 0.03 at every voting radius up to R/2 and within 0.06 at R, both footings.
- (e) **A round start gives GWP14's round galaxy back:** GWP14's history 1 (X 20, growth 0.5, gathering 3 / 1.5 Gyr), sideways motion 0.35 at the first turn, both footings: d within 0.06 of GWP14's at every voting radius up to R/2 and within 0.10 at R.
- (f) **Meetings lost:** no more than 0.03 in any run that votes or is a row.
- (g) **The radii can be read:** the first start without a push, with points of half the weight: pull within 0.05 dex at every voting radius.
- **If (d) or (g) fails only at the innermost radii,** these are dropped, for every run alike, down to where both hold; if 20 kpc has to go, NOT EVALUABLE. (g) is made beside the voting runs; they are graded only when it is in.
- **Sabotages,** each refused with exit 1: a touch that moves only one of the two (c); the push switched off for the halo laid on the law (d).

If (e) fails, the reason is looked for and written down before any voting run is graded; if the program is at fault it is mended and all known answers are made again.

## 6. What a word may say

- SETTLE: the calm-charge form's central claim holds in three dimensions for a galaxy of 1e11 Msun with this much charge, as far as such points and the stand-in for the push can tell. **No evidence over ordinary halos** beyond what the control shows.
- DO NOT: then the galaxies of the round programs stood on the law because they were round. The page on record needs that sentence. What to do about it is Carl's.
- Not covered: gas as a fluid, discs, ordinary matter inside the lumps after the galaxy has gathered (the model spreads it evenly, as GWP14 does), the exact field equation, other masses, galaxies that bring 60 times their weight, crowded places.

## 7. Not blind to

GWP14 and its blind twin (1e11 Msun: 11 and 12 of 12 on the law; usual worst miss 0.02 to 0.05); GWP16, GWP17; LGR1 and its twin (lumps make groups lighter than round starts do, under the older law; hard stops made knots). LGR2 (groups under this law) has only its criteria. Of this lane: runs without a push, to set sizes and the two conditions. Seed 1 with stronger conditions gathered 50 times the ordinary matter, too much; a second choice gave 33 and 5.6 for seeds 1 and 2 and grew too early; with TCL4's own the coarse runs of seeds 1, 2, 3 gather 24, 22 and 15. Seed 1's pull against the law without a push was seen for the first conditions only (0.04 to 0.29 dex too heavy, twice the charge that is used here). The gas tests of (a) to (c) have been run. No run of a galaxy with a push exists.

**Expected, written now:** SETTLE 0.55 canonical, 0.55 alt; DO NOT, too light 0.12; too heavy 0.10; CANNOT TELL 0.13; NOT EVALUABLE 0.10. FRAGILE, if it settles, 0.35. The control on the law by the same line: 0.25; I expect it too heavy inside 40 kpc.

A second program, blind, may follow; if the words differ, both are said and the lower one counts.

Termination line: GFL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 FITTED; footings never pooled.
