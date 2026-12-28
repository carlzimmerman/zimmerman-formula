# Can a zone travel with its galaxy? (27 December 2026)

**Yes, but it does not work as written. THE ZONE TRAVELS, BUT ITS EDGE PUSHES TOO HARD, by the lines fixed beforehand, on both footings and in two programs, FRAGILE. If the switch reads at each place how heavy the ordinary matter around is, a galaxy's zone goes with it into a cluster. Hearts, gas discs, groups and clusters then all come out right. But what reads matter must push back on it, and at the edge of such a zone that push is a trough 4 to 5 times as deep as the cluster's gas is hot. Cluster gas is far too smooth for that.**

**One row of the test comes out much better: a switch that reads *all* matter, the cold dark energy too. Its push is 12 to 15 times weaker, right at my line. It is STRAINED, not passed. It was a side row, so no more than open ([below](#the-row-that-nearly-passes)).**

**Run whole since, with its own lines: [it failed at first](../../weigh/README.md), with model galaxies far too wide. [With galaxies of measured size](../../weigh/real/README.md) nothing fails in both programs: STRAINED or CANNOT TELL, fragile. Clusters still come out right. But its push gathers in thin layers now and then, and about one galaxy in six loses its one steady pull (no vote). [Weighing a whole closed surface at once](../../weigh/smooth/README.md) stops that: FOUND by its lines, fragile, and not local.**

This is a repair after a failure ([zones](../README.md), [switch](../SWITCH.md), [cold matter](../BACK.md)). Lines first: [LINE_TRAVEL.md](LINE_TRAVEL.md) (df257762a4); programs before the graded runs: 6f44f337a7. Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## Three ways to carry a zone

1. **The clock itself goes along: no.** Even spread over a whole cluster it would open and close 78 times (at 500 km/s) to 234 times (at 1,500 km/s) faster than this clock may while it rests ([ways.out](ways.out)).
2. **The galaxy's own matter carries the mark: no.** The wind in a cluster leaves it its own gas only out to 3 to 7 kpc, and what is stripped would switch the law on in the cluster.
3. **The switch reads how heavy the matter around is, at the place itself,** from pull and tide: M = g^3/(G s^2). Near a galaxy that reads light, between galaxies it reads the cluster. No memory and no switch time. The law is on below 10^12.0 Msun and off above 10^12.3. That mark is set by hand. This way was run.

## The numbers

| canonical / alt | program one | program two |
|---|---|---|
| **T**, measured groups and clusters | CURED / CURED (worst 0.5 / 0.8 errors) | the same table |
| **Z1**, share of a cluster with the law on (safe under 0.40) | 0.008 / 0.013 SAFE | 0.003 / 0.004 SAFE |
| **Z2**, pull at the half-light radius, dex | -0.002 / -0.002 PASS | -0.004 / -0.004 PASS |
| **Z3**, line width of gas discs in clusters, dex (read: +0.001 +- 0.022) | -0.030 / -0.029, 1.4 / 1.4 errors PASS | -0.040 / -0.039, 1.9 / 1.8 errors PASS |
| **P**, depth of the trough at the edge over the heat of the gas (allowed under 0.3, fails over 3) | **4.7 / 4.7 FAIL** | **3.7 / 3.7 FAIL** |
| pull at 10, 20, 30 kpc, mean of the three heavier masses, canonical | -0.01, -0.07, -0.14 | -0.02, -0.10, -0.20 |
| zone at the side, 1,500 kpc from the centre, for 1e10, 10^10.5, 1e11, 10^11.5 Msun, canonical | 35, 53, 80, 121 kpc | 28, 42, 62, 90 kpc |

- **T is nearly free.** The switch stays dark in every measured group and cluster at the radii used, so their pulls are those of the clock with the law off ([measured.out](measured.out)).
- **Discs pass, but close to 2 errors.** Small galaxies lose most: 1e10 Msun misses 0.3 to 0.4 dex at 20 kpc and 0.5 to 0.6 at 30 kpc.
- **Why the zones differ in size:** at the same total, program two's cluster holds 1.6 to 1.8 times more ordinary matter inside 1 to 2 Mpc. A zone shrinks as one over the square root of that pull. By hand that is a factor 0.75 to 0.80, in the runs 0.77.
- By hand I had expected a trough of 5.

## Why such a push is too much

- Gas in balance piles up by exp(depth): 40 to 110 times denser in the trough, around every galaxy. Coma's gas is smooth to 5 to 10 per cent ([Churazov and others 2012](https://arxiv.org/abs/1110.5875), from its summary).
- The gas is not at rest in the galaxy's frame. Its motion past the galaxy is worth 2.0 to 3.6 times its heat, less than the trough is deep. So the trough is no small thing for streaming gas either. I have not run that.
- Inside the galaxy the push is felt too, where the edge runs through the disc. For 1e10 Msun the pull at 30 kpc jumps by about 0.5 to 1.2 dex up. No vote, but such a jump should be visible in rotation curves.

## The rows ([travel_sum.out](travel_sum.out))

T CURED, Z1 SAFE and Z2 PASS in all twelve rows, on both footings.

| row | Z3, errors (program one / two) | P (program one / two) | word, both footings |
|---|---|---|---|
| main | 1.4 / 1.9 | 4.7 / 3.7 | TRAVELS, PUSHES TOO HARD |
| mark twice | 1.4 / 1.9 | 6.6 / 5.2 | the same |
| step a third as wide | 1.4 / 1.9 | 9.7 / 11.3 | the same |
| cluster of 1e14 Msun | 1.0 / 1.2 | 5.8 / 4.8 | the same |
| galaxy without cold matter | 1.4 / 1.9 | 4.9 / 3.8 | the same |
| with all of it | 1.4 / 1.8 | 4.4 / 3.2 | the same |
| its own gas stripped | 1.4 / 1.9 | 4.7 / 3.7 | the same |
| grids finer | 1.4 / 1.9 | 4.9 / 3.7 | the same |
| one disc in two inside | 1.0 / 1.3 | as main | the same |
| mark half | 1.4 / 1.9 | 3.2 / 2.7 | CANNOT TELL |
| cluster of 10^14.5 Msun | 1.9 / 2.6 | 3.9 / 2.9 | CANNOT TELL |
| cold pull and law switched together | 1.4 / 1.8 | 2.4 / 1.6 | STRAINED |
| **all matter read** | 1.6 / 2.0 | **0.31 / 0.32** | STRAINED |

(canonical numbers; alt within 0.2 of them)

**FRAGILE** because of the last four. Three of them only slip just under my line of 3 and stay far above 0.3. The last is different.

## Is there any mark that would do? ([travel_scan.out](travel_scan.out), no vote)

With ordinary matter read (steps 0.3 dex wide): **none** of twelve marks from 1e8 to 10^13.5 Msun passes both the discs and the push, in either program, on either footing.

- Up to 10^10.5 the push is weak (0.0 to 0.8), but the discs miss by 3.4 to 6.5 errors: hardly any zone is left.
- At 10^11.5 the discs pass and the push is 1.7 to 2.0. But lone galaxies of 1e11 Msun already read 10^11.6 and would lose the law.
- From 10^12 on the push is over 3. From 10^13 on the groups break as well.

## The row that nearly passes

If the switch reads **all** matter, cold dark energy included (step 10^12.75 to 10^13.25 Msun), the same push is shared by about six to nine times as much matter and the zones are smaller. The word for that row is STRAINED, by a hair: P 0.31 / 0.32 against 0.30, discs 1.6 / 2.0 errors against 2.

I then looked further ([all_matter.py](all_matter.py), [all_matter.out](all_matter.out)). **This was after the grading and has no vote.** Program one / two:

| all matter read | Z3, errors, canonical | Z3, errors, alt | P, canonical | P, alt |
|---|---|---|---|---|
| as graded | 1.6 / 2.0 | 1.6 / 2.0 | 0.31 / 0.32 | 0.31 / 0.32 |
| grids finer | 1.6 / 2.0 | 1.6 / 2.0 | 0.31 / 0.32 | 0.32 / 0.32 |
| cluster of 1e14 Msun | 1.1 / 1.4 | 1.1 / 1.4 | 0.36 / 0.40 | 0.36 / 0.40 |
| cluster of 10^14.5 Msun | 2.1 / 2.8 | 2.1 / 3.0 | 0.26 / 0.25 | 0.26 / 0.25 |
| galaxy with all its cold matter | 1.5 / 1.9 | 1.4 / 1.9 | 0.28 / 0.29 | 0.29 / 0.28 |
| its own gas stripped | 1.6 / 2.0 | 1.6 / 2.0 | 0.30 / 0.32 | 0.31 / 0.32 |
| step 10^12.6 to 10^13.1 | 1.6 / 2.1 | 1.6 / 2.1 | 0.26 / 0.26 | 0.27 / 0.26 |
| **step 10^12.5 to 10^13.28, the widest the gap allows** | 1.6 / 2.2 | 1.6 / 2.1 | **0.17 / 0.18** | **0.18 / 0.18** |

- Groups and clusters are CURED, the share lit is under 0.005 and hearts PASS in all of them. **No row fails. None but "all its cold matter" passes everything in both programs.** With the widest step the push passes in both, and only program two's discs stay just over 2 errors.
- **Lone galaxies still light, but the heaviest only in part. Corrected 27 December, later:** I had looked only out to 300 kpc. The zone of a galaxy of 10^11.5 Msun goes out to 517 kpc. With the widest step the law is off in 83 to 92 per cent of that zone, from 100 to 200 kpc outward ([by_hand.out](../../weigh/by_hand.out)). At 10^11.25 Msun it is 0 to 41 per cent; up to 1e11 the law stays on. Inside 300 kpc, before their law comes on, those of 1e10 to 1e11 Msun read 10^12.4 at most. The lightest of the 20 groups reads 10^13.28.
- **What speaks against it:** discs in rich clusters come close to failing (3.0 errors, program two, alt). Pulls at 30 kpc are 0.25 to 0.33 dex too low, more than with ordinary matter read. Galaxies of 1e12 Msun lose the law in about 80 per cent of the ball out to 300 kpc. And I picked this version because it came out well.
- **Not looked at with it:** the light round lone galaxies, the galaxies' own history with this switch, companions, small groups inside R2500. It needed its own lines before any of that: [written](../../weigh/LINE_WEIGH.md), [run](../../weigh/README.md), and [run again](../../weigh/real/README.md) with real sizes.

## What it means

- **A zone can go with its galaxy.** That was the open question of the three pages before, and the discs, which broke the clock at any switch time, then pass.
- **The price moves to the edge.** With ordinary matter read, it is too high at any mark I can choose. With all matter read it is near what the gas allows. That version is the first of this clock that measured galaxies in clusters do not rule out here. It is not shown to work: [run whole](../../weigh/README.md) it failed with galaxies too wide, and [with real sizes](../../weigh/real/README.md) it is neither ruled out nor clean. [A third version](../../weigh/smooth/README.md) is, by its lines, but it is not local.
- **Still no win for the law.** The mark is one more number by hand, in a gap a factor of two wide (three with all matter read), and an ordinary halo needs none of this to keep a galaxy's speed in a cluster.
- kappa is not derived.

## Weak spots and slips

- **1e12 Msun:** the heaviest lone galaxies read over the mark and lose the law in their outer parts, in both versions. I have not compared that with anything measured.
- P assumes gas in balance, and it is one number for a whole edge. Nobody has let gas run through such a trough here.
- In the extra look two rows of program two first ran under wrong names: one crashed, one repeated the graded row. Seen in the table, mended, run again. No graded row is touched.
- Stills, one smooth round cluster, four model galaxies, the same 52 discs with my own 0.02 for distances and stripped gas. Not blind.
- The energy of the clock for matter that is not round is itself an assumption ([LINE_ZONES.md](../LINE_ZONES.md), point 5).
- **Program two's push was first too shallow** (1.7 to 3.2) and still rose with finer grids. I saw that before the graded runs and wrote it again without derivatives; now it stands still and agrees with the energy counted again to 2 per cent. Single stills were seen for this before the programs were committed.

## Files

`ways.py` (by hand), `travel_one.py`, `travel_two.py` (`test | run | scan`), `travel_sum.py measured | sum | scan` (grades), `all_matter.py` (the extra look, after the grading). Known answers: [travel_one_test.out](travel_one_test.out), [travel_two_test.out](travel_two_test.out), all passed. Runs outside git in `_external_data/kick_zones/travel`.
