# LHL1 frozen criteria: how fast do the simulation's lost galaxies really move?

2026-12-22, 23:40 EST, on Carl's request for closure. Committed alone, before any program of this lane and before any speed of a Simba satellite, or any speed of a DESI companion by distance, was read by this session. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded apart, never pooled. Cold dark energy, never a particle. No download.

## The question, and why it decides

Every score of a clock on lone pairs of galaxies is measured against one simulated sky (UniverseMachine, UM). OPR12 found that 35, 15, 5 and 3 per cent of its pairs, from near to far, hold a galaxy whose halo the simulation lost. Its speed comes from a recipe and is about half its neighbours' at the same place. OPR12 scored three skies: AS IS, FAST (lost galaxies as fast as their neighbours), OUT (their pairs left out), and did not decide which is right. The closing word (CLR1) turns on it. This lane measures it, from two sources that owe nothing to the recipe, and then scores the clocks once in the mended sky.

## Two numbers describe a mended sky

- **t**, speed: a lost galaxy's velocity relative to its host is multiplied by 1 + t (RAT - 1), RAT being WFI15's printed table (OPR12's FAST is t = 1, AS IS is t = 0). Allowed -0.5 to 2.
- **q**, how many exist: a pair with a lost galaxy counts with weight q(d), d its true distance. Main: what the real sky wants by WFI5's counts with fibre losses put back, hosts below log star mass 11.2, as printed in WFI15: 0.32 below 60 kpc, 0.55 to 100, 0.75 to 150, 0.92 to 250, 1 beyond. OUT is q = 0.

## Source S (main): Simba, a simulation with gas and stars and no recipe for lost halos

1. Both boxes near z = 0.19 (files on disk, as in WFI3, SBL1, WFI15). Galaxies ranked by star mass; equal number per volume is equal mass. UM's own mass scale is MGP1's.
2. Satellite: not the central, its halo's central in the list, distance from the central over 40 kpc and below r200c of that halo. Speed relative to the central, all three directions, expansion added, divided by the circular speed at that distance from the halo's own mass profile: s = sqrt(<v^2>/3)/V_c(r). UM: NFW from virial mass and highest speed. Simba: from its masses at 2500, 500 and 200 times critical, central's stars added apart.
3. Bins of r/r200c: 0.08 to 0.20, 0.20 to 0.35, 0.35 to 0.60, 0.60 to 1.
4. **Class P, like the pairs:** both galaxies above the rank of log star mass 10.6, at most 0.5 dex apart. **Class A, all:** satellite above 9.95, central above 10.6.
5. t is found by least chi-square between Simba's s in the four bins and UM's s with (q, t) put in, with one common factor free within 5 per cent. Errors from 27 rooms of Simba left out in turn, and UM's own.
6. **Main class: P if its error of t is at most 0.35. Otherwise A**, and P is a row; if P and A then differ by more than two errors the lane word is CANNOT TELL.

## Source C (second voice): the real sky's faint companions

DESI's companions round lone galaxies, WFI15's own hosts, rules and speed fit, unchanged. Read: ln of the speed at 50 to 120 kpc less ln of the speed at 200 to 400 kpc, mean over WFI15's three host classes and three shells. The same in UM with (q, t) put in. t from that. Stars and gas change the shape of the pull a little: the difference of ln V_c(80 kpc) - ln V_c(300 kpc) between Simba's and UM's halos of equal rank is taken off, with an error of 0.03. This owes nothing to any pair of equal galaxies, so it is not circular.

**S and C differ by more than two joint errors: the lane word is CANNOT TELL.** Otherwise S decides alone, and C stands as a row.

## The scores

OPR12's programs and grade, unchanged, with WGH2's joined weight 0.878 +- 0.111: the simulated sky's speeds and the moved pairs with (q, t). **W1** = light and pairs of the clock that is soft where it is held (KWH1), least over its stiffnesses: below 3 OPEN AGAIN, 3 to 5 ONLY STRAINED, from 5 STAYS SHUT. **W2** = one stiffness of 2 per Mpc: KTP1's score with the joined weight (5.87 / 6.07) plus the change of WGH1's raw main row from AS IS to the mended sky; from 5 FLOOR STANDS, below FLOOR LOWERED. Beside, no vote: W1 with standing clusters; OPR11's threshold clock; stiffness 0 and 3.5.

## The words, per footing

- **SETTLED** if W1 and W2 keep one word each at t - error, t and t + error and in every row: q = 1 for all; q half of the main; t from source C; t from the other class. Then the closing word is what `clr1_rule.py` says with these two words.
- **HANGS ON THE LOST GALAXIES** if a word changes in one of these. Then the page gives the words at the best t and says which closing word each side gives.
- **CANNOT TELL** by the two lines above.

Each row uses the t that fits its own q.

## Checks before any score is read

(a) (q 1, t 0), (q 1, t 1) and q 0 give OPR12's stored scores for its three skies to 0.1. (b) Known truth: rooms of Simba's size cut from UM, with t = 0.6 planted in the "gas" side only, must give 0.6 back on average within 0.15; their scatter is the honest error of t, and the larger of it and the 27 rooms' is used. If it is above 0.6 for both classes: NO POWER, no word. (c) In the outer bin, 0.60 to 1, where lost galaxies are few, Simba and UM must agree within three errors or 7 per cent. (d) Numbers by bin in Simba against UM are printed; Simba's finder may lose galaxies near centres, so a row leaves the first bin out. (e) A wrong twin (the factor put on the wrong galaxies) must fail (a).

## Known before

WFI15's table (lost ones at 0.46 to 0.50 of the halo's speed inside 0.3 radii, others 0.73 to 0.91) and its counts; OPR12's scores in its three skies (W1 3.52, 2.44, 0.68 canonical and 4.23, 3.15, 2.14 alt; stiffness 2: 5.9, 5.1, 4.5 and 6.1, 5.1, 4.5); that Simba's numbers of close companions agree with the sky about as they should (WFI2, WFI5). Seen tonight in UM only: lost galaxies in the pairs belong to the halo of their partner in 95 of 100 cases, at 0.17 of its radius in the nearest ring, halo mass about 10^13. A sum by head from the steady state of such a crowd (its density falls as r^-2.5) gives speeds near t = 0.8 if all lost galaxies exist. No speed of Simba's satellites and none of DESI's companions by distance was seen.

## What I expect, written now

t from S 0.8 +- 0.3. W1 canonical OPEN AGAIN 0.7; alt ONLY STRAINED 0.65. W2 below 5: 0.5. Lane word HANGS on at least one footing 0.6.

A second program is written blind from this file by an agent that does not see mine or its numbers.

Termination line: LHL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
