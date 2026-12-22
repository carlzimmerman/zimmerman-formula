# NWT31R REVIEW: is the law still needed beside the counted lump of cold dark energy?

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled. Step 1 was written before the lane was opened (`BLIND.md`, commit 7382aa51e7).

## Verdict: CONFIRMED WITH CORRECTIONS

The lane's numbers return. Its word two does not hold once the lump gets a realistic edge and realistic surroundings.

| | canonical | alt |
|---|---|---|
| **word one** (does the yielding rule describe the data?) | **PARTLY (G11a fails)**, unchanged | **PARTLY (G11a fails)**, unchanged |
| **word two** (is the law needed?) | **UNDECIDED** (was LAW NEEDED) | **UNDECIDED** (was LAW NEEDED) |
| Li et al.'s lenses alone | UNDECIDED, leaning to not needed | UNDECIDED, leaning to not needed |
| KRR alone | UNDECIDED at the gate's lens masses; NEEDED if the lenses are 0.1 dex lighter | the same |

The lane said itself that word two turns UNDECIDED with the lump carried on to 4 R200. This review finds that the cut at R200 is the unusual case, not the long lump.

## In plain words

Galaxies sit in a lump of cold dark energy. The question was whether the law is still needed once every galaxy has its lump. The first answer was yes, but it rested on a lump that stops dead at a sharp edge with nothing beyond it.
We gave the lump a soft edge and put round it what a simulated universe puts round lone galaxies. On one of the two light-bending measurements the lump alone then usually does well enough. On the other, neither version fits.
There the law helps round small galaxies and hurts round big ones, and which version comes out ahead depends on how heavy the galaxies are taken to be. So we do not know yet whether the law is needed.
The turning of discs still goes about a tenth better with the law. None of this proves the law and none of it rules it out.

## Step 2: my blind numbers against the lane's

Law setting s 1, concentration 0.8, contracted, cut at R200 (canonical / alt): G10a 0.0564 / 0.0569, KRR 146.1 / 123.0, Li et al. 26.2 / 29.3, X-COP +0.045, groups +0.082. All agree with the lane within 1 per cent.

**One row differs by more than 5 per cent: G13a.** Mine is +1.36, +1.12 / +1.27, +1.01, the lane's +0.35, +0.12 / +0.50, +0.26. The lane kept the harness's lump edge at 2 R200 in this row and cut at R200 in all others. With 2 R200 my code gives +0.354, +0.125 / +0.503, +0.264. The row passes either way, with less room.

**Two smaller points.** Li et al.'s lenses lie at an effective z of 0.19; the lane read them at 0.3. At 0.19 the best setting gives 28.5 / 31.7 against the line of 30.58, so alt fails there, while 6 of the 9 settings that pass discs, X-COP and groups still pass it. And NWT32R found the gate's KiDS lenses 0.08 to 0.09 dex too heavy; see below.

## Step 3: the lump alone with realistic surroundings

**What was built.** A soft edge (Diemer and Kravtsov 2014, from memory, PROVISIONAL) and, from the UniverseMachine catalogue that LIP3 used, the mass of all other halos round isolated central galaxies, seen in projection. Li et al.'s rule and the KiDS rule were applied separately (`mock_env.py`, three viewing directions).
LIP2 to LIP4 do not hold this: their surroundings term is linear theory for average galaxies. Halos above 1e10 Msun/h carry 54 per cent of the clustering matter; the lightest of them stand in for the rest. For KiDS the harness's neighbours were taken out when the simulated ones went in, so nothing is counted twice.
Round Li et al.'s lenses the surroundings come out near zero or slightly negative (-0.24 at 1.4 Mpc, against +0.53 without isolation). Round the KiDS lenses they are +0.3 to +0.45 Msun/pc^2 from 0.9 to 2.2 Mpc. Both arms always got the same edge and surroundings.

Best values among the settings that pass discs, X-COP and groups (9 of 24 on each side). Lines: Li et al. 30.58, KRR 73.68. "+ scatter" = lump masses scatter at fixed baryons as in the mock (0.16 to 0.37 dex).

| edge and surroundings | Li et al.: no law | canonical | alt | KRR: no law | canonical | alt |
|---|---|---|---|---|---|---|
| cut at R200, nothing round it (lane) | **72.8** | 21.2 | 24.1 | 386 | 143 | 118 |
| on to 4 R200 | 15.6 | 17.5 | 23.1 | 201 | 136 | 117 |
| soft edge, nothing round it | 28.3 | 18.3 | 22.6 | 272 | 139 | 117 |
| soft edge + simulated surroundings | **39.6** | 16.5 | 17.2 | 176 | 173 | 192 |
| **the same + scatter (most realistic)** | 24.0 | 16.6 | 20.1 | **185** | **195** | **231** |
| the same, all lenses 0.1 dex lighter | 25.8 | 14.7 | 15.2 | **183** | **139** | **152** |
| soft edge + real counted neighbours, own lumps (KiDS only) | | | | 226 | 147 | 163 |
| the same + scatter | | | | 242 | 219 | 260 |

- **Li et al.** The lump alone passes with a long or soft edge. With simulated surroundings it fails without scatter (39.6) and passes with it (24.0, 3 of 9 settings). If the matter outside resolved halos is left out, which is too little matter, it fails (42.1). With simulated surroundings the law version passes both ways and with more room. It is not immune: on alt with scatter it fails with the lump carried on to 4 R200 (32.2), where the lump alone passes (14.6). In LIP3's and LIP4's simulated universes the lone galaxies' halos are heavier than the count gives, and those lines fail by predicting too much, not too little.
- **KRR.** The lane's gap of 243 / 268 shrinks to between +79 and -47. With lenses 0.1 dex lighter, as NWT32R's finding asks, the law is ahead again by 31 to 115 in every version with surroundings. No setting of either arm that passes discs, X-COP and groups comes near 73.68 (least 106). Ranking two failing models is weak evidence.
- **By lens mass.** Most realistic version at one setting each (no law s 1.1, concentration 0.67; law s 1, 0.8), each bin alone (12 points): lightest bin 38 without the law, 14 / 13 with it; heaviest bin 63 without, 112 / 139 with it. Near 0.7 Mpc round light lenses the data ask for about 2.1 +- 0.4 Msun/pc^2; the lump with its surroundings gives 0.7, the law version 1.5. Round heavy lenses both put too much mass inside 0.5 Mpc, and the law adds too much outside 1 Mpc.
- **Frozen lines, all rows together, most realistic version:** canonical UNDECIDED, alt LAW NOT NEEDED at the gate's masses. At 0.1 dex lighter both read UNDECIDED, because the lump alone passes Li et al. and the law is ahead in KRR. I therefore write UNDECIDED on both.
- **Discs** favour the law by about 10 per cent (0.0564 / 0.0569 against 0.0625 at the same setting). That is right at the frozen 10 per cent.

Full tables: `step3.out`, `step3_mass.out`, `step3_checks.out`.

## Step 4: short attacks

**(i) Contraction.** The formula (Cautun et al. 2020, eq. 11) was compared with the paper and is written correctly; it need no longer be PROVISIONAL. At s 1, concentration 0.8 (`step4_contract.out`):

| formula | discs: law | discs: no law | KRR: law | KRR: no law |
|---|---|---|---|---|
| Cautun 2020 | 0.0564 / 0.0569 | 0.0625 | 146 / 123 | 404 |
| none | 0.0573 / 0.0558 | **0.0755** | 169 / 146 | 394 |
| Gnedin 2004 | 0.0594 / 0.0583 | **0.0675** | 135 / 112 | 361 |
| Blumenthal 1986 | 0.0586 / 0.0589 | 0.0636 | 137 / 114 | 363 |

The law version passes the disc line with all four. The lump alone fails it without contraction at every setting I tried (least 0.0681), and passes with the two older formulas (Gnedin: 0.0622 at s 1.2, concentration 1). So the lump alone needs its contraction for the discs, and the law version does not.

**(ii) Scatter in discs.** With random draws per galaxy (0.16 dex in mass, 0.11 in concentration) the law version reads 0.062 and stays under the line in 42 / 43 of 60 draws; the lump alone reads 0.074 and stays under in 4 of 60. The draws are the same, so the comparison is fair, but the test is harsh on both: a random draw does not know the real galaxy's lump.
The better question is whether such a scatter fits inside the scatter seen. At 0.16 dex it adds 0.026 with the law and 0.040 without, and both fit. At 0.30 dex it adds 0.068 and 0.084, more than is seen, so the discs allow neither arm that much. The simulated lone galaxies have 0.19 dex at 1e10 and 0.31 at 1e11 suns in stars. That is tight for both arms, tighter without the law.

**(iii) Growth with a shrinking range: the claim holds.** Own power spectrum, own integrator, power 6. Canonical at 43.5 Mpc: matter +1.17 per cent (lane +1.26), gas +1.1 (lane +1.3). Alt at 40.2 Mpc: +1.18 and +1.4 (lane +1.26, +1.6). Lines 1.29 and 5. Without a range: +9.3 / +12.1 for matter (lane +10.5 / +13.5), a fail.
Two remarks. The lines look only at k 0.05 and 0.2 per Mpc; at k 1 matter today is +4.9 / +5.6 per cent, though sigma_8 moves by only +0.5. And with a web field three times weaker these lengths fail (+2.4 / +2.3), so the length has to be chosen again, as the lane's page does. Linear growth only (`growth.out`).

**(iv) Small systems, hand estimates** (`smallsys.out`). The rule does not say which pulls are compared, and the answers differ:

| | own pulls | total pulls |
|---|---|---|
| wide binary near the Sun, speed over Newton | 1.28 / 1.32 at 10 kAU, 1.62 / 1.68 at 20 kAU | 1.00 if the lump wins, 1.16 / 1.19 if the law wins; the lump leads by 11 / 5 per cent, too close to call |
| Pal 4 (0.88 km/s measured, Newton 0.96) | 2.3 / 2.4: far too high | 2.0 / 2.1 if the law wins, Newton if the lump wins; they are within 8 / 1 per cent of each other |
| Pal 3 (1.70 +- 0.34 measured, Newton 0.83) | 2.1 / 2.2: allowed | 1.8 / 1.9 or Newton |
| ultra-faint dwarf like Segue 1 (3.7 km/s) | 0.8: far too low without an own lump | 0.2 from the law; needs an own lump, and one of 1e10 suns gives only 2.2 |

Pal 4 and Pal 3 cannot both come out right by the total-pull reading, since the Milky Way's law and lump are nearly equal at both. Until the rule says which pulls count, these rows are open.

**(v) Number of tries.** 28,224 cells per footing in four arms. This weakens the rule less than it sounds: s 1 is the counted value, the setting has no tuned length, and in my own coarse grid of 33 settings 7 pass G10a, Li et al., X-COP and groups on each footing. No needle in a haystack.
What weakens it more is that most rows are not a test of the combination. Discs pass with the law alone (0.0541 / 0.0537) and with the lump alone; X-COP, groups and G13a are carried by the lump. Only Li et al. needs both, and only while the lump is cut. The larger-of rule is also the best of four arms, not one named beforehand, and KRR, the most exacting row, is better for the law with no lump at all (127 / 95).

## Corrections for the lane's page

1. Word two: UNDECIDED on both footings. LAW NEEDED holds only for a lump that ends sharply at R200 with nothing beyond.
2. G13a was graded with the lump's edge at 2 R200. With the rule's own edge: +1.36, +1.12 / +1.27, +1.01.
3. Li et al. at their own distance: 28.5 / 31.7 at the best setting; alt then needs a slightly different setting.
4. The contraction formula is right as written.
5. "Growth does not kill this rule" is confirmed, at the price of two chosen numbers.

## Not checked

- The Milky Way row, G13a with the soft edge, raw D7 and the lane's refined cells: only read, not rerun.
- The soft edge and the mean outer profile are from memory. The matter outside resolved halos is estimated, and it decides the Li et al. row for the lump alone. Only one simulated catalogue was used for the surroundings.
- The simulated KiDS isolation uses the record's rule and one typical distance error; photometric distances of real galaxies are more uneven.
- Counted neighbours inside R200 carry their own lumps in the "real counted neighbours" rows; part of that mass belongs to the lens's own lump already, so those rows lean too heavy.
- "0.1 dex lighter" moves all lenses alike. The bins were not cut again, and the KiDS data vector was not made again.
- Growth beyond linear theory, an action for the rule, and small systems beyond hand estimates.
