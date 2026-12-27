# An independent reading of the Lean proofs of the paper TIDN

## Verdict

I found no false theorem, no empty one and no wrong number: the definitions are right physically, and every bound comes out of my own calculation. But several comments, and the paper beside them, say more than is proved: the "measure of shape" is not the paper's Q, the "heart holds" theorem is for a cluster with all its mass in one point, the mass in Milgrom's second theory is not pinned down, and "drawn out" is proved for Bekenstein and Milgrom's theory only and in one direction only. Of the 12 altered statements, 3 are refused for a reason that is not the altered number or sign (a missing argument, a proof that could not work for the right statement either, and a time limit).

Compiled here: copies of MUTATE, a control with the right numbers put back, two small theorems about the gaps, and mended versions. The kit in the scratchpad and the one in the repository are equal byte for byte. I did not rerun the whole build.

## Faults, in order of weight

**1. TIDN_Shape, `mean_cos2a`, `fifteen_per_cent`, and the head of the file: this is not the measure of section 3.** The paper's Q (its equation 5) is sum(r cos 2a)/sum(r), with weight r. The theorem is about the plain mean of cos 2a. For a ring drawn out by 1.15 the plain mean is 0.0698, but Q is 0.1045. `rad` is defined, yet no theorem uses it as a weight. Nor is it what section 5 reads in the hearts: there the stars are counted inside a circle (a quarter of the tidal radius), while the theorem follows the drawn-out ring itself. For a Plummer cluster drawn out by 1.15 and counted inside a circle of 0.25, 0.5, 1, 2 scales, seen fully from the side, the mean is 0.004, 0.012, 0.032, 0.054, and 0.070 only without an edge. A reader who takes 0.07 as what MOND asks of the hearts is misled (the paper says 0.02 to 0.03, which fits my figures).
Mend, head of the file: "TIDN_Shape: the plain mean of cos 2a over one ring that is drawn out. It is neither the measure Q of equation (5), which weights each star by its distance r (0.104 instead of 0.070 for 15 per cent), nor the mean over the stars inside a fixed circle, which section 5 uses and which is smaller." Comment of `mean_cos2a`: "THE PLAIN MEAN. ..." instead of "THE MEASURE." Better still, add a theorem for the weighted mean, or for the sign: Q > 0 if and only if q > 1.

**2. TIDN_Law, `tide_over_pull` and `heart_and_ring`: "THE HEART HOLDS ... a 64th at a quarter" is for a point of mass.** The cluster's pull is written GM/r^2 with the whole mass M also at a quarter of the tidal radius. In a real cluster only part of M is inside. For Plummer clusters with half the mass inside 0.15, 0.3, 0.45, 0.6 tidal radii (the paper's own range) the stretch over the pull at a quarter is 1/48, 1/26, 1/13, 1/7, and the squeeze, 3.36 times stronger, reaches 0.07 to 0.48 of the pull. So the theorem does not prove "the middle stays nearly round".
Mend: "THE TIDE AGAINST THE PULL OF A POINT. If all the mass sat in the middle, the stretch over the cluster's own pull would go as the cube of the distance: a 64th at a quarter of the tidal radius, an eighth at half. In a cluster whose mass is spread out the share is larger, and the squeeze is larger again by nu^2/T." The paper should not cite this theorem for loose clusters.
The same holds for `newtons_doors`, `last_surface` and `newton_lets_go`: add "for a cluster whose mass lies inside the places named" (the first needs all of it inside rN, the last inside rN/2).

**3. TIDN_Mond, `depthM_solves`: the mass is not fixed.** For the first theory `depthBM_mass` ties the depth to the mass M. For the second there is no such theorem, and `depthM_solves` holds only off the middle. One can add the depth of any other mass c and it still solves the equation (I proved in Lean that the added part is harmless: `GAPS.lean`, `extra_mass_also_solves`). So `pulls_M`, and with it "1.57 times" and "1 + K/2", rest on a depth that was written down, not derived. It is right: the flux through a sphere is 4 pi nue GM (1+K/3) on both sides (0.91860 and 0.91860).
Mend: add a theorem that the flux of depthM through a sphere is that of the source, or write: "it solves that theory's equation off the middle. That it belongs to the mass M and not to another is not proved here."

**4. TIDN_Mond, `drawn_out`: proved for the first theory only, in one direction, without the tide, and as a balance of pressure.** What is proved: a stretched copy of a Newtonian cluster in balance is in balance in the uneven pull. My solution on a grid agrees (1.150 at all radii). What a reader may take from "a settled cluster is longer by ..." (comment of `numbers_near_the_sun`) and from the paper ("a cluster that has settled ... is drawn out ... by 14 to 17 per cent") is more:
(a) that every settled cluster with speeds alike in all directions has this shape. This needs the way back (undo the stretch) and the theorem that Newton's cluster of this kind is round. Neither is there. The way back is easy: apply the same algebra with 1/s.
(b) that it holds in the second theory. There the cluster is not an exact stretched copy, and only the ratio of two pulls of a point is proved (13.8 to 14.0 per cent). My grid gives 1.140 to 1.142, so the paper's 14 per cent is right, but no theorem carries it.
(c) balance means the equations of pressure, not a proof that the stars' orbits keep it.
Mend, last sentence: "So for each round cluster of Newton's gravity there is one that is longer by the root of 1 + L along the outside pull, in its middle as at its edge, and in balance (the equation of pressure; the first theory; no tide). That a settled cluster must have this shape is not proved here." In `numbers_near_the_sun`: "and the stretched cluster of `drawn_out` is longer by ...".

**5. TIDN_MUTATE: three of the twelve refusals prove nothing.** I put the right number back in all twelve lines (`CONTROL.lean`). Eleven then pass; `mut_4` does not.
- `mut_4`: the proof ends in `rfl` for r^4 = rN^3 (r + a0/T). That fails for the RIGHT r as well. The refusal is a fault of the proof offered.
- `mut_3`: the condition `low` is left out, so `t` lands in its place. The refusal is "a number is not a proof", a wrong count of arguments.
- `mut_10`: the error is "timeout at isDefEq, maximum number of heartbeats". Lean gave up; it did not see that the statements differ. `build.py` counts any error on the line as a refusal.
Mend (tested in `MEND.lean`, each now refused by a type mismatch that shows the change):
  `mut_3`: add `(low : energy 1 0 P x y z u v w 0 < P (2 ^ 2))`, that is the door's energy without the tide's share, and offer `held p zero_le_one le_rfl hP inside low t`.
  `mut_4`: state `Law a0 (GM / r ^ 2) (T * r) ↔ r ^ 4 = rN ^ 3 * (a0 / T)` and offer `(laws_door ha hT h hr).1`.
  `mut_10`: `by have h := depthBM_solves (GM := GM) (mue := mue) hL off; exact h`.
  Also ship the control file, and let build.py ask for the words "mismatch" and refuse "timeout".

**6. TIDN_Seen, `depth_drops_out` and the paper's equation (3).** The theorem needs the places along l and along the line of sight to be unrelated. The paper states equation (3) without this condition. It fails for a cluster that is long along the line to the centre and seen at a slant: with axes 2 to 1 and drift s_x alone, equation (3) says 0.50 s_x at 45 degrees, the fitted slope is 0.80 s_x. At f = 0 and 90 degrees nothing changes if the cluster does not lean.
Mend, paper: "... we see, in a cluster whose places along l and along the line of sight are unrelated (a round one, for example), ...". Also say that s_b = s_z is for clusters in the plane.

**7. TIDN_Seen, `two_frames`: "and takes as much away along the turning" is wrong.** The term is divided by the spread along l, which is Ixx at f = 0 and Iyy at 90 degrees. The two are of opposite sign, not of equal size. In my leaning train: +0.0109 and -0.0490.
Mend: "adds a slope along the line to the centre (f = 0) and takes some away along the turning (f = 90 degrees): the same W Ixy, divided by the spread along each". The theorem also needs no condition that the spread is above zero; if it is zero, all is 0 = 0. Harmless, but say so.

**8. TIDN_Seen, `upright_and_steady`: the comment says more than the statement.** "Shows sin 2f alone" is not in the statement, which has sin 2f = 0 as a condition and gives only zero there. "Keeps its shape" is put in as "has slope zero in the turning frame", which is what one would want to get out. And the general term is sin 2f over the spread, which itself changes with f, so it is not sin 2f alone.
Mend: "in particular: if the slope in the turning frame is zero and the cluster does not lean, the slope against the fixed sky is zero from the side (f = 0) and end on (f = 90 degrees)".

**9. TIDN_Law, `law_holds` and `law_keeps_250`: conditions that the comments do not tell.** "Whatever the round pull inside" is not right. The theorem needs: a pull that is inward everywhere, that does not change with time, that from rN outward is at least the law's for all 250 suns (so all 250 suns must be inside 8.64 pc), a star that never goes through the exact middle (`apart`), and a squeeze of at most 0.0062. Also, the witness of `law_keeps_250_is_not_empty` is a pull that grows with distance without end; no cluster has it, and it is only for a0 = 2.888. It shows that the conditions do not contradict each other, no more.
Mend: "... never gets 33 pc away, whatever the inward round pull inside 8.64 pc, as long as all 250 suns are there, the pull does not change, the star never passes through the exact middle, and the squeeze is at most 0.0062 (0.0056 near the Sun)." Witness: "an even pull that grows without end; it is there to show that the conditions agree, not as a cluster".
The paper's "by the law no drift" is more than this. The theorem gives a wall at 33 pc, not zero drift inside 8.6 pc.

**10. The paper's "100 to 250 times" against `doors_80_to_2900` (88 to 355).** The proof has the wider range (5 to 95 in 100 of the clusters are at 89 to 293 and 108 to 354 by the last review). 100 to 250 belongs to 2,020 down to 129 suns for the first a0 and 3,570 to 228 for the second. Three places in the paper (plain words, section 6 "What it means", and any caption) should say "about 90 to 350 times" if this theorem is cited. The comment should say where 80 and 2,900 come from.

**11. TIDN_False: three weak ones.**
- `false_last_surface_round` says X = X - T rN^2/2. That is false at sight, a straw man. Better: "the last surface is half as long along the turning" (y = rN/2), a slip one might make.
- `false_drawn_out_by_one_plus_L` is refuted with G = 0, no stars and a saddle for the depth. Correct as logic, but it leaves open that the claim holds for real clusters. Use Plummer from `a_cluster_in_balance` with L = 1.
- `false_held_at_any_energy` leaves the condition out altogether. A careless person would rather forget the tide's share in the door's energy. That version is false too, and proved in `MEND.lean` (`false_door_energy_without_the_tide`); it compiles.
The other nine are slips that people do make.

**12. `standard_law`: the comment gives numbers that stand in another theorem.** 0.59 to 0.60 and 0.69 to 0.70 are in `standard_law_near_the_sun`, which has no comment. Move them. "It switches off faster" is true only for x > 1 (1/(1+x^2) < 1/(1+x)); say "beyond x = 1, so here".

**13. `depthBM_mass`: the slope is written by hand.** The integrand is not said to be `dx (depthBM ...) c r 0`. It is (proved in `GAPS.lean`, `mass_integrand`). Put that into the statement or cite the lemma.

**14. From `uneven` to the equation.** `uneven` gives the change of mu g. That its divergence is the uneven Laplacian is an easy step, but it is only said. For the second theory nothing links the equation in `depthM_solves` to Milgrom's own. One sentence mends it: "`uneven` with nue and K in the place of mue and L gives the second theory's equation; the last step, taking the divergence with a constant outside pull, is not written out." The same comment should say that all this is the first order in the cluster's pull over the outside pull; how good that is at a tenth is not proved.

**15. `distance_drops_out` and the paper's "A wrong distance does no harm".** The theorem is right for the slope as it comes from the sky. But the paper takes out what the cluster's motion toward us does, and that part is (speed along the line of sight)/distance. A distance wrong by 10 per cent leaves 2 km/s/kpc for a cluster at 1 kpc with 20 km/s. Mend, paper: "A wrong distance hardly harms: it changes speed and place alike, and errs only in what is taken out for the cluster's motion toward us." I have not looked at whether the program does it otherwise.

**16. Small ones.**
- `held`, `two_doors`: true for every D, not only the door. Say "(D is any distance; the door is the best one)". "For ever" also means at all earlier times.
- `door`: staying at rest is one path that fits; that it is the only one is not proved. "can stay at rest".
- `laws_door`: that the law's door exists, and is only one, is not proved (`tidal_radius` does it for Newton).
- `newton_lets_go`: the name says more than the statement. Having the energy of the door is not leaving. `newton_door_energy_at_half` would do.
- `slope_is_growth`: the stars must be the same ones, and l a fixed direction on the fixed sky.
- `swelling_drops_out` and `turning_is_A_less_B` hold by rewriting only. Correct, but do not count them as findings.
- "87 theorems": about 21 are helpers and 12 are the false versions. Write "87 statements, about 54 of them results".
- `squeeze_near_the_sun`: the comment says 3.3 to 3.4, the statement 3.35 to 3.37. The tenth of a sun per cubic parsec is a measured input and is not in the head of the file; nor are the 8,178 pc in TIDN_Mond.

**17. Words in the comments that are not mathematics.** No verdict on nature is claimed outright. These lean that way: "THE HEART HOLDS"; "THE LAW WOULD KEEP THEM"; "the numbers near the Sun: A = ..., a tenth of a solar mass" and "the Galaxy's pull at the Sun ... is 2.09 to 2.10 times a0" (measurements stated as facts: write "with A = ..., taken as given"); "THE SLIP OF OUR FIRST PROGRAM" (history; it belongs in the paper); "the programs of the paper give stars far off the heap less weight" (about programs); in `false_field_stars_along_the_line`, "as the cluster's leaving stars do" (not proved anywhere: strike it).

## Pure mathematics in the paper that no theorem covers

1. Q of equation (5) for any shape, and what a circle of fixed size does to the mean of cos 2a (fault 1).
2. s_b = s_z; equation (3) for clusters whose places and depths are related.
3. "The middle stays nearly round", "the outer half is loose", "pressed flat by the disc": no theorem on the shape of a cluster in the tide.
4. "Seen end on, by the squeeze alone"; "from the side, by both".
5. 14 per cent for the second theory as a stretch of a cluster; that a settled cluster must be stretched (fault 4). The larger a0 in the second theory (1.155) is not in the numbers.
6. The curve of McGaugh, Lelli and Schombert: "16 and 18 per cent" (right: 1.160, 1.178).
7. "By the law no drift", and "a round cluster under the law".
8. That the linear equation is good enough at a tenth of the outside pull.
9. Where the law's pull from a spread-out cluster is taken as round: that equation (2) then follows from a field equation.
10. "A drift of 10 km/s/kpc is 0.1 km/s at 10 pc and 1 per cent in a million years" (right: 1.02 per cent); "3 pc in 5 million years at 0.6 km/s" (right: 4.9).
11. The taking out of the cluster's own motion star by star, and the "stretch" term H in equation (4).
12. The fit itself: the lines are fitted with less weight for stars far off; `best_line` is for equal weights. All statements on F, H, U and their errors.
13. Speeds as M^0.35, 0.16 km/s from Newton's plain formula.
14. U = 0.6 to 0.7 for the standard law takes U to go with the stretch in proportion; only the two stretches are proved.
15. That more stars go through the door toward the centre in MOND.

## Checked and right

| what | the file | mine |
|---|---|---|
| tide in the turning frame, by differences | T = 4A(A-B), 0 | 0.0016645 against T = 0.0016646; 0.0000000 along the turning |
| squeeze over stretch | 3.35 to 3.37 | 3.3579 (with the wrong sign 3.136) |
| energy in the turning frame, orbit of 1,000 units | kept | -0.29223079, -0.29223080 |
| tidal radius, 250 suns | 8.644 to 8.645 pc | 8.6442 |
| a0 over the pull there | 200.5 to 201.5; 242.5 to 243.5 | 200.70; 242.57 |
| a0 over the pull, 80 to 2,900 suns | 88 to 355 | 88.66 to 354.64 |
| the law over Newton there | 14.6 to 14.8; 16.0 to 16.2 | 14.676; 16.083 |
| the law's doors | 32.6 to 32.8; 34.2 to 34.3 pc | 32.688; 34.253 |
| the fourth-root rule lies below | yes | 32.54; 34.11 |
| last surface along the turning | 2/3 rN | 2/3; out of the disc 0.514 rN near the Sun |
| `law_keeps_250`: left below right | yes | 2.263 below 2.361 and 2.595 |
| `newton_lets_go` for 250 suns | v^2 = GM/rN | 0.353 km/s |
| a0 in (km/s)^2/pc | 2.888; 3.4905 | 2.8883; 3.4905 |
| outside pull over a0 | 2.09 to 2.10; 1.73 to 1.74 | 2.0950; 1.7334 |
| pull along | 1.47 to 1.48; 1.57 to 1.58 | 1.4773; 1.5769 |
| pull across | 1.28 to 1.29; 1.34 to 1.36 | 1.2843; 1.3493 |
| stretch, first theory | 1.150 to 1.151; 1.168 to 1.170 | 1.1503; 1.1687; a cluster on a grid 1.150 |
| second theory, ratio of pulls | 1.138 to 1.140 | 1.1391; a cluster on a grid 1.140 to 1.142 |
| standard law over ours | 0.59 to 0.60; 0.69 to 0.70 | 0.5912; 0.6989 |
| flux of the first theory's depth through a plane | 2 pi GM | 1.0000 of it |
| plain mean of cos 2a, q = 1.15 | 0.069 to 0.070 | 0.06977 |

By hand, all right: Oort's numbers and their signs; the squeeze from Poisson's equation; L = 1/(1+x), K = -1/(2+x) and L = 1/(1+x^2); the depth in the first theory (the known one, written with the root of x^2 + (1+L)(y^2+z^2)); r^4 = rN^3 (r + a0/T); the stretched copy, with speeds squared less by mue s; the sums in `two_frames`; the sign of the leaning term (a train ahead on the inner side has Ixy below zero); field stars -(A-B) y, -(A+B) x and -A sin 2f; Plummer's depth, density and pressure. Division by zero, roots of negative numbers and slopes that do not exist play no part in any result.

## Test programs beside this page

`check_numbers.py`, `.out`; `equilibrium.py`, `.out` (grid cluster in both uneven pulls); `CONTROL.lean`, `.log` (right numbers put back); `MUT.lean`, `.log`; `GAPS.lean` (compiles); `MEND.lean`, `.log` (three better altered statements, refused as they should be, and one better false version, proved).
