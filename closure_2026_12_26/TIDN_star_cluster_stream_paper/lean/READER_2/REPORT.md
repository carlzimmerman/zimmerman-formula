# Second reading of the Lean proofs of the paper TIDN

## Verdict

I found no false theorem, and no theorem that is empty. One comment is wrong as physics: `drawn_out_speeds` says the squares of the speeds are LESS; by its own formula they are 1.28 and 1.35 times LARGER near the Sun. A few other comments, `drawn_out` first among them, say more than their theorems prove. The first reader's 17 points are mended in the Lean files but for small rests. In the older draft of the paper that I was given, several of them still stand.

## Faults, by weight

**1. `drawn_out_speeds` (TIDN_Mond): "are all less by the factor mue s". Wrong way round.**
The theorem says: new speed squared = old speed squared DIVIDED by mue s. Near the Sun mue s = 0.779 (first a0) and 0.741 (second), below 1. So the squares are larger, by 1.284 and 1.349. The statement is right. Only the comment is wrong. (The first reader's page has the same slip.)
Write: "the squares of the speeds, pressure over density, are those of Newton's cluster divided by mue s. Near the Sun mue s is 0.78 and 0.74, so they are larger, by 1.28 and 1.35."
(These numbers are mine; they equal the pull across in `numbers_near_the_sun`, since 1/(mue s) is that pull.)

**2. `drawn_out`: "and no others" is not in the statement; and `Balance` asks for less than a cluster.**
(a) The theorem speaks of a triple and ITS copy. That every balance in the uneven pull IS such a copy is one more step (undo the stretch). It is true. I proved it: `no_others` in SECOND.lean. It compiles, on the three standard axioms. Take it over, or strike "and no others".
(b) Slopes are Lean's `deriv`, which is 0 where no slope exists. The "if and only if" does not hold for a wrong reason: stretching keeps "has a slope" and "has none", so both sides err together. But `Balance` itself can be met for a wrong reason. A pressure that is 1 at ratios of whole numbers and 0 elsewhere, with no stars, meets it (`balance_without_slopes`, proved).
(c) `Balance` does not ask that the density is not below zero, that the mass is finite, or that the cluster ends. A saddle for the depth, with no stars, meets it (`empty_saddle`, proved). So "Newton's clusters of this kind are round" is not true of `Balance` alone.
Write, from the second sentence on: "Every balance in the uneven pull is such a copy (`no_others`). Balance is meant as in `Balance`: the equation of pressure, with a pressure alike in all directions; the first theory; no tide. Slopes are Lean's, which are 0 where there is none; so read it for a depth with two continuous slopes and a pressure with one, which the stretch keeps. `Balance` does not ask for a finite mass. That Newton's clusters are round holds for a density that is nowhere below zero, has a finite mass and falls away outward; it is a known theorem and not proved here."

**3. `on_a_fixed_circle` (TIDN_Shape): it is about the stars ON one circle, not INSIDE it.**
Section 5 reads the mean of cos 2a over the stars inside a quarter of the tidal radius. The heading says "the stars inside a circle", the comment says "THE HEARTS' MEASURE". Missing: multiply by r, add up the circles from 0 to the edge, and divide by the number of stars. I proved both: `on_a_fixed_disc` and `mean_on_a_fixed_disc` in SECOND.lean. Take them over.
Without them write: "ON ONE CIRCLE. A round cluster whose stars thin out outward, strictly and at every distance, `dens R` of them per area, is drawn out along the disc by q above 1. On every circle about its middle the sum of cos 2a over the stars on that circle is above zero. The hearts' measure is the mean over all stars inside such a circle: these sums added up from the middle to the edge, over the number of stars. That step is not taken here."
With them add still: "This gives the sign, not the size. It is for the smooth cluster seen on the sky; q is the stretch as seen, the full one only from the side. The tide is not in it."
The size, by my sums for Plummer's cluster drawn out by 1.15 and cut at 0.25, 0.5, 1, 2 scales: 0.004, 0.012, 0.032, 0.054. No theorem carries the paper's 0.02 to 0.03.

**4. Head of TIDN_Shape: "if and only if ... and so is, on every fixed circle, the sum of cos 2a".**
For the fixed circle only two things are proved: above zero for q above 1, zero for q = 1. Nothing for q below 1, so no "only if".
Write: "Proved: Q is above zero if and only if the ring is drawn out along the disc. And on every fixed circle the sum of cos 2a over the stars there is above zero if a cluster that thins out outward is drawn out along the disc, and zero if it is round."
Also "Q is larger, and the mean inside a fixed circle smaller" is right (0.1045; see fault 3) but not proved. Add "(by sums, not in Lean)".

**5. `depthM_mass` (TIDN_Mond): it does pin the mass, but not the depth, and its words are garbled.**
It pins the mass: an added mass c at the middle would add 2 pi c to the first integral. It does not show that no other depth fits. The depth of a double pole, x/r^3, also solves the equation without a source off the middle, and sends nothing through the plane (my sum: 0.0). It is ruled out only if the depth has to go as 1/r near the mass. The same holds for `depthBM_mass`.
"the pull nue (1 + K d/dx) of Newton's" is not a formula for a pull. The source is nue (gN + K <e,gN> e); its part along the outside pull is nue (1+K) times Newton's.
Write: "and its mass is M: through a plane at c > 0 across the outside pull go 2 pi GM nue (1 + K) of the lines of its pull. As many go through it of its source, nue (gN + K <e,gN> e), whose part along the outside pull is nue (1 + K) times Newton's. (That no other depth of the same mass solves the equation, if it goes as 1/r near the mass, is not proved here.)"

**6. `false_the_frame_does_not_matter`: the comment tells another statement.**
The statement says: the slope is the same in both frames, for all places and speeds. The comment speaks only of a cluster at rest that leans; that is the example that refutes it.
Write: "the slope is the same against the fixed sky as in the turning frame. (Refuted by two stars at rest in the turning frame, on a line that leans.)"

**7. `false_door_energy_without_the_tide` is refuted with no cluster at all (k = 0, P = 0).**
Right as logic, but the same weakness that the first reader named in another line. Write in the comment: "(Refuted by a star in the tide alone, with no cluster.)" A point of mass would be better.

**8. `law_keeps_250_is_not_empty`: for the first a0 only, and the comment does not say so.**
Its even pull gives 0.2138 at the tidal radius. The law asks 0.2112 with a0 = 2.888, but 0.2314 with 3.4905. Add: "(for a0 = 2.888; with 3.4905 this pull would be too weak)".
`law_holds` leaves out two conditions in its comment: add "the stretch and the squeeze are not below zero".

**9. `ringQ`: "Every ring ... gives the same Q, so the whole cluster ... has it too" stands as a fact.** It is right (my sum tends to 0.104 as the edge goes out). It is not proved. Add "(not proved here)".

**10. Small ones.**
- `through_the_plane`: "a pull that falls as the n-th power". It is the DEPTH that falls as the n-th power; the pull falls one power faster. Write "for a depth that falls as the n-th power".
- `tide_in_a_spread_cluster`: "it stays above zero even in the middle" is a limit for b not zero; the theorem has r > 0. Write "toward the middle it goes to (b/rN)^3, not to zero". Its rN is the tidal radius of a point of the same mass; the cluster's own balance lies at 0.973 of it for b = 0.23.
- `spread_cluster_at_a_quarter` is the stretch only. The squeeze is 3.36 times that, about 0.13 of the pull. So "the middle stays nearly round" still has no theorem.
- Head of TIDN_False: "So the true ones are not empty words" does not follow. Write: "They guard against slips. That the true ones are not empty is shown by the four examples: `held_is_not_empty`, `law_keeps_250_is_not_empty`, `thins_is_not_empty`, `a_cluster_in_balance`."
- `numbers_near_the_sun`: "the Galaxy's pull at the Sun ... is". Write "with the numbers taken as given, ... is".

**The false versions as slips.** The other twelve are slips that a careful person can make. `false_ring_half` is right to first order in q - 1 and is refuted at q = 3: a fair one. `false_laws_door_at_newtons` is not an altered copy of a theorem but a different claim; it is still a fair one.

**What is right in the new and changed statements.** All the others that you named say what their comments say. My numbers: at a quarter 1/25.51; half the mass inside 0.300; a0 over the pull 88.66 to 354.64; the law's doors 32.69 and 34.25 pc; at the wall 2.263 below 2.361 and 2.595; flux of the second theory's depth 8.5765 on both sides. The conditions can be met. No division by zero, no root of a negative number and no missing integral carries a result: the two integrals over the plane come out not zero, and Lean gives 0 to one that does not exist.

## The first reader's 17 points

In the Lean files:
- Mended: 2, 5, 6, 8, 10, 12, 13, 14, 15, 16, 17.
- 1: in the main. Rests: faults 3, 4, 9 above.
- 3: in the main. Rest: fault 5.
- 4: the way back is there, for a triple and its copy. Rest: fault 2.
- 7: the wrong words are gone. Not said: if the spread along l is zero, the statement is 0 = 0.
- 9: conditions told. Rest: fault 8.
- 11: all three replaced. Rest: fault 7.

In the older draft of the paper (you are rewriting it; look at these):
- point 6: equation (3) stands without its condition;
- point 15: "A wrong distance does no harm";
- point 10: "100 to 250 times below a0", where `doors_80_to_2900` has 88 to 355;
- point 2: "The middle ... stays nearly round";
- point 9: "by the law no drift";
- point 4: "is drawn out ... by 14 to 17 per cent" with no word that the 14, the second theory's, is computed and not proved.

## The counts (121 statements)

By my own sorting; a few could go either way. `count.py` checks that the names add up.

**56 results** (11 of them put in numbers: squeeze_near_the_sun, quarter_and_half, spread_cluster_at_a_quarter, doors_250, doors_80_to_2900, law_factor_250, laws_doors_250, law_keeps_250, fifteen_per_cent, numbers_near_the_sun, standard_law_near_the_sun)
- Tide (7): stretch, squeeze, squeeze_near_the_sun, energy_kept, held, two_doors, door
- Law (19): tidal_radius, tide_over_pull, quarter_and_half, tide_in_a_spread_cluster, spread_cluster_at_a_quarter, newtons_doors, newtons_door_energy, last_surface, law_solved, law_at_least, laws_door, laws_door_is_one, law_holds, newton_door_energy_at_half, doors_250, doors_80_to_2900, law_factor_250, laws_doors_250, law_keeps_250
- Seen (10): best_line, slope_is_growth, steady_has_no_slope, two_frames, upright_and_steady, distance_drops_out, view, depth_drops_out, field_stars, field_stars_seen
- Shape (5): mean_cos2a, fifteen_per_cent, Q_tells, on_a_fixed_circle, round_on_a_circle
- Mond (15): uneven, depthBM_solves, depthBM_mass, pulls_BM, drawn_out, longer_everywhere, drawn_out_speeds, depthM_solves, pulls_M, depthM_mass, law_L, law_K, numbers_near_the_sun, standard_law, standard_law_near_the_sun

**51 helpers**, of which 4 are examples that show that conditions can be met
- Examples (4): held_is_not_empty, law_keeps_250_is_not_empty, thins_is_not_empty, a_cluster_in_balance
- Steps, special cases and mere rewritings (47): turning_is_A_less_B, far_zero, far_deriv, Path.square, PN_slope, cube_of, sum_off_middle, half_of_root, swelling_drops_out, ring_pos, cos2a_is, re_of_quotient, on_the_circle, round_reads_nothing, weighted, rad_continuous, weighted_continuous, two_stars, turn_a_quarter, ring_turns, lean_of_ring, rad_sum_pos, Q_round, root_slope, root_slope2, open_around, root_twice, slope_on_the_plane, slope_scaled, scaled_x, scaled_xx, scaled_y, scaled_yy, scaled_z, scaled_zz, root_power, milgrom_twice, sum_pos, depthM_eq, through_the_plane, slope_on_the_plane_M, pl_y, pl_z, pl_pos, plPsi_twice, mid_pair, together_pair

**14 false versions proved false**: false_minus_in_the_squeeze, false_stretch_along_the_turning, false_door_energy_without_the_tide, false_laws_door_at_newtons, false_last_surface_half, false_growth_of_the_square, false_the_frame_does_not_matter, false_field_stars_along_the_line, false_ring_half, false_Q_without_direction, false_a_round_pull, false_drawn_out_by_one_plus_L, false_whole_K, false_half_K_through_the_plane

For the paper: "121 statements: 56 results, 47 steps on the way, 4 examples that show that the conditions can be met, and 14 false versions proved false."
With `no_others`, `on_a_fixed_disc` and `mean_on_a_fixed_disc` taken over it would be 124 and 59.

## build.py

A `sorry` does not slip through: Lean's warning and the source text are both searched. An extra axiom does not: every printed list is checked. A theorem missing from Main, or one that Main does not print, stops it. A line refused for another reason does not pass: "mismatch" is asked for, and the control must pass. I laid MUTATE and CONTROL side by side: each of the 15 pairs differs in the altered words alone. MUTATE's last log shows a mismatch on all 15 lines.

Three gaps, none of which hides a fault today:
1. **A missing file leaves the old "ACCEPTED" on the disk.** The program then stops with an error before it writes build.out. I tried it with TIDN_MUTATE.lean taken away (and a stand-in for Lean): exit 1, and build.out still said ACCEPTED. Mend: as the first step after `here` is set, `(here / "build.out").unlink(missing_ok=True)`.
2. **build.out does not say what was built.** No Lean version, no Mathlib pin, no sums of the source files. Mend: print the output of `lean --version` and the SHA-256 of each file.
3. **The option `debug.skipKernelTC` would not be seen**, for it leaves no axiom behind. No file sets any option (I searched). Mend: refuse the word `set_option` in the sources.

## What I did, and what not

Compiled: SECOND.lean (five small theorems of mine, all pass). Numbers: nums.py, nums.out. Counts: count.py, count.out.
Not done: I did not rebuild the set, and rely on build.out and on the compiled files in lean2/out. I read the unchanged statements, but did not work through them again. I did not check where 80 and 2,900 suns come from. That Newton's clusters are round, with the conditions in fault 2, I give from memory. I have not seen the new draft of the paper.
