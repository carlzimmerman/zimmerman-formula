# LBL1, frozen page: does the label of a bit follow from fields at the place where it is?

Information only; adopts nothing; no gate word moves; kappa = 1/2, the ratio 5.41 and L* are FITTED. Alt footing only (a0 = 3490.54 (km/s)^2/kpc), as RULES.md of LTF1. Footings never pooled.

Written after a pilot and before any run that votes. What the pilot showed is in section 6: this page is not blind to it. No change after an outcome; departures go to DEPARTURES.md.

## 1. The question

LTF1's RULES.md decides by hand which halo a bit of cold charge belongs to. "Held by the galaxy" is a sum over everything that the galaxy holds, repeated until nothing changes. No field at the place of the bit knows that sum. Can a rule that reads only fields at the place do the same work?

## 2. The local rule

Everything else is RULES.md: states, forces, rates, drag, speeds, payments, clause (b) of set P.

**Fields.** For each kind k of calm charge, with density rho_k and velocity v_k:
- phi_k, its own Newton potential: Laplace phi_k = 4 pi G rho_k. **P_k = -phi_k > 0**, the climb out of its own calm charge. D_k = |grad phi_k|/a0.
- H_k = Y_k - W_k, the height of the action's field y_k at the place: Y_k the depth of the push, W_k the depth of the wall.
- **u_k, the frame that the push carries:** e_k and j_k with Laplace e_k = rho_k Y_k and Laplace j_k = rho_k Y_k v_k; u_k = j_k/e_k. For a halo that moves as one body it is exactly its velocity.
- v_k, the round speed: v_k^2 = R_k a0 E(D_k), E(D) the pull that goes with D by the law of galaxies, R_k the radius of curvature of the surface phi_k = constant (in the program the distance from the middle, which is the same in a round body).

**Rules.**
1. **Held by k:** |v - u_k|^2/2 + s H_k < P_k. s = 1 for a calm bit of k itself, else 0.
2. **Home.** Of a calm bit: its own kind, if that holds it; else the other kind that holds it, if there is one. Of a broken bit: of the kinds that hold it the one against which it moves slowest.
3. **At rest against each other.** Two kinds are, at a place, if |u_j - u_k| is at or below a sixth of the smaller of v_j and v_k there. The place is then **open**.
4. **Joining and going over:** a bit may join or go over to its home only; at an open place a calm bit may go over to any kind that holds it. Both by a touch only, and by the payments of RULES.md.
5. **At rest in k:** |v - u_k| <= v_k/6. RULES.md 3(a) (two calm bits of different kinds, one or both at rest in their own: nothing) holds but at open places.
6. **Let go.** In a touch a calm bit that its own kind does not hold, where D_k < D0/2, becomes broken; the pair pays max(-H_k, 0) from its motion. Between touches no label ever changes.
7. Not in the program (it has two kinds only): where neither of two kinds has a field (H equal within 1 (km/s)^2), a bit goes over to the kind with the deeper P.

No halo is named. In the program kind 1 is the galaxy's and kind 2 the cluster's, whose own fields come from a table; its frame is at rest.

**Two readings of the fields in the program.** SPHERES: averaged over angles, which is how RULES.md reads its heights. AT THE PLACE: at the bit itself, shapes up to l = 2 (finer ones are noise of few bits). The law means the second.

**The lead by the letter (L0):** held if w^2/2 < Y_k, for every bit, w against the mean of the 16 nearest calm bits of k. It is only read, and serves as a sabotage.

## 3. The runs

Program lbl1.py: a copy of LTF1's second.py with these rules added. Set P. 8,000 star bits, **10,000 cold bits** (the record: 80,000), shapes of the pull to l = 6, 16 polar points, half-million-year steps, a round of touches every 4 million years, 5 billion years. Draws **1 and 2**.
- Galaxies 1e11 and 3e10; orbits round500 and o1000_150; rules: orig (RULES.md), place_t, sph_t. 24 runs. Snapshots at 1, 2, 3, 4, 5 billion years.
- alone, orig, both galaxies, both draws: 4 runs. With one kind and no cluster the three rules do the same; checked by one run alone with place_t.
- two50 and two15 (1e11, alone, every cold bit marked at random, share 0.5 or 0.15 of the second kind, warmth of a merger as in GRH6 section 4), place_t, both draws; one50 and one15: same warmth, one kind. 8 runs. two50 with sph_t, draw 1.
- Sabotage: deep_t (a bit belongs to the kind that holds it deepest) on 1e11 o1000_150 and 3e10 round500, draw 1; lock_t (a calm bit never changes its kind) on two50, draw 1.

Order: draw 1, then sabotage, then draw 2. If the time is over (00:50), a test is judged on the draws that are complete, and the page says so.

## 4. Tests and lines

**A. Is it the same question?** In the eight orig runs in the cluster and the four alone, at each of the five snapshots, over bits within 100 kpc of the galaxy's middle: share for which "held by the galaxy" comes out the same by RULES.md and by rule 1. Line: **calm bits 0.98, all cold bits 0.95, at every snapshot.**
- A1, fields on spheres. A2, fields at the place.
- Words: **HOLDS** (both) / **ON SPHERES ONLY** (A1) / **FAILS**. Kill line: a snapshot of A1 with calm bits below 0.95. Told beside, no line: broken bits alone, where the bits that differ sit, the same shares in the runs driven by the local rule.

**B. Do the galaxies keep their weight?** Mass inside 4/3 Re, mean of the last five outputs, log10 of cluster over alone (same draw). For place_t and for sph_t apart: **the mean over the eight runs between -0.035 and +0.045, and the mean difference to orig with the same draw within 0.020.** Words: HOLDS / MISSES, for each. The one for place_t votes. Kill line: below -0.10. Told: every run.

**C. Small satellites** (paper, test_c.py; not blind, it was run before this page). Bodies, orbits and stars of vn7_who_belongs.py. The satellite's own halo by RULES.md section 5 where that reaches 5 half-light radii, else calm charge on the threshold D0 out to there. At the slowest place of its orbit inside the host's edge: share of the satellite's bits whose label is open to the host (may go over) although its own halo holds them, for bits at rest, at round speed and as hot as the halo can hold. **Line: 0.01 or less in each of the six.** And VN7's pair of points with the label kept: all six stay together. Words: HOLDS / MISSES.

**D. Two halos become one.** two50 and two15 with place_t, at 5 billion years: **the smaller kind has 0.05 or less of the calm charge inside the edge that the halo had at the start, and the mass inside 4/3 Re, 10, 30 and 100 kpc (mean of the last five outputs) is within 0.10 dex of the law, which is the start.** Every run. Words: HOLDS / MISSES. Controls are told; a control that misses the law takes its run's reading away. Paper (test_d.py, run before this page): times for 1e9, 1e10, 1e11 Msun; many kinds at the start; no line.

**Sabotage that must be refused.** S1: L0 must miss the line of calm bits in A. S2: deep_t must miss B (its two runs against the same two runs of orig: mean below -0.035, or further than 0.020 from orig). S3: in C, "held by the host is enough" read with the lead's depth must open more than half of the resting bits of at least three of the six. S4: lock_t must miss D's first line. A test whose sabotage is not refused has no teeth and gives no word.

**Known answers.** K1: with orig the program gives the record's places, speeds and states bit for bit over 0.2 billion years. K2: in a round halo at the start P, Y and W at the place and on spheres agree with sums over the bits within 3 % beyond 5 kpc. K3: u_k at the start within 5 km/s of the middle's velocity. K4: alone, place_t and orig differ by less than 0.010 dex inside 4/3 Re. If one fails: no word.

## 5. What is written after

- **THE_LAW.md,** one page, if A1, B (place_t), C and D hold. If A2 misses, its first lines say that the local law is not RULES.md bit by bit.
- Else the exact place where it breaks.
- In both cases the statement of what no field at the place can know, in a form that could be proved in Lean.
- By hand in any case, and said: that there are labels at all, the first label of a charge, b, D0, eps, K, q = 0.15, 750 and 375 km/s, a sixth, clause (b) of set P, kappa, 5.41. A pass shows that the label can be handed on by fields, with these numbers put in. It does not show that nature does so, and it is no point over ordinary halos, which need no label.

**Expected before the runs:** A1 0.85, A2 0.05, B place_t 0.70, B sph_t 0.85, C 0.97 (seen), D 0.85; S1 0.98, S2 0.85, S4 0.90.

## 6. What was seen before this page

Draws 101 and 102 only, 10,000 cold bits or fewer, older wordings of rule 1 (the climb with the law's curve instead of P; home = the slowest frame for calm bits too; letting go without payment).
- Inner mass against alone, mean of the last five outputs. 1e11 o1000_150: orig -0.025, spheres -0.017, place -0.028, an early version with the flow of the 16 nearest bits -0.041. 3e10 round500: orig +0.001, spheres +0.001, place -0.012.
- Agreement within 100 kpc, lowest of five snapshots. Lead by the letter, in the cluster: calm bits 0.41 to 0.61, misses. Rule 1 with P on spheres, read off two orig runs: calm 0.997 to 1.000, all 0.986 to 0.995, broken bits 0.89 to 0.98. At the place, in runs driven by the place reading: calm 0.62 and 0.64. Reason: in the tails that the cluster pulls out, D at the bit is between D0/2 and D0 and its own wall holds it; on spheres there is no wall there.
- Without payment a let-go bit made 15,000 to 31,000 (km/s)^2 of energy from nothing in the place reading. Hence the payment in rule 6.
- two50, 1e11, spheres: the second kind is below 0.001 of the calm charge inside 100 kpc after 2 billion years; inner mass -0.016 against alone. 5.7 % of the calm charge, all of that kind, had flown out, nearly all of it beyond 400 kpc.
- test_c.py: 0 in all 26 satellites by the local rule; the lead alone opens more than half of the resting bits of 5 of the six. VN7's points: 26 of 26 with the label kept.
- test_d.py: two kinds become one (0.95) inside half the edge in 0.4 to 2 billion years for 1e11, a third of that for 1e10. Somewhere between 10 and 100 kinds the energy alone stops to choose; with rule 7 the time grows with the logarithm of their number.

Termination line: LBL1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
