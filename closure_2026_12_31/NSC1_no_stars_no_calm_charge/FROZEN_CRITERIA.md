# NSC1, frozen page: does a galaxy in a cluster keep its weight if calm charge needs its stars?

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED. Alt only (a0 = 3490.54 (km/s)^2/kpc), set P. Footings never pooled. Cold dark energy, never a particle. **No vote: a sixth version of a rule that was changed after failures were seen. Only Carl can admit it.**

## 1. The idea

[LBL1](../LBL1_the_label_from_fields/RESULT.md): the part that a cluster tears off a halo has a wall of its own, so the fields at the place say "held". It stays the galaxy's own and the halo runs over into it. Its [Lean file](../LBL1_the_label_from_fields/Obstruction.lean) says that no test on the cold charge's own fields can tell that part from the galaxy. One that also reads the stars can.

The law has an answer of its own. In a halo at rest the push balances two pulls, that of the calm charge and that of the stars: E(D) - D = y. Calm charge has D >= D0, so a balance exists only where **y >= y0 = E1 - D(E1), E1 = D0/(1 - D0)**: 0.005686 a0 (RULES.md, section 5). That is where a halo of the law ends: 81 kpc for 3e10 Msun of stars, 147 kpc for 1e11. Farther out the stars are too weak for any calm balance. **No stars, no calm charge.**

**The one change** to LBL1's law at the place (push's frame, rules 1 to 7 as they are):

> **8. Reach.** k holds a bit only where the stars of k pull with y0 a0 or more. A calm bit of k beyond that is let go at its next touch, by rule 6: it becomes broken, and the pair pays max(-H_k, 0). If the pair cannot pay, it stays calm.

No new number. One field more: the pull of the stars of k. By hand: that stars carry the mark of their body, as the calm charge does.

## 2. Program

nsc1.py: LBL1's frozen lbl1.py, used as it is, with the line above put into the routine that reads the fields. Pull of the stars: a direct sum over the 8,000 star bits at every cold bit. Labels read with shapes to l = 6, as fine as the forces. 10,000 cold bits, draw 1.

## 3. Runs and lines

3e10 round500; 1e11 o1000_150 (the two that miss in LBL1 at l = 6); 1e11 round500; 3e10 o1000_150; both galaxies alone.

- **On each orbit** mass inside 4/3 Re, mean of the last five outputs, in the cluster less alone of the same draw (LBL1's stored orig runs), from **-0.035 to +0.045 dex.** Words, without a vote: **KEEPS ITS WEIGHT** (all four) / **LOSES IT** (any below) / **CANNOT TELL** (a known answer fails).
- **Known answer:** alone, each galaxy within 0.010 dex of RULES.md's alone inside 4/3 Re, and nothing let go beyond 1 in 100 bits.
- **Sabotage, there already:** the same program without line 8 is LBL1's l = 6 run: -0.039, -0.076, -0.014, -0.018. So the line can be missed.
- Told beside: 10, 30, 100 kpc; the share that stays calm; where the calm charge sits against the stars.

**If all four are inside:** (a) draw 2 and shapes to l = 10 on the two worst orbits, same lines; (b) LBL2's four falls with line 8, the stars of both bodies counted where the two are at rest against each other; (c) on paper, the 26 satellites: how much of each halo lies within reach; (d) a program in three dimensions without a middle, written by somebody who has not seen these numbers. If one is outside: said so, no further version from me without Carl's word.

**Expected, written before the runs:** 3e10 round 0.75, 1e11 deep 0.6, 1e11 round 0.9, 3e10 deep 0.85; all four 0.5; alone 0.95.

## 4. What was seen before this page

- SFW1, the fifth version ("at rest" against the stars): at 3 billion years no better than LBL1 on the two orbits that miss.
- On finished snapshots three tests that read the stars were set against RULES.md's count over the whole, calm bits only. Reach (this page): of the bits that RULES.md would let go in LBL1's l = 6 runs from 2 billion years on, 0.82 to 1.00 lie beyond it, but 0.40 in one (1e11 deep, 3.0); of those that RULES.md keeps, 0.00 to 0.20. Two others do badly: "gravity, seen from the falling stars, points away from them" and "the kind's own charge pulls toward the stars with less than D0/2".
- TOR1's first three runs with RULES.md's count over the whole and the same payment are inside the lines. So letting go in a touch, and paid, is fast enough.

Termination line: NSC1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
