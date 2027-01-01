Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# TOR1, frozen page: is the pass of galaxies inside clusters paid for?

Alt footing only (a0 = 3490.54 (km/s)^2/kpc). Cold dark energy, never a particle. Written before any run of part B. No change after an outcome; what is changed later goes to DEPARTURES.md.

## 1. The question

LTF1 gave sets P and J a clean pass: galaxies that move through a cluster keep their inner mass. Its RULES.md lets a calm bit of the galaxy go, for nothing, as soon as the galaxy does not hold it and it is where D1 < D0/2 and |Hg| < 1. Both are read **on spheres** round the galaxy's middle. The forces are the exact slope of the push energy F **at the place**. LBL1 says: in the torn-off tail D at the place lies between D0/2 and D0, so the height there is 72,000 to 282,000 (km/s)^2 below nil, and each release makes that much energy from nothing. Is that so, and does the pass hang on it?

## 2. Part A, the energy, by a solver of this lane's own

F[g] = a0^2/(4 pi G) times the integral of U(|D_0 + D_g|) - U(|D_0|) - b S(|D_g|). My program sums the pull of every calm bit directly at the points of nested cubic grids (no expansion about a middle, no Fourier sums, no field routine of lbl1.py or second.py) and adds F up over the cells. A bit is a soft ball (weight (1 - r^2/L^2)^2, L = 3 s), s the smoothing length. The height is the exact slope of that sum.

Known answers, all before a tail is read:
- KA1. Round halo on the law, both galaxies, 10,000 bits, s = 3 and 5 kpc: wall part of F within 3 % of a one-dimensional integral of the smooth law, height at 20, 40, 60 % of the edge within 3 % of the full depth.
- KA2. F without one bit less F with it, against minus its height: 1 % for bits well inside and bits at the edge.
- KA3. Half of the bits at twice the weight: wall part of F within 2 %, height within 3 %.

Then: RULES.md's own runs (orig, 10,000 bits, draw 1) are taken up at 1, 2, 3, 4 billion years and go on for 0.1 billion years with nothing changed; at the rounds in which bits are let go, F before and after, for single bits and for all bits of the round together. s = 3, 5, 8, 12 kpc. And a run of my own with 80,000 bits to the first rounds of letting go, read the same way.

Words of A:
- **THE ENERGY IS MADE FROM NOTHING:** on both orbits (3e10 round500, 1e11 o1000_150) F rises by more than 36,000 (km/s)^2 for each unit of released mass (half the lowest number claimed), all bits of a round together, at each of the four smoothing lengths, and with 80,000 bits the number is not below 0.7 of that with 10,000.
- **NIL:** below 1,000 at a smoothing length at which the halo's own wall is still there to 20 %, or falling toward nil as the bits get more.
- **CANNOT TELL:** else, or a known answer fails.

The strongest defence of the record is tried on purpose: smoothing lengths up to 40 kpc beside the halo's own wall at the same smoothing. Is there one at which the tail's energy is gone and the halo's wall is not?

Told: the sum over a whole run against the push energy and the wall energy of the galaxy, its binding, its motion through the cluster.

## 3. Part B, runs with payment

Program tor1.py: lbl1.py copied, one rule added (tor1_against_lbl1.diff). **Rule "paid".** Who is held, who may join what, who is at rest, rates, drag and clause (b) of set P stay RULES.md's, read on spheres. What changes:
1. Every payment and every comparison of heights (rules 2, 3c, 4, 5, 7, 8 of section 4) uses the height at the place, shapes to l = 6, the cluster's part from its table as before.
2. A bit that RULES.md would let go is let go only in a touch, own or with the cluster's charge (any kind of partner), and only if w^2/4 is at least max(-H at the place, 0); then w'^2 = w^2 - 4 max(-H, 0), nothing else happens in that touch, and the bit is broken. If the pair cannot pay: RULES.md's touch, and the bit stays calm and the galaxy's own. If RULES.md's touch has changed the state of one of the two already, the price comes from the motion that is left.

Grid l = 6, 256 shells, 16 polar points, 10,000 cold bits, 8,000 star bits, half-million-year steps, 5 billion years, draw 1. Draw 2 only if there is time.
- Set P, paid: 3e10 round500, 1e11 o1000_150, 3e10 o1000_150, 1e11 round500. orig and alone from LBL1's finished runs (same seeds); what is missing is made here.
- Set J: alone, orig, paid for 3e10 round500 and 1e11 o1000_150.
- Sabotage, set P: **nil** (the price of letting go times 0) and **dear** (times 1000), 3e10 round500 first, 1e11 o1000_150 if there is time.
- RULES.md's own runs 3e10 round500 and 1e11 o1000_150 made once more with the books written down.
Order: set P paid; set J alone and orig; set J paid, sabotage; the books. At most four processes at once. Stop about 03:40; what is missing is then said.

Known answers: KB1. tor1.py with "orig" gives lbl1.py's places, speeds and states bit for bit (snapshot at 1 billion years). KB2. In a round of touches with made-up numbers: momentum kept in own touches, motion lost equal to the price, the cluster's half left out as RULES.md says.

**Lines** (LTF1's): mass inside 4/3 Re, mean of the last five outputs, cluster less alone, same draw: from -0.035 to +0.045 dex on every orbit. Told beside it: 10, 30, 100 kpc, and paid less orig.

Words, for each set:
- **THE PASS IS PAID FOR:** every orbit run with "paid" is inside.
- **THE PASS RESTS ON A FREE STEP:** an orbit is below -0.035 although orig is inside, and paid less orig is at or below minus twice the scatter of one run (0.002 on round500, 0.008 on o1000_150: LTF1's; two draws at 10,000 bits gave 0.001 and 0.005).
- **CANNOT TELL:** orig itself is outside on that orbit, or an orbit is below the line by no more than the scatter allows, or a known answer fails, or the sabotage is not seen. Say why.

Sabotage that must be seen: nil gives orig's loss back within twice that scatter; dear loses at least as much as paid, within the scatter.

## 4. Part C, on paper, no vote

When RULES.md lets bits go, could the torn-off piece become a halo of its own for nearly nothing? All calm bits outside (D1 < D0/2 or not held) that the galaxy does not hold go together from kind g to a new kind t. F[g without them] + F[t] - F[g], my solver, s = 3, 5, 8, 12 kpc, for each unit of mass moved; the orig snapshots and the tails of LBL1's runs place_t (l = 2 and l = 6). Beside: letting the same bits go to broken, and what a touch can pay. Push and wall of the tail on the rest before and after. **Small** means 10,000 (km/s)^2 or less at s = 5 and 8. Only then ONE run with a third kind (3e10 round500, set P); it has no vote. It would be a fifth version of a rule made after failures were seen, and only Carl can admit it.

## 5. What was seen before this page

LBL1's numbers, 10,000 bits, draw 1, inner mass against alone: 3e10 round500 orig -0.0004, place_t (labels to l = 2) -0.0095, to l = 6 -0.039; 1e11 o1000_150 orig -0.031, place_t -0.030; 1e11 round500 orig -0.008, place_t -0.021; draw 101: orig +0.001 and -0.025. 3e10 o1000_150 was not finished. LBL1's readings of the wall in the tail (its shapes and its own grid). By hand: the cluster's loose charge stays below D0 everywhere (at most 0.061), so its push on the galaxy's calm charge is nil and no term is missing in LBL1's height. A bit at 500 kpc touches the cluster's cold charge 2.3 times in a billion years at about 2,000 km/s, so w^2/4 is about a million and can pay any such wall; own touches in the tail cannot. So "paid" should let the tail go about half a billion years later than RULES.md on the round orbit.

Note: 1e11 o1000_150 with orig is only 0.004 inside the line at this number of bits. A small loss there cannot be told from chance with one draw.

**Odds.** A: made from nothing 0.90, nil 0.03, cannot tell 0.07. Set P: paid for 0.35, free step 0.30, cannot tell 0.35. Set J: paid for 0.45, free step 0.25, cannot tell 0.30. Sabotage nil seen 0.75, dear seen 0.80. C small or negative: 0.15.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
