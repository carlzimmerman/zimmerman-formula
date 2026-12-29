# LTS2, addendum A1: two known answers failed; what can still be read, and how

2026-12-28, near midnight. Written after the known answers were read ([lts2_known.out](lts2_known.out)) and before any run that votes was opened. The frozen page allows no second try without a page of its own; this is that page.

## 1. By the letter
**NOT EVALUABLE, both sets.** That stays the first word wherever this lane is quoted. LTS1 before it ended the same way, so this is the second time running that a known answer of ours fails and a second reading is written. The second reading weighs less for it.

## 2. What failed
- **K2, second line.** LTS1's law, set P, 3e10, round orbit, own halo: -0.102 in place of -0.010 (line 0.03). Up to 3.5 billion years the run stands at -0.014. Then the galaxy's halo slides off the stars: its middle goes from 2 kpc to 26 kpc between 3.5 and 3.9 billion years and comes back, and half of the cold mass inside the line's radius is gone. The middle is not lost: 90 per cent of the stars inside that radius are still there. LTS1's own run of the same start did not slide, but its halo too was once 8.9 kpc off.
- **K4, second line.** Set J, 3e10, 1500 to 300, a variant that does not vote: the run finishes and the inner mass does not move (-0.000), but the guard M2 gives 36,230 fresh shapes where 400 were allowed, nearly all after 4 billion years. The guard hides a trouble there; it does not cure it.
- The other seven lines pass.

## 3. Is the slide chance, or did our mend bring it? (S1)
The set-up of K2's second line, draws 3, 4, 5 and 6, each with LTS1's old way to find the middle and with the mended one: eight runs, and with the two there are, five of each. A run slides if its own cold mass inside the line's radius falls below half of its start while more than half of the stars there stay.
- **CHANCE:** at least one run with the old way slides.
- **OURS:** none with the old way, three or more with the mended one.
- **OPEN:** anything else.

The runs that do not slide must lie within 0.03 dex of -0.010 (inner mass against their own start, less the drift of the galaxy alone).

Expected: CHANCE 0.6, OPEN 0.25, OURS 0.15.

## 4. The second reading
Given only if S1 says CHANCE and the runs that do not slide repeat. Otherwise the lane ends at section 1, and its numbers are shown without a word. The lines are those of the page. Stricter than the page in four ways:
- an orbit is inside only if both draws are inside, and outside only if both are outside; else it is undecided (the page took the mean);
- a run of set J with more fresh shapes than one per 1,000 bits and billion years counts as undecided, votes and rows alike;
- PASSES needs all six entries of r1 to r3 inside (the page: none outside);
- it is said each time that it is a second reading, of one program, of a repair made after the failure.

FAILS, HANGS, FRAGILE and the word on the slip are as on the page. The program is [lts2_second.py](lts2_second.py), tried on made-up numbers only.
