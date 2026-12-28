# SLG1: why does a lone galaxy slide out of its halo in our programs? Rules, frozen before any run that votes

*28 December 2026. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L\* FITTED. Footings never pooled. No full theory is chosen, none is on record.*

## 1. The question

In [GIC1](../../closure_2026_12_27/GIC1_galaxies_in_clusters_all_rules/RESULT.md) a galaxy of 1e11 Msun left alone moved out of its own halo as a whole: with alt's speed limit and 20,000 charges by 160 to 370 kpc in 5 billion years, on canonical with 160,000 charges by 74 kpc in one draw of two. A real lone galaxy does not do that. If CLS1's rules do it, they are in trouble on every page that uses them. If the program does it, some of our numbers for alt need another look. Four suspects:

1. **the rules** themselves;
2. **graininess**: too few charges, each too heavy;
3. **the shortcut for the push.** The programs give each calm charge a push of strength p(q) against q, the pull of the calm charge at its place, and take off the mean. In a round halo that is the push of the action. In a halo that is not round it is no slope of any potential, keeps no energy, and breaks the third law (known since TCL3B). A galaxy that has moved makes its halo not round. The action behind rule 1 ([OWH12](../../closure_2026_12_25/OWH12_one_action_for_many_halos/RESULT.md)) has the push as the slope of y, with lap y = div( p(q) q/|q| );
4. **the time step.** Found this morning while the new program was tried (section 5): near the middle the push is stiff, and the step of GIC1, 2 million years, is at the edge of what holds there.

## 2. Two programs

**M, smooth shells** ([slg1.py](slg1.py), [slg1.c](slg1.c)). The pull is that of shells round the stars' middle with smooth shapes up to l = 4, so no two charges pull each other singly. Meetings, speed limit, charge at rest: GIC1's own code. Stars one tenth of the charges, 8,000 at least. Step 0.5 million years, meetings every 4 million years as in GIC1. Every point starts with a mirror image, so nothing moves at the start; then the stars are put 1 kpc off, once to each side. Push **S**, the shortcut, or **Q**, the slope of y. Read: distance of the stars' middle from the middle of all mass.

**D, GIC1's own program** ([slg1_direct.py](slg1_direct.py)), its own starts, nothing changed but the step: alt with the limit, 20,000 charges, mirrored, seeds 1 to 3 (they slid by 159, 261, 222 kpc), step cut in 2 and in 4; canonical, 160,000, the start that slid by 74 kpc, step cut in 2.

## 3. The words, for canonical (no limit) and for alt with the limit, each alone

A run **slides** if the stars' middle is 20 kpc or more off within 5 billion years (GIC1's line, its D6). A pair slides if both sides do, stays if neither does. Votes: M with 80,000 and 320,000 charges, S and Q, both sides.

- **THE RULES:** Q slides with 80,000 and with 320,000. Only if the rows with shapes to l = 8 and with half the step slide too; else OPEN (known answer 4).
- **THE SHORTCUT:** S slides with both numbers, Q stays with both.
- **THE STEP:** S and Q stay with 320,000, and no run of D slides with its finest step.
- **GRAININESS:** S and Q stay with 320,000, and at least one run of D (two of three for alt) slides with its finest step.
- **OPEN:** anything else.

**FRAGILE** if one of these rows, 80,000 charges, one side, S and Q, slides where the vote of the same form stays or the other way round: another draw; stars 3 kpc off; shapes up to l = 8; half the step; 10 billion years in place of 5.

Beside, no vote: M with 20,000 charges, S; M with 1.28 million, S, one side, if the time is there; form **A**, the push of the action on record (STA1), first order in what is not round; how fast the response grows (half the difference of the two sides).

**Two looks at GIC3, no vote here:** its known answer 2 for alt with five rules failed on the galaxy of 3e10 (0.0347 dex, line 0.02): the same run with half the step. And its canonical galaxy of 1e11, 80,000 charges, alone and on the round orbit, with half the step: does the change of the inner mass move by more than 0.01 dex?

## 4. What follows, written now

THE RULES: the pages of CLS1 and of HOD3 (alt) get a note that a lone galaxy does not stay in its halo under these rules and that they never looked. THE SHORTCUT or THE STEP: the same pages get a note that their programs used it, what was seen here, and which of their numbers rest on it; a number that would change must be run again before it is quoted. GRAININESS: a note with the number of charges that is enough. No word here repairs or breaks a gate, and "stays" is no proof of stability: it is 5 billion years, one galaxy, two programs.

**Expected:** THE STEP 0.4, THE SHORTCUT 0.25, GRAININESS 0.15, THE RULES 0.1, OPEN 0.1.

## 5. Known answers, and what was seen before this page

[slg1_check.py](slg1_check.py): (1) the pull of the shells against the plain sum; (2) the third law and a moved halo; (3) a galaxy with nothing to disturb it stays, S, Q and A; (4) form Q keeps the energy; (5) stars put off the middle of an ordinary halo come back; (6) sabotage: stars pushed outward must be seen to slide; (7) GIC1's step must be seen to spoil this program, a quarter of it not.

**(4) misses its line and stays a FAIL:** the energy of all moves by 0.039 of the energy of motion in half a billion years (0.022 with half the step and 40,000 charges, 0.006 with shapes up to l = 1 only), line 0.02. So the word THE RULES needs the two rows named above. A FAIL of (1), (2), (5), (6), (7), or of (3) for S or Q, makes both sets NOT EVALUABLE; of (3) for A drops A.

Not blind: GIC1's runs that slid; lone runs of GIC3 (none slid; the largest move is 12 kpc); trial runs of the new program of at most half a billion years, canonical, from which the fourth suspect came. With GIC1's step and stars in the middle, 0.74 of the charge was at rest after half a billion years; with a quarter of it 0.998. No run of M beyond 2 billion years but the sabotage, and no run of D, has been made or read.
