# TID3, addendum A, before the reading: two faults in a branch of the program that the rehearsals do not use

Written on 26 December 2026, after the rules and programs had been committed (0821227ebc) and before any number of the real hearts had been printed.

**What happened.** The first start of the reading stopped with an error before it printed anything. For the real sky the program scales what MOND asks with each cluster's own distance from the Galaxy's centre; made-up skies are read without that step, so the rehearsals had not gone through it. A bracket stood in the wrong place there. We mended it and then sent *made-up* stars through that branch, in the place of the real ones. This showed a second fault: the lists give the distance from the Galaxy's centre in kpc, and the program took it for pc, so that MOND's stretch came out a thousand times too small. The same fault was in the line that picks clusters whose own pull is under a tenth of the outside pull, and in `tid3_after.py`.

**What was changed.** One bracket and the unit, in three places of two programs. No rule, no line, no fit. The size of the scaling is now 0.64 to 1.55 times that at the Sun's distance, 1.05 in the middle. The clusters whose own pull is under a tenth of the outside pull are 88 per cent of all, not all.

**Checked** with two made-up skies in the place of the real one, through every line of the branch: a Newton sky (three in ten lists lose the thin edge) reads U = -0.06 +- 0.14, +0.03 +- 0.17, +0.12 +- 0.14 (cb, cr, ab) and gets NOT STRETCHED, ROUND AS NEWTON SAYS; a MOND sky (cb) reads +0.81 +- 0.13, +0.69 +- 0.16, +0.87 +- 0.16 and gets CANNOT TELL, since it is one of the many MOND skies for which 5 errors are not reached.

`FROZEN_PROGRAMS_A.txt` holds the new sums. The first list stays as committed.
