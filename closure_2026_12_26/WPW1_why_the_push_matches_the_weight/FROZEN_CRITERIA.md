# WPW1 frozen criteria: why should the push match the weight?

2026-12-26, on Carl's request. Committed alone with [WPW1_Statement.lean](WPW1_Statement.lean) and the number checks. **This freeze fixes what is claimed. It is no test of whether it can be proved: proofs of all of it existed already in a work folder (section 4).** **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[NCC1](../../closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md) proved what the law of galaxies takes in Einstein's gravity: at weak pull the fluid's push must match its own weight, and what is left over must be s^2/a0. It gave no reason, and said so. Two things are asked here:

1. **Is there one property that says both halves at once,** without naming a0, a galaxy or a speed? And what does it mean in Einstein's gravity in full?
2. **Is there physics that would bring it about?** Known pieces are tried one by one, each only as far as a theorem goes.

A property that turns out to be as strong as the law is the law in other words. It may show where to look for a reason; it is not one. This page will say so in its first lines if that is how it ends.

## 2. The targets, in words

"The sum" is all the halo's pressures added up: the three of the fluid's field and the three of gravity's own, which come to -g^2/(8 pi G). "Space of threads": true lengths times the clock rate.

| | statement |
|---|---|
| **W1** | exact, in every galaxy of NCC1: all pressures added up, the stars' too, are -N^2/(16 pi G) times the scalar curvature of the space of threads |
| **W2** | any fluid: push and weight agree to first order if and only if the sum fades faster than s^2 |
| W3 | the sum is what stretching costs; and it is exactly nothing below s1 if and only if Q = s - k s^2 there |
| **W4** | the same as a word on space: the stars' own pressure is all there is in the scalar curvature of the space of threads, in all exact galaxies of a fluid, if and only if Q = s - k s^2 with k > 0; and then the law holds with a0 = 1/k |
| **W5** | a smooth fluid gives the law with some a0 if and only if the sum fades faster than s^2 and its second slope b is not 0; then a0 = -2/b |
| W6 | a fluid that need not be smooth: a sum below K s^4 gives the law with one a0, or for no a0 |
| W7 | back: a fluid that gives the law has a sum that fades faster than s^3 |
| W8 | how close the match is: the weight falls short of the push by just the stars' share of the pull |
| W9 | there is such a fluid for every a0, and it has exact galaxies |
| **W10** | direction by direction the pressures are not nothing: 2/3 along the pull, -1/3 and -1/3 across it, times k g^3/(4 pi G) |
| R1 | heat: a charged hole in an expanding space is as warm as the universe if and only if its push matches its weight |
| R2 | a thing that is nothing but its push weighs as much as it pushes, in one measure of its size and not in the other |
| R3 | the warmth of empty expanding space, with Milgrom's guess put in by hand, has both halves, with a0 = 2 H |
| R4 | a free ruler gives the cube by scaling alone, but has a greatest value only where the match is there already |

**Altered statements, each to be proved false:** (X1) it is enough that the field's pressures alone add up to nothing; (X2) the match alone gives the law; (X3) the property says how large a0 is; (X4) R1 at any edge of the hole; (X5) Einstein's tensor of the space of threads has no part along the pull either.

## 3. What counts

- **PROVED:** W1 to W10 and R1 to R4 as frozen, X1 to X5 false, no `sorry`, only Lean's three standard axioms, all files compiled again from source at the end, NCC1's too; wrong proofs refused; changed statements refused where they were changed.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **The word on the reason** is given apart from the word on the proofs. A REASON FOUND needs a piece of physics that gives both halves, does not put them in, and does not clash with what is on record. Anything less is NO REASON FOUND, with a table of what each piece gives and what kills it.

## 4. Done before this page was committed

- **Numbers.** [wpw1_known.py](wpw1_known.py) tries every statement on numbers, W1 in exact galaxies whose third equation of Einstein's comes out by itself as a check: all pass, the altered ones fail as they should, and four wrong versions are caught ([output](wpw1_known.out)). This proves nothing.
- **A first wording was attacked by an independent reader** (a fresh agent with its own Lean proofs). It found no formal statement false, and thirteen places where the words said too much. The worst: "the halo holds no pressure" and "leaves space without curvature". Only the SUM of the pressures is nothing, and only the SCALAR curvature. The words were mended. W10 and X5 were added so that this stands in the formal text; W5 was made to run both ways; R1, R2 and R4 got their weak points as parts of their own.
- **The second wording went to the same reader,** who again proved all of it and found more words to mend. They are mended here; the formal text is the one the reader proved.
- **Proofs.** The reader proved or refuted every statement above; so did the author of this page, in another way, for the text as it stands here. They follow in a later commit.
- **The reasons were tried too,** and the word stood at NO REASON FOUND when this page was written.

## 5. What no word here says

- **Not that nature has such a fluid,** nor that the pressures of a real halo add up to nothing. The push on record has the property only nearly, and only for pulls between its threshold and a0.
- Nothing about the size of a0, kappa = 1/2, 5.41, the threshold, eps, K, q or 900 km/s, nor about the three failures on record (small satellites, the Milky Way, galaxies in clusters).
- **Round bodies at rest only.** Nothing on whether such a halo is stable. The even pressure of dark energy itself is not counted.
- **What is known already:** that the weak-field law is the same at every scale is Milgrom's (1997, 2009). Holes as warm as the universe with M = Q are Romans's (1992). The self-energy sum is Arnowitt, Deser and Misner's (1960), the warmth sqrt(s^2 + H^2) Deser and Levin's (1997) and its use for the law Milgrom's (1999). W1 is the trace of a textbook form of Einstein's equations at rest. What may be new is its use here (W4, W10) and the proofs.
- Lean checks the proofs, not the reading.

Termination line: WPW1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
