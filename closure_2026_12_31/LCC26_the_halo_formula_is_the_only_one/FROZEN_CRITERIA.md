# LCC26, frozen page: is the local halo rule the only one that meets three demands? To be settled in Lean

2026-12-31. Written before any Lean file and any script of this lane. **Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.** The cold field is meant as cold dark energy. No data are read, no program of another lane is run.

## 1. The subject

The cold field is made of bits. Each bit belongs to one halo k. Halo k has its own gravity potential phi_k, made by its own cold charge only, and its own push. A bit feels the gravity of all, but only the push of its own halo. [LBL1](../LBL1_the_label_from_fields/FROZEN_CRITERIA.md) writes by hand when halo k holds a bit:

    |v - u_k|^2 / 2 + s H_k < P_k            (the rule)

u_k: velocity of the halo at the place. P_k = -phi_k: climb out of its own gravity. H_k: height of its push. s = 1 for a bit that feels the push of k, else 0. **The claim: no other test meets the three demands below.** The sum of RULES.md, which no field at the place can know, is treated in LBL1's Obstruction.lean and is not repeated here.

## 2. The statements as they were given

Below, s is the speed against the halo, W the bit's potential energy per mass in the halo's own fields (W = -P, or -P + H), g the size of the pull there, e = s^2/2 + W. A test is a yes or no T(s, W, g).

**T1, only one rule.** Demands:
- **(A)** the same answer all along an orbit: for every steady potential of a class and every motion x'' = -grad W in it, T says the same at all times;
- **(B)** no new number: T(l s, l^2 W, g) if and only if T(s, W, g), for all l > 0. If possible: it is enough to ask this of the test that (A) leaves over;
- **(C)** it is a test: true at s = 0, W = -1, some g; false at s = 1, W = 0, some g.

Claim: for e not 0, T(s, W, g) if and only if e < 0. (A) is to be stated on real motions, not on energies. The class is to be as small as possible; best are real round halos (even balls of charge with their outside, any mass and size). No demand can be dropped: for each of (A), (B), (C) and for "reads only the place" a test that meets the others and is not the rule.

**T2, where s comes from.** A bit that feels the gravity of k and not its push keeps |v - u|^2/2 - P_k. One that feels both keeps |v - u|^2/2 - P_k + H_k. For any phi_k and H_k with slopes. So (A), put to each of the two, gives the rule with its factor s.

**T3, an action alone never makes two halos one.** Halos told apart by unit vectors z in C^K. Cold charge at site i: n_i = sum over its bits of m z z^dagger. Energy E(n_1, ..., n_S) real, with slopes, unchanged when one unitary U turns all n_i. Bits turn by i eta dz/dt = Y_i z, Y_i the slope of E in n_i. Claims: (a) Q = sum of m z z^dagger over all bits never changes; (b) if Q starts as M1 a a^dagger + M2 b b^dagger, a orthogonal to b, M1, M2 > 0, then at no later time do all bits share one colour; (c) a halo of one colour can not split: positive semidefinite matrices that add up to M a a^dagger are each a multiple of a a^dagger.

**T4, what a touch can do.** Two bits of equal mass, each moving with the fluid of its own halo (v1 = u_j, v2 = u_k, w = v1 - v2 not 0), heights H_j, H_k at the place. After the touch each bit is calm in j or in k and moves with that fluid, or broken, with any velocity and height 0. Momentum is kept, motion plus height does not rise. Claims: one of them going over alone: impossible. Both in the same halo: impossible. One breaking alone: needs a height that is not negative. Both breaking: needs w^2/4 >= -(H_j + H_k). So for negative heights there is, apart from an exchange of places, only "nothing" and "both break".

## 3. What counts as what

- **PROVED:** the statement, or a stronger one, is in Lean, rests on `propext`, `Classical.choice`, `Quot.sound` only, no `sorry`, no `native_decide`, and an example shows that its hypotheses can be met.
- **PROVED, REPAIRED:** the statement as given is false in some corner, the falsehood is itself a theorem here, and the statement with the corner taken out is proved. The corner stands in the first lines of RESULT.md.
- **WEAKENED:** only a version with more asked in (A), (B), (C), or less concluded, is proved. T1 with lone wells or even pulls in place of round halos counts as weakened.
- **FALSE:** a counterexample is proved and no repair is found that keeps the sense.
- **NOT DONE:** anything else. Also a statement that holds only because its hypotheses contradict each other.

Sizes of the class in (A), from weakest to strongest theorem: 1. even pulls and wells; 2. wells alone; 3. all even balls with their outside, in three dimensions; 4. fewer balls than that. The report says which was reached.

Altered statements: a file of false variants, each refuted by a proof of its negation, and a program that alters the proofs' own files and must see Lean refuse every copy. At least: s^2 for s^2/2; (A) dropped; (B) dropped; E not unchanged under U; the wrong factor in T2; a touch without w not 0.

## 4. Seen on paper before this page

The statements were handed over with a sketch of proof. On reading it, before any script or Lean:
- **T1 looks false as given in one corner.** A bit at rest at a place where nothing pulls (s = 0, g = 0, say the middle of a ball) stays there for ever. Its orbit is one point, and (A) can link it to no other state. So a test may say what it likes there. Worse: (C) allows "some g" to be 0. The test "held if at rest where nothing pulls, W < 0, else not" then seems to meet (A), (B), (C) as written and to be wrong nearly everywhere. Repair to be tried: ask the first half of (C) where something pulls (g > 0), and leave the state s = 0, g = 0 out of the conclusion.
- In an even ball with its outside W is below 0 everywhere. So with that class nothing can be said about W >= 0, and "flies by far away" has to mean W near 0, not W = 0. States with W >= 0 occur only with a push.
- At e = 0 nothing can be decided: "<" and "<=" both seem to meet all three.
- The even pulls of the sketch look unnecessary: every state should be linked to a fast one at the middle of a deep ball.

## 5. Odds, before the first script and the first Lean file

| | odds |
|---|---|
| T1 true to the letter as given | 0.02 |
| T1 repaired, for wells | 0.97 |
| T1 repaired, for all even balls with their outside, three dimensions, motions for all time | 0.85 |
| T1 repaired, for fewer balls than all | 0.65 |
| (B) needed only for what (A) leaves over | 0.90 |
| a test for each dropped demand | 0.92 |
| T2 as given | 0.97 |
| T3 (a), (b), (c) as given | 0.92 |
| T4 as given | 0.95 |
| all four in Lean at the end of this lane | 0.80 |

## 6. What is not said, whatever comes out

- Lean checks mathematics. It does not say that nature has labels, bits, halos of their own, or this rule.
- The three demands are input. (A) is put to a halo that is alone and steady. In the field of others a bit's energy against its own halo is not kept.
- (B) says that no speed of nature or of the rules (750 and 375 km/s in the law of touches, the speed of light) enters the test. That is a choice.
- The numbers of the law of touches (0.85, the sixth, 750 km/s) stay set by hand.
- A departure from this page goes to DEPARTURES.md with its reason.

LCC26; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
