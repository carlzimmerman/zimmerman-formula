# OPR1 frozen criteria: is the smoothness gap of spine row S2b exactly a published theorem?

2026-12-22. Committed alone, before any proof. Information only: adopts nothing, moves no gate word, edits no word of the derivation spine.
kappa = 1/2, 5.41 and L* are FITTED. Every statement is for all a0 > 0, so for both footings alike.

## Question

FEX1 proved that every isolated body has exactly one field, and carried smoothness as a home-made hypothesis, the Prop `FEX4.InteriorC1`.
Does a published theorem, taken with its own hypotheses, give `InteriorC1` for form B's flux? Every hypothesis has to be checked in Lean.

## What had been read before this page was written

- C. A. Antonini, "Local and global C^{1,beta}-regularity for uniformly elliptic quasilinear equations of p-Laplace and Orlicz-Laplace type",
  Nonlinear Analysis (2026), doi 10.1016/j.na.2026.114266, in the version arXiv:2601.07140v3: Theorem 1.1, equations (1.2) to (1.13) and the spaces of
  Section 2.2 read as rendered text on the arXiv page. The journal version was not opened. The proof was not checked.
- G. M. Lieberman, Comm. PDE 16 (1991) 311, Theorem 1.7: the original was NOT read. Restatements read: arXiv:2305.06874 Theorem 2.3 (global form, zero boundary
  values), arXiv:math/0602388 (4.40) (interior form, equation without source), arXiv:2112.05044v2 proof of Proposition 4.1 (conditions on A and B).

So the main road is Antonini's Theorem 1.1. It needs no boundedness of the solution. Lieberman's is a second road, its interior form with a source reconstructed.

## Frozen Lean statements: `OPR1_Statement.lean` (compiled before this commit; its text is repeated below, sha256 at the end)

| target | says |
|---|---|
| T1 `InteriorFromAntonini` | Antonini's Theorem 1.1 implies `FEX4.InteriorC1 K` for every K |
| T2 `SmoothFromAntonini` | hence every isolated body has exactly one continuous field, the gradient of a C^1 potential |
| T3 `LocallyBounded` | with no unproved premise: the potentials of the law's fields are bounded on every ball |
| T4 `InteriorFromLieberman` | the reconstructed Lieberman theorem implies `InteriorC1` (its boundedness hypothesis supplied by T3) |
| T5, T6 `WitnessAntonini`, `WitnessLieberman` | the hypotheses are met by a nonzero field |
| T7, T8 `TwinAntonini`, `TwinLieberman` | with the lower ellipticity constant allowed to be zero, both statements are FALSE |

## Done, partly done, failed

- DONE: T1, T2, T5, T7 proved, exit code 0, axioms only propext, Classical.choice, Quot.sound; no sorry, admit, axiom, native_decide.
- DONE WITH THE SECOND ROAD: also T3, T4, T6, T8.
- FAILED: T1 does not go through. Then the exact step is named, and whether `InteriorC1` is stronger than what is published.
- No statement is changed after this commit. If one has to be, the change and its reason go into RESULT.md.
- The row's word (OPEN, or A14's disclosed word PROVED MODULO NAMED CLASSICAL THEOREM) is for the spine's lane, not for this one.

## The statements

