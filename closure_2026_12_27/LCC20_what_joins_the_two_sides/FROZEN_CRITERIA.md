# LCC20 frozen criteria: does the action itself ask that a world passes the later moments as LCC19 put in by hand?

2026-12-27, on Carl's request (2026-12-27). Committed with [LCC20_Statement.lean](LCC20_Statement.lean). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

**This page comes before the proofs.** When it was committed, no target below had been proved. Written so far: two lemmas of calculus about sums of things that jump.

## 1. What was open

[LCC19](../../closure_2026_12_26/LCC19_across_the_moments_when_the_push_sets_in/RESULT.md) proved, for worlds made of flat sheets, that the state of one moment fixes the course before and after. Its second set leads across the later moments too, at which a further layer of the push springs up, one dies out, or two join. How the fields pass such a moment was put in by hand there: nothing jumps. Its page said: not proved that the action asks for this; by numbers the action accepts it.

**The question here:** let the fields jump at such a moment, ask only that the action is stationary there too, and see what of the by-hand part follows.

## 2. What stays by hand, said first

- **That the lengths in the slices and the places of matter do not jump.** Assumed, as before.
- **That every other field comes to some value from before and to some value from after,** and that such moments do not pile up. The two values may differ.
- **Four names,** for what the action leaves open: the value at the one moment itself; how fast the slices are numbered; the flux where the push acts on neither side; the speed of bits without rest mass. For charged bits without rest mass the last is a real assumption.
- For the course at later times: the limits of LCC19, and worlds made of flat sheets.

## 3. The targets, in words

| | statement |
|---|---|
| R0 | the class holds LCC19's first set, and moments may be added to those set apart |
| R1 | **the action accepts it:** a world that passes the moments as LCC19 asks is stationary at all times under every change of any one field, the moments among them; for worlds of any shape |
| **R2 (a)** | **the action asks for it:** if the action is stationary at the moments too, under changes of lengths and places alone, then k_ij (how the slice bends, the helper's part taken off) and the speed of matter with rest mass do not jump there. No limits, no names, any shape |
| **R2 (b)** | with the names and within the limits the clock's rate, the push and the even numbers do not jump either: the world passes as LCC19 asks |
| **R3** | **one state, one course,** and the push acts at the same events in both worlds, with the action's word at the moments in the place of LCC19's by-hand rule; of the second world no limits are asked |
| R4 | nothing is left beside the matter, the box and one gravity wave near a given world, in the same way |
| R5 | within the limits the three say the same: stationary under every change; stationary under changes of lengths and places; passes as LCC19 asks |
| F1 to F3, to be false | R2 (b) without the name for the pace, for the flux, for the speed of bits without rest mass |
| F4, to be false | R2 (b) without asking the action anything at the moments |
| F5, to be false | nothing is won over LCC19's first set |

R2 (a) is the same kind of condition as the one long known in Einstein's gravity for joining two pieces of space-time (Lanczos, Darmois, Israel). Nothing about the method is new.

## 4. What counts

- **PROVED:** R0 to R5 as they stand, F1 to F5 refuted, no `sorry`, only Lean's three standard axioms, every file they rest on compiled again from source in an empty folder, accepted by Lean's own second checker.
- **PART PROVED,** with the names of those that are missing. If R2 (b), R3 or R4 is missing, the page says in its first lines that clock's rate, push and even numbers are still put in by hand. A statement found false is said to be false; a corrected one stands beside it under a new name.
- Single changes of the frozen text and wrong proofs are tried at the end; each must be refused.
- **Another independent reader** attacks proofs, words and page. What is found is printed, and mended with a date.

## 5. Done before this page was committed

An independent reader attacked two drafts of the statements by hand. No target was found false, no altered statement true, none empty. Mended after it, among others:

- **A target was dropped.** It said that under every change of every field no limits are needed. That rested on how Lean writes gravity, by first slopes: there a change of the drift feels a jump of the clock's rate. In the record's own form it does not. So R2 to R4 ask only for changes of lengths and places, which feel the same in both forms.
- The draft said that a jump of the lengths has no finite action. That is wrong, and it is now called what it is: assumed.
- The draft said that the action's word is all that joins the two sides. It gives k_ij and the speed of matter with rest mass; the rest comes from the equations on each side, the limits and the names.

## 6. What no word here will say

- Not that a world with a push comes to such a moment, or with a value from each side. That is known by numbers and by hand only.
- Not that the theory is right. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters).
- No win over ordinary gravity. Not stability. Nothing beyond the limits, for streams that have folded, for edges that ride with the same charged bits, for moments that pile up, or for later times of worlds that are not made of flat sheets.
- Lean checks the proofs, not the reading of the action.

Expected, written now: R2 (a), R0, R1 and F1 to F5 done 0.85; all of it done 0.6; a statement found false or empty 0.05; the next reader finds at least one sentence that says more than its formula 0.7.

Termination line: LCC20; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## Corrected after the commit (2026-12-27)

Added after the proofs; nothing above was changed, and no formula of the frozen statements. A second reader attacked statements, proofs and both frozen texts, a third held the page and this list against the formulas. They found no theorem false, no circle and no bent definition. But these words are wrong, or say more than the formulas:

1. **Two of the three even numbers are no result.** This page (section 2 by "every other field", R2 (b) in section 3, section 4) and the head of the statement file say that the even numbers may jump and that R2 (b) shows that they do not. For nu and mu that is empty: each is a total charge over the slice's volume, and the volume does not jump where the lengths do not. So they cannot jump in this class at all, with nothing asked of the action at the moments, no names and no limits (`even_told` in [LCC20_Beside.lean](LCC20_Beside.lean)). Of the even numbers only the third, kap, is won by R2 (b), and that only if the push acts anywhere just before or just after: else kap is zero on both sides, as the push's potential is (`quiet_side`).
2. **The title of the statement file is too wide.** "Follows from the action, but for two entries that stay by hand": by hand are besides those two (lengths, places) also the four names, the limits, and that every field but the helper comes to a value from each side. All four names are parts of `Passes` itself. Within the limits they and the action's word at the moments make up the whole of it (`names_and_firm`). The file's list of what of `Passes` is in the hypotheses already leaves out two of the names, the value at the moment and the mean pace of the numbering.
3. **"Nothing jumps" (section 1) is not what LCC19 asks.** `Passes` asks it of lengths, k_ij, clock's rate, push, even numbers, places and speeds. How fast the lengths change is only bounded, and nothing is asked of the helper.
4. **R5 above leaves out the names.** "Within the limits the three say the same" holds for a world made of pieces with its names in order. F1, F2 and F3 are worlds within the limits for which it fails. R1 above leaves out that the world is made of pieces; the formula asks it.
5. **The limits are asked by R2 (b) and R5, too,** not only for the course at later times, as section 2 has it; and in R3 at the moments themselves (`Inside`, for the first world), which R3's comment leaves out.
6. **For the course at later times section 2 leaves out** that both worlds must be numbered alike at all times, that all charge is carried by matter with rest mass, and that the threshold has two continuous slopes. The formulas ask all three. If the two are numbered alike at the one time only, R3 is false (`pace_needed`).
7. **R2 (a) above:** the speed of matter is meant by the clock's own time.
8. **What is known by numbers is less than section 6 says.** LCC19's programs hold the threshold constant and do not compute kap, mu, Q, Z and Xi. That kap, Q, Z and Xi come to a value from each side is known by nothing but reckoning by hand.
9. **No world with an acting push is known in Lean to belong to this class.** Section 6 says it only of numbers. All worlds written out here hold no calm charge; and in a world that the action allows, where clock's rate and potential are alike at every place, no push acts at all (`silent`).
10. **What is gained in F5 is only a corner in how the slices are numbered,** by no push. The row above does not say so.
11. **F3 shows only the harmless half:** its bits have neither rest mass nor charge. For charged bits without rest mass, where the name is a real assumption, no example is given.
12. **"By continuity alone"** (statement file, on `bent`, `rate` and the slopes in space of places) should read "by continuity and the values from each side". A continuous shape gives no bound on its rate.
13. **That changes of lengths and places feel the same in both forms of gravity** (section 5, and the statement file) is reckoned by hand where fields jump. In Lean it stands for smooth fields only.
14. The statement file's list of what `Halves` asks beyond LCC19's second set leaves out the slopes in space of the push's potential.
