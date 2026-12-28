# LCC19 result: in worlds made of flat sheets of matter, the state of one moment fixes the whole course, also across the moments at which the push switches on or changes its layers. Proved in Lean for the action on record, within stated limits

2026-12-27, on Carl's request (2026-12-27). **Word: PROVED, for both sets of statements.** X0 to X10 hold exactly as [first frozen](LCC19_Statement.lean) (commit 0210c25968 here), Y0 to Y3 as [frozen in a second set](LCC19_Statement_2.lean) (740d6f79e9 here; the public copy numbers both differently), and all ten altered statements are proved false ([rules page](FROZEN_CRITERIA.md)). When the first set was committed, drafts of all its proofs had compiled already; the second set was committed before its proofs. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data were read.

**In plain words.** The [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) has a push that sets in where the flux of calm charge passes a threshold. On record it was silent before there were galaxies. [LCC15](../LCC15_worlds_made_of_flat_sheets/RESULT.md) and [LCC18](../LCC18_flat_sheets_and_one_gravity_wave/RESULT.md) proved for worlds made of flat sheets that the state of one moment fixes every earlier and later one, but only between the moments at which the push sets in or ends. Nothing led from the time in which it is silent into the time in which it acts. This page closes that gap, for these worlds.

> 1. **One state, one course.** Take two worlds of flat sheets, made of the same stuff and in the same state at one moment (lengths, how fast they change, where matter is and how it moves), for instance while the push is still silent. They are the same at every time before and after. In between the push may set in, spring up in further layers, lose or join them, as often as it likes, as long as these moments do not pile up. At such a moment itself the two have the same lengths, clock's rate, push and even numbers, and matter with rest mass is at the same places with the same speeds.
> 2. **The push acts at the same moments and at the same heights in both.** So among worlds of this kind a state in which it is silent leaves no choice of when and where it sets in.
> 3. **Nothing is left to choose beside matter, box and that one gravity wave,** near a given world.
>
> **Asked for, as before:** the first world stays within the limits, both are numbered alike at all times, and both stay worlds of this kind.
>
> **New: both must pass such moments.** What that means differs:
> - **Out of silence and back into it,** where single peaks of the flux reach the threshold. No field jumps. Nor does the rate at which any of them but the flux changes, nor how fast that rate itself changes for lengths and places (the whole list is `Fits` in the first text). Nothing else is put in by hand there: a world that obeys the action before the moment and after it, and passes it this smoothly, obeys the action at the moment, too. The wave runs on by the same equation, and the push does not start it by setting in.
> - **At the other moments:** when the push acts somewhere already, or when a whole stretch of heights reaches the threshold at once. Worlds are less smooth there. Asked is that the lengths, the way each slice bends (k_ij), the clock's rate, the push, the even numbers, and the places and speeds of matter do not jump, nor the slopes along the height of lengths, k_ij and clock's rate. How fast the lengths change may jump, but not without bound. **This is put in by hand.** That it is what the action itself asks for at such a moment is not proved here; by numbers the action accepts it. (Added the same day: [LCC20](../../closure_2026_12_27/LCC20_what_joins_the_two_sides/RESULT.md) proves most of it, within the limits, for worlds that come to a value from each side of the moment, and says what is left by hand. That lengths and places do not jump is still assumed.) Without the word on k_ij point 1 is false.
>
> **Where this stops.** Flat sheets with straight axes only, and one of gravity's two kinds of wave. Not told: moments that pile up, the edge of a layer that rides for a while with the same bits of matter, streams of matter that fold. And that a world with a push passes such a moment at all is known by numbers, not in Lean.

**What it is worth.** One gap less in the proofs for one very even kind of world. It is no sign that the theory is right: the three failures on record stand (small satellites, the Milky Way, galaxies in clusters). Ordinary gravity has no push, and its worlds of this kind should behave alike, so nothing is won over it.

## Why there are two sets

The first set was proved and rebuilt from source. Then a third reader found, by hand, that it does not lead as far as its page said, and the author's own numbers agree. The page says so since, with a date.

What is not smooth in a world goes with these powers of the time s since such a moment. By hand: in the first two columns for a peak of the flux that is curved like x^2 and passes its level at a pace that is not zero, in the third for a whole stretch of heights that does so at once. [lcc19_powers.py](lcc19_powers.py) measures the same powers (Checks).

| field | out of silence | a further layer, or the other corner of the push's rule, while the push acts | a whole stretch of heights at once, while it acts | the first set asks for | the second set asks for |
|---|---|---|---|---|---|
| clock's rate, push's potential | 3/2 | 3/2 | 1 | one slope in time | no jump |
| the helper's spreading | 3/2 | **1/2** | **it jumps** | no jump; that it has one slope follows (X8) | **nothing** |
| lengths | 5/2 | **3/2** | 1 | two slopes in time | no jump, a bounded rate |
| k_ij, how a slice bends with the helper's part taken off | 5/2 | 3/2 | 1 | nothing; it has one slope (X8) | no jump |
| speeds of matter | 3/2 | 3/2 | 1 | one slope in time | no jump |
| places of matter | 5/2 | 5/2 | 2 | two slopes in time | one slope in time |
| flux | 1 | 3/2 | 1 | no jump | no jump |

The second set asks besides that the even numbers do not jump, nor the slopes along the height of clock's rate, lengths (two of them) and k_ij.

So the first set leads in general, where single peaks reach the threshold, from silence up to the next moment at which the layers change. (Where whole stretches of heights do so at once, the clock's rate goes with the power 1 out of silence too. That is by hand and not tried by numbers. Only the second set holds there.) On the numbers on record that is near: the other corner of the push's rule is reached when the flux is 0.3 per cent above the threshold. The second set leads on from there.

## What is proved

**First set** (the class is LCC13's, but for one continuous slope instead of two in the clock's rate and the helper):

| | in words | file |
|---|---|---|
| X0 | LCC13's motions are among the wider class, so all this holds for them too | [Proof](LCC19_Proof.lean) |
| **X1** | **one state, one course:** LCC18's H1, letter by letter, for the wider class | [p18Course](LCC19_p18Course.lean) |
| **X2** | **nothing left beside matter, box and wave, near a given world:** LCC18's H2 | [p18Course](LCC19_p18Course.lean) |
| X3, X4 | the wave's equation holds at every event, and the wave does not start by itself: LCC18's H3 and H4 | [p18Wave2](LCC19_p18Wave2.lean), [p18Still](LCC19_p18Still.lean) |
| X5, X6 | the universe that parts, and LCC15's worlds without a wave: LCC18's H5 and H6, LCC15's H1 and H2 | [Proof](LCC19_Proof.lean) |
| **X7** | (a) two motions of any shape that are one at a moment have the push acting at the same places; (b) in two worlds as in X1 it acts at the same events | [Acts](LCC19_Acts.lean) |
| X8 | in every motion of any shape the helper's spreading has one continuous slope, though the class does not ask for it, and with it k_ij | [More](LCC19_More.lean) |
| X9 | in worlds of any shape the state of one slice, numbered alike and within `Reach`, fixes clock, push where it acts and even numbers there. If the state is told by the usual bending, it also fixes how fast shape, k_ij, places and (where there is rest mass) speeds change; not how fast the clock's rate does | [One](LCC19_One.lean), [p13Once](LCC19_p13Once.lean) |
| **X10** | if the action is stationary under all changes that vanish near finitely many moments, and the fields are as smooth as asked, it is stationary under all changes | [Moment](LCC19_Moment.lean) |

Beside the first frozen text, proved after it ([Join](LCC19_Join.lean)): `join`, a story whose fields are as smooth as asked, and which is a motion before a moment and a motion after it, is one motion; and `across`, X1 and X7 (b) said with it, for two worlds that each obey the action before such a moment and after it and pass it that smoothly.

**Second set** (the class is `Passes`: between certain moments Z that do not pile up, a motion as in the first set; at them the fields pass as in the table above):

| | in words | file |
|---|---|---|
| Y0 | the first set's motions are among these worlds, whatever moments one sets apart, and to the moments of such a world others may be added, as long as none of them pile up | [ShutY0](LCC19_ShutY0.lean) |
| **Y1** | **one state, one course, across all such moments** | [Cross](LCC19_Cross.lean), [ShutY](LCC19_ShutY.lean) |
| **Y2** | **the push acts at the same events in both,** the moments Z among them | [ShutY](LCC19_ShutY.lean) |
| Y3 | nothing left beside matter, box and wave, near a given world; the other world may have such moments of its own | [ShutY0](LCC19_ShutY0.lean) |

| altered statement | |
|---|---|
| F1 to F7: LCC18's, for the wider class | **false**, by LCC18's examples, which are in this class too |
| F8: "the first set's class is not wider than LCC13's" | **false** ([Wider](LCC19_Wider.lean)): a universe whose slices are numbered by a function with two slopes and not three. It has no push |
| G1: "in Y1 k_ij need not pass" | **false** ([ShutG1](LCC19_ShutG1.lean)): a universe parts along its sheets up to a moment and closes again from then on. Its lengths do not jump, k_ij does. Up to that moment it is in the same state as the universe that goes on parting. It has no push |
| G2: "the second class is not wider than the first" | **false** ([ShutG2](LCC19_ShutG2.lean)): a universe numbered so that its clock's rate has a corner in time. It has no push |

**The limits** are LCC18's and LCC15's, for X1, X2, X6 (b), (c), X7 (b) and Y1 to Y3 only: `Within` for the first world (there is enough rest mass, the clock's rate varies little, the push's potential is shallow, eps is at most 1), all charge carried by matter with rest mass, a threshold with two continuous slopes where it is read, slices numbered alike. At a moment Z the limits are asked without the entry on how fast the slice grows, since that rate need not have a value there. X5 asks for eps at most 1 and such a threshold too, and for Lambda above zero, lam = 0 (as on record), some rest mass, and charge carried by it. X9 asks for `Reach` alone.

## How the proofs go

**First set.** LCC13's motions have two slopes in time in the clock's rate and the helper; the second one is not there when the push sets in.

- **How fast a slice grows** was read off the helper's second slope. Now it comes from the helper's own equation, which says that the growth is one number on each slice, and that number is told by the lengths and the clock's rate alone ([Level](LCC19_Level.lean), [Grow](LCC19_Grow.lean)).
- **Two worlds near the one moment** were compared with the help of the clock's second slope in time. Now the second world's slices are read at the pace of the first, and what two worlds with the same slice at t can differ by shortly after is less than any share of the time gone by ([Scale](LCC19_Scale.lean), [DuoLate](LCC19_DuoLate.lean), [Slow](LCC19_Slow.lean), [RateTold](LCC19_RateTold.lean)).
- **That the clock's rate is nowhere steep** along the height now comes from the clock's own equation ([Steep](LCC19_Steep.lean)).
- **At the moment itself** a change of the fields is cut off around it, the cut is made narrower and narrower, and what the cut costs goes to zero, because nothing the action reads jumps ([Whole](LCC19_Whole.lean), [Cut](LCC19_Cut.lean), [Whole2](LCC19_Whole2.lean), [Moment](LCC19_Moment.lean)).
- The rest of LCC13's, LCC15's and LCC18's proofs that is needed was taken over for the wider class: 74 files, 23 word for word and 51 changed where it had to be; each says so in its first lines.

**Second set.** At such a moment z the action is not used, and nothing is known there of the helper or of how fast the shape changes. What is used is that the fields pass, as asked, and that the limits hold.

- What closes up is, near z, bounded and near one function of the height, alike at all heights ([Shut](LCC19_Shut.lean), [ShutS](LCC19_ShutS.lean), [ShutF](LCC19_ShutF.lean), [ShutG](LCC19_ShutG.lean), [ShutN](LCC19_ShutN.lean), [ShutBd](LCC19_ShutBd.lean), [ShutDens](LCC19_ShutDens.lean)).
- The equations of a slice for the clock's rate and for the shape keep their sign on all slices near z, with one set of numbers for all of them ([Cores](LCC19_Cores.lean), [ShutForm1](LCC19_ShutForm1.lean), [ShutForm2](LCC19_ShutForm2.lean)).
- Two worlds that are in one state at times as near to z as one likes differ near z by as little as one likes; here it is used that k_ij passes ([ShutDuo](LCC19_ShutDuo.lean), [ShutMov](LCC19_ShutMov.lean)).
- The rates of these differences are at most a fixed number times the largest of them. So on a short stretch of time around z the largest is at most half of itself, and all are zero, before and after ([ShutRun](LCC19_ShutRun.lean), [Cross](LCC19_Cross.lean)).
- The times around which two worlds are in one state are therefore all times ([ShutY](LCC19_ShutY.lean)).

## Corrected after the freezes

The frozen page and the frozen comments said more than the formulas in some places. Readers found them; no formula was touched. The page carries them with a date at its end. The main ones:

- The first set leads from silence up to the next moment at which the layers change, no further (above).
- X9 does not fix "the rates of all": see its row above.
- X7 and X1 speak of worlds that are both of this kind and both smooth enough. A course from the same state that is less smooth, or that does not stay flat, is not shut out. The same goes for Y1 and Y2.
- X8 is news for the helper's spreading and k_ij. For the usual bending it follows at once from what is asked.
- X10 says that nothing is put in beyond the smoothness. That smoothness itself says that neither bending nor speeds jump at the moment.
- Out of silence the push cannot set in at one height alone: the pull, summed round the glued box, is zero, so at least two layers spring up at once, one each way.

## Checks

- **Everything was compiled again from source** into an empty folder, from LCC1 on: 378 files, with Lean v4.34.0-rc2 and Mathlib as pinned ([build.py](build.py), [out](build.out)).
- **All 25 statements are settled as frozen,** 15 true and ten false, each on Lean's three standard axioms alone; no hole anywhere.
- **What the statements mean is pinned.** Asked, Lean says that everything they name is written in 13 statement files, of LCC1, 2, 3, 9 to 13, 15, 18 and 19. All are byte for byte the committed ones.
- 56 wrong proofs are refused, and both holes put in on purpose are seen. 89 changes of single places in the frozen texts (46 in the first, 43 in the second) are refused, each by the named file, while a changed comment is accepted in both. A refusal shows that this proof hangs on these words, not that the changed statement is false.
- **Lean's second checker** went once more through every declaration of this lane: all 113 files pass ([replay.py](replay.py), [out](replay.out)). The files of the lanes below were not sent through it again. The same program asks Lean on what `join`, `across` and the theorems that hold all targets together rest: the same three axioms.

- **Do such worlds exist? By numbers, yes.** It is no proof. In all four programs the threshold is held constant, where the theory reads it off the mean charge, and the fields kap, mu, Q, Z and Xi are not computed.
  - [lcc19_switch.py](lcc19_switch.py): out of silence. Two worlds with unevenly spread, moving matter and a running wave are followed from 0.02 / H before the push sets in to 0.02 / H after it. Before, it acts nowhere; after, in two layers, which at the end take up 15 per cent of the height in one world and 14 in the other. What the push adds grows with the powers 1.49 and 1.49 (clock's rate), 1.50 and 1.50 (potential), 2.45 to 2.50 (lengths and wave), 2.49 and 2.67 (places), 1.49 and 1.69 (speeds), and 1.00 (the flux's number). The action does not change to first order across the moment: of the pieces that cancel at most 5 parts in 100,000 are left over for the flux, 1 in a million for the places, and less than 1 in 100 million for the rest. A world that turns at the moment into its own mirror image in time, which obeys on either side alone, is told apart at once. All 18 lines pass ([out](lcc19_switch.out)). With the wave's beat made wrong 9 fail ([out](lcc19_switch_WRONG_BEAT.out)), with the threshold one per cent too high 4 ([out](lcc19_switch_WRONG_THRESHOLD.out)); six lines fail in neither. The helper is nearly zero in these worlds, so an error in its terms would not show.
  - [lcc19_later.py](lcc19_later.py): the later moments too. One world for each of four kinds of moment (out of silence; a further layer; the other corner of the push's rule; a whole stretch of heights at once) is started at that moment and followed to 0.005 / H before and after it. Both sides start from one state; asked is what the slice's equations make of it, so these lines say only that the slice follows the state without a jump. All twelve fields compared close up (of the even numbers only nu is computed), and the rate of the mean length along the sheets stays bounded. All 114 lines pass ([out](lcc19_later.out)). **Two lines were changed after the first run,** in which 110 passed and 4 failed ([first run](lcc19_later_FIRST_RUN.out)): one asked for a power of at most 1.1 and failed where a field closes up faster; the other read a rate with too coarse a step. Made wrong on purpose (65 lines each, on fewer grids) it fails wherever it must: 8 lines if the wave's beat turns round at the moment, so that k_ij jumps ([out](lcc19_later_WRONG_TURN.out)); 51 if the second kind of matter is given a kick ([out](lcc19_later_WRONG_KICK.out)); 13 if the threshold is one per cent too high, so that nothing happens at that time ([out](lcc19_later_WRONG_OFF.out)). Three of its 17 kinds of line fail in none of them: the places, the rate of the mean length, and, out of silence, that the helper's spreading does not change faster and faster towards the moment.
  - [lcc19_powers.py](lcc19_powers.py): the powers in the table above, measured in the same worlds. Tried first on made-up fields with known powers. Out of silence it finds 1.50 (clock's rate, potential), 2.4 to 2.6 (lengths, k_ij), 2.5 (places), 1.5 (speeds), 1.00 (flux) and 1.4 to 1.5 (the helper's spreading). For a further layer and for the other corner: 0.43 to 0.53 (spreading), 1.36 to 1.59 (lengths, k_ij, flux), 1.46 to 1.56 (clock's rate, potential, speeds), 2.4 to 2.7 (places). For a whole stretch at once 1.01 to 1.04, but for the spreading, which jumps, and the places, for which this method is blind there ([out](lcc19_powers.out)).
  - [lcc19_across.py](lcc19_across.py): does the action itself accept such a world? The worlds of lcc19_later.py are followed 0.005 / H to both sides of the moment, and every field is changed a little by smooth changes that are not zero there. At all four kinds of moment the action stays the same to first order: of the pieces that cancel at most 4 parts in 100,000 are left over for the flux, 2 parts in 100,000 for the places and less than 1 in a billion for all else. If the wave's beat turns round at the moment, so that k_ij jumps, the action is obeyed on either side alone, but across the moment 1 to 5 per cent are left over in the two lengths along the sheets. All 8 lines pass ([out](lcc19_across.out)). **One line was changed after the first run** ([first run](lcc19_across_FIRST_RUN.out)): the counter-check had asked for 5 per cent, without a ground, and failed; it now asks for 0.1 per cent, ten thousand times what a world that passes may leave over. So by numbers, for one world of each kind, the action accepts what is put in by hand at the later moments, and does not accept a k_ij that jumps.
- [same_words.py](same_words.py): X1 to X6 and F1 to F7 are LCC18's and LCC15's, letter by letter, and the first class differs from LCC13's in the two entries only.

**The readers' part.** Five, one after the other; none had a part in what they read, and none found a target false or empty.

- The first attacked two drafts of the first set. 22 comments were mended, X10 was widened from one moment to finitely many, and the reader showed that F8 is false.
- The second held the first set's page against the formulas and the proofs. Nine places said more or less than their formula (above).
- The third found that the first set does not lead as far as its page said. That is why there is a second set. It also found that both number programs of that time hold the threshold constant, that a failing line printed the words of a pass, and that one file of proofs says less than LCC18's of the same name without telling. All three are mended or said.
- The fourth attacked the draft of the second set. Six places were mended before it was frozen: Y3 allowed the other world no moments of its own, half of Y0 was missing, and four comments said too much.
- The fifth attacked the second set after its proofs, this page and [lcc19_later.py](lcc19_later.py). It worked out the powers in the table anew by hand and got the same. It showed in Lean that the limits at a moment Z are those of LCC15 but for the entry on how fast the slice grows. Ten sentences said too much or too little; all are mended here or, for the frozen words, corrected with a date.

## What this does not say

- **Not that a world with a push passes such a moment.** That is known by numbers, for a few worlds, with an eps and a threshold that are not the record's. In Lean the two classes are known to hold LCC13's motions and universes without a push.
- **Not that every world passes it like this,** nor that the action asks for it. At the later moments it is put in by hand. (Added the same day: that the action asks for most of it is proved in [LCC20](../../closure_2026_12_27/LCC20_what_joins_the_two_sides/RESULT.md).) In ordinary gravity "shape and k_ij do not jump" is the usual condition for joining two pieces of space-time with nothing in between; that it means the same here is not proved. By numbers, for one world of each kind, the action accepts it and does not accept a k_ij that jumps.
- **Not what follows from a state told at such a later moment itself.** Y1 starts from a time that is none of them.
- **Not that the push sets in, or when.** Only that it does so alike in two worlds that are alike.
- **Not that the wave's equation holds across a later moment,** or that the wave does not start there. X3 and X4 are proved for the first set's class only.
- **Not for other worlds.** For worlds that are not made of flat sheets with straight axes the later times stay open. So do gravity's other kind of wave, waves that run in other directions, and waves sent out to far away: the box has glued sides.
- **Not that a world of this kind stays so,** nor that two worlds can always be numbered alike. Both are asked.
- **Not compared:** the helper beyond its spreading, the flux where the push is silent, the vectors Q, Z, Xi, and the places of bits without rest mass.
- **Not that two slices which agree in k_ij alone change alike.** LCC13 proved that for its narrower class (its G2, and with it G7). Here it is not proved.
- **Not stability,** nothing beyond the limits, nothing about streams that have folded, gas with pressure or light.
- **Not that the theory is right.** The three failures on record stand. Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand.
- **No win over ordinary gravity.**
- **Lean checks the proofs, not the reading of the action.** The action is LCC11's `dens`, and "the action allows it" is LCC12's `Steady`.

Expected, written down before each freeze. First set: all accepted 0.97, a statement false or empty 0.03, a reader finds a sentence that says more than its formula 0.7. Second set: proved and accepted 0.8, a statement false or empty 0.04, a reader finds such a sentence 0.6. All accepted, none false or empty, and both times a reader found several such sentences.

Termination line: LCC19; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
