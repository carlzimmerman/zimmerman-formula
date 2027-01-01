Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# LCC30: the push brings no wave of its own, whatever its law and however many halos there are. In Lean

2027-01-01. Round every galaxy sits calm charge, a form of cold dark energy. Each such halo has a push of its own, which keeps its charge from falling in; the loose charge between the galaxies has one too. In the theory these pushes are fields. Shake a field and it may ring: a wave runs off, as light does. Then the theory would promise waves that nobody has seen, and they could carry energy away or grow. Can the pushes ring? **They cannot, and the reason does not depend on the law of the push.** At each moment the charges fix all the pulls, and the pulls and the clock's rate fix all the pushes, as the weight on a table fixes how far it bends. Nothing in them is left over that could run on. If space itself trembles, two waves run, both at the speed of light: those of gravity. Clock, pulls and pushes do not join in. This last part is shown for small and short ripples; the part before it for fields of any size, one moment at a time.

**Answer: T1 to T6 are settled, for every local energy W of the pulls and every number of kinds of charge.** One target was false as handed over (T5, a bit that changes its kind) and is proved after a repair. The step from the whole action to the ripples' equations, left by hand on the frozen page, is proved too. 248 theorems, no `sorry`, nothing beyond Lean's three standard axioms. Lean checks mathematics, not nature.

## What is proved

| | in words | file |
|---|---|---|
| T1 | On a closed slice of any shape the charges, less their mean, fix the slope of every chi_i. Neither the clock's rate N, nor W, nor the y_i enter | [Slice](LCC30_Slice.lean) `t1` |
| T2 | With the chi_i so fixed the push's part and the coupling together are - Int N W: no y is left, and N stands in it once | Slice `t2` |
| T3 | Given N, the slopes of every Y_i = N y_i are fixed, for every W with a slope that has no jump; with the mean of each y_i nil, the y_i themselves | Slice `t3` |
| T4s | From the action to the ripples. Near every event of every smooth state, moving or not, the second order of the WHOLE action, for ripples whose length goes to zero, is LCC11's ripple action plus Sum_i D chi_i D Y_i - a B(D chi) - H(D chi, D chi)/2, with B, H the first and second slope of W. For every W that is twice differentiable at the state's pulls | [Step](LCC30_Step.lean) `t4s`, statement [here](LCC30_StatementStep.lean) |
| T4 | In LCC11's box, for that action: clock's rate, helper's spreading and the slopes of every chi_i and Y_i have no ripple; the bending obeys the wave equation at light's speed; matter keeps its speed | [Ripples](LCC30_Ripples.lean) `t4` |
| T4w | Two shapes of a wave for each direction, no others, and every start of such waves is there | Ripples `t4w` |
| T4l, T5a | The law of the working programs is one of these W. For T1 to T3 always; for T4s where no pull stands exactly at one of the law's edges | [Edges](LCC30_Edges.lean) `t4l`, [Law](LCC30_Law.lean) `t5a` |
| T5b | Move a bit, loose or settled: F changes as its charge times the slope of its own y_i. For every W; flat slice, a clock that runs alike everywhere | [Bits](LCC30_Bits.lean) `t5b` |
| T5c | Let a bit go from kind j to kind k: F changes, to first order, as its charge times (y_k - y_j), if the mean of each y is nil. Same setting | Bits `t5c` |
| T5d | A kind without charge is invisible: F and the slopes of all other pushes stay the same, whatever the clock's rate. Flat slice | Law `t5d` |
| T5e | One round halo alone: g_N = g^2/(a0 + g) - eps g, where its charge rests, past the door and past the edge | Law `t5e` |

Gravity, clock, helper and the rest mass of matter are taken from LCC11, the round halo's law from LCC1. All of it is compiled anew here, from source. The demands of T4s can be met: flat space, any pulls, any streams slower than light (Edges `demands_met`).

## Repaired

- **T5, change of kind: FALSE as handed over.** The equations fix only the slopes of the y_i. A constant added to y_k costs nothing and changes m (y_k - y_j). True once the mean of every y_i is nil, which the nu_i-equation of the same action says. The false form is F7.
- T2, wording: "- Int N W plus the coupling" and "no y left" cannot both be. It is push part AND coupling that are - Int N W.
- A bit is a smooth lump, as small as you like. A point has an energy of its own without end.
- An empty kind's own y has a slope. It pushes nobody, for nobody carries that charge.

## Altered statements, each proved false ([False](LCC30_False.lean), Ripples)

| | altered | what happens |
|---|---|---|
| F1 | a free flux in place of the slope of a potential | the charge does not fix it |
| F2 | the action without y_i a_m | the clock's rate enters the pulls |
| F3 | a potential that does not close on itself | two slopes for one charge |
| F4 | the mean not taken off | no answer at all |
| F5 | W not multiplied by N | what is left is not linear in N |
| F6 | N not given | the slopes of Y change with it |
| F7 | T5's change of kind as handed over | false for the programs' own law, with one halo |
| F8 | ripples of the potentials that do not close on themselves | they can have slopes |
| F9 | the clock before this one, with a free flux (LCC11's F1) | a ripple in the clock's rate |

## By hand

- That what the theory's small ripples do is read from the action's second order, in the limit of short ones. (LCC11 does the same.)
- That every charge has its potentials in a curved slice. T1 and T3 say: at most one answer.
- In the ripples the numbers nu_i are held (they belong to a whole slice, not to a place), and every piece of matter keeps its kind.

## Not proved

That the theory is stable. Ripples as long as a galaxy. What comes at later times, when ripples are no longer small. Black holes. A state that sits exactly at an edge of the law: there W has no second slope, and T4 is silent (T1 to T3 are not). Nor that nature puts labels on halos.

## The weakest point

T1 to T3 hold for fields of any size, slice by slice; that is the strong part: the pushes have no start of their own to choose. T4 speaks of small and short ripples only. In between lies what nobody has proved: pushes that are fixed at every moment can still make the matter that feels them move in an unstable way.

## Odds and outcome

Before: T1, T2 0.97; T3 0.95; T4, T4w 0.85; T5 0.85 to 0.97; T6 0.85; the step (T4s) 0.3. Outcome: all proved.

## How to check

    nice -n 10 python3 -B closure_2026_12_31/LCC30_no_new_wave_whatever_the_push/build.py > build.out

It compiles everything from source into an empty folder (66 files of LCC1 to LCC11 first, half an hour; here in two goes, which build.out tells), two Lean processes at most; prints the axioms of every main theorem; catches three spoiled copies; and offers 47 altered copies ([altered.json](altered.json)), each refused by Lean: [build.out](build.out). [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), written before any proof, and its [stamp](FREEZE_STAMP.txt). Statements: [one slice](LCC30_Statement.lean), [ripples](LCC30_StatementRipples.lean). What came later: [DEPARTURES.md](DEPARTURES.md). By numbers: [by_numbers.out](by_numbers.out).

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
