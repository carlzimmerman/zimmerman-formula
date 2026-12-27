import LCC15_Statement
/-! LCC18, frozen statements: WORLDS MADE OF FLAT SHEETS OF MATTER WITH ONE GRAVITY WAVE LET IN, in the action on record since 2026-12-26 (STA1's push with OWH13's even clock). LCC15 took worlds in which everything depends on the time and on the height only and the two lengths along the sheets are alike. No gravity wave fits into those, and LCC15 proved that there the state of one moment fixes the whole course, within the limits `Within` and for slices numbered alike. Here the two lengths along the sheets may differ from each other. That is room for one of the two kinds of gravity wave that can run along the height: the kind that stretches along e 2 where it squeezes along e 3. The other kind would tilt these axes and is left out.
What is the same at every height is no wave but the shape of the box: the proportion of its two sides along the sheets, and how fast they part. Only what differs from height to height is a wave. (These two paragraphs are remarks, not proved here.)
Nothing is proved here: every `def H... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places; e 1 is the height, the sheets lie along e 2 and e 3. The box of side A has glued sides. A motion is LCC13's `Motion`: the action is stationary there under every change of every field, not only under changes that keep the sheets flat or the axes straight. No equation is put in by hand. `Look`, `One`, `Matter`, `Close`, `Carried`, `Within` are LCC15's, unchanged.
NOT SAID HERE.
That a world with a wave that runs exists. The one written out in H5 has none: it is a universe, the same at every height, whose two lengths along the sheets grow unequally. H1 to H4 are about any world of this kind that there may be. Nor is it said that any of them has a push, that a motion goes on for any time, or that near a given one there is another at all.
Anything of the other kind of wave, of waves whose axes are turned against e 2 and e 3 or turn on their way, of waves that run in other directions, of waves sent out to far away (the box has glued sides: what runs up comes round again from below), or of any world that is not made of flat sheets.
That a world which is made of flat sheets with straight axes at one moment stays so: it is asked at all times.
That anyone can tell which slices are the clock's: state, matter, box and wave are told on them, and two clocks that lie differently in one space-time count as two states.
That two worlds can always be numbered at the same pace, or their heights named alike; that clock and push of the second world are flat too, or (H2) near those of the first, could be seen from shape and matter: all this is asked.
That anything is stable: H1 speaks of motions that are the same at one moment, H2 of motions with the same matter, the same box and the same wave; neither of motions that differ a little.
What the action does not fix wholly, and `One` does not compare: the helper beyond its spreading, the flux where the push does not act, the vectors Q, Z, Xi, and the places of bits that have no rest mass.
What happens beyond the limits `Within`, what cold streams do once they have folded, that any of this is an advantage over ordinary gravity (whose even slices should behave alike here, with the same wave), or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (cube)

variable {k : ℕ}

/-! ## A. A world made of flat sheets, with room for one wave -/

/-- A WORLD MADE OF FLAT SHEETS WITH STRAIGHT AXES, at the times J: matter, clock, shape and push are told by the time and the height; the axes are not tilted; flux and matter go up and down only. This is LCC15's `Flat` without the demand that lengths along e 2 and along e 3 be the same.
Nothing is asked of the helper, of the even numbers, or of the vectors Q, Z, Xi -/
structure Sheets (K : Fin k → Kind) (J : Set ℝ) (S : Story k) : Prop where
  stuff : ∀ j e, (K j).M (place e) = (K j).M (place (lane e)) ∧ (K j).m (place e) = (K j).m (place (lane e))
  clock : ∀ e, e 0 ∈ J → S.N e = S.N (lane e)
  shape : ∀ e, e 0 ∈ J → S.h e = S.h (lane e)
  straight : ∀ e, e 0 ∈ J → ∀ i j, i ≠ j → S.h e i j = 0
  push : ∀ e, e 0 ∈ J → S.F.y e = S.F.y (lane e) ∧ S.F.P e = S.F.P (lane e) ∧ S.F.P e 1 = 0 ∧ S.F.P e 2 = 0
  places : ∀ j e, e 0 ∈ J → S.F.v j e = S.F.v j (lane e) ∧ S.F.v j e 1 = 0 ∧ S.F.v j e 2 = 0

/-- the mean length along the sheets, (h_22 h_33)^(1/4) in the usual count from 1 -/
noncomputable def side (S : Story k) (e : Event) : ℝ := √(√(S.h e 1 1 * S.h e 2 2))

/-- how fast lengths along the axis i grow, by the clock's own time: K^i_i of the usual bending, the axes being straight -/
noncomputable def stretch (S : Story k) (e : Event) (i : Fin 3) : ℝ := S.usual e i i / S.h e i i

/-- psi at an event: the lengths along e 2 and e 3 are `side` times e^psi and `side` times e^-psi. What of it differs from height to height is the wave, its even part the proportion of the box -/
noncomputable def wave (S : Story k) (e : Event) : ℝ := Real.log (S.h e 1 1 / S.h e 2 2) / 4

/-! ## B. The whole course is fixed -/

/-- H1. ONE STATE, ONE COURSE, A WAVE LET IN. Two such worlds of the same stuff that the action allows, in the same state at one moment (its shape and bending hold the wave), their slices numbered at the same pace, are one at every time of J before and after, as long as the first stays within the limits.
So among worlds that stay of this kind nothing that is not in that state at that moment can come up later: not in the clock, not in the push where it acts, not in the helper's spreading, not in the shape -/
def H1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-! ## C. What a state is made of: matter, at most six numbers of the box, and the wave -/

/-- THE SAME WAVE at the time t: at every height the two lengths along the sheets have the same ratio, and the difference of their two rates of growth times the cube of the mean length along the sheets (as in `skew`) is the same. These are two functions of the height, as for one kind of wave of ordinary gravity. Two numbers in them belong to the box and not to a wave: the proportion of its sides along the sheets, and how fast they part on the mean. And they are not wholly free: matter and wave are tied by one condition on the whole box. (All this is a remark, not proved here) -/
structure Wave (t : ℝ) (S S' : Story k) : Prop where
  ratio : ∀ e, e 0 = t → S'.h e 1 1 * S.h e 2 2 = S.h e 1 1 * S'.h e 2 2
  beat : ∀ e, e 0 = t → side S' e ^ 3 * (stretch S' e 1 - stretch S' e 2) = side S e ^ 3 * (stretch S e 1 - stretch S e 2)

/-- how much faster the box grows across the sheets than along them (the mean of the two rates along them) times the cube of the mean length along the sheets, summed over the box -/
noncomputable def skew (A t : ℝ) (S : Story k) : ℝ :=
  ∫ x in cube A, side S (Fin.cons t x) ^ 3 * (stretch S (Fin.cons t x) 0 - (stretch S (Fin.cons t x) 1 + stretch S (Fin.cons t x) 2) / 2)

/-- THE SAME BOX at the time t: LCC15's, told by the mean length along the sheets. Heights named alike: the length across the sheets over the mean length along them is the same at every height. (Heights can be renamed so that it is, if one number agrees, the proportion of the box; that remark is not proved here, and "the same places" in `Matter` means places in these names.) And three more numbers: the box's volume, how fast that grows, and how unequally. (The action ties the last three to each other, to the matter and to the wave, so fewer than four are free; not proved here either.) Two more numbers of the box, for its two sides along the sheets, stand in `Wave` -/
structure Box (A t : ℝ) (S S' : Story k) : Prop where
  names : ∀ e, e 0 = t → S'.h e 0 0 * side S e ^ 2 = S.h e 0 0 * side S' e ^ 2
  size : bulk A t S' = bulk A t S
  grow : deriv (fun s => bulk A s S') t = deriv (fun s => bulk A s S) t
  skew : LCC18.skew A t S' = LCC18.skew A t S

/-- H2. NOTHING IS LEFT BESIDE THE MATTER, THE BOX AND THAT WAVE, NEAR A GIVEN WORLD. Around a world S made of flat sheets with straight axes, within the limits at the moment t, there is an eta > 0 such that every other one, S', of the same stuff, with the same matter, the same box and the same wave at the moment t, its slice numbered at the same pace, and within eta of S there, is one with S at that moment; and at all times of any stretch I around t on which both go on, the numbering is matched and S stays within the limits.
So near such a world everything that `One` compares is told by the matter, the names of the heights, at most six numbers of the box as a whole (four in `Box`, two in `Wave`), and that wave. Clock, push, the helper's spreading and the shape of space with its bending hold nothing further of their own there: no other wave that is small in this sense can be set going in worlds of this kind.
"Near" means small in height and in slope, for lengths, clock's rate and the push's potential; how small is not said, and a second world that lies further off is not excluded -/
def H2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Sheets K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Sheets K I S' → Matter K t S S' → Box A t S S' → Wave t S S' → Pace A t S S' → Close eta t S S' →
    One w K t S S' ∧ (IsPreconnected I → (∀ s ∈ I, Pace A s S S') → (∀ s ∈ I, Within w K A s S) → ∀ s ∈ I, One w K s S S')

/-! ## D. The equation of that wave, and that nothing here starts it -/

/-- H3. ITS EQUATION. In every such world that the action allows, the wave psi obeys at every event (sqrt(h)/N psi_t)_t = (N sqrt(h) h^11 psi_x)_x, x the height. This is the equation of a wave that runs at the pace of light in that space-time (dx/dt = N/sqrt(h_11) up and down), and nothing else stands in it: no matter, no push, no part of the clock's or of the helper's own. They act on it only through N and h, as anything does that bends space-time. (It is the same equation as in ordinary gravity; that comparison is a remark.) No limit is asked for here -/
def H3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → 0 < A → Stuff K A → Motion w K J A S → Sheets K J S → ∀ e, e 0 ∈ J →
  let onward := fun z => S.root z / S.N z * D 0 (wave S) z
  let upward := fun z => S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z
  DifferentiableAt ℝ onward e ∧ DifferentiableAt ℝ upward e ∧ D 0 onward e = D 1 upward e

/-- H4. IT DOES NOT START BY ITSELF. If at one moment the lengths along e 2 and e 3 are everywhere in one proportion, h_22 = c h_33, and grow equally fast, then they are in that proportion at all times of J: as long as the world stays of this kind, neither the sheets of matter nor the push nor the clock set such a wave going. For c = 1 the world is then one of LCC15's at all times: of what LCC15 asked at all times, one thing, that the two lengths be alike, is asked here at one moment only. No limit is asked for here -/
def H4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t c : ℝ) (S : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Sheets K J S →
  (∀ e, e 0 = t → S.h e 1 1 = c * S.h e 2 2 ∧ stretch S e 1 = stretch S e 2) → (∀ e, e 0 ∈ J → S.h e 1 1 = c * S.h e 2 2) ∧ (c = 1 → Flat K J S)

/-! ## E. Not empty: a universe that grows unequally along the sheets. It is the same at every height: no wave runs in it -/

/-- V, the volume per place, of a universe of cold matter (rest mass D per place) and Lambda whose lengths along the sheets part with the beat p: V(0) = 0, V'^2 = 3 Lam V^2 + 24 pi G D V + 3 p^2 -/
noncomputable def room (w : Law) (D p t : ℝ) : ℝ := 4 * Real.pi * w.c.G * D / w.Lam * (Real.cosh (√(3 * w.Lam) * t) - 1) + |p| / √w.Lam * Real.sinh (√(3 * w.Lam) * t)
/-- psi in it, the same at every height: q at the time t0, and p/V more for every unit of time -/
noncomputable def lean (w : Law) (D p q t0 t : ℝ) : ℝ := q + p * ∫ s in t0..t, 1 / room w D p s
/-- the shape of its slices: lengths V^(1/3) across the sheets, V^(1/3) e^psi and V^(1/3) e^-psi along them -/
noncomputable def cut (w : Law) (D p q t0 t : ℝ) : LCC10.Shape := fun i j => if i = j then room w D p t ^ (2 / 3 : ℝ) * ![1, Real.exp (2 * lean w D p q t0 t), Real.exp (-(2 * lean w D p q t0 t))] i else 0
/-- THE UNIVERSE THAT PARTS: M, m, f: rest mass, charge and state of each kind, evenly spread and at rest; clock's rate 1, no push, helper zero. With p = 0 and q = 0 it is LCC13's `cosmos` at all times after its start -/
noncomputable def parting (w : Law) (M m f : Fin k → ℝ) (p q t0 : ℝ) : Story k where
  N _ := 1
  h e := cut w (∑ j, M j) p q t0 (e 0)
  l _ := 0
  F := { uniform k (fun _ => 1) (fun _ => 1) (fun _ => 0) (fun t => (∑ j, m j * f j) / room w (∑ j, M j) p t) (fun _ => 0) (fun t => (∑ j, m j) / room w (∑ j, M j) p t) with
    g := fun e => LCC10.mix 1 0 (cut w (∑ j, M j) p q t0 (e 0)) }

/-- H5. NOT EMPTY, though no wave runs in the example. (a) That universe is a motion that the action allows, made of flat sheets with straight axes, within the limits at every time after its start, and its lengths along the sheets part all the time (at the rate 2 p/V) unless p = 0. (b) Every such world that is in its state at one moment, numbered at its pace, is one with it at all times of J. (c) At every moment there is an eta > 0 such that every such world with its matter, its box and its wave, numbered at its pace, that lies within eta of it is one with it at all times of I -/
def H5 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (A B p q t0 : ℝ), w.lam = 0 → 0 < w.Lam → w.c.eps ≤ 1 → ContDiff ℝ 2 w.thr → (∀ j, 0 ≤ M j ∧ 0 ≤ m j * f j ∧ |m j| ≤ B * M j) → 0 < ∑ j, M j → 0 < A → 0 < t0 →
  let K := spread M m f
  let U := parting w M m f p q t0
  (Stuff K A ∧ Carried K B ∧ Motion w K (Ioi 0) A U ∧ Sheets K (Ioi 0) U ∧ (∀ t : ℝ, 0 < t → Within w K A t U) ∧ ∀ e, 0 < e 0 → stretch U e 1 - stretch U e 2 = 2 * p / room w (∑ j, M j) p (e 0) ∧ 0 < room w (∑ j, M j) p (e 0)) ∧
  (∀ (J : Set ℝ) (t : ℝ) (S : Story k), IsOpen J → IsPreconnected J → J ⊆ Ioi 0 → t ∈ J → Motion w K J A S → Sheets K J S → Look K t U S → (∀ s ∈ J, Pace A s U S) →
    (∀ s ∈ J, One w K s U S) ∧ ∀ e, e 0 ∈ J → S.N e = 1 ∧ S.F.y e = 0 ∧ LCC9.spread S.l e = 0) ∧
  ∀ t : ℝ, 0 < t → ∃ eta > 0, ∀ (I : Set ℝ) (S : Story k), IsOpen I → IsPreconnected I → t ∈ I → I ⊆ Ioi 0 → Motion w K I A S → Sheets K I S → Matter K t U S → Box A t U S → Wave t U S → Close eta t U S → (∀ s ∈ I, Pace A s U S) →
    (∀ s ∈ I, One w K s U S) ∧ ∀ e, e 0 ∈ I → S.N e = 1 ∧ S.F.y e = 0 ∧ LCC9.spread S.l e = 0

/-- H6. WITHOUT THAT WAVE THEY ARE LCC15's WORLDS. LCC15's worlds are among those of this file; any two of them have the same wave, none; and for them the same box means here what it means there. So for them H1 and H2 say what LCC15's H1 and H2 say -/
def H6 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S S' : Story k), IsOpen J → t ∈ J → Motion w K J A S → Motion w K J A S' → Flat K J S → Flat K J S' →
  Sheets K J S ∧ Sheets K J S' ∧ Wave t S S' ∧ (Box A t S S' ↔ LCC15.Box A t S S')

/-! ## F. Altered statements, to be proved false: something left out or asked for more -/

/-- F1. "In H2 how fast the two lengths along the sheets part need not be given." (`Wave` without `beat`; the first conclusion alone.) False: the universe that parts, and the one that parts the other way, at the moment at which both lengths are the same -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Sheets K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Sheets K I S' → Matter K t S S' → Box A t S S' →
    (∀ e, e 0 = t → S'.h e 1 1 * S.h e 2 2 = S.h e 1 1 * S'.h e 2 2) → Pace A t S S' → Close eta t S S' → One w K t S S'

/-- F2. "In H2 the ratio of the two lengths along the sheets need not be given: near S it is told by the rest." (`Wave` without `ratio`; the first conclusion alone.) False: the same universe, a little longer along e 2 and as much shorter along e 3: a box of another proportion -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Sheets K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Sheets K I S' → Matter K t S S' → Box A t S S' →
    (∀ e, e 0 = t → side S' e ^ 3 * (stretch S' e 1 - stretch S' e 2) = side S e ^ 3 * (stretch S e 1 - stretch S e 2)) → Pace A t S S' → Close eta t S S' → One w K t S S'

/-- F3. "In H1 it is enough that the two rates of growth along the sheets have the same mean." (`Look`, the bending compared across the sheets and in the mean along them.) False: the two universes of F1 -/
def F3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
  (∀ e, e 0 = t → S'.h e = S.h e) → (∀ e, e 0 = t → stretch S' e 0 = stretch S e 0 ∧ stretch S' e 1 + stretch S' e 2 = stretch S e 1 + stretch S e 2) →
  (∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e) → (∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e) →
  (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-- F4. "These worlds are LCC15's: the action does not let the two lengths along the sheets differ." False: the universe that parts -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → 0 < A → Stuff K A → Motion w K J A S → Sheets K J S → Flat K J S

/-- F5. "It is enough to match the numbering of the slices at the one moment." False, as in LCC15: the same universe with its later slices numbered otherwise -/
def F5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → Pace A t S S' → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-- F6. "The helper itself stays the same." False, as in LCC15: only its spreading does -/
def F6 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, ∀ e, e 0 = s → S'.l e = S.l e

/-- F7. "In H4 it is enough that the two lengths are in one proportion at one moment." (Without a word on how fast they grow.) False: the universe that parts, at the moment at which both lengths are the same -/
def F7 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t c : ℝ) (S : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Sheets K J S →
  (∀ e, e 0 = t → S.h e 1 1 = c * S.h e 2 2) → ∀ e, e 0 ∈ J → S.h e 1 1 = c * S.h e 2 2

end LCC18
