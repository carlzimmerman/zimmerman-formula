import LCC13_Statement_2
/-! LCC15, frozen statements: WORLDS MADE OF FLAT SHEETS OF MATTER, in the action on record since 2026-12-26 (STA1's push with OWH13's even clock). LCC13 showed what the state of a slice fixes at that one moment: clock, push, the helper's spreading, and how shape, k_ij and speeds change. Here the step to later (and earlier) times is asked for, for worlds in which everything depends on the time and on one place coordinate only, and lengths along the sheets are the same in both directions.
Why such worlds: a gravity wave that runs along the height would make the two lengths along the sheets differ or tilt the axes, so none fits in; what is left of gravity's own freedom is the even stretching of the box, which C counts. Any wave that is not one of the matter itself would then be one that ordinary gravity does not have. (This paragraph is a remark, not proved here.)
Nothing is proved here: every `def H... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places; e 1 is the height, the sheets lie along e 2 and e 3. The box of side A has glued sides. A motion is LCC13's `Motion`: the action is stationary there under every change of every field, not only under changes that are flat too. No equation is put in by hand.
NOT SAID HERE.
That such worlds exist beside the uniform universe of H3, for which H1 and H2 say little; that any of them has a push; that a motion goes on for any time; or that near a given one there is another at all.
That a world which is made of flat sheets at one moment stays so: it is asked at all times. Anything of other worlds, so nothing of gravity's own waves.
That anyone can tell which slices are the clock's: state, matter and box are told on them, and two clocks that lie differently in one space-time count as two states.
That anything is stable: H1 speaks of motions that are the same at one moment, H2 of motions with the same matter and the same box; neither of motions that differ a little.
What the action does not fix wholly, and `One` does not compare: the helper beyond its spreading, the flux where the push does not act, the vectors Q, Z, Xi, and the places of bits that have no rest mass.
That two worlds can always be numbered at the same pace, or their heights named alike; that clock and push of the second world are flat too, or (H2) near those of the first, could be seen from shape and matter: all this is asked.
What happens beyond the limits `Within`, what cold streams do once they have folded, that any of this is an advantage over ordinary gravity (whose even slices should behave alike here), or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open LCC9 (cube)

variable {k : ℕ}

/-! ## A. A world made of flat sheets -/

/-- the event at the same time and height, its two other places set to zero -/
def lane (e : Event) : Event := Fin.cons (e 0) fun i : Fin 3 => if i = 0 then e 1 else 0

/-- A WORLD MADE OF FLAT SHEETS, at the times J: matter, clock, shape and push are told by the time and the height; lengths along the sheets are the same in both directions, and the axes are not tilted; flux and matter go up and down only. There may be any number of sheets, thick or thin (none infinitely thin: `Stuff` has no jumps), of several kinds; they may move and pass through each other.
Nothing is asked of the helper, of the even numbers, or of the vectors Q, Z, Xi -/
structure Flat (K : Fin k → Kind) (J : Set ℝ) (S : Story k) : Prop where
  stuff : ∀ j e, (K j).M (place e) = (K j).M (place (lane e)) ∧ (K j).m (place e) = (K j).m (place (lane e))
  clock : ∀ e, e 0 ∈ J → S.N e = S.N (lane e)
  shape : ∀ e, e 0 ∈ J → S.h e = S.h (lane e)
  round : ∀ e, e 0 ∈ J → S.h e 1 1 = S.h e 2 2 ∧ ∀ i j, i ≠ j → S.h e i j = 0
  push : ∀ e, e 0 ∈ J → S.F.y e = S.F.y (lane e) ∧ S.F.P e = S.F.P (lane e) ∧ S.F.P e 1 = 0 ∧ S.F.P e 2 = 0
  places : ∀ j e, e 0 ∈ J → S.F.v j e = S.F.v j (lane e) ∧ S.F.v j e 1 = 0 ∧ S.F.v j e 2 = 0

/-- all charge is carried by matter with rest mass: nowhere more than B times as much of it as of rest mass -/
def Carried (K : Fin k → Kind) (B : ℝ) : Prop := ∀ j x, |(K j).m x| ≤ B * (K j).M x

/-- within the limits of LCC13's two theorems at the time t, for some numbers. Its G3 (b) is arithmetic that says which numbers meet the conditions on rate, depth and mass: such as those of galaxies, clusters and the mean universe -/
def Within (w : Law) (K : Fin k → Kind) (A t : ℝ) (S : Story k) : Prop := ∃ lo hi d C : ℝ, Reach w K A t S lo hi d C ∧ Shallow w K A t S lo hi d

/-- THE SAME STATE at the time t: shape, how fast it changes (the usual bending), and places and speeds of all matter that has rest mass. Nothing is said of the clock's rate, of the push, of the even numbers or of the helper. (Told on the clock's slice t, speeds by the clock's own time) -/
structure Look (K : Fin k → Kind) (t : ℝ) (S S' : Story k) : Prop where
  shape : ∀ e, e 0 = t → S'.h e = S.h e
  usual : ∀ e, e 0 = t → S'.usual e = S.usual e
  spots : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e
  speed : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e

/-- TWO MOTIONS ARE ONE at the time t: the same state, and also the same clock, the same push (its potential; its flux where the push acts), the same even numbers, and the helper spreads alike. Not compared, because the action does not fix them wholly: the helper beyond its spreading, the flux where the push does not act, the vectors Q, Z, Xi, the places of bits that have no rest mass -/
structure One (w : Law) (K : Fin k → Kind) (t : ℝ) (S S' : Story k) : Prop where
  look : Look K t S S'
  told : Told w t S S'
  helper : ∀ e, e 0 = t → LCC9.spread S'.l e = LCC9.spread S.l e

/-! ## B. The whole course is fixed
H1 and H2 both ask that all charge is carried by rest mass (`Carried`), and that the threshold, as a function of the charge, has two continuous slopes where it is read. -/

/-- H1. ONE STATE, ONE COURSE. Two worlds made of flat sheets that the action allows, in the same state at one moment, their slices numbered at the same pace, are one at every time of J before and after, as long as the first stays within the limits.
So nothing that is not in that state at that moment can come up later: not in the clock, not in the push where it acts, not in the helper's spreading, not in the shape -/
def H1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Flat K J S → Flat K J S' →
  Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-! ## C. What a state is made of: matter, and at most four numbers of the box -/

/-- the momentum of a bit of matter per rest mass: p_i = gamma h_il u^l, u = dx/dt by the clock's own time -/
noncomputable def carry (S : Story k) (j : Fin k) (e : Event) (i : Fin 3) : ℝ :=
  (∑ l, S.h (spot (S.F.v j) e) i l * S.speed j e l) / √(1 - ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * S.speed j e a * S.speed j e b)

/-- THE SAME MATTER at the time t: where there is rest mass, the same places and the same momenta -/
structure Matter (K : Fin k → Kind) (t : ℝ) (S S' : Story k) : Prop where
  spots : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e
  carry : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → LCC15.carry S' j e = LCC15.carry S j e

/-- how much faster the box grows across the sheets than along them: K^1_1 - K^2_2 of the usual bending times the cube of the length along the sheets, summed over the box -/
noncomputable def skew (A t : ℝ) (S : Story k) : ℝ :=
  ∫ x in cube A, √(S.h (Fin.cons t x) 1 1) ^ 3 * (S.usual (Fin.cons t x) 0 0 / S.h (Fin.cons t x) 0 0 - S.usual (Fin.cons t x) 1 1 / S.h (Fin.cons t x) 1 1)

/-- THE SAME BOX at the time t. Heights named alike: the length across the sheets over the length along them is the same at every height. (Heights can be renamed so that it is, if one number agrees, the proportion of the box; that remark is not proved here, and "the same places" in `Matter` means places in these names.) And three more numbers: the box's volume, how fast that grows, and how unequally. (The action ties the last three to each other, so fewer than four are free; not proved here either) -/
structure Box (A t : ℝ) (S S' : Story k) : Prop where
  names : ∀ e, e 0 = t → S'.h e 0 0 * S.h e 1 1 = S.h e 0 0 * S'.h e 1 1
  size : bulk A t S' = bulk A t S
  grow : deriv (fun s => bulk A s S') t = deriv (fun s => bulk A s S) t
  skew : LCC15.skew A t S' = LCC15.skew A t S

/-- within eta of each other at the time t: clock's rate, lengths, the push's potential, and their slopes along the height -/
structure Close (eta t : ℝ) (S S' : Story k) : Prop where
  clock : ∀ e, e 0 = t → |S'.N e - S.N e| ≤ eta ∧ |D 1 S'.N e - D 1 S.N e| ≤ eta
  shape : ∀ e, e 0 = t → ∀ i j, |S'.h e i j - S.h e i j| ≤ eta ∧ |D 1 (fun z => S'.h z i j) e - D 1 (fun z => S.h z i j) e| ≤ eta
  push : ∀ e, e 0 = t → |S'.Y e - S.Y e| ≤ eta ∧ |D 1 S'.Y e - D 1 S.Y e| ≤ eta

/-- H2. NO ROOM BESIDE THE MATTER, NEAR A GIVEN WORLD. Around a world S made of flat sheets, within the limits at the moment t, there is an eta > 0 such that every other one, S', with the same matter and the same box at the moment t, its slice numbered at the same pace, and within eta of S there, is one with S at that moment; and at all times of any stretch I around t on which both go on, the numbering is matched and S stays within the limits.
So near such a world everything that `One` compares is told by the matter, the names of the heights, and at most four numbers of the box as a whole. Beyond these numbers clock, push, the helper's spreading and the shape of space with its bending hold nothing of their own: no wave that is small in this sense can be set going there but by matter or by these numbers.
"Near" means small in height and in slope, for lengths, clock's rate and the push's potential; how small is not said, and a second world that lies further off is not excluded -/
def H2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Flat K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Flat K I S' → Matter K t S S' → Box A t S S' → Pace A t S S' → Close eta t S S' →
    One w K t S S' ∧ (IsPreconnected I → (∀ s ∈ I, Pace A s S S') → (∀ s ∈ I, Within w K A s S) → ∀ s ∈ I, One w K s S S')

/-! ## D. They are not empty, for worlds without a push -/

/-- H3. (a) The expanding universe of cold matter and Lambda (LCC13's `cosmos`) is a world made of flat sheets, within the limits at every time after its start. (b) So every world made of flat sheets that is in its state at one moment, numbered at its pace, is one with that universe at all times of J: clock's rate 1, no push, no spreading of the helper. (c) At every moment there is an eta > 0 such that every world made of flat sheets with its matter and its box, numbered at its pace, that lies within eta of it is one with it at all times of I -/
def H3 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (A B : ℝ), w.lam = 0 → 0 < w.Lam → w.c.eps ≤ 1 → ContDiff ℝ 2 w.thr → (∀ j, 0 ≤ M j ∧ 0 ≤ m j * f j ∧ |m j| ≤ B * M j) → 0 < ∑ j, M j → 0 < A →
  let K := spread M m f
  let U := cosmos w M m f
  (Stuff K A ∧ Carried K B ∧ Motion w K (Ioi 0) A U ∧ Flat K (Ioi 0) U ∧ ∀ t : ℝ, 0 < t → Within w K A t U) ∧
  (∀ (J : Set ℝ) (t : ℝ) (S : Story k), IsOpen J → IsPreconnected J → J ⊆ Ioi 0 → t ∈ J → Motion w K J A S → Flat K J S → Look K t U S → (∀ s ∈ J, Pace A s U S) →
    (∀ s ∈ J, One w K s U S) ∧ ∀ e, e 0 ∈ J → S.N e = 1 ∧ S.F.y e = 0 ∧ LCC9.spread S.l e = 0) ∧
  ∀ t : ℝ, 0 < t → ∃ eta > 0, ∀ (I : Set ℝ) (S : Story k), IsOpen I → IsPreconnected I → t ∈ I → I ⊆ Ioi 0 → Motion w K I A S → Flat K I S → Matter K t U S → Box A t U S → Close eta t U S → (∀ s ∈ I, Pace A s U S) →
    (∀ s ∈ I, One w K s U S) ∧ ∀ e, e 0 ∈ I → S.N e = 1 ∧ S.F.y e = 0 ∧ LCC9.spread S.l e = 0

/-! ## E. Altered statements, to be proved false: H1 or H2 with something left out or asked for more -/

/-- F1. "It is enough to match the numbering of the slices at the one moment." False: the same universe with its later slices numbered otherwise -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Flat K J S → Flat K J S' →
  Look K t S S' → Pace A t S S' → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-- F2. "The helper itself stays the same." False: only its spreading does -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Flat K J S → Flat K J S' →
  Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, ∀ e, e 0 = s → S'.l e = S.l e

/-- F3. "Shape, places and speeds are enough; how fast the shape changes need not be given." (`Look` without `usual`.) False: a universe, and the same one run backward -/
def F3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Flat K J S → Flat K J S' →
  (∀ e, e 0 = t → S'.h e = S.h e) → (∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e) → (∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e) →
  (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-- F4. "In H2 how fast the box's volume grows need not be given." (`Box` without `grow`; the first conclusion alone.) False: the same universe run backward, which is within every eta, since `Close` does not read the bending -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Flat K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Flat K I S' → Matter K t S S' →
    (∀ e, e 0 = t → S'.h e 0 0 * S.h e 1 1 = S.h e 0 0 * S'.h e 1 1) → bulk A t S' = bulk A t S → LCC15.skew A t S' = LCC15.skew A t S → Pace A t S S' → Close eta t S S' → One w K t S S'

/-- F5. "In H2 the box's volume and its growth need not be given: near S they are told by the rest." (`Box` without `size` and `grow`; the first conclusion alone.) False: the same matter in the same universe a moment later, as near as one likes -/
def F5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Flat K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Flat K I S' → Matter K t S S' →
    (∀ e, e 0 = t → S'.h e 0 0 * S.h e 1 1 = S.h e 0 0 * S'.h e 1 1) → LCC15.skew A t S' = LCC15.skew A t S → Pace A t S S' → Close eta t S S' → One w K t S S'

end LCC15
