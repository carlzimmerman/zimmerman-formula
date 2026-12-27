import LCC19_Statement
/-! LCC19, second set of statements: ACROSS THE LATER MOMENTS TOO, when the push acts somewhere already.
WHY THERE IS A SECOND SET. It was written after the first set (LCC19_Statement) had been proved, because a reader found a mistake in what that set says beside its formulas. The first set asks that the helper have one continuous slope in time. By hand, and by the program lcc19_later.py, a world of flat sheets in which the push sets in OUT OF SILENCE has one. Once the push acts somewhere, a world has none in general at the next such moment: where a further layer springs up, dies out, splits or joins another, or where a peak of the flux passes the other corner of the push's rule, the helper's spreading changes like the square root of the time, and the shape has no second slope in time. So the first set, true as it stands, leads in general from silence into the push's acting time and up to the next such moment, no further. On the numbers on record that moment is near: the other corner is reached when the flux is 0.3 per cent above the threshold.
WHAT IS ASKED HERE INSTEAD. Certain moments Z are set apart. They may be any that do not pile up (`Apart`); meant are those at which something of this kind happens. Between them a world is a motion in the sense of the first set. At them the action is not asked to be stationary; instead the fields must pass (`Passes`): the shape with its first two slopes in space, k_ij with its first, the clock's rate with its first, the push's potential and flux, the even numbers, and the places and speeds of matter all come to the same from before and after; the rate at which the shape changes may jump, but must stay bounded.
By hand, and by that program, which follows worlds of flat sheets through four kinds of such moments (out of silence; a further layer; the other corner; a whole stretch of heights at once), such worlds do pass in this way. That is a check by numbers, not a proof.
In ordinary gravity "shape and k_ij pass without a jump" is the usual condition for two pieces of space-time to join with nothing put in between. That it means the same for this action is not proved here; for worlds that pass as smoothly as `Fits` asks it is X10 of the first set. G1 shows that k_ij cannot be left off the list.
Asked besides, as in the first set: calm charge at most a fixed number times the rest mass (`Carried`), and a threshold with two continuous slopes at the mean charges met.
Nothing is proved here: Y0 to Y3 are targets, G1 and G2 altered statements that are to be proved false. All else is as in the first set, whose list of what is not said holds here too, but for its remark on a whole stretch of heights.
NOT SAID HERE.
That there is a world in which the push acts and which passes such a moment: that is known by numbers only. Y0 and G2 show only that the class holds all motions of the first set, and one more: a universe whose clock's rate has a corner in time, by the way its slices are numbered.
What follows from a state that is told at a moment of Z itself: Y1 asks that t is none of them. At such a moment the usual bending and the helper's spreading need not have a value (by the numbers they jump where a whole stretch of heights is reached at once); `Meet` leaves them out.
That the wave's equation holds across such a moment, or that the wave does not start there: X3 and X4 are not said again for the wider class.
Anything where such moments pile up, where the edge of a layer rides for a while with the same charged bits (by hand, their speeds then have no continuous slope in space), or where a cold stream folds.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
open LCC10 (Real3)

variable {k : ℕ}

/-- THE MOMENTS Z DO NOT PILE UP in J: around every time of J there is a while in which there is no other moment of Z -/
def Apart (J Z : Set ℝ) : Prop := ∀ s ∈ J, ∀ᶠ u in 𝓝[≠] s, u ∉ Z

/-- f CLOSES UP at the moments Z: at every event of such a moment f comes to one number, from before and from after and along the slice alike. What f is at the moment itself is not asked -/
def Closes (J Z : Set ℝ) (f : Event → ℝ) : Prop := ∀ e, e 0 ∈ J ∩ Z → ∃ y, Tendsto f (𝓝[{u | u 0 ∉ Z}] e) (𝓝 y)

/-- WHAT IS ASKED AT THE MOMENTS Z, all but the entry on k_ij.
`between`: at all other times of J the world is a motion as in the first set. `N`, `slope`: the clock's rate has no jump and is above zero, its slopes in space close up. `h`, `bent`: the shape has no jump and measures lengths, its first and second slopes in space close up. `rate`: how fast the shape changes stays bounded. `push`: potential and flux have no jump. `even`: nor have the even numbers. `v`: places of matter have one continuous slope, so their speeds have no jump. `slow`: matter is slower than light.
Nothing is asked of the helper there, nor of the vectors Q, Z, Xi -/
structure Joined (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k) : Prop where
  between : Motion w K (J \ Z) A S
  N : ∀ e, e 0 ∈ J ∩ Z → ContinuousAt S.N e ∧ 0 < S.N e
  slope : ∀ c : Fin 3, Closes J Z (D c.succ S.N)
  h : ∀ e, e 0 ∈ J ∩ Z → ContinuousAt S.h e ∧ Real3 (S.h e)
  bent : ∀ i j (c : Fin 3), Closes J Z (D c.succ fun z => S.h z i j) ∧ ∀ d : Fin 3, Closes J Z (D c.succ (D d.succ fun z => S.h z i j))
  rate : ∀ z ∈ J ∩ Z, ∃ B : ℝ, ∀ᶠ s in 𝓝[≠] z, ∀ e, e 0 = s → ∀ i j, |D 0 (fun z => S.h z i j) e| ≤ B
  push : ∀ e, e 0 ∈ J ∩ Z → ContinuousAt S.F.y e ∧ ContinuousAt S.F.P e
  even : ∀ e, e 0 ∈ J ∩ Z → ContinuousAt S.F.nu e ∧ ContinuousAt S.F.kap e ∧ ContinuousAt S.F.mu e
  v : ∀ j e, e 0 ∈ J ∩ Z → ContDiffAt ℝ 1 (S.F.v j) e
  slow : ∀ j e, e 0 ∈ J ∩ Z → ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * D 0 (fun z => S.F.v j z a) e * D 0 (fun z => S.F.v j z b) e < S.N (spot (S.F.v j) e) ^ 2

/-- A WORLD THAT PASSES THE MOMENTS Z: all that, and k_ij closes up there, with its slopes in space -/
structure Passes (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k) : Prop extends Joined w K J Z A S where
  bend : ∀ i j, Closes J Z (fun z => S.bend z i j) ∧ ∀ c : Fin 3, Closes J Z (D c.succ fun z => S.bend z i j)

/-- THE LIMITS AT A MOMENT OF Z. LCC15's `Within`, but for the one entry that reads how fast the slice grows (3 Lam ≤ grow^2): by its formula that rate need not have a value there. With Lam = 0 this entry asks nothing, and no other entry reads Lam -/
def Inside (w : Law) (K : Fin k → Kind) (A t : ℝ) (S : Story k) : Prop := Within { w with Lam := 0 } K A t S

/-- ONE AT A MOMENT OF Z: all that is sure to have a value there and that `One` compares elsewhere. The same shape, places and speeds of matter with rest mass, clock's rate, push (its potential; its flux where the push acts) and even numbers -/
structure Meet (w : Law) (K : Fin k → Kind) (t : ℝ) (S S' : Story k) : Prop where
  shape : ∀ e, e 0 = t → S'.h e = S.h e
  spots : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e
  speed : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e
  told : Told w t S S'

/-- Y0. THE CLASS HOLDS THE FIRST SET'S MOTIONS, whatever moments that do not pile up one calls Z; and to the moments of a world that passes one may add others (so two worlds with different moments may be compared: take the moments of both together) -/
def Y0 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A →
  (Motion w K J A S → Passes w K J Z A S) ∧ ∀ Z', Apart J Z' → Passes w K J Z A S → Passes w K J (Z ∪ Z') A S

/-- Y1. ONE STATE, ONE COURSE, ACROSS ALL SUCH MOMENTS. Two worlds of flat sheets (LCC18's `Sheets`, one kind of gravity wave let in) of the same stuff, that the action allows between the moments Z and that pass these moments. If they are in the same state at one time t, none of the moments Z, their slices numbered at the same pace, and the first stays within the limits, then they are one at all times of J before and after, however many of the moments lie between; and at the moments themselves they meet (`Meet`) -/
def Y1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → Apart J Z → t ∈ J \ Z → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Passes w K J Z A S → Passes w K J Z A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → (∀ s ∈ J \ Z, Pace A s S S') → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) →
  (∀ s ∈ J \ Z, One w K s S S') ∧ ∀ s ∈ J ∩ Z, Meet w K s S S'

/-- Y2. THE PUSH SETS IN AT THE SAME MOMENTS AND AT THE SAME PLACES. For two worlds as in Y1: at every event of J, the moments Z among them, it acts in the one if and only if it acts in the other -/
def Y2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → Apart J Z → t ∈ J \ Z → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Passes w K J Z A S → Passes w K J Z A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → (∀ s ∈ J \ Z, Pace A s S S') → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) →
  ∀ e, e 0 ∈ J → (Acts w S' e ↔ Acts w S e)

/-- Y3. NOTHING IS LEFT BESIDE THE MATTER, THE BOX AND THAT WAVE, NEAR A GIVEN WORLD: X2 with a course that passes such moments. The other world may have moments Z' of its own; the time t is none of either. How near it must be (eta) is told by the given world alone -/
def Y3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → Apart J Z → t ∈ J \ Z → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Passes w K J Z A S → Sheets K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I Z' : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Apart I Z' → t ∉ Z' → Passes w K I Z' A S' → Sheets K I S' → Matter K t S S' → LCC18.Box A t S S' → Wave t S S' → Pace A t S S' → Close eta t S S' →
    One w K t S S' ∧ (IsPreconnected I → (∀ s ∈ I \ (Z ∪ Z'), Pace A s S S') → (∀ s ∈ I \ (Z ∪ Z'), Within w K A s S) → (∀ s ∈ I ∩ (Z ∪ Z'), Inside w K A s S) →
      (∀ s ∈ I \ (Z ∪ Z'), One w K s S S') ∧ ∀ s ∈ I ∩ (Z ∪ Z'), Meet w K s S S')

/-! ## Altered statements, to be proved false -/

/-- G1. "In Y1 k_ij need not close up." False: a universe may part along its sheets up to a moment and close again from then on, by a jump in k_ij; no push has to do with it -/
def G1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → Apart J Z → t ∈ J \ Z → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Joined w K J Z A S → Joined w K J Z A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → (∀ s ∈ J \ Z, Pace A s S S') → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) →
  ∀ s ∈ J \ Z, One w K s S S'

/-- G2. "The class is not wider at all: what passes the moments Z is a motion in the sense of the first set at all times of J." False, though by no push: a universe whose slices are numbered so that the clock's rate has a corner in time -/
def G2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Passes w K J Z A S → Motion w K J A S

end LCC19
