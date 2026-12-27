import LCC18_Statement
/-! LCC19, frozen statements: ACROSS THE MOMENTS AT WHICH THE PUSH SETS IN, in the action on record since 2026-12-26 (STA1's push with OWH13's even clock).
LCC13, LCC15 and LCC18 are about motions whose clock's rate and helper have two continuous slopes, in time as well as in space. By hand, a world of flat sheets in which the push sets in does not in general have them at that moment, so those theorems do not lead from the push's silent time into its acting one. Most of what they say is asked for again here, for a wider class of motions: clock's rate and helper need one continuous slope only. All else is as it was, and the action is stationary at all times of J, such moments among them.
WHY ONE SLOPE AND NOT TWO. This is a reckoning by hand for worlds of flat sheets, not proved here. It takes the threshold to be reached at single heights, each a peak of the flux that is curved like x^2 and passes the threshold at a pace that is not zero. The push pulls nothing as long as the flux of calm charge is not above the threshold. A time s after a peak of the flux has passed it, the layer in which the push acts is as wide as sqrt(s), and the pull in it is like s. What the layer adds to clock's rate, to the push's potential and to the helper grows like s^(3/2), what it adds to shape and places like s^(5/2). The calm charge tells the flux but for one number of the whole slice; what the layer adds to that number grows like s if the push was silent everywhere before, and like s^(3/2) if it acts in another layer already. So clock's rate has a slope in time at that moment and no second one. The same holds where a layer dies out, splits or joins another, and where a peak of the flux passes the other corner of the push's rule (the pull follows one curve up to a certain strength and another one beyond it).
The program lcc19_switch.py follows two worlds of flat sheets through a moment at which the push sets in out of silence, and finds powers near these. It does not measure how the helper grows, nor does it look at the other kinds of such moments. It is a check by numbers, not a proof.
Nothing is proved here: every `def X... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places; in worlds of flat sheets e 1 is the height. The box of side A has glued sides. No equation is put in by hand. k_ij is the usual bending of the slices with the helper's part taken off. `Story`, `Soft`, `Stuff`, `Same`, `Seen`, `Pace`, `Reach`, `Told`, `Moves` are LCC13's; `Flat`, `Carried`, `Within`, `Look`, `One`, `Matter`, `Close` are LCC15's; `Sheets`, `Wave`, `Box`, `stretch`, `side`, `wave`, `room`, `parting` are LCC18's: all unchanged.
WHAT X1, X2, X6 (b), (c) AND X7 (b) ASK FOR, as LCC18 and LCC15 did: the limits `Within` of the first world (X1, X6 (b), X7 (b): at every time of J; X2, X6 (c): at the one moment, and for the course at every time of I); that all charge is carried by matter with rest mass (`Carried`); that the threshold, as a function of the mean charge that it reads, has two continuous slopes where it is read.
NOT SAID HERE.
That there is a world that crosses such a moment: that is known by numbers only. How smooth a world is that crosses one is known by hand only, for flat sheets, and not all are as smooth as is asked here (next item). For other shapes nothing is reckoned, not even by hand. No example with a push is written out. The one that shows that the class is wider at all (F8) crosses nothing: it is a universe whose slices are numbered otherwise.
What happens where the flux reaches the threshold at one moment along a whole stretch of heights at once (by hand, the push's potential has in general no continuous slope in time then), or where the edge of a layer rides for a while with the same charged bits (by hand, the corner in the pull adds up in their speeds). Such worlds are in general in neither class.
That a push must set in, or when. X7 says only that it does so alike in two worlds that are alike.
That two slices which are known to agree in k_ij, and not in the usual bending, change alike (LCC13's G2), and so that the two ways to tell a state are one (its G7): LCC13 proved this for its narrower class, here it is not asked for. Nor is its G4. LCC15's H3, the universe that grows alike in all directions, does not stand here on its own: by hand it is X5 with p = q = 0.
X1 to X6 and X7 (b) are about worlds made of flat sheets with straight axes at all times, and about the one kind of gravity wave that fits into them. Nothing is said of the other kind of wave, of waves that run in other directions or are sent out to far away, or of whether the state of one moment fixes the later course of a world that is not made of flat sheets. X7 (a), X8, X9 and X10 are about worlds of any shape, but X7 (a) and X9 speak of one moment only.
That a world made of flat sheets at one moment stays so: it is asked at all times, as in LCC18.
That anyone can tell which slices are the clock's: state, matter, box and wave are told on them, and two clocks that lie differently in one space-time count as two states.
That two worlds can always be numbered at the same pace, or their heights named alike; that clock and push of the second world are flat too, or (X2) near those of the first, could be seen from shape and matter: all this is asked, as in LCC18.
That anything is stable: X1 speaks of motions that are the same at one moment, X2 of motions with the same matter, the same box and the same wave; neither of motions that differ a little.
What the action does not fix wholly, and `One` does not compare: the helper beyond its spreading, the flux where the push does not act, the vectors Q, Z, Xi, and the places of bits that have no rest mass.
What happens beyond the limits `Within`, what cold streams do once they have folded, that any of this is an advantage over ordinary gravity (which has no push, and whose worlds of this kind should behave alike), or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
open LCC9 (Glued cube)
open LCC10 (mix Real3)

variable {k : ℕ}

/-! ## A. The wider class of motions -/

/-- WHAT IS ASKED OF THE FIELDS ALONE, at the times J, in a box of side A with glued sides, told without drift. It is LCC13's list word for word but for two entries: `N`, the clock's rate, and `l`, the helper, need ONE continuous slope and not two.
The whole list. Clock's rate: one continuous slope, and above zero. Shape: two, and it measures lengths. Helper: one. The push's potential: one; its flux: no jumps. Even numbers, the vectors that keep them even, places and speeds of matter: one. Matter is slower than light. All fields fit the box. The threshold, as a function of the mean charge, has one continuous slope where it is read -/
structure Fits (w : Law) (J : Set ℝ) (A : ℝ) (S : Story k) : Prop where
  told : ∀ e, S.F.g e = mix (S.N e) 0 (S.h e)
  N : Soft 1 J S.N ∧ ∀ e, e 0 ∈ J → 0 < S.N e
  h : Soft 2 J S.h ∧ ∀ e, e 0 ∈ J → Real3 (S.h e)
  l : Soft 1 J S.l
  y : Soft 1 J S.F.y
  P : ∀ e, e 0 ∈ J → ContinuousAt S.F.P e
  even : Soft 1 J S.F.nu ∧ Soft 1 J S.F.kap ∧ Soft 1 J S.F.mu
  keep : Soft 1 J S.F.Q ∧ Soft 1 J S.F.Z ∧ Soft 1 J S.F.Xi
  v : ∀ j, Soft 1 J (S.F.v j) ∧ ∀ i, Soft 1 J (D 0 fun z => S.F.v j z i)
  slow : ∀ j e, e 0 ∈ J → ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * D 0 (fun z => S.F.v j z a) e * D 0 (fun z => S.F.v j z b) e < S.N (spot (S.F.v j) e) ^ 2
  glued : Glued A S.N ∧ Glued A S.h ∧ Glued A S.l ∧ Glued A S.F.y ∧ Glued A S.F.P ∧ Glued A S.F.nu ∧ Glued A S.F.kap ∧ Glued A S.F.mu ∧ Glued A S.F.Q ∧ Glued A S.F.Z ∧ Glued A S.F.Xi ∧ ∀ j, Glued A (S.F.v j)
  thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 w.thr (S.F.mu e)

/-- A MOTION in the wider sense: the fields are as smooth as `Fits` asks, and the action on record is stationary under every change of every field at all times of J, at the moments at which the push sets in or ends too -/
structure Motion (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k) : Prop extends Fits w J A S where
  obeys : LCC12.Steady w K J S.F S.l

/-- X0. LCC13's motions are among them. So what is proved here holds for those too -/
def X0 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k), LCC13.Motion w K J A S → Motion w K J A S

/-! ## B. Worlds of flat sheets with one wave let in: LCC18's statements, `Motion` now being the wider class -/

/-- X1. ONE STATE, ONE COURSE, ACROSS SUCH MOMENTS TOO. LCC18's H1 word for word. Two such worlds of the same stuff that the action allows, in the same state at one moment, their slices numbered at the same pace, are one at every time of J before and after, as long as the first stays within the limits. In between the push may set in out of silence, or spring up, die out, split or join in layers, as long as both worlds go through it as smoothly as `Fits` asks -/
def X1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-- X2. NOTHING IS LEFT BESIDE THE MATTER, THE BOX AND THAT WAVE, NEAR A GIVEN WORLD. LCC18's H2 word for word. The moment t may be one at which the push sets in or ends, and the stretch I may hold such moments -/
def X2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Sheets K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Sheets K I S' → Matter K t S S' → LCC18.Box A t S S' → Wave t S S' → Pace A t S S' → Close eta t S S' →
    One w K t S S' ∧ (IsPreconnected I → (∀ s ∈ I, Pace A s S S') → (∀ s ∈ I, Within w K A s S) → ∀ s ∈ I, One w K s S S')

/-- X3. THE EQUATION OF THAT WAVE. LCC18's H3 word for word: (sqrt(h)/N psi_t)_t = (N sqrt(h) h^11 psi_x)_x at every event, also at such moments -/
def X3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → 0 < A → Stuff K A → Motion w K J A S → Sheets K J S → ∀ e, e 0 ∈ J →
  let onward := fun z => S.root z / S.N z * D 0 (wave S) z
  let upward := fun z => S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z
  DifferentiableAt ℝ onward e ∧ DifferentiableAt ℝ upward e ∧ D 0 onward e = D 1 upward e

/-- X4. IT DOES NOT START BY ITSELF. LCC18's H4 word for word: a push that sets in or ends does not start it either, as long as the world stays of this kind -/
def X4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t c : ℝ) (S : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Sheets K J S →
  (∀ e, e 0 = t → S.h e 1 1 = c * S.h e 2 2 ∧ stretch S e 1 = stretch S e 2) → (∀ e, e 0 ∈ J → S.h e 1 1 = c * S.h e 2 2) ∧ (c = 1 → Flat K J S)

/-- X5. THE UNIVERSE THAT PARTS. LCC18's H5 word for word. New in (b) and (c) is that the other world S need only be a motion in the wider sense, so that worlds in which the push sets in at some moment are no longer left out of account. By (b) the push pulls at no time of J in any world made of flat sheets that is numbered at this universe's pace and shares its state at one moment -/
def X5 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (A B p q t0 : ℝ), w.lam = 0 → 0 < w.Lam → w.c.eps ≤ 1 → ContDiff ℝ 2 w.thr → (∀ j, 0 ≤ M j ∧ 0 ≤ m j * f j ∧ |m j| ≤ B * M j) → 0 < ∑ j, M j → 0 < A → 0 < t0 →
  let K := spread M m f
  let U := parting w M m f p q t0
  (Stuff K A ∧ Carried K B ∧ Motion w K (Ioi 0) A U ∧ Sheets K (Ioi 0) U ∧ (∀ t : ℝ, 0 < t → Within w K A t U) ∧ ∀ e, 0 < e 0 → stretch U e 1 - stretch U e 2 = 2 * p / room w (∑ j, M j) p (e 0) ∧ 0 < room w (∑ j, M j) p (e 0)) ∧
  (∀ (J : Set ℝ) (t : ℝ) (S : Story k), IsOpen J → IsPreconnected J → J ⊆ Ioi 0 → t ∈ J → Motion w K J A S → Sheets K J S → Look K t U S → (∀ s ∈ J, Pace A s U S) →
    (∀ s ∈ J, One w K s U S) ∧ ∀ e, e 0 ∈ J → S.N e = 1 ∧ S.F.y e = 0 ∧ LCC9.spread S.l e = 0) ∧
  ∀ t : ℝ, 0 < t → ∃ eta > 0, ∀ (I : Set ℝ) (S : Story k), IsOpen I → IsPreconnected I → t ∈ I → I ⊆ Ioi 0 → Motion w K I A S → Sheets K I S → Matter K t U S → LCC18.Box A t U S → Wave t U S → Close eta t U S → (∀ s ∈ I, Pace A s U S) →
    (∀ s ∈ I, One w K s U S) ∧ ∀ e, e 0 ∈ I → S.N e = 1 ∧ S.F.y e = 0 ∧ LCC9.spread S.l e = 0

/-- X6. LCC15's WORLDS. (a) LCC18's H6 word for word: they are among these, any two of them have the same wave, none, and the same box means for them what it means in LCC15. (b), (c) LCC15's H1 and H2, word for word -/
def X6 : Prop :=
  (∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S S' : Story k), IsOpen J → t ∈ J → Motion w K J A S → Motion w K J A S' → Flat K J S → Flat K J S' →
  Sheets K J S ∧ Sheets K J S' ∧ Wave t S S' ∧ (LCC18.Box A t S S' ↔ LCC15.Box A t S S')) ∧
  (∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Flat K J S → Flat K J S' →
  Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S') ∧
  (∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Flat K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Flat K I S' → Matter K t S S' → LCC15.Box A t S S' → Pace A t S S' → Close eta t S S' →
    One w K t S S' ∧ (IsPreconnected I → (∀ s ∈ I, Pace A s S S') → (∀ s ∈ I, Within w K A s S) → ∀ s ∈ I, One w K s S S'))

/-! ## C. Where and when the push sets in -/

/-- THE PUSH ACTS at the event e: the flux of calm charge there is above its threshold (`door`, which reads the mean charge). By the push's rule it pulls where this is so, and nowhere else -/
def Acts (w : Law) (S : Story k) (e : Event) : Prop := LCC9.door (w.par (S.F.mu e)) < len (S.F.g e) (S.F.P e)

/-- X7. IT SETS IN AT THE SAME MOMENT AND AT THE SAME PLACES. (a) If two motions, of any shape, are one at a moment, the push acts at the same places in both. (b) So for two worlds as in X1: at every event of J it acts in the one if and only if it acts in the other. If they are in the same state at a moment at which the push is silent everywhere, and in the one it sets in later, in some layer, then it does so in the other at the same moment and at the same heights: within this class the silent state leaves no choice of when or where -/
def X7 : Prop :=
  (∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' → One w K t S S' →
    ∀ e, e 0 = t → (Acts w S' e ↔ Acts w S e)) ∧
  ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
    (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
    Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ e, e 0 ∈ J → (Acts w S' e ↔ Acts w S e)

/-! ## D. Worlds of any shape -/

/-- X8. WHAT THE CLASS DOES NOT ASK, THE ACTION GIVES. In every motion in the wider sense, of any shape, k_ij and the helper's spreading have one continuous slope, in time as well as in space, though the class asks for no slope of theirs. So the rates that `Moves` compares are there at every moment -/
def X8 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → 0 < A → Stuff K A → Motion w K J A S → Soft 1 J S.bend ∧ Soft 1 J (LCC9.spread S.l)

/-- X9. THE STATE OF ONE SLICE, AT ANY MOMENT, SUCH A MOMENT TOO, in worlds of any shape. Two motions of the same stuff, their slices numbered at the same pace at the time t, the first within `Reach` there. (a) LCC13's G1: with the same shape, k_ij, places and speeds they have the same clock, the same push where it acts and the same even numbers. (b) With the same shape, usual bending, places and speeds (the state as one would measure it) they agree in k_ij too (LCC13's G5) and have the same clock, push and even numbers; shape, k_ij and places change alike at that moment, speeds do where there is rest mass, and the helpers spread alike (LCC13's G6; there the limits `Shallow` were asked for as well, so that (b) says more of LCC13's motions too) -/
def X9 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Pace A t S S' → Reach w K A t S lo hi d C → (Same t S S' → Told w t S S') ∧ (Seen t S S' → Same t S S' ∧ Told w t S S' ∧ Moves K t S S')

/-- X10. NOTHING IS PUT IN AT SUCH A MOMENT. Z are finitely many moments. If the fields are as smooth at all times of J as `Fits` asks, and the action is stationary under all changes that vanish near the moments Z, then it is stationary under all changes. So when `Motion` asks that the action be stationary at the moment at which the push sets in too, this is no condition of its own beside the smoothness: two motions, one up to that moment and one from it on, that join as smoothly as `Fits` asks are one motion. Nothing is said of moments that pile up -/
def X10 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Z.Finite → 0 < A → Stuff K A → Fits w J A S → LCC12.Steady w K (J \ Z) S.F S.l → Motion w K J A S

/-! ## E. Altered statements, to be proved false
F1 to F7 are LCC18's, word for word, for the wider class; they are false here because they are false there. -/

/-- F1. "In X2 how fast the two lengths along the sheets part need not be given." -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Sheets K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Sheets K I S' → Matter K t S S' → LCC18.Box A t S S' →
    (∀ e, e 0 = t → S'.h e 1 1 * S.h e 2 2 = S.h e 1 1 * S'.h e 2 2) → Pace A t S S' → Close eta t S S' → One w K t S S'

/-- F2. "In X2 the ratio of the two lengths along the sheets need not be given: near S it is told by the rest." -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Sheets K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Sheets K I S' → Matter K t S S' → LCC18.Box A t S S' →
    (∀ e, e 0 = t → side S' e ^ 3 * (stretch S' e 1 - stretch S' e 2) = side S e ^ 3 * (stretch S e 1 - stretch S e 2)) → Pace A t S S' → Close eta t S S' → One w K t S S'

/-- F3. "In X1 it is enough that the two rates of growth along the sheets have the same mean." -/
def F3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
  (∀ e, e 0 = t → S'.h e = S.h e) → (∀ e, e 0 = t → stretch S' e 0 = stretch S e 0 ∧ stretch S' e 1 + stretch S' e 2 = stretch S e 1 + stretch S e 2) →
  (∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e) → (∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e) →
  (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-- F4. "These worlds are LCC15's: the action does not let the two lengths along the sheets differ." -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → 0 < A → Stuff K A → Motion w K J A S → Sheets K J S → Flat K J S

/-- F5. "It is enough to match the numbering of the slices at the one moment." -/
def F5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → Pace A t S S' → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'

/-- F6. "The helper itself stays the same." -/
def F6 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Motion w K J A S → Motion w K J A S' → Sheets K J S → Sheets K J S' →
  Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, ∀ e, e 0 = s → S'.l e = S.l e

/-- F7. "In X4 it is enough that the two lengths are in one proportion at one moment." -/
def F7 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t c : ℝ) (S : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Sheets K J S →
  (∀ e, e 0 = t → S.h e 1 1 = c * S.h e 2 2) → ∀ e, e 0 ∈ J → S.h e 1 1 = c * S.h e 2 2

/-- F8. "The class is not wider at all: every motion in the wider sense is one of LCC13's." False, though by no push: a universe whose slices are numbered by a function with two slopes and not three -/
def F8 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → 0 < A → Stuff K A → Motion w K J A S → LCC13.Motion w K J A S

end LCC19
