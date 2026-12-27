import LCC19_Statement_2
/-! LCC20, frozen statements: HOW A WORLD PASSES THE LATER MOMENTS FOLLOWS FROM THE ACTION, but for two entries that stay by hand; in the action on record since 2026-12-26 (STA1's push with OWH13's even clock).
LCC19's second set follows a world across moments Z at which its fields are less smooth: a further layer of the push springs up, a layer dies out, two of them join. How the fields pass such a moment was put in by hand there (`Passes`): lengths, k_ij, the clock's rate, the push, the even numbers, places and speeds of matter do not jump. LCC19 said openly that it is not proved that the action asks for this. Here it is the target, for all of these but the lengths and the places themselves.
WHAT STAYS BY HAND. That the lengths in the slices do not jump, and that the places of matter do not. Both are ASSUMED (`Halves`, entries `shape` and `places`), as in LCC19. A jump in a place would be faster than light. A jump in the lengths is not clearly forbidden by the action: by hand, an uneven change of all lengths at a place alike, the volume of the box kept, costs nothing in k_ij, because the helper takes it up. And Lean reads the action event by event, so it gives a jump in either no cost.
WHAT IS ASKED OF THE OTHER FIELDS (`Halves`). At all times between the moments Z the world is a motion as in LCC19: there the action is stationary under every change of every field. At a moment of Z every other field, and every slope that is listed, comes to a value from before and to a value from after; THESE TWO VALUES MAY DIFFER, for the clock's rate, the push, the even numbers, k_ij, the speeds of matter and all slopes in time.
WHAT JOINS THE TWO SIDES. (1) The action's word AT the moments: it is stationary also under changes of lengths and places that do not vanish there. This gives that k_ij and the speed of matter with rest mass do not jump, and nothing else. In Einstein's gravity the matching conditions at a sheet are long known (Lanczos, Darmois, Israel): the bending K_ij does not jump where the sheet carries no layer of matter. This is the same kind of condition, for k_ij in the place of K_ij; nothing about the method is new here. (2) So before and after the moment the world is in the same state, and the equations on each side fix clock's rate, push and even numbers from the state (as in LCC13's G1 and LCC19's X9, done again for values from a side). This uses the equations between the moments, the limits, and the names.
WHAT THE ACTION LEAVES OPEN AND HAS TO BE NAMED (`Names`). The value of a field AT the moment, one single time (named: the value from before). How fast the slices are numbered: `Firm` leaves it open, and by hand so does the record's own form (named: their mean pace does not jump). The flux where the push acts neither before nor after (named: it does not jump). The speed of bits that have no rest mass (named: it does not jump): for bits that have no charge either this is a name and no more; for charged bits without rest mass it is a real assumption, since the push reads where they are. R3 and R4 have no such bits (`Carried`). F1 to F3 say that none of the last three can be left out of R2 (b).
WHAT OF `Passes` IS ALREADY IN THE HYPOTHESES, so that nobody takes it for a result: `between`; the shape without a jump, and places without a jump; clock's rate above zero and matter slower than light. By continuity alone follow from these: `bent`, `rate`, and that the slopes in space of places do not jump; and, once clock's rate and k_ij do not jump, that their slopes in space do not. In `Names`: the flux where no push acts, the speed of bits without rest mass. What is DERIVED from the action: no jump of k_ij, of the speed of matter with rest mass, of the clock's rate, of the push's potential, of its flux where it acts, of the even numbers.
Nothing is proved here: every `def R... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places; in worlds of flat sheets e 1 is the height. The box of side A has glued sides. k_ij is the usual bending of the slices with the helper's part taken off. `Story`, `Stuff`, `Pace` are LCC13's; `Carried`, `Within`, `Look`, `One`, `Matter`, `Close` LCC15's; `Sheets`, `Wave`, `Box` LCC18's; `Motion`, `Apart`, `Closes`, `Passes`, `Inside`, `Meet`, `Acts` LCC19's; `Steady` ("the action allows it": stationary under every change of any one field) LCC12's: all unchanged.
WHY `Firm` AND NOT `Steady`. `Steady` lets all ten parts of the metric and every field vary. `Firm` lets only the lengths in the slices and the places of matter vary; what follows from `Firm` follows from `Steady` too. The record gives gravity as N sqrt(h) (R3 + k_ij k^ij - k^2). Lean's `dens` writes it by first slopes, which differs from that by a total slope. For smooth fields the two change alike (LCC11's S1). By hand they do not where the clock's rate jumps: in `dens` a change of the drift then feels the jump, in the record's own form it does not. Lengths and places feel the same in both. So R2 to R4 ask for `Firm` alone, and no result here is drawn from what a drift feels at a jump.
NOT SAID HERE.
That lengths and places do not jump (assumed, see above).
That a world comes to such a moment at all, or with a value from each side: `Halves` asks it. That a world with a push does so is known by numbers and by hand only (LCC19). No example with a push is written out.
That the moments do not pile up: `Apart` asks it.
That every world of LCC19's second set is covered: `Halves` asks for a value from each side also of how fast lengths and clock's rate change and of the vectors that keep the even numbers even; LCC19 asked only a bound of the first and nothing of the others, nor that the threshold has a continuous slope at the mean charge met at the moment (`thr`). For R2 to R4 the vectors and the clock's slope in time are more than needed, by hand.
What happens beyond the limits `Within` and `Inside`, with cold streams that have folded, where the edge of a layer rides with the same charged bits, or, as far as the later course is concerned (R3, R4), in a world that is not made of flat sheets. R1, R2 and R5 are about worlds of any shape, but speak of the passing alone.
That anything is stable, that any of this is an advantage over ordinary gravity (which has no push, and has the same rule for its own bending at a slice that carries no layer), or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18 LCC19
open LCC9 (Glued cube door)
open LCC10 (Real3)

variable {k : ℕ}

/-! ## A. A value from each side -/

/-- f COMES TO a AT e FROM BEFORE: along all events near e that are earlier than e -/
def Before (f : Event → ℝ) (e : Event) (a : ℝ) : Prop := Tendsto f (𝓝[{u | u 0 < e 0}] e) (𝓝 a)
/-- f comes to a at e from after -/
def After (f : Event → ℝ) (e : Event) (a : ℝ) : Prop := Tendsto f (𝓝[{u | e 0 < u 0}] e) (𝓝 a)
/-- A VALUE FROM EACH SIDE at the moments Z. The two may differ -/
def Sides (J Z : Set ℝ) (f : Event → ℝ) : Prop := ∀ e, e 0 ∈ J ∩ Z → (∃ a, Before f e a) ∧ ∃ b, After f e b

/-- A WORLD MADE OF PIECES that meet at the moments Z.
`between`: at all other times of J the world is a motion as in LCC19, so the action is stationary there under every change of every field. `shape`, `places`: ASSUMED, at the moments lengths and places of matter do not jump, and the shape measures lengths. All the rest comes to a value from each side, and may jump: `clock` its rate and all slopes of it; `lengths` all first slopes of the shape and its second slopes in space; `bend` k_ij and its slopes in space; `push` its potential with the slopes in space, and its flux; `even` the even numbers; `keep` the vectors that keep them even; `speeds` all first slopes of the places, the speeds among them. `rate`, `slow`: near a moment the clock's rate stays above some number above zero, and matter stays slower than light by some margin. `thr`: the threshold, as a function of the mean charge, has one continuous slope at the values the charge comes to -/
structure Halves (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k) : Prop where
  between : LCC19.Motion w K (J \ Z) A S
  shape : ∀ e, e 0 ∈ J ∩ Z → ContinuousAt S.h e ∧ Real3 (S.h e)
  places : ∀ j e, e 0 ∈ J ∩ Z → ContinuousAt (S.F.v j) e
  clock : Sides J Z S.N ∧ ∀ c : Fin 4, Sides J Z (D c S.N)
  lengths : ∀ i j, (∀ c : Fin 4, Sides J Z (D c fun z => S.h z i j)) ∧ ∀ c d : Fin 3, Sides J Z (D c.succ (D d.succ fun z => S.h z i j))
  bend : ∀ i j, Sides J Z (fun z => S.bend z i j) ∧ ∀ c : Fin 3, Sides J Z (D c.succ fun z => S.bend z i j)
  push : (Sides J Z S.F.y ∧ ∀ c : Fin 3, Sides J Z (D c.succ S.F.y)) ∧ ∀ i, Sides J Z fun z => S.F.P z i
  even : Sides J Z S.F.nu ∧ Sides J Z S.F.kap ∧ Sides J Z S.F.mu
  keep : ∀ i, (Sides J Z fun z => S.F.Q z i) ∧ (Sides J Z fun z => S.F.Z z i) ∧ Sides J Z fun z => S.F.Xi z i
  speeds : ∀ j i, ∀ c : Fin 4, Sides J Z (D c fun z => S.F.v j z i)
  rate : ∀ z ∈ J ∩ Z, ∃ c > 0, ∀ᶠ s in 𝓝[≠] z, ∀ e, e 0 = s → c ≤ S.N e
  slow : ∀ z ∈ J ∩ Z, ∃ c < 1, ∀ᶠ s in 𝓝[≠] z, ∀ j e, e 0 = s →
    ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * D 0 (fun z => S.F.v j z a) e * D 0 (fun z => S.F.v j z b) e ≤ c * S.N (spot (S.F.v j) e) ^ 2
  thr : ∀ e, e 0 ∈ J ∩ Z → ∀ m, Before S.F.mu e m ∨ After S.F.mu e m → ContDiffAt ℝ 1 w.thr m

/-! ## B. Names -/

/-- the value AT the moment is the one from before -/
def Now (J Z : Set ℝ) (S : Story k) : Prop := ∀ e, e 0 ∈ J ∩ Z →
  Before S.N e (S.N e) ∧ Before S.F.y e (S.F.y e) ∧ (∀ i, Before (fun z => S.F.P z i) e (S.F.P e i)) ∧ Before S.F.nu e (S.F.nu e) ∧ Before S.F.kap e (S.F.kap e) ∧ Before S.F.mu e (S.F.mu e)
/-- how fast the slices are numbered, on the mean of the box, does not jump -/
def Paced (J Z : Set ℝ) (A : ℝ) (S : Story k) : Prop := ∀ z ∈ J ∩ Z, ContinuousAt (fun s : ℝ => ∫ x in cube A, S.root (Fin.cons s x) * S.N (Fin.cons s x)) z
/-- where the flux is not above the threshold before nor after, so that the push acts on neither side, it does not jump -/
def Still (w : Law) (J Z : Set ℝ) (S : Story k) : Prop := ∀ e, e 0 ∈ J ∩ Z → ∀ p : Space, (∀ i, After (fun z => S.F.P z i) e (p i)) →
  len (S.F.g e) (S.F.P e) ≤ door (w.par (S.F.mu e)) → len (S.F.g e) p ≤ door (w.par (S.F.mu e)) → p = S.F.P e
/-- the speed of a bit that has no rest mass does not jump. For a bit with no charge either this is a name; for a charged one it is an assumption -/
def Idle (K : Fin k → Kind) (J Z : Set ℝ) (S : Story k) : Prop := ∀ j e, e 0 ∈ J ∩ Z → (K j).M (place e) = 0 → ∀ i, ∃ u, Before (D 0 fun z => S.F.v j z i) e u ∧ After (D 0 fun z => S.F.v j z i) e u
/-- ALL FOUR: what the action leaves open at a moment, and how it is named here -/
structure Names (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k) : Prop where
  now : Now J Z S
  paced : Paced J Z A S
  still : Still w J Z S
  idle : Idle K J Z S

/-! ## C. What is asked of the action -/

/-- LESS THAN "THE ACTION ALLOWS IT": the action does not change to first order when the lengths in the clock's slices are changed, or the places of one kind of matter, at any place and any time in T. Clock's rate, drift and all other fields are held. (Where a world made of pieces is spoken of, `between` lets all fields vary off the moments; `Firm` then adds something at the moments alone) -/
structure Firm (w : Law) (K : Fin k → Kind) (T : Set ℝ) (F : World k) (L : Event → Space) : Prop where
  lengths : ∀ X : Event → Tab, (∀ e, (X e).IsSymm) → (∀ e a, X e 0 a = 0) → (∀ a b, Bump T fun e => X e a b) → HasDerivAt (fun s : ℝ => LCC12.change w K F L { F with g := fun e => F.g e + s • X e } L) 0 0
  places : ∀ (j : Fin k) (V : Event → Space), Bump T V → HasDerivAt (fun s : ℝ => LCC12.change w K F L { F with v := Function.update F.v j fun e => F.v j e + s • V e } L) 0 0

/-! ## D. The targets -/

/-- R0. THE CLASS HOLDS THE MOTIONS OF LCC19'S FIRST SET, whatever moments that do not pile up one calls Z, and their names are in order. To the moments of a world made of pieces one may add others (so two worlds with different moments may be compared: take the moments of both together). And `Steady` asks for `Firm` -/
def R0 : Prop := (∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A →
    (LCC19.Motion w K J A S → Halves w K J Z A S ∧ Names w K J Z A S) ∧
    ∀ Z', Apart J Z' → Halves w K J Z A S → Halves w K J (Z ∪ Z') A S ∧ (Names w K J Z A S → Names w K J (Z ∪ Z') A S)) ∧
  ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (T : Set ℝ) (F : World k) (L : Event → Space), LCC12.Steady w K T F L → Firm w K T F L

/-- R1. THE ACTION ACCEPTS IT. A world made of pieces that passes the moments Z as LCC19 asks is allowed by the action at all times of J, the moments Z among them: stationary under every change of any one field, all ten parts of the metric among them. For worlds of any shape -/
def R1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A →
  Halves w K J Z A S → Passes w K J Z A S → LCC12.Steady w K J S.F S.l

/-- R2. THE ACTION ASKS FOR IT. For worlds of any shape made of pieces, that the action allows between the moments Z, and that at the moments too are stationary under changes of lengths and places:
(a) with no limits and no names: k_ij and its slopes in space do not jump at the moments, nor does the speed of matter with rest mass (by the clock's own time);
(b) with the names, and within the limits of LCC19's Y1: the world passes the moments as LCC19 asks -/
def R2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Halves w K J Z A S → Firm w K J S.F S.l →
  ((∀ i j, Closes J Z (fun z => S.bend z i j) ∧ ∀ c : Fin 3, Closes J Z (D c.succ fun z => S.bend z i j)) ∧
    ∀ j e, e 0 ∈ J ∩ Z → (K j).M (place e) ≠ 0 → ∀ i, ∃ u, Before (fun z => S.speed j z i) e u ∧ After (fun z => S.speed j z i) e u) ∧
  (Names w K J Z A S → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) → Passes w K J Z A S)

/-- R3. ONE STATE, ONE COURSE, with nothing asked by hand at the later moments but `Halves` and `Names`. LCC19's Y1 and Y2 with the action's word at the moments Z in the place of `Passes`. Two worlds of flat sheets (one kind of gravity wave let in) of the same stuff, both made of pieces, both stationary at all times of J, the moments among them. If they are in the same state at one time t, none of the moments Z, their slices numbered at the same pace, and the first stays within the limits, then they are one at all times of J before and after, they meet at the moments themselves, and the push acts at the same events in both. Of the second world no limits are asked -/
def R3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → Apart J Z → t ∈ J \ Z → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Halves w K J Z A S → Halves w K J Z A S' → Names w K J Z A S → Names w K J Z A S' → Firm w K J S.F S.l → Firm w K J S'.F S'.l → Sheets K J S → Sheets K J S' →
  Look K t S S' → (∀ s ∈ J \ Z, Pace A s S S') → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) →
  (∀ s ∈ J \ Z, One w K s S S') ∧ (∀ s ∈ J ∩ Z, Meet w K s S S') ∧ ∀ e, e 0 ∈ J → (Acts w S' e ↔ Acts w S e)

/-- R4. NOTHING IS LEFT BESIDE THE MATTER, THE BOX AND THAT WAVE, NEAR A GIVEN WORLD: LCC19's Y3 in the same way. The other world may have moments Z' of its own -/
def R4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A B t : ℝ) (S : Story k), IsOpen J → Apart J Z → t ∈ J \ Z → 0 < A → Stuff K A → Carried K B →
  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) → Halves w K J Z A S → Names w K J Z A S → Firm w K J S.F S.l → Sheets K J S → Within w K A t S →
  ∃ eta > 0, ∀ (I Z' : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Apart I Z' → t ∉ Z' → Halves w K I Z' A S' → Names w K I Z' A S' → Firm w K I S'.F S'.l → Sheets K I S' →
    Matter K t S S' → LCC18.Box A t S S' → Wave t S S' → Pace A t S S' → Close eta t S S' →
    One w K t S S' ∧ (IsPreconnected I → (∀ s ∈ I \ (Z ∪ Z'), Pace A s S S') → (∀ s ∈ I \ (Z ∪ Z'), Within w K A s S) → (∀ s ∈ I ∩ (Z ∪ Z'), Inside w K A s S) →
      (∀ s ∈ I \ (Z ∪ Z'), One w K s S S') ∧ ∀ s ∈ I ∩ (Z ∪ Z'), Meet w K s S S')

/-- R5. WITHIN THE LIMITS THE THREE ARE ONE. For a world of any shape made of pieces, with its names in order and within the limits: it is stationary at all times of J under every change of any one field if and only if it is so under changes of lengths and places at the moments, and if and only if it passes the moments as LCC19 asks. (R0, R1 and R2 taken together) -/
def R5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Halves w K J Z A S → Names w K J Z A S →
  (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) →
  (LCC12.Steady w K J S.F S.l ↔ Passes w K J Z A S) ∧ (Firm w K J S.F S.l ↔ Passes w K J Z A S)

/-! ## Altered statements, to be proved false -/

/-- F1. "How fast the slices are numbered need not be named: R2 (b) holds without `Paced`, even with all changes of all fields allowed." False: a universe, alike everywhere, whose slices are numbered at another pace from some moment on. (By hand: where sqrt(h)/N is not the same all over the slice, Lean's `dens`, under all changes, would notice a jump of the pace, by the drift alone; the record's own form would not, nor does `Firm`) -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Halves w K J Z A S →
  Now J Z S → Still w J Z S → Idle K J Z S → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) → LCC12.Steady w K J S.F S.l → Passes w K J Z A S

/-- F2. "The flux need not be named where the push does not act: R2 (b) holds without `Still`." False: a universe with a flux below the threshold, alike everywhere, that jumps -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Halves w K J Z A S →
  Now J Z S → Paced J Z A S → Idle K J Z S → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) → LCC12.Steady w K J S.F S.l → Passes w K J Z A S

/-- F3. "The speed of bits without rest mass need not be named: R2 (b) holds without `Idle`." False: bits with neither rest mass nor charge may set off at some moment and nothing feels it -/
def F3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Halves w K J Z A S →
  Now J Z S → Paced J Z A S → Still w J Z S → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) → LCC12.Steady w K J S.F S.l → Passes w K J Z A S

/-- F4. "The class does it alone: R2 (b) holds without asking the action at the moments Z." False: LCC19's universe that parts along its sheets up to a moment and closes again from then on, by a jump in k_ij. It is allowed at all other times -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Halves w K J Z A S →
  Names w K J Z A S → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) → Passes w K J Z A S

/-- F5. "Nothing is won over LCC19's first set: a world made of pieces that the action allows at all times of J is a motion as in that set." False, though by no push: LCC19's universe whose clock's rate has a corner in time -/
def F5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J Z : Set ℝ) (A : ℝ) (S : Story k), IsOpen J → Apart J Z → 0 < A → Stuff K A → Halves w K J Z A S →
  Names w K J Z A S → (∀ s ∈ J \ Z, Within w K A s S) → (∀ s ∈ J ∩ Z, Inside w K A s S) → LCC12.Steady w K J S.F S.l → LCC19.Motion w K J A S

end LCC20
