import LCC19_Statement_2
/-! LCC21, frozen statements: AN EXACT WORLD WITH A WORKING PUSH, in the action on record since 2026-12-26 (STA1's push with OWH13's even clock).
LCC13, LCC15, LCC18, LCC19 and LCC20 are about motions that the action allows. None of them wrote out one in which the push acts; their pages say so. Here one is to be written out by formulas and shown to be allowed: the whole action is stationary there, at all times, under every change of every field, all ten parts of the metric among them. No equation is put in by hand, and nothing is dropped as small, though the clock's rate varies by at most a thousandth.
WHAT IT LOOKS LIKE. A box of side 2 pi (in coordinates) with glued sides. Everything depends on one height x = e 1 alone, and nothing changes with time. In two layers per box, |cos x| < 1/2, the clock's rate has a slope, so gravity pulls; there the push acts, and it holds up matter that rests. Outside the layers no gravity pulls and no push acts. A little matter runs along the sheets, both ways and in both directions alike, in the layers only.
THE PRICE, said first (W1's entries `below` and `steep`, and W3). Lambda is below zero. In this world the threshold rises with the mean charge at least 1/om^2 times as steeply as in proportion, a million times or more. That much is this world's price, not shown to be needed; W3 shows that more than the power 2/3 is needed when Lambda is not above zero. The record's own rule (the threshold follows the expansion rate, so its square is a constant plus a multiple of the mean charge) rises at most like the square root. So by W3, with such a rule and Lambda not above zero, no push acts in any world at rest that fits a box with glued sides, whatever the shape of its slices, if its mean charge is above zero. A lone body in endless space is not covered. This world, then, is not ours, and it is not a world of the record's own threshold rule. It shows that the action's equations can hold together, exactly, with a push at work.
Nothing is proved here: every `def W... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places. `Story`, `Stuff`, `Motion`, `Same`, `Pace`, `Told`, `Moves` are LCC13's (`Motion` its narrower class: clock's rate and helper have two continuous slopes), `Acts` is LCC19's, `Steady` ("the action allows it") LCC12's: all unchanged.
NOT SAID HERE.
How such a world could come about. How much rest mass and how much calm charge lies at each height, and how much of it runs along the sheets, is chosen so that all stands still.
That one threshold rule serves all these worlds. The rule, Lambda, the size of the box and the matter are chosen anew for each om and each set of numbers.
That there is such a world around a lone body. This one is a box of endless flat layers, repeated on all sides.
That the pull is strong: the clock's rate varies by at most a thousandth.
That it stays so when it is disturbed. Nothing is said of small changes of it, and it is not called stable.
That the law of galaxies holds in it. By hand, the push in it is weaker than a0 times the threshold, on the first stretch of the push's rule, where the flux is the threshold plus eps times the push. The law of galaxies belongs to the next stretch.
What holds when Lambda is above zero, as in nature. W3 is silent there. By hand, for flat sheets at rest and any Lambda, the push can act only if the threshold rises more steeply than in proportion to the mean charge; that is not a target here.
That matter of this kind is found in nature: cold streams that run through each other are used because the action on record has no gas with pressure.
That any of this is an advantage over ordinary gravity, or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19

variable {k : ℕ}

/-! ## A. The world -/

/-- A WORLD AT REST, MADE OF FLAT SHEETS. `alike`: every field is the same at all times and all along a sheet, so it depends on the height e 1 alone. `axes`: the lengths have the three straight axes. `helper`: the helper is zero. `runs`: each kind of matter j runs along the sheets with one constant dx/dt, u j, or rests (u j = 0) -/
structure Rests (S : Story k) (u : Fin k → Space) : Prop where
  alike : ∀ e e' : Event, e 1 = e' 1 → S.N e = S.N e' ∧ S.h e = S.h e' ∧ S.F.y e = S.F.y e' ∧ S.F.P e = S.F.P e' ∧ S.F.nu e = S.F.nu e' ∧ S.F.kap e = S.F.kap e' ∧ S.F.mu e = S.F.mu e' ∧ S.F.Q e = S.F.Q e' ∧ S.F.Z e = S.F.Z e' ∧ S.F.Xi e = S.F.Xi e'
  axes : ∀ (e : Event) (i j : Fin 3), i ≠ j → S.h e i j = 0
  helper : ∀ e, S.l e = 0
  runs : ∀ (j : Fin k) (e : Event), S.F.v j e = e 0 • u j ∧ u j 0 = 0

/-- WHAT IS CLAIMED OF THE WORLD (w, K, S, u). c: the action's numbers G, a0, eps and the threshold's value D0, any above zero. om: how deep it is; the clock's rate varies by at most the share om and by at least a third of it (`depth`, `deep`) -/
structure Held (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) : Prop where
  /-- the action's numbers are the given ones -/
  law : w.c = c ∧ w.lam = 0
  /-- matter without jumps, nowhere below zero, fitting the box -/
  stuff : Stuff K (2 * Real.pi)
  /-- THE ACTION ON RECORD IS STATIONARY THERE, at all times, under every change of every field -/
  motion : LCC13.Motion w K univ (2 * Real.pi) S
  rests : Rests S u
  /-- THE PUSH ACTS in the layers |cos x| < 1/2, and nowhere else -/
  acts : ∀ e, Acts w S e ↔ 4 * Real.cos (e 1) ^ 2 < 1
  /-- the first kind of matter rests, and has rest mass and calm charge at every place -/
  body : u 0 = 0 ∧ (K 0).f = 1 ∧ ∀ x, 0 < (K 0).M x ∧ 0 < (K 0).m x
  /-- gravity pulls wherever the push acts: the clock's rate has a slope there -/
  pulls : ∀ e, Acts w S e → D 1 S.N e ≠ 0
  /-- THE PUSH HOLDS IT UP: at every place gravity's pull on its rest mass and the push on its calm charge cancel. (The third potential, kap, does not push: N kap is the same everywhere) -/
  holds : ∀ e, (K 0).M (place e) * D 1 S.N e + (K 0).m (place e) * D 1 S.Y e = 0
  even : ∀ e e', S.N e * S.F.kap e = S.N e' * S.F.kap e'
  /-- the other four kinds run along the sheets: two against each other along e 2, two along e 3, all equally fast -/
  ways : ∃ r > 0, u 1 = r • EuclideanSpace.single 1 1 ∧ u 2 = -u 1 ∧ u 3 = r • EuclideanSpace.single 2 1 ∧ u 4 = -u 3
  /-- they are there in the layers and nowhere else, and at each place each has at most om times the rest mass, and om times the calm charge, of the first -/
  streams : ∀ (j : Fin 4) (x : Space), (K j.succ).M x ≤ om * (K 0).M x ∧ (K j.succ).m x ≤ om * (K 0).m x ∧ (4 * Real.cos (x 0) ^ 2 < 1 → 0 < (K j.succ).M x) ∧ (1 ≤ 4 * Real.cos (x 0) ^ 2 → (K j.succ).M x = 0 ∧ (K j.succ).m x = 0)
  /-- the clock's rate varies by at most the share om -/
  depth : ∃ L > 0, ∀ e, L ≤ S.N e ∧ S.N e ≤ (1 + om) * L
  /-- and by no less than a third of that share -/
  deep : ∃ e e', (1 + om / 3) * S.N e ≤ S.N e'
  /-- the threshold there has the given value, and what it reads is the mean charge -/
  reads : ∀ e, w.thr (S.F.mu e) = c.D0 ∧ S.F.mu e = charge K (2 * Real.pi) (e 0) S
  /-- THE PRICE: Lambda is below zero -/
  below : w.Lam < 0
  /-- THE PRICE: the threshold rises at least 1/om^2 times as steeply as in proportion to the mean charge -/
  steep : ∀ e, w.thr (S.F.mu e) / om ^ 2 ≤ S.F.mu e * deriv w.thr (S.F.mu e)

/-- W1. THERE IS AN EXACT WORLD WITH A WORKING PUSH, for all numbers of the action (G, a0, eps and D0 above zero, so for either footing) and every depth om up to 1/1000 -/
def W1 : Prop := ∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 1000 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u

/-- W2. LCC13'S THEOREM IS NOT EMPTY WITH A PUSH AT WORK. For eps at most 1 the world can be had within the limits of LCC13's G2, so that this holds: every motion of the same stuff that the action allows, in the same state at one moment, its slices numbered at the same pace there, has at that moment the same clock's rate and the same push, and changes as this world does: shape, bending and speeds not at all, places only by the streams' even running -/
def W2 : Prop := ∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 1000 → c.eps ≤ 1 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u ∧
  ∀ (J : Set ℝ) (t : ℝ) (S' : Story 5), IsOpen J → t ∈ J → LCC13.Motion w K J (2 * Real.pi) S' → Same t S S' → Pace (2 * Real.pi) t S S' → Told w t S S' ∧ Moves K t S S'

/-! ## B. The price, for boxes of any shape -/

/-- W3. (a) Take any motion that the action allows, of any shape, in a box with glued sides, at a moment at which the rate at which its slices spread does not change; so any world at rest, at any time. If Lambda is not above zero and the push acts somewhere on the slice, then the threshold rises there more steeply than the mean charge to the power 2/3.
    (b) So with a threshold whose square is a constant plus a multiple of the mean charge, as the record has it, and Lambda not above zero, the push acts nowhere on such a slice -/
def W3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → LCC13.Motion w K J A S →
  (∀ e, e 0 = t → D 0 S.grow e = 0) → w.Lam ≤ 0 →
  ((∃ e, e 0 = t ∧ Acts w S e) → ∀ e, e 0 = t → 2 * w.thr (S.F.mu e) < 3 * (S.F.mu e * deriv w.thr (S.F.mu e))) ∧
  ∀ a b : ℝ, 0 ≤ a → 0 ≤ b → (∀ m, 0 < m → w.thr m ^ 2 = a + b * m) → (∀ e, e 0 = t → 0 < S.F.mu e) → ∀ e, e 0 = t → ¬ Acts w S e

/-! ## C. Altered statements, to be proved false -/

/-- F1. "In a world at rest no push acts." False: W1 -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k) (u : Fin k → Space), 0 < A → Stuff K A → LCC13.Motion w K univ A S → Rests S u → ∀ e, ¬ Acts w S e

/-- F2. "There is a motion, of whatever shape and at rest or not, in which the push acts everywhere on a slice." False: on every slice the push is silent at some place -/
def F2 : Prop := ∃ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S : Story k), IsOpen J ∧ t ∈ J ∧ 0 < A ∧ Stuff K A ∧ LCC13.Motion w K J A S ∧ ∀ e, e 0 = t → Acts w S e

/-- F3. "With Lambda not above zero, a world at rest with a push that acts can be had with a threshold that does not read the mean charge at all." False: W3 -/
def F3 : Prop := ∃ (k : ℕ) (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k) (u : Fin k → Space), (∀ m m', w.thr m = w.thr m') ∧ w.Lam ≤ 0 ∧ 0 < A ∧ Stuff K A ∧ LCC13.Motion w K univ A S ∧ Rests S u ∧ ∃ e, Acts w S e

end LCC21
