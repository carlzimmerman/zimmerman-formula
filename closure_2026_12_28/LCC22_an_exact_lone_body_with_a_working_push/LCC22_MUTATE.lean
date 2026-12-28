import LCC22_All
/-! Must NOT compile: true proofs offered for another target or for an altered statement, conditions left out, more read off from a theorem than it says; and two proofs with a hole. -/
open MeasureTheory Set
namespace LCC22
open LCC1 LCC2 LCC3
open LCC19 (Acts)
-- one target's proof offered for another
example : W1 := W2_holds
example : W2 := W1_holds
example : F1 := W1_holds
example : F2 := W1_holds
example : F2 := W2_holds
example : ¬F1 := F2_false
example : ¬F2 := F1_false
-- W1: deeper balls; no depth at all; eps up to one; a threshold no higher than eps and the depth; Lambda of any value; a threshold rule without a slope
example : ∀ (w : Law) (mu0 del : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → 0 < del → del ≤ 1 / 5 → w.c.eps ≤ 1 / 2 → w.c.eps + 2 * del ≤ w.thr mu0 → ∃ (b : Body) (R R2 mass : ℝ), Lone w mu0 del b R R2 mass := fun w m d a b c e f g => W1_holds w m d a b c e f g
example : ∀ (w : Law) (mu0 del : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → 0 ≤ del → del ≤ 1 / 10 → w.c.eps ≤ 1 / 2 → w.c.eps + 2 * del ≤ w.thr mu0 → ∃ (b : Body) (R R2 mass : ℝ), Lone w mu0 del b R R2 mass := fun w m d a b c e f g => W1_holds w m d a b c e f g
example : ∀ (w : Law) (mu0 del : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → 0 < del → del ≤ 1 / 10 → w.c.eps ≤ 1 → w.c.eps + 2 * del ≤ w.thr mu0 → ∃ (b : Body) (R R2 mass : ℝ), Lone w mu0 del b R R2 mass := fun w m d a b c e f g => W1_holds w m d a b c e f g
example : ∀ (w : Law) (mu0 del : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → 0 < del → del ≤ 1 / 10 → w.c.eps ≤ 1 / 2 → w.c.eps + del ≤ w.thr mu0 → ∃ (b : Body) (R R2 mass : ℝ), Lone w mu0 del b R R2 mass := fun w m d a b c e f g => W1_holds w m d a b c e f g
example : ∀ (w : Law) (mu0 del : ℝ), 0 ≤ w.Lam → ContDiffAt ℝ 1 w.thr mu0 → 0 < del → del ≤ 1 / 10 → w.c.eps ≤ 1 / 2 → w.c.eps + 2 * del ≤ w.thr mu0 → ∃ (b : Body) (R R2 mass : ℝ), Lone w mu0 del b R R2 mass := fun w m d a b c e f g => W1_holds w m d a b c e f g
example : ∀ (w : Law) (mu0 del : ℝ), w.Lam = 0 → ContinuousAt w.thr mu0 → 0 < del → del ≤ 1 / 10 → w.c.eps ≤ 1 / 2 → w.c.eps + 2 * del ≤ w.thr mu0 → ∃ (b : Body) (R R2 mass : ℝ), Lone w mu0 del b R R2 mass := fun w m d a b c e f g => W1_holds w m d a b c e f g
-- what `Lone` does not say
section
variable (w : Law) (mu0 del : ℝ) (b : Body) (R R2 mass : ℝ) (L : Lone w mu0 del b R R2 mass)
example : ∀ r, 0 ≤ r → r ≤ R → 0 < b.m r ∧ b.m r ≤ b.M r ∧ (1 - del) * b.M r ≤ b.m r := L.inside
example : ∀ r, 0 < r → r ≤ R → b.M r ≤ b.m r := fun r h k => (L.inside r h k).2.1
example : ∀ r, 0 < r → b.M r = 0 ∧ b.m r = 0 := L.outside
example : ∀ e, Acts w b.story e ↔ far e < R2 := L.acts
example : ∀ e, Acts w b.story e ↔ 0 < far e ∧ far e < R := L.acts
example : ∀ e, Acts w b.story e := fun e => (L.acts e).2 L.edges.1
example : ∀ r, R ≤ r → b.N r = (1 - mass / (2 * r)) / (1 + mass / (2 * r)) ∧ b.B r = (1 + mass / (2 * r)) ^ 2 ∧ b.y r = 0 := L.alone.2
example : mass < 0 := L.alone.1
example : ∀ r, 0 < r → b.M r * b.push r = b.m r * b.pull r := L.held
example : ∀ r, 0 < r → r ≤ R → b.push r ≤ b.pull r := fun r h k => (L.strong r h k).2.1
example : ∀ r, 0 < r → r ≤ R → b.push r ≤ w.c.a0 * w.thr mu0 / (1 - w.c.eps) := fun r h k => (L.strong r h k).2.2
example : ∀ r, ContDiffAt ℝ 1 b.N r := fun r => (L.slopes.1 r (le_refl r)).1
example : ContinuousOn b.M (Icc 0 R) := L.finite.1
example : ∃ C : ℝ, ∀ r, 0 < r → r ≤ R → b.M r ≤ C := L.finite.2.2
example : LCC12.Steady { w with Lam := 1 } b.stuff univ b.story.F b.story.l := L.allowed
example : LCC12.Steady w (fun _ => ⟨fun x => 2 * b.M ‖x‖, fun x => b.m ‖x‖, 1⟩) univ b.story.F b.story.l := L.allowed
end
-- W2: greater depths; another eps; a rule without its square; F1 for Lambda above zero; F2 for a threshold above one, and for the push at the threshold alone
example : ∀ (c : Par) (p q mu0 del : ℝ), c.eps = 3 / 1000 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < del → del ≤ 1 / 10 → ∃ (w : Law) (b : Body) (R R2 mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x ^ 2 = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧ Lone w mu0 del b R R2 mass := W2_holds
example : ∀ (c : Par) (p q mu0 del : ℝ), c.eps = 3 / 100 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < del → del ≤ 35 / 1000 → ∃ (w : Law) (b : Body) (R R2 mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x ^ 2 = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧ Lone w mu0 del b R R2 mass := W2_holds
example : ∀ (c : Par) (p q mu0 del : ℝ), c.eps = 3 / 1000 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < del → del ≤ 35 / 1000 → ∃ (w : Law) (b : Body) (R R2 mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧ Lone w mu0 del b R R2 mass := W2_holds
example : ¬ ∀ (w : Law) (b : Body), 0 < w.Lam → LCC12.Steady w b.stuff univ b.story.F b.story.l → ∀ e, ¬ Acts w b.story e := F1_false
example : ¬ ∃ (w : Law) (mu0 del : ℝ) (b : Body) (R R2 mass : ℝ), 0 < del ∧ w.c.eps + 2 * del ≤ w.thr mu0 ∧ Lone w mu0 del b R R2 mass ∧ ∃ r, 0 < r ∧ r ≤ R ∧ w.c.a0 * w.thr mu0 / (1 - w.thr mu0) ≤ b.push r := F2_false
example : ¬ ∃ (w : Law) (mu0 del : ℝ) (b : Body) (R R2 mass : ℝ), w.thr mu0 < 1 ∧ 0 < del ∧ w.c.eps + 2 * del ≤ w.thr mu0 ∧ Lone w mu0 del b R R2 mass ∧ ∃ r, 0 < r ∧ r ≤ R ∧ w.c.a0 * w.thr mu0 ≤ b.push r := F2_false
-- two holes
theorem hole1 : W1 := sorry
theorem hole2 : ¬F1 := fun h => by sorry
#print axioms hole1
#print axioms hole2
end LCC22
