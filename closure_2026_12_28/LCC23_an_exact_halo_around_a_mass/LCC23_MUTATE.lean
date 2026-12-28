import LCC23_All
/-! Must NOT compile: true proofs offered for another target or for an altered statement, conditions left out, more read off from a theorem than it says; and two proofs with a hole. -/
open MeasureTheory Set
namespace LCC23
open LCC1 LCC2 LCC3 LCC22
open LCC19 (Acts)
-- one target's proof offered for another
example : W1 := W2_holds
example : W2 := W1_holds
example : F1 := W1_holds
example : F2 := W1_holds
example : F2 := W2_holds
example : ¬F1 := F2_false
example : ¬F2 := F1_false
-- W1: a higher threshold; a larger eps; no core; a halo that starts at the core; a halo twice as far out; a halo near the length c^2/a0; Lambda of any value; a threshold rule without a slope
example : ∀ (w : Law) (mu0 c1 c3 : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → w.thr mu0 ≤ 1 / 4 → 8 * w.c.eps ≤ w.thr mu0 → 0 < c1 → 5 / 4 * c1 < c3 → w.thr mu0 * c3 ≤ 4 / 5 * c1 → c3 ≤ w.thr mu0 ^ 2 / 100 → ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass := fun w m a b h1 h2 h3 h4 h5 h6 h7 h8 => W1_holds w m a b h1 h2 h3 h4 h5 h6 h7 h8
example : ∀ (w : Law) (mu0 c1 c3 : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → w.thr mu0 ≤ 1 / 8 → 4 * w.c.eps ≤ w.thr mu0 → 0 < c1 → 5 / 4 * c1 < c3 → w.thr mu0 * c3 ≤ 4 / 5 * c1 → c3 ≤ w.thr mu0 ^ 2 / 100 → ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass := fun w m a b h1 h2 h3 h4 h5 h6 h7 h8 => W1_holds w m a b h1 h2 h3 h4 h5 h6 h7 h8
example : ∀ (w : Law) (mu0 c1 c3 : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → w.thr mu0 ≤ 1 / 8 → 8 * w.c.eps ≤ w.thr mu0 → 0 ≤ c1 → 5 / 4 * c1 < c3 → w.thr mu0 * c3 ≤ 4 / 5 * c1 → c3 ≤ w.thr mu0 ^ 2 / 100 → ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass := fun w m a b h1 h2 h3 h4 h5 h6 h7 h8 => W1_holds w m a b h1 h2 h3 h4 h5 h6 h7 h8
example : ∀ (w : Law) (mu0 c1 c3 : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → w.thr mu0 ≤ 1 / 8 → 8 * w.c.eps ≤ w.thr mu0 → 0 < c1 → c1 < c3 → w.thr mu0 * c3 ≤ 4 / 5 * c1 → c3 ≤ w.thr mu0 ^ 2 / 100 → ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass := fun w m a b h1 h2 h3 h4 h5 h6 h7 h8 => W1_holds w m a b h1 h2 h3 h4 h5 h6 h7 h8
example : ∀ (w : Law) (mu0 c1 c3 : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → w.thr mu0 ≤ 1 / 8 → 8 * w.c.eps ≤ w.thr mu0 → 0 < c1 → 5 / 4 * c1 < c3 → w.thr mu0 * c3 ≤ 8 / 5 * c1 → c3 ≤ w.thr mu0 ^ 2 / 100 → ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass := fun w m a b h1 h2 h3 h4 h5 h6 h7 h8 => W1_holds w m a b h1 h2 h3 h4 h5 h6 h7 h8
example : ∀ (w : Law) (mu0 c1 c3 : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → w.thr mu0 ≤ 1 / 8 → 8 * w.c.eps ≤ w.thr mu0 → 0 < c1 → 5 / 4 * c1 < c3 → w.thr mu0 * c3 ≤ 4 / 5 * c1 → c3 ≤ w.thr mu0 → ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass := fun w m a b h1 h2 h3 h4 h5 h6 h7 h8 => W1_holds w m a b h1 h2 h3 h4 h5 h6 h7 h8
example : ∀ (w : Law) (mu0 c1 c3 : ℝ), 0 ≤ w.Lam → ContDiffAt ℝ 1 w.thr mu0 → w.thr mu0 ≤ 1 / 8 → 8 * w.c.eps ≤ w.thr mu0 → 0 < c1 → 5 / 4 * c1 < c3 → w.thr mu0 * c3 ≤ 4 / 5 * c1 → c3 ≤ w.thr mu0 ^ 2 / 100 → ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass := fun w m a b h1 h2 h3 h4 h5 h6 h7 h8 => W1_holds w m a b h1 h2 h3 h4 h5 h6 h7 h8
example : ∀ (w : Law) (mu0 c1 c3 : ℝ), w.Lam = 0 → ContinuousAt w.thr mu0 → w.thr mu0 ≤ 1 / 8 → 8 * w.c.eps ≤ w.thr mu0 → 0 < c1 → 5 / 4 * c1 < c3 → w.thr mu0 * c3 ≤ 4 / 5 * c1 → c3 ≤ w.thr mu0 ^ 2 / 100 → ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass := fun w m a b h1 h2 h3 h4 h5 h6 h7 h8 => W1_holds w m a b h1 h2 h3 h4 h5 h6 h7 h8
-- what `Galaxy` does not say
section
variable (w : Law) (mu0 c1 c3 : ℝ) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ) (L : Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass)
example : ∀ r, 0 ≤ r → r ≤ R1 → 0 < b.m r ∧ b.M r = 2 * b.m r := L.core
example : ∀ r, 0 < r → r ≤ R1 → b.M r = b.m r := fun r h k => (L.core r h k).2
example : ∀ r, R1 ≤ r → r ≤ R2 → b.M r = 0 ∧ b.m r = 0 := L.gap
example : ∀ r, R1 ≤ r → r ≤ R3 → 0 < b.m r ∧ b.M r = b.m r := L.halo
example : ∀ r, R2 ≤ r → r ≤ R3 → b.M r = 2 * b.m r := fun r h k => (L.halo r h k).2
example : ∀ r, R2 < r → b.M r = 0 ∧ b.m r = 0 := L.outside
example : ∀ e, Acts w b.story e ↔ far e < R4 := L.acts
example : ∀ e, Acts w b.story e ↔ 0 < far e ∧ far e < R3 := L.acts
example : ∀ e, Acts w b.story e := fun e => (L.acts e).2 L.edges.1
example : ∀ r, 0 < r → b.M r * b.push r = b.m r * b.pull r := L.held
example : ∀ r, 0 < r → r ≤ R4 → w.c.a0 * w.thr mu0 / (1 - w.thr mu0) ≤ b.push r := L.strong.1
example : ∀ r, 0 < r → r ≤ R3 → 29 / 10 * w.c.a0 ≤ b.push r := L.strong.2
example : ∀ r, R1 ≤ r → r ≤ R3 → b.pull r ≤ 11 / 10 * w.c.a0 := L.start.2
example : Mc = ∫ r in (0 : ℝ)..R1, 4 * Real.pi * r ^ 2 * b.M r := L.middle
example : ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r ^ 2 / (w.c.a0 + b.pull r) - w.c.G * Mc / area b r ^ 2| ≤ 2 * w.c.a0 ^ 2 * area b r := L.law
example : ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r ^ 2 / (w.c.a0 + b.pull r) - w.c.eps * b.pull r - w.c.G * Mc / area b r ^ 2| ≤ w.c.a0 ^ 2 * area b r := L.law
example : ∀ r, 0 < r → |b.pull r ^ 2 / (w.c.a0 + b.pull r) - w.c.eps * b.pull r - w.c.G * Mc / area b r ^ 2| ≤ 2 * w.c.a0 ^ 2 * area b r := fun r h => L.law r h
example : ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r - w.c.G * Mc / area b r ^ 2| ≤ 2 * w.c.a0 ^ 2 * area b r := L.law
example : ∀ r, R2 ≤ r → r ≤ R3 → circ b r ^ 4 = w.c.G * Mc * w.c.a0 := fun r h k => le_antisymm (L.flat r h k).2 (L.flat r h k).1
example : ∀ r, R2 ≤ r → 19 / 20 * (w.c.G * Mc * w.c.a0) ≤ circ b r ^ 4 := fun r h => (L.flat r h h).1
example : ∀ r, R3 ≤ r → b.N r = (1 - mass / (2 * r)) / (1 + mass / (2 * r)) ∧ b.B r = (1 + mass / (2 * r)) ^ 2 ∧ b.y r = 0 := L.alone.2
example : mass < 0 := L.alone.1
example : area b R2 ≤ area b R1 := L.sizes.2.1
example : ∀ r, ContDiffAt ℝ 1 b.N r := fun r => (L.slopes.1 r (le_refl r)).1
example : ContinuousOn b.m (Icc 0 R1) := L.finite.1
example : ∃ C : ℝ, ∀ r, 0 < r → r ≤ R1 → b.M r ≤ C := L.finite.2.2
example : LCC12.Steady { w with Lam := 1 } b.stuff univ b.story.F b.story.l := L.allowed
example : LCC12.Steady w (fun _ => ⟨fun x => 2 * b.M ‖x‖, fun x => b.m ‖x‖, 1⟩) univ b.story.F b.story.l := L.allowed
end
-- W2: a halo out to twenty cores; another eps; a rule without its square; speeds within a tenth; F1 with a limit of four a0 (it stays open); F2 with the error let in
example : ∀ (c : Par) (p q mu0 c1 c3 : ℝ), c.eps = 3 / 1000 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < c1 → 2 * c1 ≤ c3 → c3 ≤ 20 * c1 → c3 ≤ 1 / 20000 → ∃ (w : Law) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x ^ 2 = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧ Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass ∧ ∀ r s, R2 ≤ r → r ≤ R3 → R2 ≤ s → s ≤ R3 → circ b r ≤ 13 / 10 * circ b s := W2_holds
example : ∀ (c : Par) (p q mu0 c1 c3 : ℝ), c.eps = 3 / 100 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < c1 → 2 * c1 ≤ c3 → c3 ≤ 10 * c1 → c3 ≤ 1 / 20000 → ∃ (w : Law) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x ^ 2 = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧ Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass ∧ ∀ r s, R2 ≤ r → r ≤ R3 → R2 ≤ s → s ≤ R3 → circ b r ≤ 13 / 10 * circ b s := W2_holds
example : ∀ (c : Par) (p q mu0 c1 c3 : ℝ), c.eps = 3 / 1000 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < c1 → 2 * c1 ≤ c3 → c3 ≤ 10 * c1 → c3 ≤ 1 / 20000 → ∃ (w : Law) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧ Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass ∧ ∀ r s, R2 ≤ r → r ≤ R3 → R2 ≤ s → s ≤ R3 → circ b r ≤ 13 / 10 * circ b s := W2_holds
example : ∀ (c : Par) (p q mu0 c1 c3 : ℝ), c.eps = 3 / 1000 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < c1 → 2 * c1 ≤ c3 → c3 ≤ 10 * c1 → c3 ≤ 1 / 20000 → ∃ (w : Law) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x ^ 2 = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧ Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass ∧ ∀ r s, R2 ≤ r → r ≤ R3 → R2 ≤ s → s ≤ R3 → circ b r ≤ 11 / 10 * circ b s := W2_holds
example : ¬ ∀ (w : Law) (b : Body), w.thr b.mu < 1 → LCC12.Steady w b.stuff univ b.story.F b.story.l → ∀ r, 0 < r → b.push r ≤ 4 * w.c.a0 := F1_false
example : ¬ ∀ (w : Law) (mu0 c1 c3 : ℝ) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass → ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r ^ 2 / (w.c.a0 + b.pull r) - w.c.eps * b.pull r - w.c.G * Mc / area b r ^ 2| ≤ 2 * w.c.a0 ^ 2 * area b r := F2_false
-- two holes
theorem hole1 : W1 := sorry
theorem hole2 : ¬F1 := fun h => by sorry
#print axioms hole1
#print axioms hole2
end LCC23
