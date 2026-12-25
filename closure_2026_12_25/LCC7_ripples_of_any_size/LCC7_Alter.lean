import LCC7_Statement
/-! The five altered statements. Each differs from a true one by one thing, and each is proved false in LCC7_False. -/
open MeasureTheory Set Filter Topology
namespace LCC7
open LCC1

/-- a ripple that lasts for ever after t0 with bounded slopes -/
structure Lasts (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L Q S t0 : ℝ) : Prop where
  opened : IsOpen J
  ripple : Ripple b J F
  obeys : Obeys c lam b J F
  ring : Ring L J F
  after : Ici t0 ⊆ J
  within : Within b F Q S (Ici t0)

/-- the true one, S5 for all later time -/
def F0 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L Q S t0 : ℝ), 0 < lam → Lasts c lam b J F L Q S t0 → 0 < lift L F t0 → False
/-- also for lam = 0 -/
def F1 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L Q S t0 : ℝ), 0 ≤ lam → Lasts c lam b J F L Q S t0 → 0 < lift L F t0 → False
/-- without the quantity above zero -/
def F2 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L Q S t0 : ℝ), 0 < lam → Lasts c lam b J F L Q S t0 → False
/-- S7 (c) for lam of either sign -/
def F3 : Prop := ∀ (n : ℕ) [NeZero n] (p : ℝ → ℝ) (K Q h : ℝ), Rule p → K ≠ 0 → 0 < Q → 0 < h → ∀ (x th : ℝ → Fin n → ℝ) (t0 t1 : ℝ), Cells p K Q h (Icc t0 t1) x th →
  t0 < t1 → x t1 = x t0 → th t1 = th t0 → ∀ t ∈ Icc t0 t1, ∀ i, x t i = x t0 0 ∧ th t i = th t0 0
/-- S7 (c) if only the slopes return -/
def F4 : Prop := ∀ (n : ℕ) [NeZero n] (p : ℝ → ℝ) (K Q h : ℝ), Rule p → 0 < K → 0 < Q → 0 < h → ∀ (x th : ℝ → Fin n → ℝ) (t0 t1 : ℝ), Cells p K Q h (Icc t0 t1) x th →
  t0 < t1 → x t1 = x t0 → ∀ t ∈ Icc t0 t1, ∀ i, x t i = x t0 0 ∧ th t i = th t0 0
/-- no start of cells lasts but rest -/
def F5 : Prop := ∀ (n : ℕ) [NeZero n] (p : ℝ → ℝ) (K Q h : ℝ), Rule p → 0 < K → 0 < Q → 0 < h → ∀ (x th : ℝ → Fin n → ℝ), Cells p K Q h (Ici 0) x th →
  ∀ i, x 0 i = x 0 0 ∧ th 0 i = th 0 0

end LCC7
