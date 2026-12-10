import FPC1_A13

/-!
FPC1 addendum A13, MUTATE twin I-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the temp directory by `build_a13.sh`).
Planted error: a quantity with zero derivative (rho_L of I3) is constant on the open set I = (-3, -2) ∪ (-1, 1),
which contains 0 but is NOT connected, used without a connectedness field. The claim is false (f = 1 on (-3, -2),
f = 0 elsewhere has zero derivative on I and f(-5/2) != f(0)); the "proof" asserts that I is preconnected.
-/

open Set

namespace FPC1A13

theorem rhoL_const_disconnected_M2 (f f' : ℝ → ℝ)
    (hd : ∀ t ∈ Ioo (-3 : ℝ) (-2) ∪ Ioo (-1) 1, HasDerivAt f (f' t) t)
    (h0 : ∀ t ∈ Ioo (-3 : ℝ) (-2) ∪ Ioo (-1) 1, f' t = 0) : f (-5 / 2) = f 0 := by
  -- the planted claim: the two pieces form a preconnected set
  have hconn : IsPreconnected (Ioo (-3 : ℝ) (-2) ∪ Ioo (-1) 1) := by
    rw [isPreconnected_iff_ordConnected]
    refine ⟨fun x hx y hy z hz => ?_⟩
    simp only [mem_union, mem_Ioo, mem_Icc] at hx hy hz ⊢
    rcases hx with hx | hx <;> rcases hy with hy | hy <;>
      first
        | (left; constructor <;> linarith)
        | (right; constructor <;> linarith)
  exact const_on (isOpen_Ioo.union isOpen_Ioo) hconn hd h0 (by norm_num) (by norm_num)

end FPC1A13
