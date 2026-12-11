import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Order.Monotone.Basic
import Mathlib.Tactic

/-! STV1 MUTATE twin: planted false claims; this file must FAIL to compile.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
M1: L3 reversed (a soft site slower than a stiff site is claimed to admit mu0).
M2: L2 at p = 1 (S'(0) = 0 claimed; the true value is -1). -/

namespace STV1M

noncomputable def S (p : ℕ) (x : ℝ) : ℝ := 1 / (1 + x ^ p)

theorem M1_reversed (S : ℝ → ℝ) (hS : AntitoneOn S (Set.Ici 0)) (dsoft dstiff : ℝ) (hds : 0 ≤ dsoft)
    (hle : dsoft ≤ dstiff) : ∃ mu0 : ℝ, 0 < mu0 ∧ mu0 * S dsoft ≤ 1 ∧ 17.02 ≤ mu0 * S dstiff := by
  refine ⟨1, by norm_num, ?_, ?_⟩ <;> nlinarith [hS (Set.mem_Ici.mpr hds) (Set.mem_Ici.mpr (le_trans hds hle)) hle]

theorem M2_p_one : HasDerivAt (S 1) 0 0 := by
  have h1 : HasDerivAt (fun x : ℝ => 1 + x ^ 1) ((1 : ℕ) * (0 : ℝ) ^ (1 - 1)) 0 :=
    (hasDerivAt_pow 1 (0 : ℝ)).const_add 1
  have h2 := h1.inv (by norm_num)
  have hS : S 1 = fun x : ℝ => (1 + x ^ 1)⁻¹ := by funext x; simp [S]
  rw [hS]; exact h2.congr_deriv (by norm_num)

end STV1M
