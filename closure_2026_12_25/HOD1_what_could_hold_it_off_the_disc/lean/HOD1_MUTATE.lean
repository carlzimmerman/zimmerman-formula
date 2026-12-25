import Mathlib

/-! HOD1's false twins: every statement below is changed and must be refused. -/

namespace HOD1M

theorem factor_is_fixed (F M : ℝ → ℝ) (hF : ∀ b, 0 < b → 0 < F b) (h : ∀ b, 0 < b → M (F b) * F b = b) (b : ℝ) (hb : 0 < b) : M (F b) = F b / b := by
  have := hF b hb
  rw [eq_div_iff hb.ne']; exact h b hb

theorem layer_size (F M : ℝ → ℝ) (hF : ∀ b, 0 < b → 0 < F b) (h : ∀ b, 0 < b → M (F b) * F b = b) (b bn gn : ℝ) (hb : 0 < b) (hn : 0 < bn)
    (e : M (F b) * gn = bn) : (gn - bn) / bn = (F b - b) / F b := by
  have k : 0 < F b := hF b hb
  have : gn = bn * F b / b := by have := h b hb; field_simp; nlinarith
  rw [this]; field_simp

theorem layer_is_there (F M : ℝ → ℝ) (hF : ∀ b, 0 < b → 0 < F b) (h : ∀ b, 0 < b → M (F b) * F b = b) (b bn gn : ℝ) (hb : 0 < b) (hn : 0 < bn)
    (e : M (F b) * gn = bn) : 0 < gn - bn := by
  have := hF b hb; have := h b hb; nlinarith

end HOD1M
