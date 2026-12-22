import Mathlib
/-! NWT6 twin: altered statements, each must fail to compile. -/
namespace NWT6M
/-- altered: round-body equation of chi dropped -/
theorem transverse_response (Fx Fy Fz a b nu : ℝ) (ha : a ≠ 0) (hD : Fy ≠ 0)
    (hphi : Fx * a + Fz * b = nu * a) : Fx - Fz ^ 2 / Fy = nu := by
  have hb : b = -(Fz * a) / Fy := by field_simp; linarith
  rw [hb] at hphi
  have h2 : (Fx - Fz ^ 2 / Fy) * a = nu * a := by rw [← hphi]; field_simp; ring
  exact mul_right_cancel₀ ha h2
/-- altered: lam may be zero -/
theorem no_isotropic_member (T : ℝ → ℝ) (nu lam : ℝ) (h0 : T 0 = nu) (h1 : T 1 = nu + lam) (hl : lam ≤ 0) :
    ¬ ∃ c, ∀ s, T s = c := by
  rintro ⟨c, hc⟩; have := hc 0; have := hc 1; linarith
/-- altered: Saturn is met -/
theorem saturn_met (g y : ℝ) (hg : 100000 ≤ g) (h : g ^ 2 = (1 + g) * y) : 9.3603e-11 * (g - y) < (6.9e-15 : ℝ) := by
  have h1 : (0 : ℝ) < 1 + g := by linarith
  nlinarith
/-- altered: sigma = -1 of any size stays attractive -/
theorem subclass_attractive (nu lam k s : ℝ) (h0 : 0 ≤ s) (h1 : s ≤ 1) (hn : 0 < nu) (hp : 0 < nu + lam) (hk : 0 ≤ k) :
    0 < nu + lam * s - k * (s * (1 - s)) := by
  have : 0 ≤ k * (s * (1 - s)) := mul_nonneg hk (mul_nonneg h0 (by linarith))
  nlinarith [mul_nonneg h0 hp.le]
end NWT6M
