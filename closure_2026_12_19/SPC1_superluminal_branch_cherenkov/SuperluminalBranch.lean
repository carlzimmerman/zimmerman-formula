/-
SPC1 certificate: kinematic facts behind the superluminal-branch Cherenkov test.
Physics premises appear as explicit hypotheses; no axiom declarations.
(a) front speed^2 gamma/eta exceeds 1 iff eta < gamma (eta, gamma > 0);
(b) a particle with 0 < v_p < 1 cannot emit a mode of phase speed >= 1: cos(theta_c) = v_ph/v_p would exceed 1;
(c) omega^2 = m^2 + c^2 k^2 with c >= 1, m^2 >= 0 gives omega^2/k^2 >= 1 for every k /= 0;
(d) the heavy-mode trap: a phase speed Lambda^2/k^3 drops below any v_p > 0 for all large k.
-/
import Mathlib

namespace SPC1

theorem front_superluminal_iff (η γ : ℝ) (hη : 0 < η) (_hγ : 0 < γ) :
    1 < γ / η ↔ η < γ := by
  rw [lt_div_iff₀ hη, one_mul]

theorem no_cherenkov_superluminal (vp vph : ℝ) (h0 : 0 < vp) (h1 : vp < 1) (hph : 1 ≤ vph) :
    1 < vph / vp := by
  rw [lt_div_iff₀ h0, one_mul]
  linarith

theorem massive_dispersion_fast (m2 c k : ℝ) (hm : 0 ≤ m2) (hc : 1 ≤ c) (hk : k ≠ 0) :
    1 ≤ (m2 + c ^ 2 * k ^ 2) / k ^ 2 := by
  have hk2 : 0 < k ^ 2 := by positivity
  rw [le_div_iff₀ hk2, one_mul]
  have : 1 ≤ c ^ 2 := by nlinarith
  nlinarith

theorem heavy_mode_trap (Λ vp : ℝ) (hΛ : 0 < Λ) (hv : 0 < vp) :
    ∃ K : ℝ, ∀ k : ℝ, K < k → Λ ^ 2 / k ^ 3 < vp := by
  refine ⟨max 1 (Λ ^ 2 / vp), fun k hk => ?_⟩
  have hk1 : 1 < k := lt_of_le_of_lt (le_max_left _ _) hk
  have hk2 : Λ ^ 2 / vp < k := lt_of_le_of_lt (le_max_right _ _) hk
  have hkpos : 0 < k := by linarith
  have h2 : 1 ≤ k * k := by nlinarith
  have hk3 : k ≤ k ^ 3 := by
    calc k = k * 1 := by ring
      _ ≤ k * (k * k) := mul_le_mul_of_nonneg_left h2 hkpos.le
      _ = k ^ 3 := by ring
  have hk3pos : 0 < k ^ 3 := by positivity
  rw [div_lt_iff₀ hk3pos]
  have : Λ ^ 2 < vp * k := by rwa [div_lt_iff₀ hv, mul_comm] at hk2
  nlinarith

#print axioms front_superluminal_iff
#print axioms no_cherenkov_superluminal
#print axioms massive_dispersion_fast
#print axioms heavy_mode_trap

end SPC1
