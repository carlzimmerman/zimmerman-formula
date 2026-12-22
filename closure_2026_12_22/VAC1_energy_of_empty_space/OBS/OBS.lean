import Mathlib

/-! VAC1 OBS. Two statements that do not depend on any halo model.
1. With one a0 everywhere, a region has a larger kappa exactly when it has a smaller vacuum density; a0 cancels.
   So the chance of a kappa above the measured one is the chance of a vacuum density below the measured one.
2. The Newtonian pull of a disc, in units of a0, times kappa, is a pure number times (halo speed)/c. -/

namespace OBS

/-- a0 = kappa c sqrt(G rho), written squared -/
def Law (a0 k c G rho : ℝ) : Prop := a0 ^ 2 = k ^ 2 * c ^ 2 * (G * rho)

theorem rank {a0 k k0 c G r r0 : ℝ} (hc : 0 < c) (hG : 0 < G) (hr : 0 < r) (hr0 : 0 < r0)
    (hk : 0 < k) (hk0 : 0 < k0) (h : Law a0 k c G r) (h0 : Law a0 k0 c G r0) :
    k0 ≤ k ↔ r ≤ r0 := by
  unfold Law at h h0
  have hcg : 0 < c ^ 2 * G := by positivity
  have e : k ^ 2 * r = k0 ^ 2 * r0 := by
    apply mul_left_cancel₀ hcg.ne'
    linarith
  constructor
  · intro hle
    by_contra hlt
    push_neg at hlt
    have h1 : k0 ^ 2 ≤ k ^ 2 := by gcongr
    have h2 : k0 ^ 2 * r0 < k0 ^ 2 * r := by gcongr
    have h3 : k0 ^ 2 * r ≤ k ^ 2 * r := by gcongr
    linarith
  · intro hle
    by_contra hlt
    push_neg at hlt
    have h1 : k ^ 2 < k0 ^ 2 := by gcongr
    have h2 : k ^ 2 * r < k0 ^ 2 * r := by gcongr
    have h3 : k0 ^ 2 * r ≤ k0 ^ 2 * r0 := by gcongr
    linarith

/-- b = q V^2/R, R = V/(H s), H = e HL, HL^2 = (8 pi/3) G rho -/
theorem disc {a0 k c G rho q V R H s e HL b : ℝ} (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho)
    (hV : 0 < V) (hH : 0 < H) (hs : 0 < s)
    (h : Law a0 k c G rho) (hb : b = q * V ^ 2 / R) (hR : R = V / (H * s)) (hHe : H = e * HL)
    (hHL : HL ^ 2 = 8 * Real.pi / 3 * (G * rho)) :
    b ^ 2 * (k ^ 2 * c ^ 2) = a0 ^ 2 * (q * s * e) ^ 2 * (8 * Real.pi / 3) * V ^ 2 := by
  have hb' : b = q * V * (H * s) := by
    rw [hb, hR]; field_simp
  unfold Law at h
  rw [hb', h, hHe]
  have : (q * V * (e * HL * s)) ^ 2 = (q * V * e * s) ^ 2 * HL ^ 2 := by ring
  rw [this, hHL]; ring

/-- altered copy 1: the order reversed is false -/
theorem rank_reversed_false : ¬ ∀ a0 k k0 c G r r0 : ℝ, 0 < c → 0 < G → 0 < r → 0 < r0 → 0 < k → 0 < k0 →
    Law a0 k c G r → Law a0 k0 c G r0 → (k0 ≤ k ↔ r0 ≤ r) := by
  intro H
  have := (H 2 2 1 1 1 1 4 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by unfold Law; norm_num) (by unfold Law; norm_num)).1 (by norm_num)
  norm_num at this

/-- altered copy 2: the law does not fix kappa; every positive kappa occurs for the same a0 -/
theorem every_kappa (a0 c G k : ℝ) (ha : 0 < a0) (hc : 0 < c) (hG : 0 < G) (hk : 0 < k) :
    ∃ rho : ℝ, 0 < rho ∧ Law a0 k c G rho := by
  refine ⟨a0 ^ 2 / (k ^ 2 * c ^ 2 * G), by positivity, ?_⟩
  unfold Law; field_simp

end OBS
#print axioms OBS.rank
#print axioms OBS.disc
#print axioms OBS.rank_reversed_false
#print axioms OBS.every_kappa
