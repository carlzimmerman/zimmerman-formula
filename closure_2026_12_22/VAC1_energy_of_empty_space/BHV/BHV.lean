import Mathlib
/-! # BHV: what the black-hole picture says about kappa (nothing: kappa is NOT derived here)
1. `never_higher_before`: a vacuum fed at a rate >= 0, and with it `a0 = kappa c sqrt (G rho)`, was never higher in the past.
2. `ratio_blind`: the past of a0 in units of today's is the same for every kappa.
3. `neighbour`: if a0 is the pull of one hole on the next, `rho = M/d^3`, then `kappa^2 = G M/(d c^2)`.
4. `trade`: holes growing as `a^k` that also keep a medium of pressure P up: `kappa^2 = 4 pi (1 - k/3)/s`. kappa is traded for k.
5. `half_k`: one half is `k = 3 - 3 s/(16 pi)`; `half_k_number` for s = 14/3.
Premises: energy balance, MGE1's `kappa^2 = 4 pi P/rho` (c = 1), the dark total has `w = -k/3`. Names ending in `_altered` are altered copies, proved false. -/
open Real
namespace BHV

theorem never_higher_before {r S : ℝ → ℝ} (h : ∀ t, HasDerivAt r (S t) t) (hS : ∀ t, 0 ≤ S t) {k G : ℝ} (hk : 0 ≤ k) (hG : 0 ≤ G)
    {t u : ℝ} (htu : t ≤ u) : k * sqrt (G * r t) ≤ k * sqrt (G * r u) := by
  have m : Monotone r := monotone_of_deriv_nonneg (fun x => (h x).differentiableAt) (fun x => by rw [(h x).deriv]; exact hS x)
  exact mul_le_mul_of_nonneg_left (sqrt_le_sqrt (mul_le_mul_of_nonneg_left (m htu) hG)) hk

theorem never_higher_altered : ¬ ∀ r : ℝ → ℝ, Monotone r → ∀ t u : ℝ, t ≤ u → r u ≤ r t := by
  intro h; have := h id monotone_id 0 1 (by norm_num); norm_num at this

theorem ratio_blind {k x y : ℝ} (hk : k ≠ 0) : k * x / (k * y) = x / y := mul_div_mul_left x y hk

theorem neighbour {k c G M d : ℝ} (hc : 0 < c) (hG : 0 < G) (hM : 0 < M) (hd : 0 < d)
    (h : G * M / d ^ 2 = k * c * sqrt (G * (M / d ^ 3))) : k ^ 2 = G * M / (d * c ^ 2) := by
  have q := congrArg (· ^ 2) h
  simp only [mul_pow] at q
  rw [sq_sqrt (by positivity)] at q
  field_simp at q ⊢
  nlinarith [q]

theorem neighbour_altered : ¬ ∀ k c G M d : ℝ, 0 < c → 0 < G → 0 < M → 0 < d →
    G * M / d ^ 2 = k * c * sqrt (G * (M / d ^ 3)) → k ^ 2 = 2 * G * M / (d * c ^ 2) := by
  intro h; have := h 1 1 1 1 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

theorem trade {q k s P r w : ℝ} (hs : s ≠ 0) (h1 : q ^ 2 = 4 * π * (P / r)) (h2 : 1 + w = s * (P / r)) (h3 : w = -k / 3) :
    q ^ 2 = 4 * π * (1 - k / 3) / s := by
  have : P / r = (1 - k / 3) / s := by rw [eq_div_iff hs]; linarith
  rw [h1, this]; ring

theorem trade_altered : ¬ ∀ q k s P r w : ℝ, s ≠ 0 → q ^ 2 = 4 * π * (P / r) → 1 + w = s * (P / r) → w = -k / 3 →
    q ^ 2 = 4 * π * (1 - k / 3) := by
  intro h
  have := h (sqrt (4 * π)) (-3) 2 1 1 1 (by norm_num) (by rw [sq_sqrt (by positivity)]; ring) (by norm_num) (by norm_num)
  rw [sq_sqrt (by positivity)] at this; nlinarith [pi_pos]

theorem half_k {k s : ℝ} (hs : s ≠ 0) : (1 / 2 : ℝ) ^ 2 = 4 * π * (1 - k / 3) / s ↔ k = 3 - 3 * s / (16 * π) := by
  have := pi_pos.ne'
  constructor
  · intro h; field_simp at h ⊢; linarith
  · intro h; rw [h]; field_simp; ring

theorem half_k_number : 2.721 < 3 - 3 * (14 / 3) / (16 * π) ∧ 3 - 3 * (14 / 3) / (16 * π) < 2.722 := by
  have a := pi_gt_d4; have b := pi_lt_d4; have p := pi_pos
  constructor
  · have : 3 * (14 / 3) / (16 * π) < 0.279 := by rw [div_lt_iff₀ (by positivity)]; linarith
    linarith
  · have : 0.278 < 3 * (14 / 3) / (16 * π) := by rw [lt_div_iff₀ (by positivity)]; linarith
    linarith

theorem half_k_altered : ¬ (3 - 3 * (14 / 3) / (16 * π) = 3) := by have := pi_pos; intro h; have : 3 * (14 / 3) / (16 * π) > 0 := by positivity
                                                                   linarith
end BHV
#print axioms BHV.never_higher_before
#print axioms BHV.never_higher_altered
#print axioms BHV.ratio_blind
#print axioms BHV.neighbour
#print axioms BHV.neighbour_altered
#print axioms BHV.trade
#print axioms BHV.trade_altered
#print axioms BHV.half_k
#print axioms BHV.half_k_number
#print axioms BHV.half_k_altered
