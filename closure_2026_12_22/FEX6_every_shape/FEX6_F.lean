import FEX6_Statement

/-! FEX6 part F: one field for every body from its parts, and the flat curve from Newton's flux far away. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
open Astra63.Gap (Space)
namespace FEX6
open FEX2 (Isolated)

/-- target 2 from existence and smoothness; uniqueness is FEX2's, which never asked for a continuous density -/
theorem oneFieldEveryBody (K : SOB1.Coef) (hB : BodyField K) (hE : Edges K) : OneFieldEveryBody K := by
  intro f hf h0
  obtain ⟨g0, hg0⟩ := hB f hf h0
  obtain ⟨u, hu⟩ := hg0.1
  obtain ⟨φ, p1, -, p3⟩ := hE f u g0 hf hu hg0.2.1
  have hi : Isolated K f (fun x => gradient (𝕜 := ℝ) φ x) := FEX4.C.isolated_congr hg0 p3
  have hc : Continuous fun x => gradient (𝕜 := ℝ) φ x := FEX4.C.grad_continuous p1
  have hu' : ∀ g', Isolated K f g' → g' =ᵐ[volume] fun x => gradient (𝕜 := ℝ) φ x := fun g' h' =>
    FEX2.C.unique (FEX2.U.uniqueCore FEX2.P.modularPoincare FEX2.M.smoothApprox) h' hi
  exact ⟨_, hi, hc, ⟨φ, p1, fun x => rfl⟩, hu', fun g' h' c' => FEX4.C.eq_of_continuous hc c' (hu' g' h')⟩

namespace F
/-- the map w -> |w| w cannot bring two vectors much closer together -/
lemma sq_map (a b : Space) : ‖a - b‖ ^ 2 ≤ 2 * ‖‖a‖ • a - ‖b‖ • b‖ := by
  rcases eq_or_ne a b with rfl | hab
  · simp
  have hp : 0 < ‖a - b‖ := norm_pos_iff.2 (sub_ne_zero.2 hab)
  have h1 := real_inner_le_norm (‖a‖ • a - ‖b‖ • b) (a - b)
  have h2 : inner ℝ (‖a‖ • a - ‖b‖ • b) (a - b) = ‖a‖ ^ 3 + ‖b‖ ^ 3 - (‖a‖ + ‖b‖) * inner ℝ a b := by
    simp only [inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_self_eq_norm_sq, real_inner_comm a b]; ring
  have h3 : ‖a - b‖ ^ 2 = ‖a‖ ^ 2 - 2 * inner ℝ a b + ‖b‖ ^ 2 := norm_sub_sq_real a b
  have h4 := norm_sub_le a b
  have na := norm_nonneg a
  have nb := norm_nonneg b
  have h5 : ‖a - b‖ * ‖a - b‖ ^ 2 ≤ 2 * (‖‖a‖ • a - ‖b‖ • b‖ * ‖a - b‖) := by
    have h6 : ‖a - b‖ * ‖a - b‖ ^ 2 ≤ (‖a‖ + ‖b‖) * ‖a - b‖ ^ 2 := mul_le_mul_of_nonneg_right h4 (sq_nonneg _)
    have h7 : (‖a‖ + ‖b‖) * ‖a - b‖ ^ 2 ≤ 2 * inner ℝ (‖a‖ • a - ‖b‖ • b) (a - b) := by
      rw [h2, h3]; nlinarith [mul_nonneg (add_nonneg na nb) (sq_nonneg (‖a‖ - ‖b‖))]
    linarith
  nlinarith
end F

/-- target 3 from Newton's flux far away -/
theorem flatFarAway (K : SOB1.Coef) (hN : FluxFar K) : FlatFarAway K := by
  intro f g hf h0 hi hc
  have ha := K.a0_pos
  have hcp := K.c_pos
  have hpi := Real.pi_pos
  have hM : 0 ≤ ∫ y, f y := integral_nonneg h0
  have hd : 0 < d K := by unfold d; positivity
  set M := ∫ y, f y
  set k := flat K M with hk
  have k0 : 0 ≤ k := Real.sqrt_nonneg _
  have k2 : k ^ 2 = K.a0 / d K * (M / (4 * Real.pi)) := by
    rw [hk, flat, Real.sq_sqrt (by positivity)]; field_simp
  have h1 := hN f g hf h0 hi hc
  set n : Space → Space := fun x => ‖x‖⁻¹ • x with hn
  set W : Space → ℝ := fun x => ‖x‖ * ‖g x‖ with hW
  have hWn : ∀ x, ‖‖x‖ • g x‖ = W x := fun x => by rw [norm_smul, norm_norm]
  have h2 := tendsto_zero_iff_norm_tendsto_zero.1 h1
  set B := (M / (4 * Real.pi) + 1) / d K + K.a0 with hB
  have B0 : 0 < B := by positivity
  have far : ∀ᶠ x : Space in cocompact Space, 1 ≤ ‖x‖ := (tendsto_norm_cocompact_atTop (E := Space)).eventually_ge_atTop 1
  -- r |g| stays bounded
  have bd : ∀ᶠ x : Space in cocompact Space, W x ≤ B := by
    filter_upwards [far, h2.eventually_lt_const one_pos] with x hx h3
    have r0 : 0 < ‖x‖ := by linarith
    have hnx : ‖n x‖ = 1 := by simp only [hn, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ r0.ne']
    have h4 : ‖‖x‖ ^ 2 • K.Df (g x)‖ ≤ M / (4 * Real.pi) + 1 := by
      have h5 := norm_le_norm_add_norm_sub' (‖x‖ ^ 2 • K.Df (g x)) ((M / (4 * Real.pi)) • n x)
      have h6 : ‖(M / (4 * Real.pi)) • n x‖ = M / (4 * Real.pi) := by rw [norm_smul, hnx, mul_one, Real.norm_of_nonneg (by positivity)]
      rw [h6] at h5
      linarith
    have t0 := norm_nonneg (g x)
    have h7 : ‖‖x‖ ^ 2 • K.Df (g x)‖ = d K * W x ^ 2 / (K.a0 + ‖g x‖) := by
      rw [FEX1.A23.Df_eq, norm_smul, norm_smul, Real.norm_of_nonneg (by positivity), Real.norm_of_nonneg (by positivity)]
      simp only [hW, d]; ring
    rw [h7, div_le_iff₀ (by positivity)] at h4
    have h8 : ‖g x‖ ≤ W x := le_mul_of_one_le_left t0 hx
    by_contra h9
    push Not at h9
    have h10 : (M / (4 * Real.pi) + 1) = (B - K.a0) * d K := by rw [hB]; field_simp; ring
    rw [h10] at h4
    have b1 : 0 < B - K.a0 := by rw [hB]; simp only [add_sub_cancel_right]; positivity
    have h11 : W x ^ 2 ≤ (B - K.a0) * (K.a0 + W x) := by
      have : (B - K.a0) * d K * (K.a0 + ‖g x‖) ≤ d K * ((B - K.a0) * (K.a0 + W x)) := by
        rw [mul_comm (B - K.a0), mul_assoc]
        exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (by linarith) b1.le) hd.le
      exact le_of_mul_le_mul_left (h4.trans this) hd
    nlinarith
  -- |w| w tends to k^2 n, with w = r g
  have key : Tendsto (fun x : Space => ‖‖‖x‖ • g x‖ • (‖x‖ • g x) - ‖k • n x‖ • (k • n x)‖) (cocompact Space) (𝓝 0) := by
    have z1 : Tendsto (fun x : Space => K.a0 / d K * ‖‖x‖ ^ 2 • K.Df (g x) - (M / (4 * Real.pi)) • n x‖ + B ^ 3 / K.a0 * ‖x‖⁻¹) (cocompact Space) (𝓝 0) := by
      have := (h2.const_mul (K.a0 / d K)).add ((tendsto_norm_cocompact_atTop (E := Space)).inv_tendsto_atTop.const_mul (B ^ 3 / K.a0))
      simpa using this
    refine squeeze_zero' (Eventually.of_forall fun x => norm_nonneg _) ?_ z1
    filter_upwards [far, bd] with x hx hb
    have r0 : 0 < ‖x‖ := by linarith
    have t0 := norm_nonneg (g x)
    have hnx : ‖n x‖ = 1 := by simp only [hn, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ r0.ne']
    have W0 : 0 ≤ W x := by simp only [hW]; positivity
    have e1 : ‖k • n x‖ • (k • n x) = (K.a0 / d K) • ((M / (4 * Real.pi)) • n x) := by
      have nk : ‖k • n x‖ = k := by rw [norm_smul, hnx, mul_one, Real.norm_of_nonneg k0]
      rw [nk, smul_smul k k, smul_smul (K.a0 / d K), ← pow_two, k2]
    have e2 : W x • (‖x‖ • g x) = (K.a0 / d K) • (‖x‖ ^ 2 • K.Df (g x)) + (‖x‖ ^ 2 * ‖g x‖ * (‖g x‖ / (K.a0 + ‖g x‖))) • g x := by
      rw [FEX1.A23.Df_eq]
      simp only [smul_smul, ← add_smul, hW]
      congr 1
      have : K.a0 + ‖g x‖ ≠ 0 := by positivity
      have hd' : d K ≠ 0 := hd.ne'
      unfold d at hd' ⊢
      field_simp
    rw [hWn, e1, e2, add_sub_right_comm, ← smul_sub]
    refine (norm_add_le _ _).trans (add_le_add (le_of_eq ?_) ?_)
    · rw [norm_smul, Real.norm_of_nonneg (by positivity)]
    · rw [norm_smul, Real.norm_of_nonneg (by positivity)]
      have h3 : ‖g x‖ / (K.a0 + ‖g x‖) ≤ ‖g x‖ / K.a0 := div_le_div_of_nonneg_left t0 ha (by linarith)
      calc ‖x‖ ^ 2 * ‖g x‖ * (‖g x‖ / (K.a0 + ‖g x‖)) * ‖g x‖ ≤ ‖x‖ ^ 2 * ‖g x‖ * (‖g x‖ / K.a0) * ‖g x‖ := by gcongr
        _ = W x ^ 3 / K.a0 * ‖x‖⁻¹ := by simp only [hW]; field_simp
        _ ≤ B ^ 3 / K.a0 * ‖x‖⁻¹ := by gcongr
  -- and the map w -> |w| w can be undone
  rw [tendsto_zero_iff_norm_tendsto_zero]
  have z2 : Tendsto (fun x : Space => √(2 * ‖‖‖x‖ • g x‖ • (‖x‖ • g x) - ‖k • n x‖ • (k • n x)‖)) (cocompact Space) (𝓝 0) := by
    have := (key.const_mul 2).sqrt
    simpa using this
  refine squeeze_zero (fun x => norm_nonneg _) (fun x => ?_) z2
  exact Real.le_sqrt_of_sq_le (F.sq_map _ _)
end FEX6
#print axioms FEX6.oneFieldEveryBody
#print axioms FEX6.flatFarAway
