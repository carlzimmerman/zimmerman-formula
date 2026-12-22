/-
HSX2 MUTATE twin: every statement of HSX2.lean altered by one premise or one sign. Each must fail to build.
Build: cd fable_independent_2026/lean_2026 && lake env lean
  ../../closure_2026_12_21/HSX_healthy_screen_model_a/HSX2_other_stabiliser/HSX2_MUTATE.lean
-/
import Mathlib

namespace HSX2M

noncomputable def alphaOf (W : ℝ) : ℝ := 2 * W / (1 + W)

/-- altered: the static response claimed to be the unscreened 1 + 2W -/
theorem static_is_law {W : ℝ} (hW : 0 < W) : 2 / (2 - alphaOf W) = 1 + 2 * W := by
  unfold alphaOf
  have h1 : (1 + W) ≠ 0 := by positivity
  have h2 : (2 - 2 * W / (1 + W)) = 2 / (1 + W) := by field_simp; ring
  rw [h2]; field_simp

/-- altered: the rate claimed to fall as the screen closes (factor W instead of 1/W) -/
theorem rate_identity {Pi W : ℝ} (hW : 0 < W) : Pi / alphaOf W = Pi * (1 + W) * W / 2 := by
  unfold alphaOf
  have : (1 + W) ≠ 0 := by positivity
  field_simp

/-- altered: order reversed -/
theorem rate_antitone {Pi W1 W2 : ℝ} (hP : 0 < Pi) (h1 : 0 < W1) (h12 : W1 < W2) :
    Pi * (1 + W1) / (2 * W1) ≤ Pi * (1 + W2) / (2 * W2) := by
  have h2 : 0 < W2 := lt_trans h1 h12
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_pos hP h1, mul_pos hP h2]

/-- altered: threshold dropped (any lambda claimed to cure) -/
theorem lambda_cure_stable {Pi K2 lam : ℝ} (hP : 0 < Pi) (hK : 0 < K2) (hl : 0 < lam) :
    0 < Pi * K2 * lam / (2 * K2 * lam - 3 * Pi * lam - 2 * Pi) := by
  apply div_pos (by positivity); nlinarith

/-- altered: sign of the conclusion flipped -/
theorem lambda_below_threshold {Pi K2 lam : ℝ} (hP : 0 < Pi) (hK : 0 < K2) (hl : 0 < lam) (h : 2 * K2 * lam < Pi * (2 + 3 * lam)) :
    0 < Pi * K2 * lam / (2 * K2 * lam - 3 * Pi * lam - 2 * Pi) := by
  apply div_pos (by positivity); nlinarith

/-- altered: sigma < 0 claimed to reach the pole -/
theorem sa1_pole {aF sigma : ℝ} (hs : sigma < 0) (ha : aF < 2) : ∃ x : ℝ, 0 < x ∧ aF + 2 * sigma * x = 2 :=
  ⟨(2 - aF) / (2 * sigma), by positivity, by field_simp; ring⟩

/-- altered: sigma > 0 claimed to give a ghost -/
theorem sa1_ghost {aF sigma : ℝ} (hs : 0 < sigma) (ha : 0 ≤ aF) : ∃ x : ℝ, 0 < x ∧ aF + 2 * sigma * x < 0 := by
  refine ⟨(aF + 1) / (-2 * sigma), by apply div_pos <;> linarith, ?_⟩
  have hne : sigma ≠ 0 := by linarith
  have : 2 * sigma * ((aF + 1) / (-2 * sigma)) = -(aF + 1) := by field_simp
  linarith

/-- altered: G9 line read as 1e-1 -/
theorem sa_g9 : (10000 : ℝ) < (2 * 0.308 / 1.308) / (1e-1 / 4) := by norm_num

/-- altered: hypothesis reversed (FRW allows more than B2 needs at k0) -/
theorem sb1_no_function {need allow : ℕ → ℝ} {k0 : ℕ} (h : need k0 < allow k0) :
    ¬ ∃ lam : ℕ → ℝ, ∀ k, need k ≤ lam k ∧ lam k ≤ allow k := by
  rintro ⟨lam, hl⟩
  have := hl k0
  linarith [this.1, this.2]

/-- altered: the inequality required only at one k, yet claimed at every k -/
theorem sb1_pointwise_exists {need allow : ℕ → ℝ} (h : need 0 ≤ allow 0) :
    ∃ lam : ℕ → ℝ, ∀ k, need k ≤ lam k ∧ lam k ≤ allow k :=
  ⟨need, fun k => ⟨le_refl _, h⟩⟩

/-- altered: r below 1/W -/
theorem moving_lambda_zero {W r : ℝ} (hW : 0 < W) (hr : 0 < r) (hr2 : r < 1 / W) : (1 + W) / (1 - W * r) < 0 := by
  have : W * r < 1 := by rwa [lt_div_iff₀ hW, mul_comm] at hr2
  apply div_neg_of_pos_of_neg (by linarith); linarith

/-- altered: G4 line read as 7e-15 -/
theorem beta_short : (2 * 7e-15 : ℝ) < 3.21e-15 := by norm_num

/-- altered: lambda at 10 per Mpc read as 8.1e-4 -/
theorem sb3_moving : (9.2e-4 : ℝ) ≤ 8.1e-4 ∧ (8.1e-3 : ℝ) ≤ 8.1e-4 := by norm_num

end HSX2M
