/-
HSX2: stabilisers other than a constant lambda K^2 for model A. Exact statements behind the words.
Premises, visible as definitions or hypotheses: the per-mode model L = A z'^2 + (a/2) pi'^2 + 2 K2 pi' z + K2 z^2 - (b/2) pi^2
(SHO30's reduced action plus the clock's charge tilt, hsx2.py section 1), its static response G_eff/G = 2/(2 - alpha), the
charges of SFR1's B2, the G4 / G9 lines and the numbers printed by hsx2.py. Lean certifies that conclusions follow, not the
premises. Build: cd fable_independent_2026/lean_2026 && lake env lean
  ../../closure_2026_12_21/HSX_healthy_screen_model_a/HSX2_other_stabiliser/HSX2.lean
-/
import Mathlib

namespace HSX2

/-- the law's acceleration coefficient for a static extra pull W -/
noncomputable def alphaOf (W : ℝ) : ℝ := 2 * W / (1 + W)

/-- static response of the model: 2/(2 - alpha) is 1 + W -/
theorem static_is_law {W : ℝ} (hW : 0 < W) : 2 / (2 - alphaOf W) = 1 + W := by
  unfold alphaOf
  have h1 : (1 + W) ≠ 0 := by positivity
  have h2 : (2 - 2 * W / (1 + W)) = 2 / (1 + W) := by field_simp; ring
  rw [h2]; field_simp

/-- lambda = beta = 0: the squared growth rate |Pi|/alpha equals |Pi|(1 + W)/(2 W). A screen (small W) means a large rate -/
theorem rate_identity {Pi W : ℝ} (hW : 0 < W) : Pi / alphaOf W = Pi * (1 + W) / (2 * W) := by
  unfold alphaOf
  have : (1 + W) ≠ 0 := by positivity
  field_simp

/-- ... and it falls as W grows: a smaller static extra pull can only raise the rate -/
theorem rate_antitone {Pi W1 W2 : ℝ} (hP : 0 < Pi) (h1 : 0 < W1) (h12 : W1 ≤ W2) :
    Pi * (1 + W2) / (2 * W2) ≤ Pi * (1 + W1) / (2 * W1) := by
  have h2 : 0 < W2 := lt_of_lt_of_le h1 h12
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_pos hP h1, mul_pos hP h2]

/-- constant lambda with the filter fully on: the short-wave root Pi K2 lam/(2 K2 lam - 3 Pi lam - 2 Pi) is positive (stable)
once the cure threshold 2 K2 lam > Pi (2 + 3 lam) is passed -/
theorem lambda_cure_stable {Pi K2 lam : ℝ} (hP : 0 < Pi) (hK : 0 < K2) (hl : 0 < lam) (h : Pi * (2 + 3 * lam) < 2 * K2 * lam) :
    0 < Pi * K2 * lam / (2 * K2 * lam - 3 * Pi * lam - 2 * Pi) := by
  apply div_pos (by positivity); nlinarith

/-- below the threshold the same root is negative: the other root carries SFR1's unbounded growth -/
theorem lambda_below_threshold {Pi K2 lam : ℝ} (hP : 0 < Pi) (hK : 0 < K2) (hl : 0 < lam) (h : 2 * K2 * lam < Pi * (2 + 3 * lam)) :
    Pi * K2 * lam / (2 * K2 * lam - 3 * Pi * lam - 2 * Pi) < 0 := by
  apply div_neg_of_pos_of_neg (by positivity); nlinarith

/-- S-a1 with sigma > 0: alpha(k) = aF + 2 sigma x reaches 2 (pole of the static response) -/
theorem sa1_pole {aF sigma : ℝ} (hs : 0 < sigma) (ha : aF < 2) : ∃ x : ℝ, 0 < x ∧ aF + 2 * sigma * x = 2 :=
  ⟨(2 - aF) / (2 * sigma), by positivity, by field_simp; ring⟩

/-- S-a1 with sigma < 0: the acceleration coefficient turns negative (ghost) -/
theorem sa1_ghost {aF sigma : ℝ} (hs : sigma < 0) (ha : 0 ≤ aF) : ∃ x : ℝ, 0 < x ∧ aF + 2 * sigma * x < 0 := by
  refine ⟨(aF + 1) / (-2 * sigma), by apply div_pos <;> linarith, ?_⟩
  have hne : sigma ≠ 0 := by linarith
  have : 2 * sigma * ((aF + 1) / (-2 * sigma)) = -(aF + 1) := by field_simp
  linarith

/-- S-a against G9: alpha at Solar-System k is at most 2.5e-5 (alpha1 = -4 alpha, line 1e-4); the B2 class needs alpha_unf.
Rate ratio squared alpha_unf / alpha_max exceeds 1e4 for the smallest alpha_unf of the four cases (canonical Sun, w 0.308) -/
theorem sa_g9 : (10000 : ℝ) < (2 * 0.308 / 1.308) / (1e-4 / 4) := by norm_num

/-- S-b1, pointwise in k: if what B2 needs exceeds what FRW allows at one k, no lambda(k) meets both -/
theorem sb1_no_function {need allow : ℕ → ℝ} {k0 : ℕ} (h : allow k0 < need k0) :
    ¬ ∃ lam : ℕ → ℝ, ∀ k, need k ≤ lam k ∧ lam k ≤ allow k := by
  rintro ⟨lam, hl⟩
  have := hl k0
  linarith [this.1, this.2]

/-- ... and conversely: if B2's need never exceeds FRW's allowance, lambda = need is a function of k meeting both (S-b1's open case) -/
theorem sb1_pointwise_exists {need allow : ℕ → ℝ} (h : ∀ k, need k ≤ allow k) :
    ∃ lam : ℕ → ℝ, ∀ k, need k ≤ lam k ∧ lam k ≤ allow k :=
  ⟨need, fun k => ⟨le_refl _, h k⟩⟩

/-- moving bodies at lambda = 0: r = (2 + 3 lam) v^2/lam is unbounded, and for r > 1/W the response (1+W)/(1 - W r) is negative -/
theorem moving_lambda_zero {W r : ℝ} (hW : 0 < W) (hr : 1 / W < r) : (1 + W) / (1 - W * r) < 0 := by
  have : 1 < W * r := by rwa [div_lt_iff₀ hW, mul_comm] at hr
  apply div_neg_of_pos_of_neg (by linarith); linarith

/-- beta K_ij K^ij: G4 (|c_T - 1| <= 7e-16, c_T^2 = 1/(1 - beta)) allows |beta| <= 1.4e-15, below the 3.2e-15 B2 needs
(smallest of the four cases) -/
theorem beta_short : (2 * 7e-16 : ℝ) < 3.21e-15 := by norm_num

/-- S-b3: lambda at 10 per Mpc meets the 3000 km/s / 0.1 a0 line (8.1e-3) and the 600 km/s / 0.01 a0 line (9.2e-4) -/
theorem sb3_moving : (9.2e-4 : ℝ) ≤ 8.1e-3 ∧ (8.1e-3 : ℝ) ≤ 8.1e-3 := by norm_num

end HSX2

#print axioms HSX2.static_is_law
#print axioms HSX2.rate_identity
#print axioms HSX2.rate_antitone
#print axioms HSX2.lambda_cure_stable
#print axioms HSX2.lambda_below_threshold
#print axioms HSX2.sa1_pole
#print axioms HSX2.sa1_ghost
#print axioms HSX2.sa_g9
#print axioms HSX2.sb1_no_function
#print axioms HSX2.sb1_pointwise_exists
#print axioms HSX2.moving_lambda_zero
#print axioms HSX2.beta_short
#print axioms HSX2.sb3_moving
