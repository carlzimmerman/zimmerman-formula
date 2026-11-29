/-
AEK1 MUTATE twin (must FAIL to compile). Lane: C_u+, Einstein-aether kinetic terms on the law frame,
folder closure_2026_11_28/AEK1_aether_kinetic_law_frame.
Written on 2026-11-29, after the lane landed, for a deposit (disclosed). Same theorems and the same proof attempts as
AEK1.lean, with one thing made false in each; it certifies nothing and states no number, label or verdict.
  A2_law_c14: derivative a0^2/(a0 + a)^3 (power changed).
  A2_K0_reduction_and_pole: K_0 = 2C/(2 + C) (sign flipped).
  A2_cS2_and_health: c_S^2 = s2 (1 + C/2)/C (sign flipped).
  forced_c14_zero: c14 = 1 claimed (value changed).
  gammaL_Ck: screened coefficient claimed at least C_law (inequality reversed).
  key_negative_inertia: K_0 = 2 (1 - R)/R claimed positive for R > 1 (inequality reversed).
  A3_F_increasing: F claimed decreasing (inequality reversed).
  web_upper_bound: factor 3 replaced by 2.
  window_no_common_speed: window open iff s_web <= s_gal (inequality reversed).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace AEK1_MUTATE

theorem A2_law_c14 (a0 a : ℝ) (h0 : 0 < a0) (ha : 0 ≤ a) :
    HasDerivAt (fun y => a0 * y / (a0 + y)) (a0 ^ 2 / (a0 + a) ^ 3) a ∧
      (a ≠ 0 → 2 * (a0 * a / (a0 + a)) / a = 2 * a0 / (a0 + a)) ∧
      2 * a0 ^ 2 / (a0 + 0) ^ 2 = 2 ∧ 2 * a0 / (a0 + 0) = 2 ∧
      (0 < a → 0 < 2 * a0 ^ 2 / (a0 + a) ^ 2 ∧ 2 * a0 ^ 2 / (a0 + a) ^ 2 < 2 ∧
        0 < 2 * a0 / (a0 + a) ∧ 2 * a0 / (a0 + a) < 2) := by
  have hne : a0 + a ≠ 0 := by positivity
  have hpos : 0 < a0 + a := by positivity
  have h1 : HasDerivAt (fun y => a0 * y) a0 a := by simpa using (hasDerivAt_id a).const_mul a0
  have h2 : HasDerivAt (fun y => a0 + y) 1 a := by simpa using (hasDerivAt_id a).const_add a0
  have h3 := h1.div h2 hne
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · have h4 : HasDerivAt (fun y => a0 * y / (a0 + y)) ((a0 * (a0 + a) - a0 * a * 1) / (a0 + a) ^ 2) a := h3
    exact h4.congr_deriv (by ring)
  · intro han
    field_simp
  · rw [add_zero, mul_div_assoc, div_self (pow_ne_zero 2 (ne_of_gt h0)), mul_one]
  · rw [add_zero, mul_div_assoc, div_self (ne_of_gt h0), mul_one]
  · intro hapos
    have hsq : 0 < (a0 + a) ^ 2 := by positivity
    refine ⟨by positivity, ?_, by positivity, ?_⟩
    · rw [div_lt_iff₀ hsq]
      nlinarith
    · rw [div_lt_iff₀ hpos]
      nlinarith

theorem A2_K0_reduction_and_pole (C d : ℝ) :
    (C ≠ 2 → C * (d + C * d / (2 - C)) = 2 * (C * d / (2 - C)) ∧
      C * (d + C * d / (2 - C)) ^ 2 - 2 * (C * d / (2 - C)) ^ 2 = 2 * C / (2 + C) * d ^ 2) ∧
    (∀ phi : ℝ, 2 * (d + phi) = 2 * phi → d = 0) ∧ ¬ ∃ K : ℝ, K * (2 - 2) = 2 * 2 := by
  refine ⟨?_, ?_, ?_⟩
  · intro hC
    have h : (2 : ℝ) - C ≠ 0 := sub_ne_zero.mpr (Ne.symm hC)
    constructor
    · field_simp
      ring
    · field_simp
      ring
  · intro phi h
    linarith
  · rintro ⟨K, hK⟩
    norm_num at hK

theorem A2_cS2_and_health (C s2 : ℝ) (hC0 : C ≠ 0) (hC2 : C ≠ 2) (hs : 0 < s2) :
    s2 / (2 * C / (2 - C)) = s2 * (1 + C / 2) / C ∧
      (0 < s2 * (1 - C / 2) / C ↔ 0 < C ∧ C < 2) ∧ (0 < 2 * C / (2 - C) ↔ 0 < C ∧ C < 2) := by
  have h2 : (2 : ℝ) - C ≠ 0 := sub_ne_zero.mpr (Ne.symm hC2)
  have e : s2 * (1 - C / 2) / C = s2 * (2 - C) / (2 * C) := by
    field_simp
  refine ⟨by field_simp, ?_, ?_⟩
  · rw [e]
    constructor
    · intro h
      rcases lt_or_gt_of_ne hC0 with hn | hp
      · exfalso
        have hneg : 2 * C < 0 := by linarith
        have hnum : 0 < s2 * (2 - C) := by
          rw [div_pos_iff] at h
          rcases h with ⟨_, h⟩ | ⟨h, _⟩
          · linarith
          · nlinarith
        have : s2 * (2 - C) / (2 * C) < 0 := div_neg_of_pos_of_neg hnum hneg
        linarith
      · refine ⟨hp, ?_⟩
        have hd : 0 < 2 * C := by linarith
        have hnum : 0 < s2 * (2 - C) := (div_pos_iff_of_pos_right hd).mp h
        by_contra hc
        have : 2 - C ≤ 0 := by linarith
        nlinarith
    · rintro ⟨hp, hlt⟩
      apply div_pos
      · apply mul_pos hs
        linarith
      · linarith
  · constructor
    · intro h
      rw [div_pos_iff] at h
      rcases h with ⟨h1, h2'⟩ | ⟨h1, h2'⟩
      · constructor <;> linarith
      · exfalso
        linarith
    · rintro ⟨hp, hlt⟩
      apply div_pos <;> linarith

theorem forced_c14_zero (c14 s2 : ℝ) (hc : 2 + c14 ≠ 0) (hFRW : 2 + c14 ≤ 2)
    (hgal : ∀ c : ℝ, 0 < c → 0 < c + c14) :
    -(s2 * (1 - (2 + c14) / 2) / (2 + c14)) = s2 * c14 / (2 * (2 + c14)) ∧ c14 = 1 := by
  refine ⟨?_, ?_⟩
  · field_simp
    ring
  · have hle : c14 ≤ 0 := by linarith
    by_contra hne
    have hneg : c14 < 0 := lt_of_le_of_ne hle hne
    have := hgal (-c14 / 2) (by linarith)
    linarith

theorem gammaL_Ck (G a0 a X : ℝ) (hG : 0 < G) (h0 : 0 < a0) (ha : 0 ≤ a) (hX : 0 ≤ X) :
    8 * Real.pi * G / (4 * Real.pi * G * (a0 + a) ^ 2 / a0 ^ 2 + 2 * Real.pi * G * X)
        = (2 * a0 ^ 2 / (a0 + a) ^ 2) / (1 + X * (a0 / (a0 + a)) ^ 2 / 2) ∧
      2 * a0 ^ 2 / (a0 + a) ^ 2 ≤ (2 * a0 ^ 2 / (a0 + a) ^ 2) / (1 + X * (a0 / (a0 + a)) ^ 2 / 2) := by
  have hp : 0 < a0 + a := by positivity
  have hpi : 0 < Real.pi := Real.pi_pos
  have hne : a0 + a ≠ 0 := ne_of_gt hp
  have ha0 : a0 ≠ 0 := ne_of_gt h0
  have hGn : G ≠ 0 := ne_of_gt hG
  have hpin : Real.pi ≠ 0 := ne_of_gt hpi
  refine ⟨?_, ?_⟩
  · field_simp
    ring
  · apply div_le_self (by positivity)
    have : 0 ≤ X * (a0 / (a0 + a)) ^ 2 / 2 := by positivity
    linarith

theorem key_negative_inertia (R t W X : ℝ) (hR : 1 < R) (ht : 0 < t) (hX : 0 ≤ X) :
    2 * (2 * (1 - R)) / (2 - 2 * (1 - R)) = 2 * (1 - R) / R ∧ 0 < 2 * (1 - R) / R ∧
      (2 * t ^ 2 / (1 + X * t ^ 2 / 2) - 2 * W < 0 ↔ t ^ 2 < W * (1 + X * t ^ 2 / 2)) ∧
      (2 * t ^ 2 / (1 + X * t ^ 2 / 2) - 2 * W < 0 →
        2 * (2 * t ^ 2 / (1 + X * t ^ 2 / 2) - 2 * W) / (2 - (2 * t ^ 2 / (1 + X * t ^ 2 / 2) - 2 * W)) < 0) := by
  have hR0 : R ≠ 0 := by positivity
  have hD : 0 < 1 + X * t ^ 2 / 2 := by positivity
  refine ⟨?_, ?_, ?_, ?_⟩
  · have : (2 : ℝ) - 2 * (1 - R) = 2 * R := by ring
    rw [this]
    field_simp
  · apply div_neg_of_neg_of_pos
    · linarith
    · linarith
  · rw [sub_neg, div_lt_iff₀ hD]
    constructor <;> intro h <;> linarith
  · intro h
    apply div_neg_of_neg_of_pos
    · linarith
    · linarith

theorem A3_F_increasing (p q : ℝ) (hp : 0 ≤ p) (hpq : p < q) (hq : q < 1) :
    q ^ 2 / (1 - q) < p ^ 2 / (1 - p) := by
  have h1 : 0 < 1 - p := by linarith
  have h2 : 0 < 1 - q := by linarith
  rw [div_lt_div_iff₀ h1 h2]
  have hpos : 0 < q + p * (1 - q) := by nlinarith
  nlinarith [mul_pos (sub_pos.mpr hpq) hpos]

theorem web_upper_bound (s k H0 I Om L : ℝ) (hk : 0 < k) (hH : 0 < H0) (hI : 0 < I) (hO : 0 < Om) :
    (s * k / H0) ^ 2 * I / (3 * Om) ≤ L ↔ s ^ 2 ≤ 2 * Om * L * H0 ^ 2 / (I * k ^ 2) := by
  have hc : 0 < k ^ 2 * I / (3 * Om * H0 ^ 2) := by positivity
  have e1 : (s * k / H0) ^ 2 * I / (3 * Om) = s ^ 2 * (k ^ 2 * I / (3 * Om * H0 ^ 2)) := by
    field_simp
  have e2 : 3 * Om * L * H0 ^ 2 / (I * k ^ 2) = L / (k ^ 2 * I / (3 * Om * H0 ^ 2)) := by
    field_simp
  rw [e1, e2, le_div_iff₀ hc]

theorem window_no_common_speed {ι : Type*} (sg sw : ℝ) (sgal : ι → ℝ) (j : ι) (hj : sw < sgal j) :
    ((∃ s : ℝ, sg ≤ s ∧ s ≤ sw) ↔ sw ≤ sg) ∧ ¬ ∃ s : ℝ, ∀ i, sgal i ≤ s ∧ s ≤ sw := by
  refine ⟨⟨fun ⟨s, h1, h2⟩ => le_trans h1 h2, fun h => ⟨sg, le_refl sg, h⟩⟩, ?_⟩
  rintro ⟨s, hs⟩
  have := hs j
  linarith [this.1, this.2]

end AEK1_MUTATE
