import TPS1_Defs

/-! # TPS1_Density: block 1 (the two-potential leading density, its exact remainder, the diagonal, the bound)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace TPS1
open scoped ContDiff


/-! ## Helper lemmas (tag `dn_`) -/

/-- two-sided difference bound for h = `SRA1.legH`: |h(v) - h(u)| <= |v - u| M for u, v in [0, M]. -/
lemma dn_h_two {u v M : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (huM : u ≤ M) (hvM : v ≤ M) :
    |SRA1.legH v - SRA1.legH u| ≤ |v - u| * M := by
  rcases le_total u v with h | h
  · obtain ⟨a, b⟩ := SRA1.wk_h_diff hu h
    rw [abs_of_nonneg a, abs_of_nonneg (by linarith : (0:ℝ) ≤ v - u)]
    nlinarith [mul_le_mul_of_nonneg_left hvM (by linarith : (0:ℝ) ≤ v - u)]
  · obtain ⟨a, b⟩ := SRA1.wk_h_diff hv h
    rw [abs_sub_comm (SRA1.legH v), abs_of_nonneg a, abs_sub_comm v u,
      abs_of_nonneg (by linarith : (0:ℝ) ≤ u - v)]
    nlinarith [mul_le_mul_of_nonneg_left huM (by linarith : (0:ℝ) ≤ u - v)]

lemma dn_T1 {φ ψ : ℝ} (hψ : |ψ| ≤ 1 / 2) (s : ℝ) :
    |s ^ 2 * (φ + ψ) / (2 * (1 - ψ))| ≤ (|φ| + |ψ|) * s ^ 2 := by
  obtain ⟨h3, h4⟩ := abs_le.mp hψ
  have hp : 1 ≤ 2 * (1 - ψ) := by linarith
  rw [abs_div, abs_of_pos (by linarith : (0:ℝ) < 2 * (1 - ψ))]
  calc |s ^ 2 * (φ + ψ)| / (2 * (1 - ψ)) ≤ |s ^ 2 * (φ + ψ)| := div_le_self (abs_nonneg _) hp
    _ = s ^ 2 * |φ + ψ| := by rw [abs_mul, abs_of_nonneg (sq_nonneg s)]
    _ ≤ s ^ 2 * (|φ| + |ψ|) := mul_le_mul_of_nonneg_left (abs_add_le _ _) (sq_nonneg s)
    _ = (|φ| + |ψ|) * s ^ 2 := by ring

lemma dn_T2 {φ ψ : ℝ} (hφ : |φ| ≤ 1 / 2) (hψ : |ψ| ≤ 1 / 2) (Lam : ℝ) :
    |Lam * ((1 + φ) * (1 - ψ) ^ 3 - (1 + φ - 3 * ψ)) / 2| ≤ 3 * ((|φ| + |ψ|) * (|Lam| * (|φ| + |ψ|))) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hφ
  obtain ⟨h3, h4⟩ := abs_le.mp hψ
  have e : Lam * ((1 + φ) * (1 - ψ) ^ 3 - (1 + φ - 3 * ψ)) / 2
      = Lam * ψ * (-(3 * φ) + (1 + φ) * ψ * (3 - ψ)) / 2 := by ring
  have a1 : |1 + φ| ≤ 3 / 2 := abs_le.mpr ⟨by linarith, by linarith⟩
  have a2 : |3 - ψ| ≤ 7 / 2 := abs_le.mpr ⟨by linarith, by linarith⟩
  have a3 : |(1 + φ) * ψ * (3 - ψ)| ≤ 3 / 2 * |ψ| * (7 / 2) := by
    rw [abs_mul, abs_mul]; gcongr
  have a4 : |-(3 * φ) + (1 + φ) * ψ * (3 - ψ)| ≤ 6 * (|φ| + |ψ|) := by
    have := abs_add_le (-(3 * φ)) ((1 + φ) * ψ * (3 - ψ))
    rw [abs_neg, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 3)] at this
    have := abs_nonneg φ
    have := abs_nonneg ψ
    linarith
  have hψe : |ψ| ≤ |φ| + |ψ| := by have := abs_nonneg φ; linarith
  rw [e, abs_div, abs_mul, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  have hL := abs_nonneg Lam
  calc |Lam| * |ψ| * |-(3 * φ) + (1 + φ) * ψ * (3 - ψ)| / 2
      ≤ |Lam| * (|φ| + |ψ|) * (6 * (|φ| + |ψ|)) / 2 := by gcongr
    _ = 3 * ((|φ| + |ψ|) * (|Lam| * (|φ| + |ψ|))) := by ring

lemma dn_cube {ψ : ℝ} (hψ : |ψ| ≤ 1 / 2) : |(1 - ψ) ^ 3 - 1| ≤ 19 / 4 * |ψ| := by
  obtain ⟨h3, h4⟩ := abs_le.mp hψ
  have e : (1 - ψ) ^ 3 - 1 = ψ * (-3 + 3 * ψ - ψ ^ 2) := by ring
  have b : |-3 + 3 * ψ - ψ ^ 2| ≤ 19 / 4 := by
    rw [abs_le]; constructor <;> nlinarith
  rw [e, abs_mul]
  have := mul_le_mul_of_nonneg_left b (abs_nonneg ψ)
  linarith

lemma dn_T3 {φ ψ : ℝ} (hφ : |φ| ≤ 1 / 2) (hψ : |ψ| ≤ 1 / 2) (mu : ℝ) :
    |mu ^ 2 * φ ^ 2 / 2 * ((1 - ψ) ^ 3 / (1 + φ) - 1)| ≤ 5 * ((|φ| + |ψ|) * (mu ^ 2 * φ ^ 2)) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hφ
  have hp : 0 < 1 + φ := by linarith
  have e : (1 - ψ) ^ 3 / (1 + φ) - 1 = (((1 - ψ) ^ 3 - 1) - φ) / (1 + φ) := by
    field_simp; ring
  have hc := dn_cube hψ
  have hN : |((1 - ψ) ^ 3 - 1) - φ| ≤ 5 * (|φ| + |ψ|) := by
    have := abs_sub ((1 - ψ) ^ 3 - 1) φ
    have := abs_nonneg φ
    have := abs_nonneg ψ
    linarith
  have hg : |(((1 - ψ) ^ 3 - 1) - φ) / (1 + φ)| ≤ 10 * (|φ| + |ψ|) := by
    rw [abs_div, abs_of_pos hp, div_le_iff₀ hp]
    have := abs_nonneg φ
    have := abs_nonneg ψ
    nlinarith
  rw [e, abs_mul, abs_of_nonneg (by positivity : (0:ℝ) ≤ mu ^ 2 * φ ^ 2 / 2)]
  have h0 : 0 ≤ mu ^ 2 * φ ^ 2 / 2 := by positivity
  calc mu ^ 2 * φ ^ 2 / 2 * |(((1 - ψ) ^ 3 - 1) - φ) / (1 + φ)|
      ≤ mu ^ 2 * φ ^ 2 / 2 * (10 * (|φ| + |ψ|)) := mul_le_mul_of_nonneg_left hg h0
    _ = 5 * ((|φ| + |ψ|) * (mu ^ 2 * φ ^ 2)) := by ring

lemma dn_T4 {a0 φ ψ : ℝ} (ha : 0 < a0) (hφ : |φ| ≤ 1 / 2) (hψ : |ψ| ≤ 1 / 2) (q : ℝ) :
    |a0 ^ 2 * ((1 + φ) * (1 - ψ) ^ 3 * SRA1.legH (|q| / (a0 * (1 + φ) * (1 - ψ))) - SRA1.legH (|q| / a0))| ≤
      5 * ((|φ| + |ψ|) * (a0 ^ 2 * SRA1.legH (|q| / a0))) + 14 * ((|φ| + |ψ|) * q ^ 2) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hφ
  obtain ⟨h3, h4⟩ := abs_le.mp hψ
  have hφ0 := abs_nonneg φ
  have hψ0 := abs_nonneg ψ
  set e := |φ| + |ψ| with he
  set u := |q| / a0 with hu_def
  set D := (1 + φ) * (1 - ψ) with hD_def
  have hu : 0 ≤ u := by positivity
  have hD1 : 1 / 4 ≤ D := by rw [hD_def]; nlinarith
  have hDp : 0 < D := by linarith
  have hv : |q| / (a0 * (1 + φ) * (1 - ψ)) = u / D := by rw [hu_def, hD_def, div_div, mul_assoc]
  rw [hv]
  set v := u / D with hv_def
  have hv0 : 0 ≤ v := by positivity
  have hv4 : v ≤ 4 * u := by rw [hv_def, div_le_iff₀ hDp]; nlinarith
  have hh := dn_h_two hu hv0 (by linarith : u ≤ 4 * u) hv4
  set c := (1 + φ) * (1 - ψ) ^ 3 with hc_def
  have hcD : c = D * (1 - ψ) ^ 2 := by rw [hc_def, hD_def]; ring
  have hc0 : 0 ≤ c := by rw [hcD]; positivity
  -- |c - 1| <= 5 e
  have hcube := dn_cube hψ
  have hm3 : |(1 - ψ) ^ 3| ≤ 27 / 8 := by
    rw [abs_of_nonneg (pow_nonneg (by linarith) 3)]
    calc (1 - ψ) ^ 3 ≤ (3 / 2) ^ 3 := pow_le_pow_left₀ (by linarith) (by linarith) 3
      _ = 27 / 8 := by norm_num
  have hc1 : |c - 1| ≤ 5 * e := by
    have ec : c - 1 = φ * (1 - ψ) ^ 3 + ((1 - ψ) ^ 3 - 1) := by rw [hc_def]; ring
    rw [ec]
    have t1 : |φ * (1 - ψ) ^ 3| ≤ |φ| * (27 / 8) := by
      rw [abs_mul]; exact mul_le_mul_of_nonneg_left hm3 hφ0
    have := abs_add_le (φ * (1 - ψ) ^ 3) ((1 - ψ) ^ 3 - 1)
    rw [he]; linarith
  -- c |v - u| = (1 - psi)^2 u |1 - D|
  have hcv : c * |v - u| = (1 - ψ) ^ 2 * u * |1 - D| := by
    have e1 : c * (v - u) = (1 - ψ) ^ 2 * u * (1 - D) := by
      rw [hcD, hv_def]; field_simp
    rw [← abs_of_nonneg hc0, ← abs_mul, e1, abs_mul, abs_mul, abs_of_nonneg (sq_nonneg _),
      abs_of_nonneg hu]
  have h1D : |1 - D| ≤ 3 / 2 * e := by
    have e2 : 1 - D = ψ - φ + φ * ψ := by rw [hD_def]; ring
    rw [e2]
    have t : |φ * ψ| ≤ |φ| * (1 / 2) := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left hψ hφ0
    have := abs_add_le (ψ - φ) (φ * ψ)
    have := abs_sub ψ φ
    rw [he]; linarith
  have hm2 : (1 - ψ) ^ 2 ≤ 9 / 4 := by nlinarith
  have hX : c * |SRA1.legH v - SRA1.legH u| ≤ 27 / 2 * e * u ^ 2 := by
    calc c * |SRA1.legH v - SRA1.legH u| ≤ c * (|v - u| * (4 * u)) := mul_le_mul_of_nonneg_left hh hc0
      _ = 4 * u ^ 2 * ((1 - ψ) ^ 2 * |1 - D|) := by rw [← mul_assoc, hcv]; ring
      _ ≤ 4 * u ^ 2 * (9 / 4 * (3 / 2 * e)) := by
          apply mul_le_mul_of_nonneg_left _ (by positivity)
          exact mul_le_mul hm2 h1D (abs_nonneg _) (by norm_num)
      _ = 27 / 2 * e * u ^ 2 := by ring
  have hhu := SRA1.wk_h_nonneg hu
  have hsplit : c * SRA1.legH v - SRA1.legH u = (c - 1) * SRA1.legH u + c * (SRA1.legH v - SRA1.legH u) := by
    ring
  have hY : |c * SRA1.legH v - SRA1.legH u| ≤ 5 * e * SRA1.legH u + 27 / 2 * e * u ^ 2 := by
    rw [hsplit]
    have e1 : |(c - 1) * SRA1.legH u| ≤ 5 * e * SRA1.legH u := by
      rw [abs_mul, abs_of_nonneg hhu]; exact mul_le_mul_of_nonneg_right hc1 hhu
    have e2 : |c * (SRA1.legH v - SRA1.legH u)| ≤ 27 / 2 * e * u ^ 2 := by
      rw [abs_mul, abs_of_nonneg hc0]; exact hX
    calc |(c - 1) * SRA1.legH u + c * (SRA1.legH v - SRA1.legH u)|
        ≤ |(c - 1) * SRA1.legH u| + |c * (SRA1.legH v - SRA1.legH u)| := abs_add_le _ _
      _ ≤ _ := add_le_add e1 e2
  have hq2 : a0 ^ 2 * u ^ 2 = q ^ 2 := by
    rw [hu_def, div_pow, sq_abs]; field_simp
  have he0 : 0 ≤ e := by rw [he]; positivity
  rw [abs_mul, abs_of_nonneg (sq_nonneg a0)]
  calc a0 ^ 2 * |c * SRA1.legH v - SRA1.legH u|
      ≤ a0 ^ 2 * (5 * e * SRA1.legH u + 27 / 2 * e * u ^ 2) := mul_le_mul_of_nonneg_left hY (sq_nonneg a0)
    _ = 5 * (e * (a0 ^ 2 * SRA1.legH u)) + 27 / 2 * (e * (a0 ^ 2 * u ^ 2)) := by ring
    _ ≤ 5 * (e * (a0 ^ 2 * SRA1.legH u)) + 14 * (e * q ^ 2) := by
        rw [hq2]; have : 0 ≤ e * q ^ 2 := by positivity
        linarith

/-- D1: the exact two-potential identity: with N = 1 + phi, B = 1 - psi, N' = q, B' = -s (no slip put in),
SRA1's P-eliminated reduced density is r^2 (L2 + Rem2), for |phi| < 1, |psi| < 1. -/
theorem lstar_two {K : ℝ} (hK : K ≠ 0) (a0 Lam mu r φ ψ q s : ℝ) (hφ : |φ| < 1) (hψ : |ψ| < 1) :
    SRA1.lstar a0 Lam mu K r (1 + φ) q (1 - ψ) (-s) =
      r ^ 2 * (L2 a0 K mu Lam φ ψ q s + Rem2 a0 Lam mu K φ ψ q s) := by
  obtain ⟨h1, h2⟩ := abs_lt.mp hφ
  obtain ⟨h3, h4⟩ := abs_lt.mp hψ
  have hp : 1 + φ ≠ 0 := by linarith
  have hm : 1 - ψ ≠ 0 := by linarith
  unfold SRA1.lstar SRA1.lgrav SRA1.lmatstar L2 Rem2
  generalize SRA1.legH (|q| / (a0 * (1 + φ) * (1 - ψ))) = H1
  generalize SRA1.legH (|q| / a0) = H2
  field_simp
  ring

/-- D2: on the diagonal psi = phi, s = q the leading density is FPC1 A5's L_static with density slot -Lam/K. -/
theorem L2_diag {a0 : ℝ} (ha : 0 < a0) (K mu Lam φ q : ℝ) :
    L2 a0 K mu Lam φ φ q q = FPC1A5.Ldens a0 K mu 0 Lam (-(Lam / K)) φ q := by
  unfold L2 FPC1A5.Ldens FPC1A5.Lgrad FPC1A5.Fj SRA1.legH
  rw [SRA1.wk_sqrt ha q]
  have : q ^ 2 / a0 ^ 2 = (|q| / a0) ^ 2 := by rw [div_pow, sq_abs]
  rw [this]
  generalize Real.log (1 + |q| / a0) = L
  have ha0 : a0 ≠ 0 := ha.ne'
  have hq : q ^ 2 = |q| ^ 2 := (sq_abs q).symm
  field_simp
  rw [hq]; ring

/-- D3: on the diagonal the remainder is SRA1's one-potential remainder. -/
theorem Rem2_diag (a0 Lam mu K φ q : ℝ) : Rem2 a0 Lam mu K φ φ q q = SRA1.Rem a0 Lam mu K φ q := by
  unfold Rem2 SRA1.Rem
  rw [show a0 * (1 + φ) * (1 - φ) = a0 * (1 - φ ^ 2) by ring]
  have e : q ^ 2 * (φ + φ) / (2 * K * (1 - φ)) = q ^ 2 * φ / (K * (1 - φ)) := by
    by_cases h : K * (1 - φ) = 0
    · rw [show 2 * K * (1 - φ) = 2 * (K * (1 - φ)) by ring, h]; simp
    · rw [show 2 * K * (1 - φ) = 2 * (K * (1 - φ)) by ring]; field_simp; ring
  rw [e]; ring

/-- D4: the remainder vanishes at phi = psi = 0 (every q, s). -/
theorem Rem2_zero (a0 Lam mu K q s : ℝ) : Rem2 a0 Lam mu K 0 0 q s = 0 := by
  simp [Rem2]

/-- D5: the remainder is first order in (|phi| + |psi|) relative to the leading terms, constant 40, on
|phi|, |psi| <= 1/2 (worst sampled ratio 2.875 in tps1_check.py K6; hand per-term constants give 7.125). -/
theorem Rem2_bound {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (Lam mu φ ψ q s : ℝ) (hφ : |φ| ≤ 1 / 2)
    (hψ : |ψ| ≤ 1 / 2) :
    |K * Rem2 a0 Lam mu K φ ψ q s| ≤
      40 * (|φ| + |ψ|) * (q ^ 2 + s ^ 2 + mu ^ 2 * φ ^ 2 + |Lam| * (|φ| + |ψ|) + a0 ^ 2 * SRA1.legH (|q| / a0)) := by
  obtain ⟨h3, h4⟩ := abs_le.mp hψ
  have hm : 1 - ψ ≠ 0 := by linarith
  have hK0 : K ≠ 0 := hK.ne'
  have e : K * Rem2 a0 Lam mu K φ ψ q s =
      s ^ 2 * (φ + ψ) / (2 * (1 - ψ)) - Lam * ((1 + φ) * (1 - ψ) ^ 3 - (1 + φ - 3 * ψ)) / 2
        + mu ^ 2 * φ ^ 2 / 2 * ((1 - ψ) ^ 3 / (1 + φ) - 1)
        + a0 ^ 2 * ((1 + φ) * (1 - ψ) ^ 3 * SRA1.legH (|q| / (a0 * (1 + φ) * (1 - ψ))) - SRA1.legH (|q| / a0)) := by
    unfold Rem2
    generalize SRA1.legH (|q| / (a0 * (1 + φ) * (1 - ψ))) = H1
    generalize SRA1.legH (|q| / a0) = H2
    generalize (1 - ψ) ^ 3 / (1 + φ) - 1 = G
    field_simp
  have b1 := dn_T1 (φ := φ) hψ s
  have b2 := dn_T2 hφ hψ Lam
  have b3 := dn_T3 hφ hψ mu
  have b4 := dn_T4 ha hφ hψ q
  set A1 := s ^ 2 * (φ + ψ) / (2 * (1 - ψ))
  set A2 := Lam * ((1 + φ) * (1 - ψ) ^ 3 - (1 + φ - 3 * ψ)) / 2
  set A3 := mu ^ 2 * φ ^ 2 / 2 * ((1 - ψ) ^ 3 / (1 + φ) - 1)
  set A4 := a0 ^ 2 * ((1 + φ) * (1 - ψ) ^ 3 * SRA1.legH (|q| / (a0 * (1 + φ) * (1 - ψ))) - SRA1.legH (|q| / a0))
  set e0 := |φ| + |ψ| with he0
  have hφ0 := abs_nonneg φ
  have hψ0 := abs_nonneg ψ
  have hE : 0 ≤ e0 := by rw [he0]; positivity
  have hh := SRA1.wk_h_nonneg (u := |q| / a0) (by positivity)
  have n1 : 0 ≤ e0 * q ^ 2 := by positivity
  have n2 : 0 ≤ e0 * s ^ 2 := by positivity
  have n3 : 0 ≤ e0 * (mu ^ 2 * φ ^ 2) := by positivity
  have n4 : 0 ≤ e0 * (|Lam| * e0) := by positivity
  have n5 : 0 ≤ e0 * (a0 ^ 2 * SRA1.legH (|q| / a0)) := by positivity
  have eR : 40 * e0 * (q ^ 2 + s ^ 2 + mu ^ 2 * φ ^ 2 + |Lam| * e0 + a0 ^ 2 * SRA1.legH (|q| / a0)) =
      40 * (e0 * q ^ 2) + 40 * (e0 * s ^ 2) + 40 * (e0 * (mu ^ 2 * φ ^ 2)) + 40 * (e0 * (|Lam| * e0))
        + 40 * (e0 * (a0 ^ 2 * SRA1.legH (|q| / a0))) := by ring
  have b1' : |A1| ≤ e0 * s ^ 2 := b1
  rw [e, eR]
  have t : |A1 - A2 + A3 + A4| ≤ |A1| + |A2| + |A3| + |A4| := by
    calc |A1 - A2 + A3 + A4| ≤ |A1 - A2 + A3| + |A4| := abs_add_le _ _
      _ ≤ |A1 - A2| + |A3| + |A4| := by gcongr; exact abs_add_le _ _
      _ ≤ |A1| + |A2| + |A3| + |A4| := by gcongr; exact abs_sub _ _
  linarith

/-- D6: the remainder is not zero off the diagonal: at a0 = Lam = mu = K = 1, phi = 0, psi = 1/2, q = s = 0 it is
-5/16 (the Lambda part alone). -/
theorem Rem2_ne : Rem2 1 1 1 1 0 (1 / 2) 0 0 = -(5 / 16) := by
  simp [Rem2, SRA1.legH]
  norm_num

/-- D7: the link with the slip kept: for |phi|, |psi| < 1 the reduced density is
r^2 [A5's L_static at (phi, q) with density slot -Lam/K + (s - q)^2/(2K) + 3 Lam (psi - phi)/(2K) + Rem2];
the middle two terms are the slip's part of the leading density (zero on the diagonal). -/
theorem lstar_two_link {a0 K : ℝ} (ha : 0 < a0) (hK : K ≠ 0) (Lam mu r φ ψ q s : ℝ) (hφ : |φ| < 1)
    (hψ : |ψ| < 1) :
    SRA1.lstar a0 Lam mu K r (1 + φ) q (1 - ψ) (-s) =
      r ^ 2 * (FPC1A5.Ldens a0 K mu 0 Lam (-(Lam / K)) φ q
        + ((s - q) ^ 2 / (2 * K) + 3 * Lam * (ψ - φ) / (2 * K))
        + Rem2 a0 Lam mu K φ ψ q s) := by
  rw [lstar_two hK a0 Lam mu r φ ψ q s hφ hψ, ← L2_diag ha K mu Lam φ q]
  unfold L2
  ring

end TPS1
end
