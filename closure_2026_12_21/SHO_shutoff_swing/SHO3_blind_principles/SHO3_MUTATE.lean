import Mathlib

/-!
MUTATED TWIN: a wrong constant in each main theorem; every one of them must fail to compile.
SHO3: three principles from CANDIDATES.md, each carried from premises to mu, Delta and kappa.
Lean certifies that the conclusions follow from the premises. It does not certify the premises.
All three miss the frozen kappa window 0.47 to 0.71.

Notation: s = gN/a0, x = g/a0, s = x mu(x), x = s nu(s).
-/

open Real Set Filter MeasureTheory Topology

namespace SHO3

/-- The number the lane is about: Delta = 2 Int_0^inf x (1 - mu x) dx. -/
noncomputable def Delta (mu : ℝ → ℝ) : ℝ := 2 * ∫ x in Ioi (0:ℝ), x * (1 - mu x)

/-- The offset reading (P1 and P2 of the frozen criteria), taken as given: kappa^2 = 8 pi / Delta. -/
noncomputable def kappaOf (D : ℝ) : ℝ := √(8 * π / D)

/-- Extra pull h = x - s for the thermal laws, written with y = sqrt s. -/
noncomputable def h (a y : ℝ) : ℝ := a * y ^ 2 / (exp (a * y) - 1)

/-- x as a function of y. -/
noncomputable def f (a y : ℝ) : ℝ := y ^ 2 + h a y

noncomputable def hp (a y : ℝ) : ℝ :=
  (a * (2 * y) * (exp (a * y) - 1) - a * y ^ 2 * (exp (a * y) * a)) / (exp (a * y) - 1) ^ 2

/-! ### Elementary bounds -/

lemma exp_bound {t : ℝ} (ht : 0 < t) : t * exp (t / 2) ≤ exp t - 1 := by
  have h1 : t / 2 ≤ sinh (t / 2) := self_le_sinh_iff.2 (by positivity)
  rw [sinh_eq] at h1
  have h2 : exp t = exp (t / 2) * exp (t / 2) := by rw [← exp_add]; ring_nf
  have h3 : exp (t / 2) * exp (-(t / 2)) = 1 := by rw [← exp_add]; simp
  have h4 := exp_pos (t / 2)
  nlinarith

lemma em1_pos {t : ℝ} (ht : 0 < t) : 0 < exp t - 1 := by
  have := add_one_lt_exp ht.ne'
  linarith

lemma h_pos {a y : ℝ} (ha : 0 < a) (hy : 0 < y) : 0 < h a y := by
  have := em1_pos (mul_pos ha hy)
  unfold h; positivity

lemma h_le {a y : ℝ} (ha : 0 < a) (hy : 0 < y) : h a y ≤ y * exp (-(a / 2) * y) := by
  have hE := em1_pos (mul_pos ha hy)
  have hb := exp_bound (mul_pos ha hy)
  unfold h
  rw [div_le_iff₀ hE]
  have h3 : exp (-(a / 2) * y) * exp (a * y / 2) = 1 := by rw [← exp_add]; ring_nf; simp
  have h5 := exp_pos (-(a / 2) * y)
  calc a * y ^ 2 = y * (exp (-(a / 2) * y) * exp (a * y / 2)) * (a * y) := by rw [h3]; ring
    _ = y * exp (-(a / 2) * y) * (a * y * exp (a * y / 2)) := by ring
    _ ≤ y * exp (-(a / 2) * y) * (exp (a * y) - 1) := by gcongr

lemma h_le_self {a y : ℝ} (ha : 0 < a) (hy : 0 < y) : h a y ≤ y := by
  refine (h_le ha hy).trans ?_
  have : exp (-(a / 2) * y) ≤ 1 := exp_le_one_iff.2 (by nlinarith [mul_pos ha hy])
  nlinarith

lemma hasDeriv_h {a y : ℝ} (ha : 0 < a) (hy : 0 < y) : HasDerivAt (h a) (hp a y) y := by
  have hE := em1_pos (mul_pos ha hy)
  have h1 : HasDerivAt (fun y : ℝ => a * y ^ 2) (a * (2 * y)) y := by
    simpa using (hasDerivAt_pow 2 y).const_mul a
  have h2 : HasDerivAt (fun y : ℝ => exp (a * y) - 1) (exp (a * y) * a) y := by
    have h0 : HasDerivAt (fun y : ℝ => a * y) a y := by simpa using (hasDerivAt_id y).const_mul a
    exact h0.exp.sub_const 1
  exact h1.div h2 hE.ne'

lemma hasDeriv_f {a y : ℝ} (ha : 0 < a) (hy : 0 < y) : HasDerivAt (f a) (2 * y + hp a y) y := by
  have h1 : HasDerivAt (fun y : ℝ => y ^ 2) (2 * y) y := by simpa using hasDerivAt_pow 2 y
  exact h1.add (hasDeriv_h ha hy)

lemma fp_pos {a y : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) (hy : 0 < y) : 0 < 2 * y + hp a y := by
  have ht := mul_pos ha hy
  have hE := em1_pos ht
  have hE1 := add_one_le_exp (a * y)
  unfold hp
  set E := exp (a * y) with hEdef
  have key : 0 < 2 * (E - 1) ^ 2 + 2 * a * (E - 1) - a * (a * y) * E := by
    have h1 : 0 ≤ (2 - a) * (E - 1) ^ 2 := mul_nonneg (by linarith) (by positivity)
    have h2 : 0 < E ^ 2 - 1 - (a * y) * E := by nlinarith
    nlinarith [mul_pos ha h2]
  have : 2 * y + (a * (2 * y) * (E - 1) - a * y ^ 2 * (E * a)) / (E - 1) ^ 2
      = y * (2 * (E - 1) ^ 2 + 2 * a * (E - 1) - a * (a * y) * E) / (E - 1) ^ 2 := by
    field_simp; ring
  rw [this]; positivity

lemma hp_le {a y : ℝ} (ha : 0 < a) (hy : 0 < y) : hp a y ≤ 2 := by
  have ht := mul_pos ha hy
  have hE := em1_pos ht
  have hE1 := add_one_le_exp (a * y)
  unfold hp
  rw [div_le_iff₀ (by positivity)]
  have h0 : 0 < exp (a * y) := exp_pos _
  have h1 : 0 ≤ a * y ^ 2 * (exp (a * y) * a) := by positivity
  nlinarith [mul_nonneg hE.le (by linarith : 0 ≤ exp (a * y) - 1 - a * y)]

/-! ### x(y) is a bijection of the positive half line -/

lemma f_strictMono {a : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) : StrictMonoOn (f a) (Ioi 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
  · intro y hy; exact (hasDeriv_f ha hy).continuousAt.continuousWithinAt
  · intro y hy
    rw [interior_Ioi] at hy
    rw [(hasDeriv_f ha hy).deriv]; exact fp_pos ha ha2 hy

lemma f_image {a : ℝ} (ha : 0 < a) : f a '' Ioi 0 = Ioi 0 := by
  ext X
  constructor
  · rintro ⟨y, hy, rfl⟩
    have := h_pos ha hy
    simp only [mem_Ioi, f] at *; positivity
  · intro hX
    simp only [mem_Ioi] at hX
    set l := min (X / 4) (1 / 2) with hl
    have hl0 : 0 < l := by positivity
    have hl1 : l ≤ X / 4 := min_le_left _ _
    have hl2 : l ≤ 1 / 2 := min_le_right _ _
    have hlu : l ≤ X + 1 := by linarith
    have hc : ContinuousOn (f a) (Icc l (X + 1)) := fun y hy =>
      (hasDeriv_f ha (hl0.trans_le hy.1)).continuousAt.continuousWithinAt
    have h1 : f a l ≤ X := by
      have := h_le_self ha hl0
      unfold f; nlinarith
    have h2 : X ≤ f a (X + 1) := by
      have := h_pos ha (by linarith : (0:ℝ) < X + 1)
      unfold f; nlinarith
    obtain ⟨y, hy, hyX⟩ := intermediate_value_Icc hlu hc ⟨h1, h2⟩
    exact ⟨y, hl0.trans_le hy.1, hyX⟩

/-! ### The Bose integral -/

lemma int_pow_exp (n : ℕ) {b : ℝ} (hb : 0 < b) :
    IntegrableOn (fun y : ℝ => y ^ n * exp (-b * y)) (Ioi 0) := by
  have := integrableOn_rpow_mul_exp_neg_mul_rpow (s := (n:ℝ)) (p := 1) (b := b)
    (by have : (0:ℝ) ≤ n := n.cast_nonneg
        linarith) one_pos hb
  simpa [rpow_natCast] using this

lemma cube_integral {b : ℝ} (hb : 0 < b) :
    ∫ y in Ioi (0:ℝ), y ^ 3 * exp (-b * y) = 6 / b ^ 4 := by
  have h1 := integral_rpow_mul_exp_neg_mul_Ioi (a := 4) (r := b) (by norm_num) hb
  have h2 : Gamma 4 = 6 := by
    rw [show (4:ℝ) = ((3:ℕ):ℝ) + 1 by norm_num, Gamma_nat_eq_factorial]
    norm_num [Nat.factorial]
  rw [h2] at h1
  have h3 : ∀ y : ℝ, y ^ 3 * exp (-b * y) = y ^ ((4:ℝ) - 1) * exp (-(b * y)) := by
    intro y
    rw [show ((4:ℝ) - 1) = ((3:ℕ):ℝ) by norm_num, rpow_natCast, neg_mul]
  simp_rw [h3]
  rw [h1, show (4:ℝ) = ((4:ℕ):ℝ) by norm_num, rpow_natCast]
  field_simp

lemma sum_exp {t : ℝ} (ht : 0 < t) :
    ∑' n : ℕ, exp (-((n:ℝ) + 1) * t) = 1 / (exp t - 1) := by
  have hr : exp (-t) < 1 := by rw [← exp_zero]; exact exp_lt_exp.2 (by linarith)
  have h1 : ∀ n : ℕ, exp (-((n:ℝ) + 1) * t) = exp (-t) * exp (-t) ^ n := by
    intro n; rw [← exp_nat_mul, ← exp_add]; ring_nf
  simp_rw [h1]
  rw [tsum_mul_left, tsum_geometric_of_lt_one (exp_pos _).le hr, exp_neg]
  have h2 := em1_pos ht
  have h3 := exp_pos t
  have h4 : 1 - (exp t)⁻¹ ≠ 0 := by
    have : (exp t)⁻¹ < 1 := by rw [← exp_neg]; exact hr
    linarith
  field_simp

lemma zeta4_shift {a : ℝ} (ha : 0 < a) :
    HasSum (fun n : ℕ => 6 / (((n:ℝ) + 1) * a) ^ 4) (π ^ 4 / (15 * a ^ 4)) := by
  have h1 := (hasSum_nat_add_iff' (f := fun n : ℕ => (1:ℝ) / (n:ℝ) ^ 4) 1).2 hasSum_zeta_four
  have h2 := h1.mul_left (6 / a ^ 4)
  convert! h2 using 1
  · ext n; push_cast; field_simp
  · simp; field_simp; norm_num

theorem bose_integral {a : ℝ} (ha : 0 < a) :
    ∫ y in Ioi (0:ℝ), y ^ 3 / (exp (a * y) - 1) = π ^ 4 / (14 * a ^ 4) := by
  let F : ℕ → ℝ → ℝ := fun n y => y ^ 3 * exp (-(((n:ℝ) + 1) * a) * y)
  have hb : ∀ n : ℕ, 0 < ((n:ℝ) + 1) * a := fun n => by positivity
  have hint : ∀ n, Integrable (F n) (volume.restrict (Ioi 0)) := fun n => int_pow_exp 3 (hb n)
  have hnorm : ∀ n, ∫ y in Ioi (0:ℝ), ‖F n y‖ = 6 / (((n:ℝ) + 1) * a) ^ 4 := by
    intro n
    rw [← cube_integral (hb n)]
    refine setIntegral_congr_fun measurableSet_Ioi fun y hy => ?_
    have hy' : (0:ℝ) < y := hy
    exact norm_of_nonneg (by positivity)
  have hS := hasSum_integral_of_summable_integral_norm hint
    (by simp_rw [hnorm]; exact (zeta4_shift ha).summable)
  have h1 : ∀ n, ∫ y in Ioi (0:ℝ), F n y = 6 / (((n:ℝ) + 1) * a) ^ 4 := fun n => cube_integral (hb n)
  simp_rw [h1] at hS
  rw [← hS.unique (zeta4_shift ha)]
  refine setIntegral_congr_fun measurableSet_Ioi fun y hy => ?_
  have hy' : (0:ℝ) < y := hy
  simp only [F]
  rw [tsum_mul_left]
  have := sum_exp (mul_pos ha hy')
  have h3 : ∀ n : ℕ, exp (-(((n:ℝ) + 1) * a) * y) = exp (-((n:ℝ) + 1) * (a * y)) := by
    intro n; ring_nf
  simp_rw [h3]
  rw [this]; ring

/-! ### Delta for the thermal laws -/

lemma int_yh {a : ℝ} (ha : 0 < a) : IntegrableOn (fun y => (2 * y + 2) * h a y) (Ioi 0) := by
  have hdom : IntegrableOn (fun y : ℝ => 2 * (y ^ 2 * exp (-(a / 2) * y))
      + 2 * (y ^ 1 * exp (-(a / 2) * y))) (Ioi 0) :=
    ((int_pow_exp 2 (half_pos ha)).const_mul 2).add ((int_pow_exp 1 (half_pos ha)).const_mul 2)
  refine Integrable.mono' hdom ?_ ?_
  · refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
    intro y hy
    exact (((continuous_const.mul continuous_id).add continuous_const).continuousAt.mul
      (hasDeriv_h ha hy).continuousAt).continuousWithinAt
  · refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall fun y hy => ?_)
    have hy' : (0:ℝ) < y := hy
    have h1 := h_pos ha hy'
    have h2 := h_le ha hy'
    rw [norm_of_nonneg (by positivity)]
    nlinarith

lemma cont_hp {a : ℝ} (ha : 0 < a) : ContinuousOn (hp a) (Ioi 0) := by
  unfold hp
  refine ContinuousOn.div (by fun_prop) (by fun_prop) ?_
  intro y hy
  have := em1_pos (mul_pos ha hy)
  positivity

lemma int_hhp {a : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) :
    IntegrableOn (fun y => h a y * hp a y) (Ioi 0) := by
  refine Integrable.mono' (int_yh ha) ?_ ?_
  · refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
    exact ContinuousOn.mul (fun y hy => (hasDeriv_h ha hy).continuousAt.continuousWithinAt)
      (cont_hp ha)
  · refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall fun y hy => ?_)
    have hy' : (0:ℝ) < y := hy
    have h1 := h_pos ha hy'
    have h2 := fp_pos ha ha2 hy'
    have h3 := hp_le ha hy'
    rw [norm_mul, norm_of_nonneg h1.le, mul_comm]
    have : ‖hp a y‖ ≤ 2 * y + 2 := by rw [norm_eq_abs, abs_le]; constructor <;> linarith
    gcongr

lemma h_tendsto_top {a : ℝ} (ha : 0 < a) : Tendsto (h a) atTop (𝓝 0) := by
  have h1 : Tendsto (fun y : ℝ => y * exp (-(a / 2) * y)) atTop (𝓝 0) := by
    simpa using tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero 1 (a / 2) (half_pos ha)
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds h1 ?_ ?_
  · filter_upwards [eventually_gt_atTop 0] with y hy using (h_pos ha hy).le
  · filter_upwards [eventually_gt_atTop 0] with y hy using h_le ha hy

/-- The boundary term [h^2] vanishes. -/
lemma boundary {a : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) :
    ∫ y in Ioi (0:ℝ), h a y * hp a y = 1 := by
  have h0 : h a 0 = 0 := by simp [h]
  have hc : ContinuousWithinAt (fun y => h a y ^ 2 / 2) (Ici 0) 0 := by
    have : ContinuousWithinAt (h a) (Ici 0) 0 := by
      unfold ContinuousWithinAt
      rw [h0]
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds
        (tendsto_id.mono_left nhdsWithin_le_nhds) ?_ ?_
      · filter_upwards [self_mem_nhdsWithin] with y hy
        rcases (mem_Ici.1 hy).eq_or_lt with rfl | hy
        · exact h0.ge
        · exact (h_pos ha hy).le
      · filter_upwards [self_mem_nhdsWithin] with y hy
        rcases (mem_Ici.1 hy).eq_or_lt with rfl | hy
        · exact h0.le
        · exact h_le_self ha hy
    exact (this.pow 2).div_const 2
  have := integral_Ioi_of_hasDerivAt_of_tendsto (m := 0) hc
    (f' := fun y => h a y * hp a y) (fun y hy => by
      have := ((hasDeriv_h ha hy).pow 2).div_const 2
      convert! this using 1
      simp; ring) (int_hhp ha ha2)
    (by simpa using ((h_tendsto_top ha).pow 2).div_const 2)
  rw [this, h0]; simp

/-- Delta for every law of the form x = y^2 + h a y, s = y^2, with the integral shown to converge. -/
theorem Delta_thermal {a : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) (mu : ℝ → ℝ)
    (hmu : ∀ y > 0, mu (f a y) = y ^ 2 / f a y) :
    IntegrableOn (fun x => x * (1 - mu x)) (Ioi 0) ∧ Delta mu = 4 * π ^ 4 / (15 * a ^ 4 + 1) := by
  have hinj := (f_strictMono ha ha2).injOn
  have hd : ∀ y ∈ Ioi (0:ℝ), HasDerivWithinAt (f a) (2 * y + hp a y) (Ioi 0) y :=
    fun y hy => (hasDeriv_f ha hy).hasDerivWithinAt
  have hpt : EqOn (fun y => |2 * y + hp a y| • (f a y * (1 - mu (f a y))))
      (fun y => 2 * (y * h a y) + h a y * hp a y) (Ioi 0) := by
    intro y hy
    have hy' : (0:ℝ) < y := hy
    have h1 := h_pos ha hy'
    have h2 : 0 < f a y := by unfold f; positivity
    simp only [smul_eq_mul]
    rw [abs_of_pos (fp_pos ha ha2 hy'), hmu y hy']
    have : f a y * (1 - y ^ 2 / f a y) = h a y := by
      field_simp; unfold f; ring
    rw [this]; ring
  have hi1 : IntegrableOn (fun y => 2 * (y * h a y)) (Ioi 0) := by
    refine Integrable.mono' (int_yh ha) ?_ ?_
    · refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
      intro y hy
      exact (continuousAt_const.mul (continuousAt_id.mul
        (hasDeriv_h ha hy).continuousAt)).continuousWithinAt
    · refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall fun y hy => ?_)
      have hy' : (0:ℝ) < y := hy
      have h1 := h_pos ha hy'
      rw [norm_of_nonneg (by positivity)]
      nlinarith
  have hi2 := int_hhp ha ha2
  constructor
  · rw [← f_image ha, integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi hd hinj]
    exact (hi1.add hi2).congr_fun hpt.symm measurableSet_Ioi
  · unfold Delta
    have e1 : ∫ x in Ioi (0:ℝ), x * (1 - mu x) = ∫ x in f a '' Ioi 0, x * (1 - mu x) := by
      rw [f_image ha]
    rw [e1, integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi hd hinj,
      setIntegral_congr_fun measurableSet_Ioi hpt, integral_add hi1 hi2, boundary ha ha2,
      integral_const_mul]
    have e2 : ∫ y in Ioi (0:ℝ), y * h a y = a * ∫ y in Ioi (0:ℝ), y ^ 3 / (exp (a * y) - 1) := by
      rw [← integral_const_mul]
      refine setIntegral_congr_fun measurableSet_Ioi fun y _ => ?_
      simp only [h]; ring
    rw [e2, bose_integral ha]
    field_simp; ring

/-- Such a mu exists, so the theorem above is not empty. -/
theorem mu_exists {a : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) :
    ∃ mu : ℝ → ℝ, ∀ y > 0, mu (f a y) = y ^ 2 / f a y := by
  refine ⟨fun x => (Function.invFunOn (f a) (Ioi 0) x) ^ 2 / x, fun y hy => ?_⟩
  have hm : f a y ∈ f a '' Ioi 0 := ⟨y, hy, rfl⟩
  have h1 := Function.invFunOn_mem hm
  have h2 := Function.invFunOn_eq hm
  have h3 := (f_strictMono ha ha2).injOn h1 hy h2
  simp only [h3]

/-! ### The classical limit fixes the power and the coefficient -/

lemma power_unique {c p : ℝ} (hc : 0 < c)
    (hlim : Tendsto (fun s : ℝ => √s / (c * s ^ p)) (𝓝[>] 0) (𝓝 1)) : c = 1 ∧ p = 1 := by
  have h1 : Tendsto (fun s : ℝ => s ^ (1 / 2 - p)) (𝓝[>] 0) (𝓝 c) := by
    have := hlim.const_mul c
    rw [mul_one] at this
    refine this.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : (0:ℝ) < s := hs
    have := rpow_pos_of_pos hs' p
    rw [rpow_sub hs', sqrt_eq_rpow]
    field_simp
  have hz : ∀ q : ℝ, 0 < q → Tendsto (fun s : ℝ => s ^ q) (𝓝[>] 0) (𝓝 0) := by
    intro q hq
    have := (continuousAt_rpow_const 0 q (Or.inr hq.le)).tendsto
    rw [zero_rpow hq.ne'] at this
    exact this.mono_left nhdsWithin_le_nhds
  rcases lt_trichotomy (1 / 2 - p) 0 with hq | hq | hq
  · have h2 := h1.mul (hz (-(1 / 2 - p)) (by linarith))
    have h3 : Tendsto (fun s : ℝ => s ^ (1 / 2 - p) * s ^ (-(1 / 2 - p))) (𝓝[>] 0) (𝓝 1) := by
      refine tendsto_const_nhds.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with s hs
      have hs' : (0:ℝ) < s := hs
      rw [← rpow_add hs']; simp
    have := tendsto_nhds_unique h2 h3
    simp at this
  · rw [hq] at h1
    simp only [rpow_zero] at h1
    exact ⟨(tendsto_nhds_unique h1 tendsto_const_nhds), by linarith⟩
  · have := tendsto_nhds_unique h1 (hz _ hq)
    exact absurd this hc.ne'

/-- y (e^y - 1)^(-1) -> 1 as y -> 0+: the classical (Rayleigh-Jeans) limit of the occupation number. -/
lemma em1_ratio : Tendsto (fun y : ℝ => y / (exp y - 1)) (𝓝[>] 0) (𝓝 1) := by
  have h1 : HasDerivAt exp 1 0 := by simpa using Real.hasDerivAt_exp 0
  have h2 := (hasDerivAt_iff_tendsto_slope.1 h1).mono_left
    (nhdsWithin_mono 0 (fun y (hy : y ∈ Ioi (0:ℝ)) => ne_of_gt hy))
  have h3 := h2.inv₀ one_ne_zero
  rw [inv_one] at h3
  refine h3.congr fun y => ?_
  simp [slope_def_field]

lemma arg_tendsto {c p : ℝ} (hc : 0 < c) (hp : 0 < p) :
    Tendsto (fun s : ℝ => c * s ^ p) (𝓝[>] 0) (𝓝[>] 0) := by
  refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
  · have := (continuousAt_rpow_const 0 p (Or.inr hp.le)).tendsto
    rw [zero_rpow hp.ne'] at this
    simpa using (this.mono_left nhdsWithin_le_nhds).const_mul c
  · filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : (0:ℝ) < s := hs
    have := rpow_pos_of_pos hs' p
    exact mem_Ioi.2 (by positivity)

/-- If nu(s) = phi(c s^p), phi(y) y -> 1 and nu(s) sqrt s -> 1, then c = 1 and p = 1/2. -/
lemma fix_argument {phi nu : ℝ → ℝ} {c p : ℝ} (hc : 0 < c) (hp : 0 < p)
    (hphi : Tendsto (fun y => phi y * y) (𝓝[>] 0) (𝓝 1))
    (hnu : ∀ s > 0, nu s = phi (c * s ^ p))
    (hflat : Tendsto (fun s => nu s * √s) (𝓝[>] 0) (𝓝 1)) : c = 1 ∧ p = 1 / 2 := by
  apply power_unique hc
  have h1 := hphi.comp (arg_tendsto hc hp)
  have h2 := hflat.div h1 one_ne_zero
  rw [div_one] at h2
  have hne : ∀ᶠ s in 𝓝[>] (0:ℝ), phi (c * s ^ p) * (c * s ^ p) ≠ 0 :=
    h1.eventually_ne one_ne_zero
  refine h2.congr' ?_
  filter_upwards [self_mem_nhdsWithin, hne] with s hs hs2
  have h3 := left_ne_zero_of_mul hs2
  have h4 := right_ne_zero_of_mul hs2
  simp only [Pi.div_apply, Function.comp]
  rw [hnu s hs]
  field_simp

lemma phi2_lim : Tendsto (fun y : ℝ => (1 + 1 / (exp y - 1)) * y) (𝓝[>] 0) (𝓝 1) := by
  have h1 : Tendsto (fun y : ℝ => y) (𝓝[>] 0) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have := h1.add em1_ratio
  rw [zero_add] at this
  exact this.congr fun y => by ring

lemma coth_eq {y : ℝ} (hy : 0 < y) : cosh y / sinh y = 1 + 2 / (exp (2 * y) - 1) := by
  have h1 := em1_pos (by linarith : (0:ℝ) < 2 * y)
  have h2 : exp (2 * y) = exp y * exp y := by rw [← exp_add]; ring_nf
  have h3 := exp_pos y
  rw [cosh_eq, sinh_eq, exp_neg]
  rw [h2] at h1 ⊢
  have h4 : exp y - (exp y)⁻¹ ≠ 0 := by
    have : exp y * (exp y - (exp y)⁻¹) = exp y * exp y - 1 := by field_simp
    intro h0; rw [h0] at this; linarith
  have h5 : exp y ^ 2 - 1 ≠ 0 := by nlinarith
  field_simp
  ring

lemma phi3_lim : Tendsto (fun y : ℝ => cosh y / sinh y * y) (𝓝[>] 0) (𝓝 1) := by
  have h1 : Tendsto (fun y : ℝ => y) (𝓝[>] 0) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have h2 := em1_ratio.comp (arg_tendsto (c := 2) (p := 1) two_pos one_pos)
  have := h1.add h2
  rw [zero_add] at this
  refine this.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  rw [coth_eq hy]
  simp only [Function.comp, rpow_one]
  ring

/-! ### C2: detailed balance -/

/-- C2. Premises: total response / spontaneous response = 1 + n with n the Bose occupation (`hbal`),
its argument a power of the source, c s^p; flat-curve limit nu -> s^(-1/2) (`hflat`); mu is the same
law read in x (`hmu`). Conclusions: the argument is sqrt s with coefficient one, and Delta = 4 pi^4/15. -/
theorem C2_detailed_balance {nu mu : ℝ → ℝ} {c p : ℝ} (hc : 0 < c) (hp : 0 < p)
    (hbal : ∀ s > 0, nu s = 1 + 1 / (exp (c * s ^ p) - 1))
    (hflat : Tendsto (fun s => nu s * √s) (𝓝[>] 0) (𝓝 1))
    (hmu : ∀ s > 0, mu (s * nu s) = 1 / nu s) :
    (c = 1 ∧ p = 1 / 2) ∧ IntegrableOn (fun x => x * (1 - mu x)) (Ioi 0) ∧
      Delta mu = 2 * π ^ 4 / 15 := by
  have hcp := fix_argument hc hp phi2_lim hbal hflat
  refine ⟨hcp, ?_⟩
  obtain ⟨rfl, rfl⟩ := hcp
  have := Delta_thermal (a := 1) one_pos one_le_two mu (fun y hy => by
    have hE := em1_pos hy
    have h1 := hmu (y ^ 2) (by positivity)
    have h2 := hbal (y ^ 2) (by positivity)
    rw [← sqrt_eq_rpow, sqrt_sq hy.le, one_mul] at h2
    have h3 : y ^ 2 * nu (y ^ 2) = f 1 y := by rw [h2]; simp only [f, h, one_mul]; ring
    have h4 : 0 < nu (y ^ 2) := by rw [h2]; positivity
    rw [h3] at h1
    rw [h1, ← h3]; field_simp)
  simpa using this

theorem C2_kappa : 0.985 < kappaOf (4 * π ^ 4 / 15) ∧ kappaOf (4 * π ^ 4 / 15) < 0.984 := by
  have h1 := pi_gt_d4
  have h2 := pi_lt_d4
  have h0 := pi_pos
  have e : 8 * π / (4 * π ^ 4 / 15) = 30 / π ^ 3 := by field_simp; norm_num
  have l : (3.1415:ℝ) ^ 3 < π ^ 3 := by gcongr
  have u : π ^ 3 < (3.1416:ℝ) ^ 3 := by gcongr
  unfold kappaOf
  rw [e]
  constructor
  · rw [lt_sqrt (by norm_num), lt_div_iff₀ (by positivity)]
    norm_num at u ⊢; linarith
  · rw [sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]
    norm_num at l ⊢; linarith

/-! ### C3: fluctuation-dissipation -/

/-- C3. Premises: total / zero-point fluctuation power = coth of the argument c s^p, the zero-point part
being Newton's; flat-curve limit; mu the same law read in x. -/
theorem C3_fluctuation_dissipation {nu mu : ℝ → ℝ} {c p : ℝ} (hc : 0 < c) (hp : 0 < p)
    (hfdt : ∀ s > 0, nu s = cosh (c * s ^ p) / sinh (c * s ^ p))
    (hflat : Tendsto (fun s => nu s * √s) (𝓝[>] 0) (𝓝 1))
    (hmu : ∀ s > 0, mu (s * nu s) = 1 / nu s) :
    (c = 1 ∧ p = 1 / 2) ∧ IntegrableOn (fun x => x * (1 - mu x)) (Ioi 0) ∧
      Delta mu = π ^ 4 / 15 := by
  have hcp := fix_argument (phi := fun y => cosh y / sinh y) hc hp phi3_lim hfdt hflat
  refine ⟨hcp, ?_⟩
  obtain ⟨rfl, rfl⟩ := hcp
  have := Delta_thermal (a := 2) two_pos le_rfl mu (fun y hy => by
    have hE := em1_pos (by linarith : (0:ℝ) < 2 * y)
    have h1 := hmu (y ^ 2) (by positivity)
    have h2 := hfdt (y ^ 2) (by positivity)
    rw [← sqrt_eq_rpow, sqrt_sq hy.le, one_mul, coth_eq hy] at h2
    have h3 : y ^ 2 * nu (y ^ 2) = f 2 y := by rw [h2]; simp only [f, h]; ring
    have h4 : 0 < nu (y ^ 2) := by rw [h2]; positivity
    rw [h3] at h1
    rw [h1, ← h3]; field_simp)
  refine ⟨this.1, this.2.trans ?_⟩
  ring

theorem C3_kappa : 2.78 < kappaOf (π ^ 4 / 30) ∧ kappaOf (π ^ 4 / 30) < 2.77 := by
  have h1 := pi_gt_d4
  have h2 := pi_lt_d4
  have h0 := pi_pos
  have e : 8 * π / (π ^ 4 / 30) = 240 / π ^ 3 := by field_simp; norm_num
  have l : (3.1415:ℝ) ^ 3 < π ^ 3 := by gcongr
  have u : π ^ 3 < (3.1416:ℝ) ^ 3 := by gcongr
  unfold kappaOf
  rw [e]
  constructor
  · rw [lt_sqrt (by norm_num), lt_div_iff₀ (by positivity)]
    norm_num at u ⊢; linarith
  · rw [sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]
    norm_num at l ⊢; linarith

/-! ### C5: independent increments -/

lemma u_pow {u : ℝ → ℝ} (hmul : ∀ x > 0, ∀ y > 0, u (x + y) = u x * u y) {z : ℝ} (hz : 0 < z) :
    ∀ n : ℕ, u (((n:ℝ) + 1) * z) = u z ^ (n + 1) := by
  intro n
  induction n with
  | zero => simp
  | succ n ih =>
    have e : (((n + 1 : ℕ):ℝ) + 1) * z = ((n:ℝ) + 1) * z + z := by push_cast; ring
    rw [e, hmul _ (by positivity) _ hz, ih]; ring

/-- C5, the law. Premises: the unswitched fraction u = 1 - mu is multiplicative under added
acceleration; deep limit mu/x -> 1. No continuity is assumed. -/
theorem C5_law {mu : ℝ → ℝ}
    (hmul : ∀ x > 0, ∀ y > 0, 1 - mu (x + y) = (1 - mu x) * (1 - mu y))
    (hdeep : Tendsto (fun x => mu x / x) (𝓝[>] 0) (𝓝 1)) :
    ∀ x > 0, mu x = 1 - exp (-(2 * x)) := by
  intro x hx
  have hz : Tendsto (fun n : ℕ => x / (n:ℝ)) atTop (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨tendsto_const_div_atTop_nhds_zero_nat x, ?_⟩
    filter_upwards [eventually_gt_atTop 0] with n hn
    have : (0:ℝ) < n := by exact_mod_cast hn
    exact mem_Ioi.2 (by positivity)
  have h1 : Tendsto (fun n : ℕ => (n:ℝ) * (-mu (x / n))) atTop (𝓝 (-x)) := by
    have := (hdeep.comp hz).const_mul (-x)
    rw [mul_one] at this
    refine this.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    have : (0:ℝ) < n := by exact_mod_cast hn
    simp only [Function.comp]
    field_simp
  have h2 := tendsto_one_add_pow_exp_of_tendsto h1
  have h3 : Tendsto (fun n : ℕ => (1 + -mu (x / n)) ^ n) atTop (𝓝 (1 - mu x)) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hn.ne'
    have hm : (0:ℝ) < (m:ℝ) + 1 := by positivity
    have := u_pow (u := fun x => 1 - mu x) hmul (z := x / ((m:ℝ) + 1)) (by positivity) m
    rw [mul_div_cancel₀ _ hm.ne'] at this
    simp only [Nat.succ_eq_add_one, Nat.cast_add, Nat.cast_one]
    rw [this]; ring
  have := tendsto_nhds_unique h2 h3
  linarith

theorem C5_Delta {mu : ℝ → ℝ}
    (hmul : ∀ x > 0, ∀ y > 0, 1 - mu (x + y) = (1 - mu x) * (1 - mu y))
    (hdeep : Tendsto (fun x => mu x / x) (𝓝[>] 0) (𝓝 1)) :
    IntegrableOn (fun x => x * (1 - mu x)) (Ioi 0) ∧ Delta mu = 1 := by
  have hl := C5_law hmul hdeep
  have he : EqOn (fun x => x * (1 - mu x)) (fun x => x ^ 1 * exp (-1 * x)) (Ioi 0) := by
    intro x hx
    simp only [hl x hx]
    ring_nf
  refine ⟨(int_pow_exp 1 one_pos).congr_fun he.symm measurableSet_Ioi, ?_⟩
  unfold Delta
  rw [setIntegral_congr_fun measurableSet_Ioi he]
  have h1 := integral_rpow_mul_exp_neg_mul_Ioi (a := 2) (r := 1) two_pos one_pos
  rw [Gamma_two] at h1
  have h3 : ∀ y : ℝ, y ^ 1 * exp (-1 * y) = y ^ ((2:ℝ) - 1) * exp (-(1 * y)) := by
    intro y
    rw [show ((2:ℝ) - 1) = ((1:ℕ):ℝ) by norm_num, rpow_natCast, neg_mul]
  simp_rw [h3]
  rw [h1]; simp

theorem C5_kappa : 3.56 < kappaOf 2 ∧ kappaOf 2 < 3.55 := by
  have h1 := pi_gt_d4
  have h2 := pi_lt_d4
  unfold kappaOf
  constructor
  · rw [lt_sqrt (by norm_num)]; norm_num at h1 ⊢; linarith
  · rw [sqrt_lt' (by norm_num)]; norm_num at h2 ⊢; linarith

/-! ### The premises of C2, C3 and C5 can be met -/

lemma arg_half : Tendsto (fun s : ℝ => √s) (𝓝[>] 0) (𝓝[>] 0) := by
  have := arg_tendsto (c := 1) (p := 1 / 2) one_pos (by norm_num)
  refine this.congr fun s => ?_
  rw [one_mul, sqrt_eq_rpow]

theorem C2_premises_met : ∃ nu mu : ℝ → ℝ,
    (∀ s > 0, nu s = 1 + 1 / (exp (1 * s ^ (1 / 3 : ℝ)) - 1)) ∧
    Tendsto (fun s => nu s * √s) (𝓝[>] 0) (𝓝 1) ∧ ∀ s > 0, mu (s * nu s) = 1 / nu s := by
  obtain ⟨mu, hmu⟩ := mu_exists (a := 1) one_pos one_le_two
  refine ⟨fun s => 1 + 1 / (exp (√s) - 1), mu, ?_, phi2_lim.comp arg_half, ?_⟩
  · intro s _; simp only [one_mul, sqrt_eq_rpow]
  · intro s hs
    have hy := sqrt_pos.2 hs
    have hE := em1_pos hy
    have h1 := hmu _ hy
    have h2 : s * (1 + 1 / (exp (√s) - 1)) = f 1 (√s) := by
      simp only [f, h, one_mul, sq_sqrt hs.le]; ring
    simp only
    rw [h2, h1, ← h2, sq_sqrt hs.le]
    have : 0 < 1 + 1 / (exp (√s) - 1) := by positivity
    field_simp

theorem C3_premises_met : ∃ nu mu : ℝ → ℝ,
    (∀ s > 0, nu s = cosh (1 * s ^ (1 / 3 : ℝ)) / sinh (1 * s ^ (1 / 2 : ℝ))) ∧
    Tendsto (fun s => nu s * √s) (𝓝[>] 0) (𝓝 1) ∧ ∀ s > 0, mu (s * nu s) = 1 / nu s := by
  obtain ⟨mu, hmu⟩ := mu_exists (a := 2) two_pos le_rfl
  refine ⟨fun s => cosh (√s) / sinh (√s), mu, ?_, phi3_lim.comp arg_half, ?_⟩
  · intro s _; simp only [one_mul, sqrt_eq_rpow]
  · intro s hs
    have hy := sqrt_pos.2 hs
    have hE := em1_pos (by linarith : (0:ℝ) < 2 * √s)
    have h1 := hmu _ hy
    simp only
    rw [coth_eq hy]
    have h2 : s * (1 + 2 / (exp (2 * √s) - 1)) = f 2 (√s) := by
      simp only [f, h, sq_sqrt hs.le]; ring
    rw [h2, h1, ← h2, sq_sqrt hs.le]
    have : 0 < 1 + 2 / (exp (2 * √s) - 1) := by positivity
    field_simp

theorem C5_premises_met :
    (∀ x > 0, ∀ y > 0, 1 - (1 - exp (-(x + y))) = (1 - (1 - exp (-x))) * (1 - (1 - exp (-y)))) ∧
    Tendsto (fun x : ℝ => (1 - exp (-x)) / x) (𝓝[>] 0) (𝓝 2) := by
  constructor
  · intro x _ y _
    have : exp (-(x + y)) = exp (-x) * exp (-y) := by rw [← exp_add]; ring_nf
    rw [this]; ring
  · have h1 : HasDerivAt (fun x : ℝ => 1 - exp (-x)) 1 0 := by
      have := ((hasDerivAt_neg (0:ℝ)).exp).const_sub 1
      simpa using this
    have h2 := (hasDerivAt_iff_tendsto_slope.1 h1).mono_left
      (nhdsWithin_mono 0 (fun y (hy : y ∈ Ioi (0:ℝ)) => ne_of_gt hy))
    exact h2.congr fun y => by simp [slope_def_field]

end SHO3

/-! Axiom lists for every theorem and lemma -/
#print axioms SHO3.exp_bound
#print axioms SHO3.em1_pos
#print axioms SHO3.h_pos
#print axioms SHO3.h_le
#print axioms SHO3.h_le_self
#print axioms SHO3.hasDeriv_h
#print axioms SHO3.hasDeriv_f
#print axioms SHO3.fp_pos
#print axioms SHO3.hp_le
#print axioms SHO3.f_strictMono
#print axioms SHO3.f_image
#print axioms SHO3.int_pow_exp
#print axioms SHO3.cube_integral
#print axioms SHO3.sum_exp
#print axioms SHO3.zeta4_shift
#print axioms SHO3.bose_integral
#print axioms SHO3.int_yh
#print axioms SHO3.cont_hp
#print axioms SHO3.int_hhp
#print axioms SHO3.h_tendsto_top
#print axioms SHO3.boundary
#print axioms SHO3.Delta_thermal
#print axioms SHO3.mu_exists
#print axioms SHO3.power_unique
#print axioms SHO3.em1_ratio
#print axioms SHO3.arg_tendsto
#print axioms SHO3.fix_argument
#print axioms SHO3.phi2_lim
#print axioms SHO3.coth_eq
#print axioms SHO3.phi3_lim
#print axioms SHO3.C2_detailed_balance
#print axioms SHO3.C2_kappa
#print axioms SHO3.C3_fluctuation_dissipation
#print axioms SHO3.C3_kappa
#print axioms SHO3.u_pow
#print axioms SHO3.C5_law
#print axioms SHO3.C5_Delta
#print axioms SHO3.C5_kappa
#print axioms SHO3.arg_half
#print axioms SHO3.C2_premises_met
#print axioms SHO3.C3_premises_met
#print axioms SHO3.C5_premises_met
