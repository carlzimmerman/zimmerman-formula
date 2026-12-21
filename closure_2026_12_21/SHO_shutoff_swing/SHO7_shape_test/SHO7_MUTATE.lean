import Mathlib

/-!
MUTATED TWIN. The true file is kept; after it, one copy of each main theorem with one wrong constant, sign or exponent and the
same proof. Every copy (suffix _M) must fail; the true ones must not.
SHO7: the algebra behind test M1 (relation R1). Lean certifies that the conclusions follow from the premises; it does not
certify the premises, and nothing here fixes a or derives kappa = 1/2.
The block from `Delta` to `mu_exists` is copied from SHO3.lean (same folder), where Int y^3/(e^y - 1) = pi^4/15 is proved.

Notation: s = gN/a0, y = sqrt s, x = g/a0, law nu(s) = 1 + a/(e^(a sqrt s) - 1), 0 < a <= 2.
-/

open Real Set Filter MeasureTheory Topology

namespace SHO7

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
    ∫ y in Ioi (0:ℝ), y ^ 3 / (exp (a * y) - 1) = π ^ 4 / (15 * a ^ 4) := by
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
    ∫ y in Ioi (0:ℝ), h a y * hp a y = 0 := by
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
    IntegrableOn (fun x => x * (1 - mu x)) (Ioi 0) ∧ Delta mu = 4 * π ^ 4 / (15 * a ^ 3) := by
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


/-! ### Relation R1 -/

/-- Right side of R1. -/
noncomputable def R1rhs (a : ℝ) : ℝ := √(30 / π ^ 3) * a ^ (3 / 2 : ℝ)

/-- The law of the family, as a function of s = gN/a0. -/
noncomputable def nu (a s : ℝ) : ℝ := 1 + a / (exp (a * √s) - 1)

/-- The curve (y^2, f a y) used for Delta is the law nu: x = s nu(s). -/
theorem f_is_law {a s : ℝ} (hs : 0 < s) : f a (√s) = s * nu a s := by
  unfold f h nu; rw [sq_sqrt hs.le]; ring

/-- sqrt(8 pi / Delta) for the family. -/
theorem kappa_family {a : ℝ} (ha : 0 < a) :
    √(8 * π / (4 * π ^ 4 / (15 * a ^ 3))) = R1rhs a := by
  have hp := pi_pos
  have h1 : 8 * π / (4 * π ^ 4 / (15 * a ^ 3)) = 30 / π ^ 3 * a ^ 3 := by
    field_simp; ring
  have h2 : a ^ 3 = (a ^ (3 / 2 : ℝ)) ^ 2 := by
    rw [← rpow_natCast (a ^ (3 / 2 : ℝ)) 2, ← rpow_mul ha.le, ← rpow_natCast a 3]; norm_num
  unfold R1rhs
  rw [h1, h2, sqrt_mul (by positivity), sqrt_sq (by positivity)]

/-- R1 from the premises. `hread` is the offset reading (P1 and P2 of the frozen criteria) in physical units: the
dark-energy density times c^2 is the zero-field energy a0^2 Delta/(8 pi G). It is a hypothesis, not a result. -/
theorem R1_from_reading {a a0 c G rho : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) (h0 : 0 < a0) (hc : 0 < c)
    (hG : 0 < G) (hr : 0 < rho) (mu : ℝ → ℝ) (hmu : ∀ y > 0, mu (f a y) = y ^ 2 / f a y)
    (hread : rho * c ^ 2 = a0 ^ 2 * Delta mu / (8 * π * G)) :
    a0 / (c * √(G * rho)) = R1rhs a := by
  have hp := pi_pos
  rw [(Delta_thermal ha ha2 mu hmu).2] at hread
  rw [← kappa_family ha]
  symm
  rw [sqrt_eq_iff_mul_self_eq (by positivity) (by positivity)]
  have h1 : √(G * rho) * √(G * rho) = G * rho := mul_self_sqrt (by positivity)
  have h2 : a0 / (c * √(G * rho)) * (a0 / (c * √(G * rho))) = a0 ^ 2 / (c ^ 2 * (G * rho)) := by
    rw [div_mul_div_comm]
    congr 1
    · ring
    · calc c * √(G * rho) * (c * √(G * rho)) = c ^ 2 * (√(G * rho) * √(G * rho)) := by ring
        _ = c ^ 2 * (G * rho) := by rw [h1]
  rw [h2]
  have h3 : c ^ 2 * (G * rho) = G * (a0 ^ 2 * (4 * π ^ 4 / (15 * a ^ 3)) / (8 * π * G)) := by
    rw [← hread]; ring
  rw [h3]; field_simp

/-- The right side of R1 rises strictly with a. -/
theorem R1_strictMono : StrictMonoOn R1rhs (Ioi 0) := by
  intro a ha b _ hab
  have hp := pi_pos
  unfold R1rhs
  exact mul_lt_mul_of_pos_left (rpow_lt_rpow (le_of_lt ha) hab (by norm_num)) (sqrt_pos.2 (by positivity))

/-- Under R1, at fixed c, G, rho, the pair (a, a0) has one free number: equal a0 exactly when equal a. -/
theorem R1_one_to_one {a b a0 b0 c G rho : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hG : 0 < G) (hr : 0 < rho) (h1 : a0 / (c * √(G * rho)) = R1rhs a)
    (h2 : b0 / (c * √(G * rho)) = R1rhs b) : a0 = b0 ↔ a = b := by
  have hs : 0 < √(G * rho) := sqrt_pos.2 (by positivity)
  constructor
  · intro h
    exact R1_strictMono.injOn ha hb (by rw [← h1, ← h2, h])
  · intro h
    rw [← h, ← h1] at h2
    have hd : c * √(G * rho) ≠ 0 := by positivity
    field_simp at h2; linarith

/-- The inverse of R1: a from the measured ratio k = a0/(c sqrt(G rho)). -/
theorem R1_inverse {a k : ℝ} (ha : 0 < a) (hk : k = R1rhs a) : a ^ 3 = k ^ 2 * π ^ 3 / 30 := by
  have hp := pi_pos
  have h2 : (a ^ (3 / 2 : ℝ)) ^ 2 = a ^ 3 := by
    rw [← rpow_natCast (a ^ (3 / 2 : ℝ)) 2, ← rpow_mul ha.le, ← rpow_natCast a 3]; norm_num
  rw [hk]; unfold R1rhs
  rw [mul_pow, sq_sqrt (by positivity), h2]; field_simp

/-! ### Shape at small s -/

lemma quad_lim : Tendsto (fun t : ℝ => (exp t - 1 - t) / t ^ 2) (𝓝[>] 0) (𝓝 (1 / 2)) := by
  have hb : ∀ᶠ t : ℝ in 𝓝[>] 0, |(exp t - 1 - t) / t ^ 2 - 1 / 2| ≤ t := by
    filter_upwards [Ioo_mem_nhdsGT (show (0:ℝ) < 1 by norm_num)] with t ht
    have ht0 : 0 < t := ht.1
    have h1 := Real.exp_bound (x := t) (by rw [abs_of_pos ht0]; exact ht.2.le) (n := 3) (by norm_num)
    simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h1
    norm_num [Nat.factorial] at h1
    rw [abs_of_pos ht0] at h1
    have h2 : (exp t - 1 - t) / t ^ 2 - 1 / 2 = (exp t - (1 + t + t ^ 2 / 2)) / t ^ 2 := by
      field_simp; ring
    rw [h2, abs_div, abs_of_pos (show (0:ℝ) < t ^ 2 by positivity), div_le_iff₀ (by positivity)]
    have h3 : 0 < t ^ 3 := by positivity
    nlinarith
  have h0 : Tendsto (fun t : ℝ => t) (𝓝[>] 0) (𝓝 0) := tendsto_id.mono_left nhdsWithin_le_nhds
  have := squeeze_zero_norm' (f := fun t : ℝ => (exp t - 1 - t) / t ^ 2 - 1 / 2)
    (by simpa only [Real.norm_eq_abs] using hb) h0
  have h2 := this.add_const (1 / 2)
  rw [zero_add] at h2
  exact h2.congr fun t => by ring

lemma em1_lim : Tendsto (fun t : ℝ => t / (exp t - 1)) (𝓝[>] 0) (𝓝 1) := by
  have h1 : Tendsto (fun t : ℝ => 1 + t * ((exp t - 1 - t) / t ^ 2)) (𝓝[>] 0) (𝓝 (1 + 0 * (1 / 2))) :=
    ((tendsto_id.mono_left nhdsWithin_le_nhds).mul quad_lim).const_add 1
  have h2 := h1.inv₀ (by norm_num)
  norm_num at h2
  refine h2.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with t ht
  have ht0 : 0 < t := ht
  have := em1_pos ht0
  rw [← one_div, div_eq_div_iff (by
    have : 1 + t * ((exp t - 1 - t) / t ^ 2) = (exp t - 1) / t := by field_simp; ring
    rw [this]; positivity) this.ne']
  field_simp; ring

/-- Next term of the law at small s: nu(s) - 1/sqrt s tends to 1 - a/2. -/
theorem small_s {a : ℝ} (ha : 0 < a) :
    Tendsto (fun s : ℝ => nu a s - 1 / √s) (𝓝[>] 0) (𝓝 (1 - a / 2)) := by
  have hy : Tendsto (fun s : ℝ => a * √s) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun s : ℝ => a * √s) (𝓝 0) (𝓝 (a * √0)) :=
        (continuous_const.mul continuous_sqrt).tendsto 0
      simpa using this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with s hs
      have : 0 < √s := sqrt_pos.2 hs
      exact mul_pos ha this
  have h1 := ((quad_lim.mul em1_lim).const_mul (-a)).const_add 1
  have h2 := h1.comp hy
  have e : 1 + -a * (1 / 2 * 1) = 1 - a / 2 := by ring
  rw [e] at h2
  refine h2.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  have hr : 0 < √s := sqrt_pos.2 hs
  have h3 := em1_pos (mul_pos ha hr)
  simp only [Function.comp, nu]
  field_simp; ring

/-! ### Mutated copies, each must fail by itself -/

theorem bose_integral_M {a : ℝ} (ha : 0 < a) :
    ∫ y in Ioi (0:ℝ), y ^ 3 / (exp (a * y) - 1) = π ^ 4 / (16 * a ^ 4) := by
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

theorem Delta_thermal_M {a : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) (mu : ℝ → ℝ)
    (hmu : ∀ y > 0, mu (f a y) = y ^ 2 / f a y) :
    IntegrableOn (fun x => x * (1 - mu x)) (Ioi 0) ∧ Delta mu = 4 * π ^ 4 / (15 * a ^ 2) := by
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

theorem mu_exists_M {a : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) :
    ∃ mu : ℝ → ℝ, ∀ y > 0, mu (f a y) = 2 * y ^ 2 / f a y := by
  refine ⟨fun x => (Function.invFunOn (f a) (Ioi 0) x) ^ 2 / x, fun y hy => ?_⟩
  have hm : f a y ∈ f a '' Ioi 0 := ⟨y, hy, rfl⟩
  have h1 := Function.invFunOn_mem hm
  have h2 := Function.invFunOn_eq hm
  have h3 := (f_strictMono ha ha2).injOn h1 hy h2
  simp only [h3]

theorem f_is_law_M {a s : ℝ} (hs : 0 < s) : f a (√s) = s * nu a (2 * s) := by
  unfold f h nu; rw [sq_sqrt hs.le]; ring

theorem kappa_family_M {a : ℝ} (ha : 0 < a) :
    √(8 * π / (4 * π ^ 4 / (15 * a ^ 3))) = 2 * R1rhs a := by
  have hp := pi_pos
  have h1 : 8 * π / (4 * π ^ 4 / (15 * a ^ 3)) = 30 / π ^ 3 * a ^ 3 := by
    field_simp; ring
  have h2 : a ^ 3 = (a ^ (3 / 2 : ℝ)) ^ 2 := by
    rw [← rpow_natCast (a ^ (3 / 2 : ℝ)) 2, ← rpow_mul ha.le, ← rpow_natCast a 3]; norm_num
  unfold R1rhs
  rw [h1, h2, sqrt_mul (by positivity), sqrt_sq (by positivity)]

theorem R1_from_reading_M {a a0 c G rho : ℝ} (ha : 0 < a) (ha2 : a ≤ 2) (h0 : 0 < a0) (hc : 0 < c)
    (hG : 0 < G) (hr : 0 < rho) (mu : ℝ → ℝ) (hmu : ∀ y > 0, mu (f a y) = y ^ 2 / f a y)
    (hread : rho * c ^ 2 = a0 ^ 2 * Delta mu / (8 * π * G)) :
    a0 / (c * √(G * rho)) = √(30 / π ^ 3) * a ^ (1 / 2 : ℝ) := by
  have hp := pi_pos
  rw [(Delta_thermal ha ha2 mu hmu).2] at hread
  rw [← kappa_family ha]
  symm
  rw [sqrt_eq_iff_mul_self_eq (by positivity) (by positivity)]
  have h1 : √(G * rho) * √(G * rho) = G * rho := mul_self_sqrt (by positivity)
  have h2 : a0 / (c * √(G * rho)) * (a0 / (c * √(G * rho))) = a0 ^ 2 / (c ^ 2 * (G * rho)) := by
    rw [div_mul_div_comm]
    congr 1
    · ring
    · calc c * √(G * rho) * (c * √(G * rho)) = c ^ 2 * (√(G * rho) * √(G * rho)) := by ring
        _ = c ^ 2 * (G * rho) := by rw [h1]
  rw [h2]
  have h3 : c ^ 2 * (G * rho) = G * (a0 ^ 2 * (4 * π ^ 4 / (15 * a ^ 3)) / (8 * π * G)) := by
    rw [← hread]; ring
  rw [h3]; field_simp

theorem R1_strictMono_M : StrictAntiOn R1rhs (Ioi 0) := by
  intro a ha b _ hab
  have hp := pi_pos
  unfold R1rhs
  exact mul_lt_mul_of_pos_left (rpow_lt_rpow (le_of_lt ha) hab (by norm_num)) (sqrt_pos.2 (by positivity))

theorem R1_one_to_one_M {a b a0 b0 c G rho : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hG : 0 < G) (hr : 0 < rho) (h1 : a0 / (c * √(G * rho)) = R1rhs a)
    (h2 : b0 / (c * √(G * rho)) = R1rhs b) : a0 = b0 ↔ a = 2 * b := by
  have hs : 0 < √(G * rho) := sqrt_pos.2 (by positivity)
  constructor
  · intro h
    exact R1_strictMono.injOn ha hb (by rw [← h1, ← h2, h])
  · intro h
    rw [← h, ← h1] at h2
    have hd : c * √(G * rho) ≠ 0 := by positivity
    field_simp at h2; linarith

theorem R1_inverse_M {a k : ℝ} (ha : 0 < a) (hk : k = R1rhs a) : a ^ 3 = k ^ 2 * π ^ 3 / 15 := by
  have hp := pi_pos
  have h2 : (a ^ (3 / 2 : ℝ)) ^ 2 = a ^ 3 := by
    rw [← rpow_natCast (a ^ (3 / 2 : ℝ)) 2, ← rpow_mul ha.le, ← rpow_natCast a 3]; norm_num
  rw [hk]; unfold R1rhs
  rw [mul_pow, sq_sqrt (by positivity), h2]; field_simp

theorem small_s_M {a : ℝ} (ha : 0 < a) :
    Tendsto (fun s : ℝ => nu a s - 1 / √s) (𝓝[>] 0) (𝓝 (1 - a)) := by
  have hy : Tendsto (fun s : ℝ => a * √s) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun s : ℝ => a * √s) (𝓝 0) (𝓝 (a * √0)) :=
        (continuous_const.mul continuous_sqrt).tendsto 0
      simpa using this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with s hs
      have : 0 < √s := sqrt_pos.2 hs
      exact mul_pos ha this
  have h1 := ((quad_lim.mul em1_lim).const_mul (-a)).const_add 1
  have h2 := h1.comp hy
  have e : 1 + -a * (1 / 2 * 1) = 1 - a / 2 := by ring
  rw [e] at h2
  refine h2.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  have hr : 0 < √s := sqrt_pos.2 hs
  have h3 := em1_pos (mul_pos ha hr)
  simp only [Function.comp, nu]
  field_simp; ring

#print axioms SHO7.bose_integral_M
#print axioms SHO7.Delta_thermal_M
#print axioms SHO7.mu_exists_M
#print axioms SHO7.f_is_law_M
#print axioms SHO7.kappa_family_M
#print axioms SHO7.R1_from_reading_M
#print axioms SHO7.R1_strictMono_M
#print axioms SHO7.R1_one_to_one_M
#print axioms SHO7.R1_inverse_M
#print axioms SHO7.small_s_M

end SHO7
