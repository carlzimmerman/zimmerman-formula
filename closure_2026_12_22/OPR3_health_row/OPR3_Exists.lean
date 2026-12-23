import OPR3_Abstract

/-!
# OPR3, part A6: finite-energy waves exist for all finite-energy data

B = J J* is the bounded inverse of 1 + A (A the operator of the form). With b in [0,1] standing for B and
om(b) = sqrt((1-b)/b) for sqrt(A), the functions b cos(t om), b om sin(t om) are continuous on [0,1], so Mathlib's
continuous functional calculus for the bounded self-adjoint B builds the waves on a dense set of data. The bound
`wave_bound` (energy conservation) passes to all data. No unbounded operator is needed.
-/

open Set Filter Topology MeasureTheory
open scoped InnerProduct

noncomputable section

namespace OPR3

/-! ## scalar functions of b -/

def om (b : ℝ) : ℝ := Real.sqrt ((1 - b) / b)
def h0 (t b : ℝ) : ℝ := b * Real.cos (t * om b)
def h1 (t b : ℝ) : ℝ := -(Real.sqrt (b * (1 - b))) * Real.sin (t * om b)
def g0 (t b : ℝ) : ℝ := b * h1 t b
def g1 (t b : ℝ) : ℝ := -((1 - b) * h0 t b)

theorem cont_damped {q θ : ℝ → ℝ} (hq : Continuous q) (hq0 : q 0 = 0) (h1 : ∀ b, |θ b| ≤ 1)
    (hθ : ContinuousOn θ (Ioi 0)) : ContinuousOn (fun b => q b * θ b) (Icc 0 1) := by
  intro b hb
  rcases eq_or_lt_of_le hb.1 with h | h
  · subst h
    refine ContinuousAt.continuousWithinAt ?_
    unfold ContinuousAt
    beta_reduce
    rw [hq0, zero_mul]
    refine squeeze_zero_norm (a := fun b => |q b|) (fun b => ?_) ?_
    · rw [Real.norm_eq_abs, abs_mul]
      exact mul_le_of_le_one_right (abs_nonneg _) (h1 b)
    · simpa [hq0] using (hq.abs).tendsto 0
  · exact (hq.continuousAt.mul (hθ.continuousAt (Ioi_mem_nhds h))).continuousWithinAt

theorem cont_om : ContinuousOn om (Ioi 0) := by
  unfold om
  exact ((continuousOn_const.sub continuousOn_id).div continuousOn_id fun b hb => (ne_of_gt hb)).sqrt

theorem cont_h0 (t : ℝ) : ContinuousOn (h0 t) (Icc 0 1) :=
  cont_damped continuous_id rfl (fun _ => Real.abs_cos_le_one _)
    (Real.continuous_cos.comp_continuousOn (continuousOn_const.mul cont_om))

theorem cont_h1 (t : ℝ) : ContinuousOn (h1 t) (Icc 0 1) :=
  cont_damped (q := fun b => -(Real.sqrt (b * (1 - b)))) (by fun_prop) (by simp) (fun _ => Real.abs_sin_le_one _)
    (Real.continuous_sin.comp_continuousOn (continuousOn_const.mul cont_om))

theorem cont_g0 (t : ℝ) : ContinuousOn (g0 t) (Icc 0 1) := continuousOn_id.mul (cont_h1 t)
theorem cont_g1 (t : ℝ) : ContinuousOn (g1 t) (Icc 0 1) :=
  ((continuousOn_const.sub continuousOn_id).mul (cont_h0 t)).neg

theorem om_facts {b : ℝ} (hb : b ∈ Icc (0 : ℝ) 1) :
    0 ≤ om b ∧ b * om b = Real.sqrt (b * (1 - b)) ∧ (0 < b → b * om b ^ 2 = 1 - b) := by
  refine ⟨Real.sqrt_nonneg _, ?_, fun h => ?_⟩
  · rcases eq_or_lt_of_le hb.1 with h | h
    · simp [← h]
    · unfold om
      conv_lhs => rw [← Real.sqrt_sq hb.1]
      rw [← Real.sqrt_mul (sq_nonneg b)]
      congr 1
      rw [Real.sqrt_sq hb.1]
      field_simp
  · unfold om
    rw [Real.sq_sqrt (div_nonneg (by linarith [hb.2]) h.le)]
    field_simp

theorem sin_sub_self_le (y : ℝ) : |Real.sin y - y| ≤ 2 * y ^ 2 := by
  rcases le_or_gt |y| 1 with h | h
  · have h3 := Real.sin_bound h
    have h4 : |Real.sin y - y| ≤ |Real.sin y - (y - y ^ 3 / 6)| + |y ^ 3 / 6| := by
      have := abs_sub (Real.sin y - (y - y ^ 3 / 6)) (y ^ 3 / 6)
      have e : Real.sin y - (y - y ^ 3 / 6) - y ^ 3 / 6 = Real.sin y - y := by ring
      rwa [e] at this
    have h5 : |y ^ 3 / 6| = |y| ^ 3 / 6 := by rw [abs_div, abs_pow]; norm_num
    have h6 : |y| ^ 2 = y ^ 2 := sq_abs y
    have h7 : |y| ^ 3 ≤ y ^ 2 := by rw [← h6]; nlinarith [abs_nonneg y, sq_nonneg |y|]
    have h8 : |y| ^ 4 ≤ y ^ 2 := by rw [← h6]; nlinarith [abs_nonneg y, sq_nonneg |y|, pow_nonneg (abs_nonneg y) 3]
    nlinarith [sq_nonneg y, h3, h4, h5]
  · have h2 : |Real.sin y| ≤ |y| := Real.abs_sin_le_abs
    have := abs_sub (Real.sin y) y
    have h6 : |y| ^ 2 = y ^ 2 := sq_abs y
    nlinarith

theorem one_sub_cos_le (y : ℝ) : |Real.cos y - 1| ≤ y ^ 2 := by
  rw [abs_le]
  have := Real.one_sub_sq_div_two_le_cos (x := y)
  constructor
  · nlinarith [sq_nonneg y]
  · nlinarith [Real.cos_le_one y, sq_nonneg y]

theorem cos_taylor (x y : ℝ) : |Real.cos (x + y) - Real.cos x + y * Real.sin x| ≤ 3 * y ^ 2 := by
  have e : Real.cos (x + y) - Real.cos x + y * Real.sin x =
      Real.cos x * (Real.cos y - 1) - Real.sin x * (Real.sin y - y) := by rw [Real.cos_add]; ring
  rw [e]
  refine (abs_sub _ _).trans ?_
  rw [abs_mul, abs_mul]
  have h1 := mul_le_mul (Real.abs_cos_le_one x) (one_sub_cos_le y) (abs_nonneg _) zero_le_one
  have h2 := mul_le_mul (Real.abs_sin_le_one x) (sin_sub_self_le y) (abs_nonneg _) zero_le_one
  linarith

theorem sin_taylor (x y : ℝ) : |Real.sin (x + y) - Real.sin x - y * Real.cos x| ≤ 3 * y ^ 2 := by
  have e : Real.sin (x + y) - Real.sin x - y * Real.cos x =
      Real.sin x * (Real.cos y - 1) + Real.cos x * (Real.sin y - y) := by rw [Real.sin_add]; ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  have h1 := mul_le_mul (Real.abs_sin_le_one x) (one_sub_cos_le y) (abs_nonneg _) zero_le_one
  have h2 := mul_le_mul (Real.abs_cos_le_one x) (sin_sub_self_le y) (abs_nonneg _) zero_le_one
  linarith

theorem h0_taylor {b : ℝ} (hb : b ∈ Icc (0 : ℝ) 1) (t s : ℝ) :
    |h0 (t + s) b - h0 t b - s * h1 t b| ≤ 3 * s ^ 2 := by
  obtain ⟨hw, e1, e2⟩ := om_facts hb
  rcases eq_or_lt_of_le hb.1 with h | h
  · rw [← h]; simp [h0, h1]; positivity
  have e : h0 (t + s) b - h0 t b - s * h1 t b = b * (Real.cos (t * om b + s * om b) - Real.cos (t * om b) +
      s * om b * Real.sin (t * om b)) := by unfold h0 h1; rw [← e1, add_mul]; ring
  rw [e, abs_mul, abs_of_pos h]
  calc _ ≤ b * (3 * (s * om b) ^ 2) := mul_le_mul_of_nonneg_left (cos_taylor _ _) h.le
    _ = 3 * s ^ 2 * (b * om b ^ 2) := by ring
    _ ≤ 3 * s ^ 2 * 1 := by rw [e2 h]; exact mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    _ = _ := mul_one _

theorem g0_taylor {b : ℝ} (hb : b ∈ Icc (0 : ℝ) 1) (t s : ℝ) :
    |g0 (t + s) b - g0 t b - s * g1 t b| ≤ 3 * s ^ 2 := by
  obtain ⟨hw, e1, e2⟩ := om_facts hb
  rcases eq_or_lt_of_le hb.1 with h | h
  · rw [← h]; simp [g0, h0, h1, g1]; positivity
  have e : g0 (t + s) b - g0 t b - s * g1 t b = -(b * (b * om b)) * (Real.sin (t * om b + s * om b) -
      Real.sin (t * om b) - s * om b * Real.cos (t * om b)) := by
    unfold g0 g1 h0 h1; rw [← e1, ← e2 h, add_mul]; ring
  have h3 : b * om b ≤ 1 := by
    rw [e1]; exact Real.sqrt_le_one.2 (by nlinarith [hb.1, hb.2])
  have h4 : 0 ≤ b * om b := mul_nonneg h.le hw
  rw [e, abs_mul, abs_neg, abs_of_nonneg (mul_nonneg h.le h4)]
  calc _ ≤ b * (b * om b) * (3 * (s * om b) ^ 2) := mul_le_mul_of_nonneg_left (sin_taylor _ _) (by positivity)
    _ = 3 * s ^ 2 * ((b * om b) * (b * om b ^ 2)) := by ring
    _ ≤ 3 * s ^ 2 * (1 * 1) := by
        refine mul_le_mul_of_nonneg_left (mul_le_mul h3 ?_ ?_ zero_le_one) (by positivity)
        · rw [e2 h]; linarith
        · rw [e2 h]; linarith [hb.2]
    _ = _ := by ring

/-! ## functions of B -/

variable {V H : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V] [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  [CompleteSpace V] [CompleteSpace H]

theorem hasDeriv_cfc {B : H →L[ℂ] H} (_hB : IsSelfAdjoint B) (hs : spectrum ℝ B ⊆ Icc 0 1) {F F' : ℝ → ℝ → ℝ}
    (hF : ∀ t, ContinuousOn (F t) (Icc 0 1)) (hF' : ∀ t, ContinuousOn (F' t) (Icc 0 1))
    (hT : ∀ b ∈ Icc (0 : ℝ) 1, ∀ t s, |F (t + s) b - F t b - s * F' t b| ≤ 3 * s ^ 2) (t : ℝ) :
    HasDerivAt (fun t => cfc (F t) B) (cfc (F' t) B) t := by
  rw [hasDerivAt_iff_isLittleO_nhds_zero]
  refine Asymptotics.IsBigO.trans_isLittleO (g := fun s : ℝ => s ^ 2) ?_ ?_
  · refine Asymptotics.IsBigO.of_bound 3 (.of_forall fun s => ?_)
    have c1 := (hF (t + s)).mono hs
    have c2 := (hF t).mono hs
    have c3 := (hF' t).mono hs
    rw [← cfc_sub (F (t + s)) (F t) B c1 c2, ← cfc_const_mul s (F' t) B c3,
      ← cfc_sub (fun b => F (t + s) b - F t b) (fun b => s * F' t b) B (c1.sub c2) (continuousOn_const.mul c3)]
    refine norm_cfc_le (by positivity) fun b hb => ?_
    rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (sq_nonneg s)]
    exact hT b (hs hb) t s
  · simpa [pow_two] using (Asymptotics.isLittleO_pow_id (𝕜 := ℝ) (n := 2) one_lt_two)

variable (J : V →L[ℂ] H)

/-- (1 + A)^{-1} -/
def Bop : H →L[ℂ] H := J ∘L J.adjoint

theorem Bop_sa : IsSelfAdjoint (Bop J) := (ContinuousLinearMap.isPositive_self_comp_adjoint J).isSelfAdjoint

variable {J}

theorem Bop_spec (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) : spectrum ℝ (Bop J) ⊆ Icc 0 1 := by
  intro b hb
  have h0 : 0 ≤ Bop J := ContinuousLinearMap.nonneg_iff_isPositive.2 (ContinuousLinearMap.isPositive_self_comp_adjoint J)
  have hn : ‖J‖ ≤ 1 := J.opNorm_le_bound zero_le_one fun v => by simpa using hJ v
  have hBn : ‖Bop J‖ ≤ 1 := by
    refine (ContinuousLinearMap.opNorm_comp_le _ _).trans ?_
    rw [LinearIsometryEquiv.norm_map]
    exact mul_le_one₀ hn (norm_nonneg _) hn
  refine ⟨spectrum_nonneg_of_nonneg h0 hb, ?_⟩
  have := spectrum.norm_le_norm_mul_of_mem hb
  have h1 : ‖(1 : H →L[ℂ] H)‖ ≤ 1 := ContinuousLinearMap.norm_id_le
  have h2 : ‖b‖ ≤ 1 := this.trans (mul_le_one₀ hBn (norm_nonneg _) h1)
  exact (le_abs_self b).trans h2

/-- the wave with data u(0) = J* B f, u_t(0) = 0 -/
theorem cos_wave (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (f : H) :
    ∃ (u : ℝ → V) (w : ℝ → H), Wave J u w ∧ u 0 = J.adjoint (Bop J f) ∧ w 0 = 0 := by
  have hB := Bop_sa J
  have hs := Bop_spec hJ
  have ev : ∀ {F : ℝ → H →L[ℂ] H} {F' : H →L[ℂ] H} {t : ℝ}, HasDerivAt F F' t →
      HasDerivAt (fun s => F s f) (F' f) t := fun {F F' t} h =>
    ((ContinuousLinearMap.apply ℂ H f).restrictScalars ℝ).hasFDerivAt.comp_hasDerivAt t h
  have d0 : ∀ t, HasDerivAt (fun t => cfc (h0 t) (Bop J) f) (cfc (h1 t) (Bop J) f) t := fun t =>
    ev (hasDeriv_cfc hB hs cont_h0 cont_h1 (fun b hb t s => h0_taylor hb t s) t)
  have d1 : ∀ t, HasDerivAt (fun t => cfc (g0 t) (Bop J) f) (cfc (g1 t) (Bop J) f) t := fun t =>
    ev (hasDeriv_cfc hB hs cont_g0 cont_g1 (fun b hb t s => g0_taylor hb t s) t)
  have eB : cfc (fun b : ℝ => b) (Bop J) = Bop J := cfc_id' ℝ (Bop J)
  have m0 : ∀ t, cfc (g0 t) (Bop J) f = Bop J (cfc (h1 t) (Bop J) f) := fun t => by
    have : cfc (g0 t) (Bop J) = cfc (fun b : ℝ => b) (Bop J) * cfc (h1 t) (Bop J) :=
      cfc_mul (fun b : ℝ => b) (h1 t) (Bop J) continuousOn_id ((cont_h1 t).mono hs)
    rw [this, eB]; rfl
  have m1 : ∀ t, cfc (g1 t) (Bop J) f = -(cfc (h0 t) (Bop J) f - Bop J (cfc (h0 t) (Bop J) f)) := fun t => by
    have e : g1 t = fun b => b * h0 t b - h0 t b := funext fun b => by unfold g1; ring
    have c0 := (cont_h0 t).mono hs
    have : cfc (g1 t) (Bop J) = cfc (fun b : ℝ => b) (Bop J) * cfc (h0 t) (Bop J) - cfc (h0 t) (Bop J) := by
      rw [e, cfc_sub (fun b => b * h0 t b) (h0 t) (Bop J) (continuousOn_id.mul c0) c0,
        cfc_mul (fun b : ℝ => b) (h0 t) (Bop J) continuousOn_id c0]
    rw [this, eB]
    simp
  refine ⟨fun t => J.adjoint (cfc (h0 t) (Bop J) f), fun t => cfc (g0 t) (Bop J) f, ⟨?_, ?_, ?_, ?_⟩, ?_, ?_⟩
  · exact J.adjoint.continuous.comp (continuous_iff_continuousAt.2 fun t => (d0 t).continuousAt)
  · exact continuous_iff_continuousAt.2 fun t => (d1 t).continuousAt
  · intro t
    rw [m0]
    exact ((Bop J).restrictScalars ℝ).hasFDerivAt.comp_hasDerivAt t (d0 t)
  · intro φ t
    have := (hasDerivAt_const t (J φ)).inner ℂ (d1 t)
    refine this.congr_deriv ?_
    rw [m1, ContinuousLinearMap.adjoint_inner_right]
    simp [inner_sub_right, Bop]
  · have : h0 0 = fun b => b := funext fun b => by simp [h0]
    simp only [this, eB]
  · have : g0 0 = fun _ => 0 := funext fun b => by simp [g0, h1]
    simp [this]

/-- the wave with data u(0) = 0, u_t(0) = B B g: the time integral of a cosine wave -/
theorem sin_wave (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (g : H) :
    ∃ (u : ℝ → V) (w : ℝ → H), Wave J u w ∧ u 0 = 0 ∧ w 0 = Bop J (Bop J g) := by
  obtain ⟨u, w, h, hu, hw⟩ := cos_wave hJ g
  have hP := prim_hasDeriv h.cont_u
  refine ⟨prim u, fun t => J (u t), ⟨continuous_iff_continuousAt.2 fun t => (hP t).continuousAt,
    J.continuous.comp h.cont_u, fun t => ((J.restrictScalars ℝ).hasFDerivAt.comp_hasDerivAt t (hP t)), ?_⟩, ?_, ?_⟩
  · intro φ t
    refine ((hasDerivAt_const t (J φ)).inner ℂ (h.vel t)).congr_deriv ?_
    have := weak_integrated h φ t
    rw [hw, inner_zero_right] at this
    rw [inner_zero_left, add_zero]
    linear_combination this
  · simp [prim]
  · simp [hu, Bop]

theorem tlu_of_bound {E : Type*} [NormedAddCommGroup E] {F : ℕ → ℝ → E} {f : ℝ → E} {e : ℕ → ℝ} {C : ℝ}
    (hC : 0 ≤ C) (he : Tendsto e atTop (𝓝 0)) (hb : ∀ n t, ‖F n t - f t‖ ≤ C * (2 + |t|) * e n) :
    TendstoLocallyUniformlyOn F f atTop univ := by
  rw [Metric.tendstoLocallyUniformlyOn_iff]
  intro ε hε x _
  refine ⟨Metric.ball x 1, by simpa using Metric.ball_mem_nhds x one_pos, ?_⟩
  have h2 : Tendsto (fun n => C * (3 + |x|) * |e n|) atTop (𝓝 0) := by simpa using he.abs.const_mul (C * (3 + |x|))
  filter_upwards [h2.eventually (gt_mem_nhds hε)] with n hn y hy
  rw [dist_comm, dist_eq_norm]
  refine (hb n y).trans_lt (lt_of_le_of_lt ?_ hn)
  have h3 : |y| ≤ 1 + |x| := by
    have h4 : |y - x| < 1 := by simpa [Real.dist_eq] using hy
    have := abs_add_le (y - x) x
    rw [sub_add_cancel] at this
    linarith
  calc C * (2 + |y|) * e n ≤ C * (2 + |y|) * |e n| := mul_le_mul_of_nonneg_left (le_abs_self _) (by positivity)
    _ ≤ C * (3 + |x|) * |e n| :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (by linarith) hC) (abs_nonneg _)

omit [CompleteSpace V] [CompleteSpace H] in
/-- waves are closed under limits that are uniform on bounded times -/
theorem wave_limit {U : ℕ → ℝ → V} {W : ℕ → ℝ → H} {u : ℝ → V} {w : ℝ → H} {e : ℕ → ℝ} (hJ : ∀ v, ‖J v‖ ≤ ‖v‖)
    (h : ∀ n, Wave J (U n) (W n)) (he : Tendsto e atTop (𝓝 0)) (h1 : ∀ n t, ‖U n t - u t‖ ≤ 1 * (2 + |t|) * e n)
    (h2 : ∀ n t, ‖W n t - w t‖ ≤ 1 * (2 + |t|) * e n) : Wave J u w := by
  have t1 := tlu_of_bound zero_le_one he h1
  have t2 := tlu_of_bound zero_le_one he h2
  refine ⟨?_, ?_, fun t => ?_, fun φ t => ?_⟩
  · exact continuousOn_univ.1 (t1.continuousOn (.of_forall fun n => (h n).cont_u.continuousOn))
  · exact continuousOn_univ.1 (t2.continuousOn (.of_forall fun n => (h n).cont_w.continuousOn))
  · refine hasDerivAt_of_tendstoLocallyUniformlyOn isOpen_univ t2 (.of_forall fun n s _ => (h n).vel s)
      (fun s _ => ?_) (mem_univ t)
    exact (J.continuous.tendsto _).comp (t1.tendsto_at (mem_univ s))
  · refine hasDerivAt_of_tendstoLocallyUniformlyOn (f := fun n s => inner ℂ (J φ) (W n s))
      (g := fun s => inner ℂ (J φ) (w s)) (g' := fun s => -(inner ℂ φ (u s) - inner ℂ (J φ) (J (u s))))
      (f' := fun n s => -(inner ℂ φ (U n s) - inner ℂ (J φ) (J (U n s)))) isOpen_univ
      (tlu_of_bound (e := e) (C := 2 * ‖φ‖) (by positivity) he fun n s => ?_)
      (.of_forall fun n s _ => (h n).weak φ s) (fun s _ => ?_) (mem_univ t)
    · have e1 : -(inner ℂ φ (U n s) - inner ℂ (J φ) (J (U n s))) - -(inner ℂ φ (u s) - inner ℂ (J φ) (J (u s))) =
          inner ℂ (J φ) (J (U n s - u s)) - inner ℂ φ (U n s - u s) := by
        simp only [map_sub, inner_sub_right]; ring
      rw [e1]
      have a1 := norm_inner_le_norm (𝕜 := ℂ) (J φ) (J (U n s - u s))
      have a2 := norm_inner_le_norm (𝕜 := ℂ) φ (U n s - u s)
      have a3 := mul_le_mul (hJ φ) (hJ (U n s - u s)) (norm_nonneg _) (norm_nonneg _)
      have a4 := mul_le_mul_of_nonneg_left (h1 n s) (norm_nonneg φ)
      refine (norm_sub_le _ _).trans ?_
      linarith
    · exact ((continuous_const.inner continuous_id).tendsto (w s)).comp (t2.tendsto_at (mem_univ s))

theorem denseRange_of_adjoint_injective {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace E] [CompleteSpace F] (T : E →L[ℂ] F)
    (h : Function.Injective T.adjoint) : DenseRange T := by
  have horth : T.rangeᗮ = ⊥ := by
    rw [ContinuousLinearMap.orthogonal_range, LinearMap.ker_eq_bot]; exact h
  have := Submodule.topologicalClosure_eq_top_iff.mpr horth
  rw [DenseRange, dense_iff_closure_eq]
  exact congrArg (fun S : Submodule ℂ F => (S : Set F)) this

theorem adjoint_injective_of_dense (hd : DenseRange J) : Function.Injective J.adjoint := by
  intro x y hxy
  apply hd.eq_of_inner_left ℂ
  intro v
  rw [← ContinuousLinearMap.adjoint_inner_left, ← ContinuousLinearMap.adjoint_inner_left, hxy]

theorem Bop_dense (hd : DenseRange J) : DenseRange (Bop J) := by
  refine denseRange_of_adjoint_injective _ ?_
  rw [(Bop_sa J).adjoint_eq, injective_iff_map_eq_zero]
  intro x hx
  refine (injective_iff_map_eq_zero _).1 (adjoint_injective_of_dense hd) x ?_
  have : inner ℂ (J.adjoint x) (J.adjoint x) = 0 := by
    rw [ContinuousLinearMap.adjoint_inner_left]
    change inner ℂ x (Bop J x) = 0
    rw [hx, inner_zero_right]
  exact inner_self_eq_zero.1 this

theorem cauchy_aux {E : Type*} [NormedAddCommGroup E] {F : ℕ → E} {e : ℕ → ℝ} (he : Tendsto e atTop (𝓝 0)) (t : ℝ)
    (hF : ∀ n m, ‖F n - F m‖ ≤ (2 + |t|) * (e n + e m)) : CauchySeq F := by
  rw [cauchySeq_iff_tendsto_dist_atTop_0]
  refine squeeze_zero (g := fun p : ℕ × ℕ => (2 + |t|) * (e p.1 + e p.2)) (fun _ => dist_nonneg)
    (fun p => by rw [dist_eq_norm]; exact hF p.1 p.2) ?_
  rw [← prod_atTop_atTop_eq]
  simpa using ((he.comp tendsto_fst).add (he.comp tendsto_snd)).const_mul (2 + |t|)

theorem lim_aux {E : Type*} [NormedAddCommGroup E] {F : ℕ → E} {f : E} {e : ℕ → ℝ} (he : Tendsto e atTop (𝓝 0))
    (t : ℝ) (hF : Tendsto F atTop (𝓝 f)) (hb : ∀ n m, ‖F n - F m‖ ≤ (2 + |t|) * (e n + e m)) (n : ℕ) :
    ‖F n - f‖ ≤ 1 * (2 + |t|) * e n := by
  have k1 : Tendsto (fun m => ‖F n - F m‖) atTop (𝓝 ‖F n - f‖) := (hF.const_sub (F n)).norm
  have k2 : Tendsto (fun m => (2 + |t|) * (e n + e m)) atTop (𝓝 ((2 + |t|) * (e n + 0))) :=
    (he.const_add (e n)).const_mul _
  simpa using le_of_tendsto_of_tendsto' k1 k2 (hb n)

/-- A6: A FINITE-ENERGY WAVE EXISTS FOR ALL FINITE-ENERGY DATA -/
theorem wave_exists (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (hi : Function.Injective J) (hd : DenseRange J) (u0 : V) (v0 : H) :
    ∃ (u : ℝ → V) (w : ℝ → H), Wave J u w ∧ u 0 = u0 ∧ w 0 = v0 := by
  have dB := Bop_dense hd
  have dV : DenseRange fun f => J.adjoint (Bop J f) :=
    (denseRange_of_adjoint_injective J.adjoint (by rwa [ContinuousLinearMap.adjoint_adjoint])).comp dB
      J.adjoint.continuous
  have dH : DenseRange fun g => Bop J (Bop J g) := dB.comp dB (Bop J).continuous
  obtain ⟨x, hx, hxl⟩ := mem_closure_iff_seq_limit.1 (dV u0)
  obtain ⟨y, hy, hyl⟩ := mem_closure_iff_seq_limit.1 (dH (-v0))
  choose f hf using hx
  choose g hg using hy
  have hdat : ∀ n, ∃ (u : ℝ → V) (w : ℝ → H), Wave J u w ∧ u 0 = x n ∧ w 0 = -y n := by
    intro n
    obtain ⟨u1, w1, h1, a1, b1⟩ := cos_wave hJ (f n)
    obtain ⟨u2, w2, h2, a2, b2⟩ := sin_wave hJ (g n)
    exact ⟨_, _, h1.sub h2, by rw [a1, a2, sub_zero, ← hf], by rw [b1, b2, zero_sub, ← hg]⟩
  choose U W hW hU0 hW0 using hdat
  set e : ℕ → ℝ := fun n => ‖x n - u0‖ + ‖-y n - v0‖ with hedef
  have he : Tendsto e atTop (𝓝 0) := by
    have k1 := (hxl.sub_const u0).norm
    have k2 := (hyl.neg.sub_const v0).norm
    simpa using k1.add k2
  have hnm : ∀ n m t, ‖W n t - W m t‖ ≤ (2 + |t|) * (‖x n - x m‖ + ‖-y n - -y m‖) ∧
      ‖U n t - U m t‖ ≤ (2 + |t|) * (‖x n - x m‖ + ‖-y n - -y m‖) := by
    intro n m t
    have := wave_bound hJ ((hW n).sub (hW m)) t
    simp only [hU0, hW0] at this
    refine ⟨this.1.trans ?_, this.2⟩
    have h0 : 0 ≤ ‖x n - x m‖ + ‖-y n - -y m‖ := by positivity
    nlinarith [mul_nonneg (abs_nonneg t) h0]
  have hsum : ∀ n m, ‖x n - x m‖ + ‖-y n - -y m‖ ≤ e n + e m := by
    intro n m
    have k1 := norm_sub_le_norm_sub_add_norm_sub (x n) u0 (x m)
    have k2 := norm_sub_le_norm_sub_add_norm_sub (-y n) v0 (-y m)
    rw [norm_sub_rev u0] at k1
    rw [norm_sub_rev v0] at k2
    simp only [hedef]
    linarith
  have pos : ∀ t : ℝ, 0 ≤ 2 + |t| := fun t => by positivity
  have cU : ∀ t, CauchySeq fun n => U n t := fun t => cauchy_aux he t fun n m =>
    (hnm n m t).2.trans (mul_le_mul_of_nonneg_left (hsum n m) (pos t))
  have cW : ∀ t, CauchySeq fun n => W n t := fun t => cauchy_aux he t fun n m =>
    (hnm n m t).1.trans (mul_le_mul_of_nonneg_left (hsum n m) (pos t))
  choose u hu using fun t => cauchySeq_tendsto_of_complete (cU t)
  choose w hw using fun t => cauchySeq_tendsto_of_complete (cW t)
  refine ⟨u, w, wave_limit hJ hW he (fun n t => lim_aux he t (hu t) (fun n m =>
      (hnm n m t).2.trans (mul_le_mul_of_nonneg_left (hsum n m) (pos t))) n)
    (fun n t => lim_aux he t (hw t) (fun n m =>
      (hnm n m t).1.trans (mul_le_mul_of_nonneg_left (hsum n m) (pos t))) n), ?_, ?_⟩
  · refine tendsto_nhds_unique (hu 0) ?_
    simpa only [hU0] using hxl
  · refine tendsto_nhds_unique (hw 0) ?_
    simp only [hW0]
    simpa using hyl.neg

end OPR3

#print axioms OPR3.wave_limit
#print axioms OPR3.wave_exists
