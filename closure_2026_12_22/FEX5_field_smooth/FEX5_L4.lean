import FEX5_Statement
import FEX2_U

/-! FEX5 part L4: around every point the flux of a solution settles to a constant, faster than the radius.
Taken as hypotheses: RadialFlux, FluxIdentity, BallPoincare, Regularised K, SecondDerivatives K.
(a) `cac`: the cutoff identity bounds the derivative of the flux on a ball of radius 2. (b) `decay`: the weight (|x-z|^2 + r^2)^(-9/16) in the flux through
spheres, with 17/20 * 9/8 * 26/25 < 1, gives a bound r^(9/8) on the ball of radius r. The error of the regular problem is chosen as r^(25/8), so no limit is taken. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)

namespace FEX5.L4

/-! one point -/

lemma hs_nn (p : Mat) : 0 ≤ hs p := by unfold hs; positivity

lemma along_le (p : Mat) (y : Space) : ‖along p y‖ ^ 2 ≤ ‖y‖ ^ 2 * hs p := by
  have h1 : ‖along p y‖ ≤ ∑ i, |y i| * ‖p i‖ := by
    unfold along
    refine (norm_sum_le _ _).trans (le_of_eq ?_)
    simp only [norm_smul, Real.norm_eq_abs]
  have h2 := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i => |y i|) (fun i => ‖p i‖)
  have h3 : ‖y‖ ^ 2 = ∑ i, |y i| ^ 2 := by rw [EuclideanSpace.norm_sq_eq]; simp
  rw [h3]
  exact (pow_le_pow_left₀ (norm_nonneg _) h1 2).trans h2

lemma tr2_le (p : Mat) : tr2 p ≤ hs p := by
  have h : ∀ i, ‖p i‖ ^ 2 = ∑ j, p i j ^ 2 := fun i => by rw [EuclideanSpace.norm_sq_eq]; simp
  unfold tr2 hs
  simp only [h, Fin.sum_univ_three]
  nlinarith [sq_nonneg (p 0 1 - p 1 0), sq_nonneg (p 0 2 - p 2 0), sq_nonneg (p 1 2 - p 2 1)]

lemma neg_tr2_le (p : Mat) : -hs p ≤ tr2 p := by
  have h : ∀ i, ‖p i‖ ^ 2 = ∑ j, p i j ^ 2 := fun i => by rw [EuclideanSpace.norm_sq_eq]; simp
  unfold tr2 hs
  simp only [h, Fin.sum_univ_three]
  nlinarith [sq_nonneg (p 0 1 + p 1 0), sq_nonneg (p 0 2 + p 2 0), sq_nonneg (p 1 2 + p 2 1), sq_nonneg (p 0 0), sq_nonneg (p 1 1), sq_nonneg (p 2 2)]

lemma dv_le (p : Mat) : dv p ^ 2 ≤ 3 * hs p := by
  have h : ∀ i, ‖p i‖ ^ 2 = ∑ j, p i j ^ 2 := fun i => by rw [EuclideanSpace.norm_sq_eq]; simp
  unfold dv hs
  simp only [h, Fin.sum_univ_three]
  nlinarith [sq_nonneg (p 0 0 - p 1 1), sq_nonneg (p 0 0 - p 2 2), sq_nonneg (p 1 1 - p 2 2), sq_nonneg (p 0 1), sq_nonneg (p 0 2),
    sq_nonneg (p 1 0), sq_nonneg (p 1 2), sq_nonneg (p 2 0), sq_nonneg (p 2 1)]

/-- the cutoff identity at one point: a is the slope of the cutoff x -/
lemma cac_pt {p : Mat} (hp : Good p) {x M F : ℝ} {a V : Space} (hx : 0 ≤ x) (hM : 0 ≤ M) (ha : ‖a‖ ^ 2 ≤ M * x) (hF : dv p = F) :
    2 / 5 * (x * hs p) ≤ x * (tr2 p - dv p ^ 2) - (dv p * inner ℝ a V - inner ℝ a (along p V)) + (2 * x * F ^ 2 + 4 * M * ‖V‖ ^ 2) := by
  have h0 := hs_nn p
  have h1 := mul_le_mul_of_nonneg_left hp.low hx
  have h2 : F * inner ℝ a V ≤ x * F ^ 2 + M * ‖V‖ ^ 2 := by
    have c1 : (inner ℝ a V) ^ 2 ≤ (M * x) * ‖V‖ ^ 2 := by
      have := abs_real_inner_le_norm a V
      calc (inner ℝ a V) ^ 2 = |inner ℝ a V| ^ 2 := (sq_abs _).symm
        _ ≤ (‖a‖ * ‖V‖) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) this 2
        _ = ‖a‖ ^ 2 * ‖V‖ ^ 2 := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_right ha (by positivity)
    refine le_of_sq_le_sq ?_ (by positivity)
    nlinarith [sq_nonneg (x * F ^ 2 - M * ‖V‖ ^ 2), mul_le_mul_of_nonneg_left c1 (sq_nonneg F), mul_nonneg (mul_nonneg hx (sq_nonneg F)) (mul_nonneg hM (sq_nonneg ‖V‖))]
  have h3 : - inner ℝ a (along p V) ≤ 2 / 5 * (x * hs p) + 5 / 2 * (M * ‖V‖ ^ 2) := by
    have c1 : (- inner ℝ a (along p V)) ^ 2 ≤ (M * x) * (‖V‖ ^ 2 * hs p) := by
      have := abs_real_inner_le_norm a (along p V)
      calc (- inner ℝ a (along p V)) ^ 2 = |inner ℝ a (along p V)| ^ 2 := by rw [sq_abs, neg_sq]
        _ ≤ (‖a‖ * ‖along p V‖) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) this 2
        _ = ‖a‖ ^ 2 * ‖along p V‖ ^ 2 := by ring
        _ ≤ _ := mul_le_mul ha (along_le p V) (by positivity) (by positivity)
    refine le_of_sq_le_sq ?_ (by positivity)
    nlinarith [sq_nonneg (2 / 5 * (x * hs p) - 5 / 2 * (M * ‖V‖ ^ 2)), mul_nonneg (mul_nonneg hx h0) (mul_nonneg hM (sq_nonneg ‖V‖))]
  have h4 : 0 ≤ M * ‖V‖ ^ 2 := by positivity
  rw [hF]
  linarith

/-- the integrand of the flux through spheres at one point -/
lemma rad_pt {p : Mat} (hp : Good p) {F : ℝ} (hF : dv p = F) (y : Space) :
    ‖y‖ ^ 2 * hs p - ‖along p y‖ ^ 2 + ‖normal p y - dv p • y‖ ^ 2 ≤ 2 * ‖y‖ ^ 2 * (26 / 25 * tr2 p + 13 * F ^ 2) := by
  have h1 := hp.high y
  have h2 := along_le p y
  have h3 : ‖normal p y - F • y‖ ^ 2 ≤ 26 / 25 * ‖normal p y‖ ^ 2 + 26 * (F ^ 2 * ‖y‖ ^ 2) := by
    have h := norm_sub_le (normal p y) (F • y)
    have e : ‖F • y‖ ^ 2 = F ^ 2 * ‖y‖ ^ 2 := by rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
    rw [← e]
    nlinarith [pow_le_pow_left₀ (norm_nonneg _) h 2, sq_nonneg (‖normal p y‖ - 25 * ‖F • y‖)]
  rw [hF]
  nlinarith

/-! the weight |x|^(-9/8) -/

lemma weight : IntegrableOn (fun x : Space => ‖x‖ ^ (-(9 / 8) : ℝ)) (ball 0 3) volume := by
  rw [integrableOn_fun_norm_addHaar (volume : Measure Space) (f := fun t : ℝ => t ^ (-(9 / 8) : ℝ))]
  have h : IntegrableOn (fun t : ℝ => t ^ (7 / 8 : ℝ)) (Set.Ioo 0 3) volume :=
    ((intervalIntegral.integrableOn_Ioo_rpow_iff (by norm_num)).2 (by norm_num))
  refine h.congr_fun (fun t ht => ?_) measurableSet_Ioo
  have : Module.finrank ℝ Space = 3 := by simp
  simp only [this, smul_eq_mul]
  rw [← Real.rpow_natCast, ← Real.rpow_add ht.1]
  norm_num

/-! cutoffs in space, one slope for all centres -/

lemma cut : ∃ M : ℝ, 0 ≤ M ∧ ∀ z : Space, ∃ χ : Space → ℝ, Test χ ∧ tsupport χ ⊆ closedBall z 3 ∧ (∀ x, 0 ≤ χ x) ∧ (∀ x, χ x ≤ 1) ∧
    (∀ x ∈ closedBall z 2, χ x = 1) ∧ ∀ x, ‖gradient χ x‖ ^ 2 ≤ M * χ x := by
  let b : ContDiffBump (0 : Space) := ⟨2, 3, by norm_num, by norm_num⟩
  have hb : Test (b : Space → ℝ) := ⟨b.contDiff, b.hasCompactSupport⟩
  obtain ⟨gc, gs⟩ := FEX2.U.grad_cont hb
  obtain ⟨C, hC⟩ := gc.bounded_above_of_compact_support gs
  refine ⟨4 * C ^ 2, by positivity, fun z => ?_⟩
  have hs : tsupport (fun x : Space => b (x - z) ^ 2) ⊆ closedBall z 3 := by
    refine closure_minimal (fun x hx => ?_) isClosed_closedBall
    by_contra h
    apply hx
    have : b (x - z) = 0 := b.zero_of_le_dist (by
      rw [mem_closedBall, not_le, dist_eq_norm] at h
      rw [dist_zero_right]; exact h.le)
    simp [this]
  refine ⟨fun x => b (x - z) ^ 2, ⟨(b.contDiff.comp (contDiff_id.sub contDiff_const)).pow 2, ?_⟩, hs, fun x => by positivity,
    fun x => pow_le_one₀ b.nonneg b.le_one, fun x hx => ?_, fun x => ?_⟩
  · exact (isCompact_closedBall z 3).of_isClosed_subset (isClosed_tsupport _) hs
  · have : b (x - z) = 1 := b.one_of_mem_closedBall (by
      rw [mem_closedBall_zero_iff, ← dist_eq_norm]; exact mem_closedBall.1 hx)
    simp [this]
  · have hg : gradient (fun x : Space => b (x - z) ^ 2) x = (2 * b (x - z)) • gradient (b : Space → ℝ) (x - z) := by
      refine ext_inner_right ℝ fun v => ?_
      have d : HasFDerivAt (fun x : Space => b (x - z)) (fderiv ℝ (b : Space → ℝ) (x - z)) x := by
        have d1 : DifferentiableAt ℝ (b : Space → ℝ) (x - z) := (b.contDiff (n := 1)).differentiable (by simp) _
        have d2 := d1.hasFDerivAt.comp x ((hasFDerivAt_id x).sub_const z)
        rw [ContinuousLinearMap.comp_id] at d2
        exact d2
      rw [FEX2.U.grad_inner, real_inner_smul_left, FEX2.U.grad_inner, (d.pow 2).fderiv]
      simp
    rw [hg, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
    have := pow_le_pow_left₀ (norm_nonneg _) (hC (x - z)) 2
    nlinarith [sq_nonneg (b (x - z)), mul_le_mul_of_nonneg_left this (sq_nonneg (b (x - z)))]

end FEX5.L4

namespace FEX5.L4

/-! the weight in t = |x|^2 -/

/-- a smooth step: 1 up to t = 1, 0 from t = 4 on -/
def st (t : ℝ) : ℝ := Real.smoothTransition ((4 - t) / 3)

lemma st_smooth : ContDiff ℝ ∞ st := Real.smoothTransition.contDiff.comp ((contDiff_const.sub contDiff_id).div_const 3)
lemma st_nn (t : ℝ) : 0 ≤ st t := Real.smoothTransition.nonneg _
lemma st_le (t : ℝ) : st t ≤ 1 := Real.smoothTransition.le_one _
lemma st_one {t : ℝ} (h : t ≤ 1) : st t = 1 := Real.smoothTransition.one_of_one_le (by linarith)
lemma st_zero {t : ℝ} (h : 4 ≤ t) : st t = 0 := Real.smoothTransition.zero_of_nonpos (by linarith)

lemma st_deriv : ∃ L : ℝ, 0 ≤ L ∧ ∀ t, |deriv st t| ≤ L ∧ (t < 1 → deriv st t = 0) ∧ (4 < t → deriv st t = 0) := by
  have hc : Continuous (deriv st) := st_smooth.continuous_deriv (by simp)
  have h1 : ∀ t, t < 1 → deriv st t = 0 := fun t ht => by
    have : st =ᶠ[𝓝 t] fun _ => (1 : ℝ) := by filter_upwards [Iio_mem_nhds ht] with s hs using st_one (le_of_lt hs)
    rw [this.deriv_eq]; simp
  have h4 : ∀ t, 4 < t → deriv st t = 0 := fun t ht => by
    have : st =ᶠ[𝓝 t] fun _ => (0 : ℝ) := by filter_upwards [Ioi_mem_nhds ht] with s hs using st_zero (le_of_lt hs)
    rw [this.deriv_eq]; simp
  obtain ⟨L, hL⟩ := (isCompact_Icc (a := (1 : ℝ)) (b := 4)).exists_bound_of_continuousOn hc.continuousOn
  refine ⟨max L 0, le_max_right _ _, fun t => ⟨?_, h1 t, h4 t⟩⟩
  rcases lt_or_ge t 1 with h | h
  · simp [h1 t h]
  rcases lt_or_ge 4 t with h' | h'
  · simp [h4 t h']
  · exact (hL t ⟨h, h'⟩).trans (le_max_left _ _)

/-- the weight (t + r^2)^(-9/16), cut off for large t and made smooth for negative t -/
def Psi (r t : ℝ) : ℝ := Real.smoothTransition ((t + r ^ 2 / 2) / (r ^ 2 / 4)) * (st t * (t + r ^ 2) ^ (-(9 / 16) : ℝ))

lemma Psi_smooth {r : ℝ} (hr : 0 < r) : ContDiff ℝ ∞ (Psi r) := by
  have hr2 : 0 < r ^ 2 := by positivity
  rw [contDiff_iff_contDiffAt]
  intro t
  rcases lt_or_ge (-r ^ 2) t with h | h
  · have h1 : ContDiffAt ℝ ∞ (fun t : ℝ => (t + r ^ 2) ^ (-(9 / 16) : ℝ)) t :=
      (contDiffAt_id.add contDiffAt_const).rpow_const_of_ne (by simp only [id]; linarith)
    have h2 : ContDiff ℝ ∞ (fun t : ℝ => Real.smoothTransition ((t + r ^ 2 / 2) / (r ^ 2 / 4))) :=
      Real.smoothTransition.contDiff.comp ((contDiff_id.add contDiff_const).div_const _)
    exact h2.contDiffAt.mul (st_smooth.contDiffAt.mul h1)
  · have : Psi r =ᶠ[𝓝 t] fun _ => (0 : ℝ) := by
      filter_upwards [Iio_mem_nhds (show t < -(r ^ 2 / 2) by linarith)] with s hs
      have : s < -(r ^ 2 / 2) := hs
      unfold Psi
      rw [Real.smoothTransition.zero_of_nonpos (div_nonpos_of_nonpos_of_nonneg (by linarith) (by positivity)), zero_mul]
    exact contDiffAt_const.congr_of_eventuallyEq this

lemma Psi_eq {r t : ℝ} (hr : 0 < r) (ht : -(r ^ 2 / 4) ≤ t) : Psi r t = st t * (t + r ^ 2) ^ (-(9 / 16) : ℝ) := by
  have hr2 : 0 < r ^ 2 := by positivity
  unfold Psi
  rw [Real.smoothTransition.one_of_one_le (by rw [one_le_div (by positivity)]; linarith), one_mul]

lemma Psi_zero {r t : ℝ} (h : 4 ≤ t) : Psi r t = 0 := by simp [Psi, st_zero h]

lemma Psi_deriv_zero {r t : ℝ} (h : 4 < t) : deriv (Psi r) t = 0 := by
  have : Psi r =ᶠ[𝓝 t] fun _ => (0 : ℝ) := by filter_upwards [Ioi_mem_nhds h] with s hs using Psi_zero (le_of_lt hs)
  rw [this.deriv_eq]; simp

lemma Psi_nn {r t : ℝ} (hr : 0 < r) (ht : 0 ≤ t) : 0 ≤ Psi r t := by
  rw [Psi_eq hr (by nlinarith [sq_nonneg r])]
  exact mul_nonneg (st_nn t) (by positivity)

lemma pw_r {r : ℝ} (hr : 0 < r) : (r ^ 2) ^ (-(9 / 16) : ℝ) = r ^ (-(9 / 8) : ℝ) := by
  rw [← Real.rpow_natCast, ← Real.rpow_mul hr.le]; norm_num

lemma Psi_le_r {r t : ℝ} (hr : 0 < r) (ht : 0 ≤ t) : Psi r t ≤ r ^ (-(9 / 8) : ℝ) := by
  rw [Psi_eq hr (by nlinarith [sq_nonneg r]), ← pw_r hr]
  refine (mul_le_of_le_one_left (by positivity) (st_le t)).trans ?_
  exact Real.rpow_le_rpow_of_nonpos (by positivity) (by linarith) (by norm_num)

lemma Psi_le_s {r s : ℝ} (hr : 0 < r) (hs : 0 < s) : Psi r (s ^ 2) ≤ s ^ (-(9 / 8) : ℝ) := by
  rw [Psi_eq hr (by nlinarith [sq_nonneg r, sq_nonneg s]), ← pw_r hs]
  refine (mul_le_of_le_one_left (by positivity) (st_le _)).trans ?_
  exact Real.rpow_le_rpow_of_nonpos (by positivity) (by nlinarith [sq_nonneg r]) (by norm_num)

lemma Psi_ge {r t : ℝ} (hr : 0 < r) (hr1 : r ≤ 1) (ht : 0 ≤ t) (h : t ≤ r ^ 2) : 1 / 2 * r ^ (-(9 / 8) : ℝ) ≤ Psi r t := by
  have h1 : r ^ 2 ≤ 1 := pow_le_one₀ hr.le hr1
  have h2 : (2 : ℝ)⁻¹ ≤ 2 ^ (-(9 / 16) : ℝ) := by
    rw [← Real.rpow_neg_one]
    exact Real.rpow_le_rpow_of_exponent_le (by norm_num) (by norm_num)
  rw [Psi_eq hr (by nlinarith [sq_nonneg r]), st_one (h.trans h1), one_mul]
  calc 1 / 2 * r ^ (-(9 / 8) : ℝ) ≤ 2 ^ (-(9 / 16) : ℝ) * (r ^ 2) ^ (-(9 / 16) : ℝ) := by
        rw [pw_r hr, one_div]; exact mul_le_mul_of_nonneg_right h2 (by positivity)
    _ = (2 * r ^ 2) ^ (-(9 / 16) : ℝ) := (Real.mul_rpow (by norm_num) (by positivity)).symm
    _ ≤ _ := Real.rpow_le_rpow_of_nonpos (by positivity) (by linarith) (by norm_num)

lemma Psi_deriv : ∃ L : ℝ, 0 ≤ L ∧ ∀ r t : ℝ, 0 < r → 0 ≤ t → t * |deriv (Psi r) t| ≤ 9 / 16 * Psi r t + L := by
  obtain ⟨L, L0, hL⟩ := st_deriv
  refine ⟨4 * L, by positivity, fun r t hr ht => ?_⟩
  have hr2 : 0 < r ^ 2 := by positivity
  have hp : 0 < t + r ^ 2 := by linarith
  have he : Psi r =ᶠ[𝓝 t] fun t => st t * (t + r ^ 2) ^ (-(9 / 16) : ℝ) := by
    filter_upwards [Ioi_mem_nhds (show -(r ^ 2 / 4) < t by linarith)] with s hs using Psi_eq hr (le_of_lt hs)
  have d1 : HasDerivAt (fun t : ℝ => (t + r ^ 2) ^ (-(9 / 16) : ℝ)) (1 * (-(9 / 16)) * (t + r ^ 2) ^ (-(9 / 16) - 1 : ℝ)) t :=
    ((hasDerivAt_id t).add_const (r ^ 2)).rpow_const (Or.inl hp.ne')
  have d2 : HasDerivAt st (deriv st t) t := (st_smooth.differentiable (by simp) t).hasDerivAt
  have d3 : HasDerivAt (fun t : ℝ => st t * (t + r ^ 2) ^ (-(9 / 16) : ℝ)) _ t := d2.mul d1
  rw [he.deriv_eq, d3.deriv, Psi_eq hr (by linarith)]
  set w : ℝ := (t + r ^ 2) ^ (-(9 / 16) : ℝ) with hw
  have w0 : 0 ≤ w := by positivity
  have e1 : (t + r ^ 2) ^ (-(9 / 16) - 1 : ℝ) = w / (t + r ^ 2) := by rw [Real.rpow_sub hp, Real.rpow_one]
  rw [e1]
  have a1 : t * |deriv st t * w| ≤ 4 * L := by
    obtain ⟨b1, b2, b3⟩ := hL t
    rcases lt_or_ge t 1 with h | h
    · rw [b2 h]; simpa using L0
    rcases lt_or_ge 4 t with h' | h'
    · rw [b3 h']; simpa using L0
    · have w1 : w ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos (by linarith) (by norm_num)
      rw [abs_mul, abs_of_nonneg w0]
      exact mul_le_mul h' ((mul_le_of_le_one_right (abs_nonneg _) w1).trans b1) (by positivity) (by norm_num)
  have a2 : t * |st t * (1 * (-(9 / 16)) * (w / (t + r ^ 2)))| ≤ 9 / 16 * (st t * w) := by
    have : st t * (1 * (-(9 / 16)) * (w / (t + r ^ 2))) = -(9 / 16 * (st t * w) * (1 / (t + r ^ 2))) := by ring
    have n := mul_nonneg (st_nn t) w0
    rw [this, abs_neg, abs_of_nonneg (by positivity)]
    have q : t * (1 / (t + r ^ 2)) ≤ 1 := by rw [mul_one_div, div_le_one hp]; linarith
    calc _ = 9 / 16 * (st t * w) * (t * (1 / (t + r ^ 2))) := by ring
      _ ≤ _ := mul_le_of_le_one_right (by positivity) q
  have a3 := mul_le_mul_of_nonneg_left (abs_add_le (deriv st t * w) (st t * (1 * (-(9 / 16)) * (w / (t + r ^ 2))))) ht
  linarith

end FEX5.L4

namespace FEX5.L4

/-! measurability and integrability of the matrix quantities -/

section meas
variable {μ : Measure Space} {P : Space → Mat} {V : Space → Space}

lemma coord {W : Space → Space} (h : AEStronglyMeasurable W μ) (j : Fin 3) : AEStronglyMeasurable (fun x => W x j) μ :=
  (by fun_prop : Continuous fun v : Space => v j).comp_aestronglyMeasurable h

lemma m_hs (h : ∀ i, AEStronglyMeasurable (fun x => P x i) μ) : AEStronglyMeasurable (fun x => hs (P x)) μ := by
  unfold hs
  exact Finset.aestronglyMeasurable_fun_sum _ fun i _ => (h i).norm.pow 2

lemma m_tr2 (h : ∀ i, AEStronglyMeasurable (fun x => P x i) μ) : AEStronglyMeasurable (fun x => tr2 (P x)) μ := by
  unfold tr2
  exact Finset.aestronglyMeasurable_fun_sum _ fun i _ => Finset.aestronglyMeasurable_fun_sum _ fun j _ => (coord (h i) j).mul (coord (h j) i)

lemma m_dv (h : ∀ i, AEStronglyMeasurable (fun x => P x i) μ) : AEStronglyMeasurable (fun x => dv (P x)) μ := by
  unfold dv
  exact Finset.aestronglyMeasurable_fun_sum _ fun i _ => coord (h i) i

lemma m_along (h : ∀ i, AEStronglyMeasurable (fun x => P x i) μ) (hV : AEStronglyMeasurable V μ) :
    AEStronglyMeasurable (fun x => along (P x) (V x)) μ := by
  unfold along
  exact Finset.aestronglyMeasurable_fun_sum _ fun i _ => (coord hV i).smul (h i)

lemma m_normal (h : ∀ i, AEStronglyMeasurable (fun x => P x i) μ) (hV : AEStronglyMeasurable V μ) :
    AEStronglyMeasurable (fun x => normal (P x) (V x)) μ := by
  unfold normal
  exact Finset.aestronglyMeasurable_fun_sum _ fun i _ => ((h i).inner hV).smul_const _

end meas

lemma i_hs {U : Set Space} {V : Space → Space} {P : Space → Mat} (h : SobolevOn U V P) : IntegrableOn (fun x => hs (P x)) U volume := by
  unfold hs
  exact integrable_finsetSum _ fun i _ => (h.memP i).integrable_norm_pow (by norm_num)

lemma i_V {U : Set Space} {V : Space → Space} {P : Space → Mat} (h : SobolevOn U V P) : IntegrableOn (fun x => ‖V x‖ ^ 2) U volume :=
  h.memV.integrable_norm_pow (by norm_num)

lemma sup {S : Set Space} {h : Space → ℝ} (hh : ∀ x, x ∉ S → h x = 0) : (∫ x, h x) = ∫ x in S, h x :=
  (setIntegral_eq_integral_of_forall_compl_eq_zero hh).symm

lemma comb {μ : Measure Space} {a b c d : Space → ℝ} (ha : Integrable a μ) (hb : Integrable b μ) (hc : Integrable c μ) (hd : Integrable d μ) :
    (∫ x, ((a x - b x) + (c x + d x)) ∂μ) = ((∫ x, a x ∂μ) - ∫ x, b x ∂μ) + ((∫ x, c x ∂μ) + ∫ x, d x ∂μ) := by
  rw [← integral_sub ha hb, ← integral_add hc hd]
  exact integral_add (ha.sub hb) (hc.add hd)

lemma right_abs (p : Mat) {M : ℝ} {a V : Space} (ha : ‖a‖ ^ 2 ≤ M) :
    |dv p * inner ℝ a V - inner ℝ a (along p V)| ≤ 4 * hs p + 2 * (M * ‖V‖ ^ 2) := by
  have h0 := hs_nn p
  have i1 := abs_real_inner_le_norm a V
  have i2 := abs_real_inner_le_norm a (along p V)
  have c := along_le p V
  have h1 : |dv p * inner ℝ a V| ≤ dv p ^ 2 + M * ‖V‖ ^ 2 := by
    rw [abs_mul]
    have q1 := mul_le_mul_of_nonneg_right ha (sq_nonneg ‖V‖)
    have q2 := mul_le_mul_of_nonneg_left i1 (abs_nonneg (dv p))
    nlinarith [sq_nonneg (|dv p| - ‖a‖ * ‖V‖), sq_abs (dv p), sq_nonneg (‖a‖ * ‖V‖), sq_nonneg (dv p)]
  have h2 : ‖a‖ * ‖along p V‖ ≤ hs p + M * ‖V‖ ^ 2 := by
    have M0 : 0 ≤ M := (sq_nonneg _).trans ha
    have p0 : 0 ≤ M * ‖V‖ ^ 2 := by positivity
    refine le_of_sq_le_sq ?_ (by positivity)
    have := mul_le_mul ha c (by positivity) M0
    nlinarith [mul_nonneg h0 p0, sq_nonneg (hs p), sq_nonneg (M * ‖V‖ ^ 2)]
  have h3 := dv_le p
  have h4 := abs_sub (dv p * inner ℝ a V) (inner ℝ a (along p V))
  linarith

/-- (a) the derivative of the flux on the ball of radius 2 is bounded by the flux and its divergence -/
lemma cac (hI : FluxIdentity) : ∃ C : ℝ, 0 ≤ C ∧ ∀ (U : Set Space) (V : Space → Space) (P : Space → Mat) (F : Space → ℝ) (z : Space), IsOpen U → SobolevOn U V P →
    IntegrableOn (fun x => F x ^ 2) U volume → (∀ᵐ x : Space ∂volume, x ∈ U → Good (P x) ∧ dv (P x) = F x) → closedBall z 3 ⊆ U →
    (∫ x in closedBall z 2, hs (P x)) ≤ C * ((∫ x in U, ‖V x‖ ^ 2) + ∫ x in U, F x ^ 2) := by
  obtain ⟨M, M0, hM⟩ := cut
  refine ⟨5 + 10 * M, by positivity, fun U V P F z hU hS hF hG hz => ?_⟩
  obtain ⟨χ, c1, c2, c3, c4, c5, c6⟩ := hM z
  have hid := hI U V P hU hS χ c1 (c2.trans hz)
  have mP := fun i => (hS.memP i).1
  have mV := hS.memV.1
  have iH := i_hs hS
  have iV := i_V hS
  have mχ : AEStronglyMeasurable χ (volume.restrict U) := c1.1.continuous.aestronglyMeasurable
  have mg : AEStronglyMeasurable (gradient χ) (volume.restrict U) := (FEX2.U.grad_cont c1).1.aestronglyMeasurable
  have z1 : ∀ x, x ∉ U → χ x = 0 := fun x hx => image_eq_zero_of_notMem_tsupport fun h => hx (hz (c2 h))
  have z2 : ∀ x, x ∉ U → gradient χ x = 0 := fun x hx => by
    have := c6 x
    rw [z1 x hx, mul_zero] at this
    exact norm_eq_zero.1 (pow_eq_zero_iff (two_ne_zero) |>.1 (le_antisymm this (sq_nonneg _)))
  have hE : ∀ x, x ∉ U → dv (P x) * inner ℝ (gradient χ x) (V x) - inner ℝ (gradient χ x) (along (P x) (V x)) = 0 := fun x hx => by
    rw [z2 x hx]; simp
  have hD : ∀ x, x ∉ U → χ x * (tr2 (P x) - dv (P x) ^ 2) = 0 := fun x hx => by rw [z1 x hx, zero_mul]
  rw [sup hD, sup hE] at hid
  have iD : IntegrableOn (fun x => χ x * (tr2 (P x) - dv (P x) ^ 2)) U volume := by
    refine (iH.const_mul 4).mono' (mχ.mul ((m_tr2 mP).sub ((m_dv mP).pow 2))) (Eventually.of_forall fun x => ?_)
    have h1 := tr2_le (P x)
    have h2 := neg_tr2_le (P x)
    have h3 := dv_le (P x)
    have h4 : |tr2 (P x) - dv (P x) ^ 2| ≤ 4 * hs (P x) := abs_le.2 ⟨by linarith, by nlinarith [sq_nonneg (dv (P x)), hs_nn (P x)]⟩
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (c3 x)]
    exact (mul_le_of_le_one_left (abs_nonneg _) (c4 x)).trans h4
  have iE : IntegrableOn (fun x => dv (P x) * inner ℝ (gradient χ x) (V x) - inner ℝ (gradient χ x) (along (P x) (V x))) U volume := by
    refine ((iH.const_mul 4).add ((iV.const_mul M).const_mul 2)).mono' (((m_dv mP).mul (mg.inner mV)).sub (mg.inner (m_along mP mV)))
      (Eventually.of_forall fun x => ?_)
    exact right_abs (P x) ((c6 x).trans (mul_le_of_le_one_right M0 (c4 x)))
  have iχ : IntegrableOn (fun x => χ x * hs (P x)) U volume := by
    refine iH.mono' (mχ.mul (m_hs mP)) (Eventually.of_forall fun x => ?_)
    rw [Real.norm_of_nonneg (mul_nonneg (c3 x) (hs_nn _))]
    exact mul_le_of_le_one_left (hs_nn _) (c4 x)
  have key : (∫ x in U, 2 / 5 * (χ x * hs (P x))) ≤ ∫ x in U, ((χ x * (tr2 (P x) - dv (P x) ^ 2) -
      (dv (P x) * inner ℝ (gradient χ x) (V x) - inner ℝ (gradient χ x) (along (P x) (V x)))) + (2 * F x ^ 2 + 4 * M * ‖V x‖ ^ 2)) := by
    refine integral_mono_ae (iχ.const_mul _) ((iD.sub iE).add ((hF.const_mul 2).add (iV.const_mul (4 * M)))) ?_
    filter_upwards [(ae_restrict_iff' hU.measurableSet).2 hG] with x hx
    have h1 := cac_pt hx.1 (c3 x) M0 (c6 x) hx.2 (V := V x)
    have h2 := mul_le_of_le_one_left (sq_nonneg (F x)) (c4 x)
    linarith
  rw [comb iD iE (hF.const_mul 2) (iV.const_mul (4 * M)), hid, sub_self, zero_add, integral_const_mul, integral_const_mul, integral_const_mul] at key
  have hb : closedBall z 2 ⊆ U := (closedBall_subset_closedBall (by norm_num)).trans hz
  have h1 : (∫ x in closedBall z 2, hs (P x)) ≤ ∫ x in U, χ x * hs (P x) := by
    calc _ = ∫ x in closedBall z 2, χ x * hs (P x) := setIntegral_congr_fun isClosed_closedBall.measurableSet fun x hx => by simp only [c5 x hx, one_mul]
      _ ≤ _ := setIntegral_mono_set iχ (Eventually.of_forall fun x => mul_nonneg (c3 x) (hs_nn _)) hb.eventuallyLE
  have a1 : 0 ≤ ∫ x in U, ‖V x‖ ^ 2 := integral_nonneg fun x => by positivity
  have a2 : 0 ≤ ∫ x in U, F x ^ 2 := integral_nonneg fun x => by positivity
  nlinarith [mul_nonneg M0 a1, mul_nonneg M0 a2]

/-- (b) the derivative of the flux thins out towards every point -/
lemma decay (hR : RadialFlux) (hI : FluxIdentity) : ∃ C : ℝ, 0 ≤ C ∧ ∀ (U : Set Space) (V : Space → Space) (P : Space → Mat) (F f : Space → ℝ) (m : ℝ) (z : Space) (r : ℝ),
    IsOpen U → SobolevOn U V P → AEStronglyMeasurable F volume → IntegrableOn (fun x => F x ^ 2) U volume → IntegrableOn (fun x => (F x - f x) ^ 2) U volume → (∀ x, |f x| ≤ m) →
    (∀ᵐ x : Space ∂volume, x ∈ U → Good (P x) ∧ dv (P x) = F x) → closedBall z 3 ⊆ U → 0 < r → r ≤ 1 →
    (∫ x in ball z r, hs (P x)) ≤ C * (r ^ (9 / 8 : ℝ) * (m ^ 2 + (∫ x in U, ‖V x‖ ^ 2) + ∫ x in U, F x ^ 2) + ∫ x in U, (F x - f x) ^ 2) := by
  obtain ⟨C1, C10, hC⟩ := cac hI
  obtain ⟨L, L0, hL⟩ := Psi_deriv
  let g : Space → ℝ := (closedBall (0 : Space) 2).indicator fun x => ‖x‖ ^ (-(9 / 8) : ℝ)
  have ig : Integrable g volume := (integrable_indicator_iff isClosed_closedBall.measurableSet).2 (weight.mono_set (closedBall_subset_ball (by norm_num)))
  have g0 : ∀ x, 0 ≤ g x := fun x => Set.indicator_nonneg (fun y _ => by positivity) x
  have W0 : 0 ≤ ∫ x, g x := integral_nonneg g0
  set W := ∫ x, g x with hW
  refine ⟨5000 / 11 * (28 * W + 28 + 30 * L * (C1 + 1)), by positivity, fun U V P F f m z r hU hS mF hF hFf hf hG hz hr hr1 => ?_⟩
  have hb : closedBall z 2 ⊆ U := (closedBall_subset_closedBall (by norm_num)).trans hz
  have h2 := hC U V P F z hU hS hF hG hz
  have hid := hR U V P hU hS z 2 (Psi r) two_pos hb (Psi_smooth hr) (fun t ht => Psi_zero (by linarith))
  have mP := fun i => (hS.memP i).1.mono_set hb
  have iH := (i_hs hS).mono_set hb
  have iF := hF.mono_set hb
  have iFf := hFf.mono_set hb
  have far : ∀ x, x ∉ closedBall z 2 → 4 < ‖x - z‖ ^ 2 := fun x hx => by
    rw [mem_closedBall, not_le, dist_eq_norm] at hx; nlinarith
  have hD : ∀ x, x ∉ closedBall z 2 → Psi r (‖x - z‖ ^ 2) * (tr2 (P x) - dv (P x) ^ 2) = 0 := fun x hx => by rw [Psi_zero (far x hx).le, zero_mul]
  have hE : ∀ x, x ∉ closedBall z 2 → |deriv (Psi r) (‖x - z‖ ^ 2)| *
      (‖x - z‖ ^ 2 * hs (P x) - ‖along (P x) (x - z)‖ ^ 2 + ‖normal (P x) (x - z) - dv (P x) • (x - z)‖ ^ 2) = 0 := fun x hx => by
    rw [Psi_deriv_zero (far x hx), abs_zero, zero_mul]
  rw [sup hD, sup hE] at hid
  have cs : Continuous fun x : Space => ‖x - z‖ ^ 2 := by fun_prop
  have mΨ : AEStronglyMeasurable (fun x : Space => Psi r (‖x - z‖ ^ 2)) (volume.restrict (closedBall z 2)) :=
    ((Psi_smooth hr).continuous.comp cs).aestronglyMeasurable
  have mΨ' : AEStronglyMeasurable (fun x : Space => |deriv (Psi r) (‖x - z‖ ^ 2)|) (volume.restrict (closedBall z 2)) :=
    ((((Psi_smooth hr).continuous_deriv (by simp)).comp cs).abs).aestronglyMeasurable
  have my : AEStronglyMeasurable (fun x : Space => x - z) (volume.restrict (closedBall z 2)) :=
    (continuous_id.sub continuous_const).aestronglyMeasurable
  have n0 : ∀ x : Space, 0 ≤ Psi r (‖x - z‖ ^ 2) := fun x => Psi_nn hr (by positivity)
  have n1 : ∀ x : Space, Psi r (‖x - z‖ ^ 2) ≤ r ^ (-(9 / 8) : ℝ) := fun x => Psi_le_r hr (by positivity)
  have mulΨ : ∀ h : Space → ℝ, IntegrableOn h (closedBall z 2) volume → IntegrableOn (fun x => Psi r (‖x - z‖ ^ 2) * h x) (closedBall z 2) volume := by
    intro h hh
    refine (hh.norm.const_mul (r ^ (-(9 / 8) : ℝ))).mono' (mΨ.mul hh.1) (Eventually.of_forall fun x => ?_)
    rw [norm_mul, Real.norm_of_nonneg (n0 x)]
    exact mul_le_mul_of_nonneg_right (n1 x) (norm_nonneg _)
  have it : IntegrableOn (fun x => tr2 (P x)) (closedBall z 2) volume :=
    iH.mono' (m_tr2 mP) (Eventually.of_forall fun x => abs_le.2 ⟨neg_tr2_le _, tr2_le _⟩)
  have id : IntegrableOn (fun x => dv (P x) ^ 2) (closedBall z 2) volume :=
    (iH.const_mul 3).mono' ((m_dv mP).pow 2) (Eventually.of_forall fun x => by rw [Real.norm_of_nonneg (sq_nonneg _)]; exact dv_le _)
  have iD : IntegrableOn (fun x => Psi r (‖x - z‖ ^ 2) * (tr2 (P x) - dv (P x) ^ 2)) (closedBall z 2) volume := mulΨ _ (it.sub id)
  have iHF : IntegrableOn (fun x => hs (P x) + F x ^ 2) (closedBall z 2) volume := iH.add iF
  have good : ∀ᵐ x ∂(volume.restrict (closedBall z 2)), Good (P x) ∧ dv (P x) = F x :=
    (ae_restrict_iff' isClosed_closedBall.measurableSet).2 (hG.mono fun x hx h => hx (hb h))
  have bd : ∀ᵐ x ∂(volume.restrict (closedBall z 2)), |deriv (Psi r) (‖x - z‖ ^ 2)| *
      (‖x - z‖ ^ 2 * hs (P x) - ‖along (P x) (x - z)‖ ^ 2 + ‖normal (P x) (x - z) - dv (P x) • (x - z)‖ ^ 2) ≤
      (9 / 8 * Psi r (‖x - z‖ ^ 2) + 2 * L) * (26 / 25 * tr2 (P x) + 13 * F x ^ 2) := by
    filter_upwards [good] with x hx
    have a1 := rad_pt hx.1 hx.2 (x - z)
    have a2 := hL r (‖x - z‖ ^ 2) hr (by positivity)
    have a3 : 0 ≤ 26 / 25 * tr2 (P x) + 13 * F x ^ 2 := by nlinarith [hx.1.low, hs_nn (P x), sq_nonneg (F x)]
    have a4 := mul_le_mul_of_nonneg_left a1 (abs_nonneg (deriv (Psi r) (‖x - z‖ ^ 2)))
    have a5 := mul_le_mul_of_nonneg_right a2 a3
    nlinarith
  have iB : IntegrableOn (fun x => (9 / 8 * Psi r (‖x - z‖ ^ 2) + 2 * L) * (26 / 25 * tr2 (P x) + 13 * F x ^ 2)) (closedBall z 2) volume := by
    have h := (it.const_mul (26 / 25)).add (iF.const_mul 13)
    refine (((mulΨ _ h).const_mul (9 / 8)).add (h.const_mul (2 * L))).congr (Eventually.of_forall fun x => ?_)
    simp only [Pi.add_apply]; ring
  have iE : IntegrableOn (fun x => |deriv (Psi r) (‖x - z‖ ^ 2)| *
      (‖x - z‖ ^ 2 * hs (P x) - ‖along (P x) (x - z)‖ ^ 2 + ‖normal (P x) (x - z) - dv (P x) • (x - z)‖ ^ 2)) (closedBall z 2) volume := by
    refine iB.mono' (mΨ'.mul ((((my.norm.pow 2).mul (m_hs mP)).sub ((m_along mP my).norm.pow 2)).add
      (((m_normal mP my).sub ((m_dv mP).smul my)).norm.pow 2))) ?_
    filter_upwards [bd] with x hx
    rw [Real.norm_of_nonneg (mul_nonneg (abs_nonneg _) (by linarith [along_le (P x) (x - z), sq_nonneg ‖normal (P x) (x - z) - dv (P x) • (x - z)‖]))]
    exact hx
  have iΨH := mulΨ _ iH
  have iΨF := mulΨ _ iF
  have key : (∫ x in closedBall z 2, 11 / 2500 * (Psi r (‖x - z‖ ^ 2) * hs (P x))) ≤ ∫ x in closedBall z 2,
      ((Psi r (‖x - z‖ ^ 2) * (tr2 (P x) - dv (P x) ^ 2) - 17 / 20 * (|deriv (Psi r) (‖x - z‖ ^ 2)| *
        (‖x - z‖ ^ 2 * hs (P x) - ‖along (P x) (x - z)‖ ^ 2 + ‖normal (P x) (x - z) - dv (P x) • (x - z)‖ ^ 2))) +
        (14 * (Psi r (‖x - z‖ ^ 2) * F x ^ 2) + 30 * L * (hs (P x) + F x ^ 2))) := by
    refine integral_mono_ae (iΨH.const_mul _) ((iD.sub (iE.const_mul _)).add ((iΨF.const_mul 14).add ((iH.add iF).const_mul (30 * L)))) ?_
    filter_upwards [good, bd] with x hx hx2
    have a1 := mul_le_mul_of_nonneg_left hx.1.low (n0 x)
    have a2 := mul_le_mul_of_nonneg_left (tr2_le (P x)) L0
    have a3 := mul_nonneg (n0 x) (sq_nonneg (F x))
    have a4 := mul_nonneg L0 (sq_nonneg (F x))
    have a5 := mul_nonneg L0 (hs_nn (P x))
    simp only [hx.2] at hx2 ⊢
    nlinarith
  rw [comb iD (iE.const_mul _) (iΨF.const_mul 14) (iHF.const_mul (30 * L)), integral_const_mul, integral_const_mul, integral_const_mul, integral_const_mul,
    integral_add iH iF] at key
  -- the matter term
  have igz : Integrable (fun x => g (x - z)) volume := ig.comp_sub_right z
  have hm : (∫ x in closedBall z 2, Psi r (‖x - z‖ ^ 2) * F x ^ 2) ≤ 2 * m ^ 2 * W + 2 * r ^ (-(9 / 8) : ℝ) * ∫ x in closedBall z 2, (F x - f x) ^ 2 := by
    have h1 : (∫ x in closedBall z 2, Psi r (‖x - z‖ ^ 2) * F x ^ 2) ≤
        ∫ x in closedBall z 2, (2 * m ^ 2 * g (x - z) + 2 * r ^ (-(9 / 8) : ℝ) * (F x - f x) ^ 2) := by
      refine integral_mono_ae iΨF ((igz.integrableOn.const_mul _).add (iFf.const_mul _)) ?_
      have ne : ∀ᵐ x : Space ∂(volume.restrict (closedBall z 2)), x ≠ z := ae_restrict_of_ae (Measure.ae_ne volume z)
      filter_upwards [ne, ae_restrict_mem isClosed_closedBall.measurableSet] with x hx hx2
      have b1 : g (x - z) = ‖x - z‖ ^ (-(9 / 8) : ℝ) := Set.indicator_of_mem (by rwa [mem_closedBall_zero_iff, ← dist_eq_norm]) _
      have b2 : Psi r (‖x - z‖ ^ 2) ≤ g (x - z) := by rw [b1]; exact Psi_le_s hr (norm_pos_iff.2 (sub_ne_zero.2 hx))
      have b3 : f x ^ 2 ≤ m ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hf x) 2
      have b4 : F x ^ 2 ≤ 2 * m ^ 2 + 2 * (F x - f x) ^ 2 := by nlinarith [sq_nonneg (F x - 2 * f x)]
      have b5 := mul_le_mul_of_nonneg_left b4 (n0 x)
      have b6 := mul_le_mul_of_nonneg_right b2 (sq_nonneg m)
      have b7 := mul_le_mul_of_nonneg_right (n1 x) (sq_nonneg (F x - f x))
      nlinarith
    rw [integral_add (igz.integrableOn.const_mul _) (iFf.const_mul _), integral_const_mul, integral_const_mul] at h1
    have h3 : (∫ x in closedBall z 2, g (x - z)) ≤ W := by
      rw [hW, ← integral_sub_right_eq_self g z]
      exact setIntegral_le_integral igz (Eventually.of_forall fun x => g0 _)
    have := mul_le_mul_of_nonneg_left h3 (show 0 ≤ 2 * m ^ 2 by positivity)
    linarith
  -- the small ball
  have hs1 : ball z r ⊆ closedBall z 2 := ball_subset_closedBall.trans (closedBall_subset_closedBall (by linarith))
  have hl : 1 / 2 * r ^ (-(9 / 8) : ℝ) * (∫ x in ball z r, hs (P x)) ≤ ∫ x in closedBall z 2, Psi r (‖x - z‖ ^ 2) * hs (P x) := by
    rw [← integral_const_mul]
    refine (setIntegral_mono_on ((iH.mono_set hs1).const_mul _) (iΨH.mono_set hs1) measurableSet_ball fun x hx => ?_).trans
      (setIntegral_mono_set iΨH (Eventually.of_forall fun x => mul_nonneg (n0 x) (hs_nn _)) hs1.eventuallyLE)
    rw [mem_ball, dist_eq_norm] at hx
    exact mul_le_mul_of_nonneg_right (Psi_ge hr hr1 (by positivity) (pow_le_pow_left₀ (norm_nonneg _) hx.le 2)) (hs_nn _)
  have s1 : (∫ x in closedBall z 2, F x ^ 2) ≤ ∫ x in U, F x ^ 2 := setIntegral_mono_set hF (Eventually.of_forall fun x => sq_nonneg _) hb.eventuallyLE
  have s2 : (∫ x in closedBall z 2, (F x - f x) ^ 2) ≤ ∫ x in U, (F x - f x) ^ 2 := setIntegral_mono_set hFf (Eventually.of_forall fun x => sq_nonneg _) hb.eventuallyLE
  have a1 : 0 ≤ ∫ x in U, ‖V x‖ ^ 2 := integral_nonneg fun x => by positivity
  have a2 : 0 ≤ ∫ x in U, F x ^ 2 := integral_nonneg fun x => by positivity
  have a3 : 0 ≤ ∫ x in U, (F x - f x) ^ 2 := integral_nonneg fun x => by positivity
  have pq : r ^ (9 / 8 : ℝ) * r ^ (-(9 / 8) : ℝ) = 1 := by rw [← Real.rpow_add hr]; norm_num
  have q0 : 0 < r ^ (9 / 8 : ℝ) := by positivity
  have p0 : 0 < r ^ (-(9 / 8) : ℝ) := by positivity
  generalize r ^ (9 / 8 : ℝ) = q at *
  generalize r ^ (-(9 / 8) : ℝ) = p at *
  generalize (∫ x in U, ‖V x‖ ^ 2) = v at *
  generalize (∫ x in U, F x ^ 2) = w at *
  generalize (∫ x in U, (F x - f x) ^ 2) = d at *
  generalize (∫ x in ball z r, hs (P x)) = H at *
  have k1 : 11 / 5000 * (p * H) ≤ 14 * (2 * m ^ 2 * W + 2 * p * d) + 30 * L * (C1 * (v + w) + w) := by
    have := mul_le_mul_of_nonneg_left s2 p0.le
    have := mul_le_mul_of_nonneg_left (add_le_add h2 s1) (show 0 ≤ 30 * L by positivity)
    linarith
  have k2 := mul_le_mul_of_nonneg_left k1 q0.le
  have k3 : q * (11 / 5000 * (p * H)) = 11 / 5000 * H := by linear_combination (11 / 5000 * H) * pq
  have k4 : q * (14 * (2 * m ^ 2 * W + 2 * p * d) + 30 * L * (C1 * (v + w) + w)) = 28 * W * (q * m ^ 2) + 28 * d + 30 * L * (C1 * (q * (v + w)) + q * w) := by
    linear_combination (28 * d) * pq
  rw [k3, k4] at k2
  have t1 : 0 ≤ q * m ^ 2 := by positivity
  have t2 : 0 ≤ q * v := by positivity
  have t3 : 0 ≤ q * w := by positivity
  have k5 : 28 * W * (q * m ^ 2) + 28 * d + 30 * L * (C1 * (q * (v + w)) + q * w) ≤ (28 * W + 28 + 30 * L * (C1 + 1)) * (q * (m ^ 2 + v + w) + d) := by
    rw [← sub_nonneg]
    have : (28 * W + 28 + 30 * L * (C1 + 1)) * (q * (m ^ 2 + v + w) + d) - (28 * W * (q * m ^ 2) + 28 * d + 30 * L * (C1 * (q * (v + w)) + q * w)) =
      28 * W * (q * v + q * w + d) + 28 * (q * m ^ 2 + q * v + q * w) + 30 * L * (C1 * (q * m ^ 2 + d) + (q * m ^ 2 + q * v + d)) := by ring
    rw [this]
    positivity
  linarith

end FEX5.L4

namespace FEX5.L4

/-- two fields close in mean square: the size of one from the other -/
lemma sq_two {E : Type*} [NormedAddCommGroup E] {S : Set Space} {p q : Space → E} (hp : IntegrableOn (fun x => ‖p x‖ ^ 2) S volume)
    (hpq : IntegrableOn (fun x => ‖q x - p x‖ ^ 2) S volume) (hq : AEStronglyMeasurable q (volume.restrict S)) :
    IntegrableOn (fun x => ‖q x‖ ^ 2) S volume ∧ (∫ x in S, ‖q x‖ ^ 2) ≤ 2 * (∫ x in S, ‖p x‖ ^ 2) + 2 * ∫ x in S, ‖q x - p x‖ ^ 2 := by
  have hb : ∀ x, ‖q x‖ ^ 2 ≤ 2 * ‖p x‖ ^ 2 + 2 * ‖q x - p x‖ ^ 2 := fun x => by
    have h := norm_add_le (p x) (q x - p x)
    rw [add_sub_cancel] at h
    nlinarith [pow_le_pow_left₀ (norm_nonneg _) h 2, sq_nonneg (‖p x‖ - ‖q x - p x‖)]
  have hi := (hp.const_mul 2).add (hpq.const_mul 2)
  have h1 : IntegrableOn (fun x => ‖q x‖ ^ 2) S volume :=
    hi.mono' (hq.norm.pow 2) (Eventually.of_forall fun x => by rw [Real.norm_of_nonneg (by positivity)]; exact hb x)
  refine ⟨h1, ?_⟩
  rw [← integral_const_mul, ← integral_const_mul, ← integral_add (hp.const_mul 2) (hpq.const_mul 2)]
  exact integral_mono h1 hi hb

end FEX5.L4

open FEX5.L4 in
/-- L4. around every point the flux of a solution settles to a constant, faster than the radius -/
theorem FEX5.fluxDecay (hR : FEX5.RadialFlux) (hI : FEX5.FluxIdentity) (hB : FEX5.BallPoincare) (K : SOB1.Coef) (hr : FEX5.Regularised K)
    (hd : FEX5.SecondDerivatives K) : FEX5.FluxDecay K := by
  intro f u g hf hfc hu hs R hR0
  obtain ⟨A, A0, hA⟩ := decay hR hI
  obtain ⟨B, B0, hB⟩ := hB
  obtain ⟨m, hm⟩ := hf.bounded_above_of_compact_support hfc
  have ha := K.a0_pos
  have hcp := K.c_pos
  have mv : AEStronglyMeasurable (fun x => K.Df (g x)) volume := K.Df_continuous.comp_aestronglyMeasurable hu.meas_g
  have iv : ∀ S : ℝ, IntegrableOn (fun x => ‖K.Df (g x)‖ ^ 2) (ball 0 S) volume := fun S => by
    refine Integrable.mono' ((hu.sq_g S).const_mul ((2 * K.c / K.a0 ^ 2) ^ 2)) (mv.norm.pow 2).restrict (Eventually.of_forall fun x => ?_)
    have h1 : ‖K.Df (g x)‖ ≤ 2 * K.c / K.a0 ^ 2 * ‖g x‖ := by
      rw [FEX2.U.Df_eq, norm_smul, Real.norm_of_nonneg (mul_nonneg (by positivity) (FEX2.U.mu_nn ha (norm_nonneg _)))]
      exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_right (by positivity) (FEX2.U.mu_le_one ha (norm_nonneg _))) (norm_nonneg _)
    rw [Real.norm_of_nonneg (by positivity), ← mul_pow]
    exact pow_le_pow_left₀ (norm_nonneg _) h1 2
  have ff : ∀ S : ℝ, IntegrableOn (fun x => ‖f x‖ ^ 2) (ball 0 S) volume := fun S => FEX2.U.cont_ball (hf.norm.pow 2) S
  set a := ∫ x in ball (0 : Space) (R + 4), ‖K.Df (g x)‖ ^ 2 with hav
  set b := ∫ x in ball (0 : Space) (R + 4), ‖f x‖ ^ 2 with hbv
  have a0 : 0 ≤ a := integral_nonneg fun x => by positivity
  have b0 : 0 ≤ b := integral_nonneg fun x => by positivity
  refine ⟨2 + 2 * (B * (A * (m ^ 2 + (2 * a + 2) + (2 * b + 2) + 1))), by positivity, fun z hz r r0 r1 => ?_⟩
  have e0 : 0 < r ^ (25 / 8 : ℝ) := by positivity
  have e1 : r ^ (25 / 8 : ℝ) ≤ 1 := Real.rpow_le_one r0.le r1 (by norm_num)
  have e2 : r ^ (25 / 8 : ℝ) ≤ r ^ (9 / 8 : ℝ) := Real.rpow_le_rpow_of_exponent_ge r0 r1 (by norm_num)
  have e3 : r ^ 2 * r ^ (9 / 8 : ℝ) = r ^ (25 / 8 : ℝ) := by rw [← Real.rpow_natCast, ← Real.rpow_add r0]; norm_num
  obtain ⟨ε, w, G, F, h0, h1, h2, h3, h4, h5⟩ := hr f u g hf hfc hu hs (R + 5) (r ^ (25 / 8 : ℝ)) (by linarith) e0
  obtain ⟨P, hS, hG⟩ := hd ε (R + 5) w G F h0 h1 h2 h3 (R + 4) (by linarith) (by linarith)
  have hsub : ball (0 : Space) (R + 4) ⊆ ball 0 (R + 5) := ball_subset_ball (by linarith)
  have mV : AEStronglyMeasurable (fun x => K.Df (G x) + ε • G x) volume :=
    (K.Df_continuous.comp_aestronglyMeasurable h1.mem_G.1).add (h1.mem_G.1.const_smul ε)
  have iG : Integrable (fun x => ‖G x‖ ^ 2) volume := h1.mem_G.integrable_norm_pow (by norm_num)
  -- the regular flux is square integrable on the larger ball too
  have iV5 : IntegrableOn (fun x => ‖K.Df (G x) + ε • G x‖ ^ 2) (ball 0 (R + 5)) volume := by
    refine (iG.integrableOn.const_mul ((2 * K.c / K.a0 ^ 2 + ε) ^ 2)).mono' (mV.norm.pow 2).restrict (Eventually.of_forall fun x => ?_)
    have h1 : ‖K.Df (G x) + ε • G x‖ ≤ (2 * K.c / K.a0 ^ 2 + ε) * ‖G x‖ := by
      refine (norm_add_le _ _).trans ?_
      rw [FEX2.U.Df_eq, norm_smul, norm_smul, Real.norm_of_nonneg (mul_nonneg (by positivity) (FEX2.U.mu_nn ha (norm_nonneg _))), Real.norm_of_nonneg h0.le, add_mul]
      exact add_le_add (mul_le_mul_of_nonneg_right (mul_le_of_le_one_right (by positivity) (FEX2.U.mu_le_one ha (norm_nonneg _))) (norm_nonneg _)) le_rfl
    rw [Real.norm_of_nonneg (by positivity), ← mul_pow]
    exact pow_le_pow_left₀ (norm_nonneg _) h1 2
  have iF5 : IntegrableOn (fun x => ‖F x‖ ^ 2) (ball 0 (R + 5)) volume := (h2.integrable_norm_pow (by norm_num)).integrableOn
  have iVd : IntegrableOn (fun x => ‖K.Df (G x) + ε • G x - K.Df (g x)‖ ^ 2) (ball 0 (R + 5)) volume := FEX2.U.sq_sub mV mv iV5 (iv _)
  have iFd : IntegrableOn (fun x => ‖F x - f x‖ ^ 2) (ball 0 (R + 5)) volume := FEX2.U.sq_sub h2.1 hf.aestronglyMeasurable iF5 (ff _)
  have nn : ∀ (x : Space), ‖F x - f x‖ ^ 2 = (F x - f x) ^ 2 := fun x => by rw [Real.norm_eq_abs, sq_abs]
  have nF : ∀ (x : Space), ‖F x‖ ^ 2 = F x ^ 2 := fun x => by rw [Real.norm_eq_abs, sq_abs]
  have dV : (∫ x in ball (0 : Space) (R + 4), ‖K.Df (G x) + ε • G x - K.Df (g x)‖ ^ 2) ≤ r ^ (25 / 8 : ℝ) :=
    (setIntegral_mono_set iVd (Eventually.of_forall fun x => by positivity) hsub.eventuallyLE).trans h4
  have dF : (∫ x in ball (0 : Space) (R + 4), ‖F x - f x‖ ^ 2) ≤ r ^ (25 / 8 : ℝ) := by
    refine (setIntegral_mono_set iFd (Eventually.of_forall fun x => by positivity) hsub.eventuallyLE).trans ?_
    simp only [nn]; exact h5
  have sV := (sq_two (iv (R + 4)) (iVd.mono_set hsub) mV.restrict).2
  have sF := (sq_two (ff (R + 4)) (iFd.mono_set hsub) h2.1.restrict).2
  have zb : ∀ s : ℝ, s ≤ 3 → closedBall z s ⊆ ball (0 : Space) (R + 4) := fun s hs x hx => by
    rw [mem_ball_zero_iff] at hz ⊢
    rw [mem_closedBall, dist_eq_norm] at hx
    have := norm_add_le (x - z) z
    rw [sub_add_cancel] at this
    linarith
  have k1 := hA (ball 0 (R + 4)) _ P F f m z r isOpen_ball hS h2.1 (by simpa only [nF] using iF5.mono_set hsub) (by simpa only [nn] using iFd.mono_set hsub)
    (fun x => hm x) hG (zb 3 le_rfl) r0 r1
  simp only [nn] at dF
  simp only [nF] at sF
  have hzr : ball z r ⊆ ball (0 : Space) (R + 4) := ball_subset_closedBall.trans (zb r (by linarith))
  obtain ⟨c, hc⟩ := hB _ _ P isOpen_ball hS z r r0 (zb r (by linarith))
  refine ⟨c, ?_⟩
  have k2 : (∫ x in ball z r, FEX5.hs (P x)) ≤ A * (m ^ 2 + (2 * a + 2) + (2 * b + 2) + 1) * r ^ (9 / 8 : ℝ) := by
    refine k1.trans ?_
    rw [mul_assoc]
    refine mul_le_mul_of_nonneg_left ?_ A0
    have q0 : 0 ≤ r ^ (9 / 8 : ℝ) := by positivity
    have s1 : (∫ x in ball (0 : Space) (R + 4), ‖K.Df (G x) + ε • G x‖ ^ 2) ≤ 2 * a + 2 := by linarith
    have s2 : (∫ x in ball (0 : Space) (R + 4), F x ^ 2) ≤ 2 * b + 2 := by
      simp only [nn] at sF; linarith
    have := mul_le_mul_of_nonneg_left (add_le_add (add_le_add (le_refl (m ^ 2)) s1) s2) q0
    linarith
  have k3 : (∫ x in ball z r, ‖K.Df (G x) + ε • G x - c‖ ^ 2) ≤ B * (A * (m ^ 2 + (2 * a + 2) + (2 * b + 2) + 1)) * r ^ (25 / 8 : ℝ) := by
    refine hc.trans ((mul_le_mul_of_nonneg_left k2 (by positivity)).trans (le_of_eq ?_))
    rw [← e3]; ring
  have cc : IntegrableOn (fun _ : Space => ‖c‖ ^ 2) (ball z r) volume := integrableOn_const (by exact measure_ball_lt_top.ne)
  have j1 : IntegrableOn (fun x => ‖K.Df (G x) + ε • G x - c‖ ^ 2) (ball z r) volume :=
    FEX2.U.sq_sub mV aestronglyMeasurable_const ((iV5.mono_set hsub).mono_set hzr) cc
  have j2 : IntegrableOn (fun x => ‖(K.Df (g x) - c) - (K.Df (G x) + ε • G x - c)‖ ^ 2) (ball z r) volume := by
    refine ((iVd.mono_set hsub).mono_set hzr).congr_fun (fun x _ => ?_) measurableSet_ball
    simp only [sub_sub_sub_cancel_right]; rw [norm_sub_rev]
  have k4 := (sq_two j1 j2 (mv.sub aestronglyMeasurable_const).restrict).2
  have k5 : (∫ x in ball z r, ‖(K.Df (g x) - c) - (K.Df (G x) + ε • G x - c)‖ ^ 2) ≤ r ^ (25 / 8 : ℝ) := by
    refine le_trans (le_of_eq ?_) ((setIntegral_mono_set (iVd.mono_set hsub) (Eventually.of_forall fun x => by positivity) hzr.eventuallyLE).trans dV)
    refine setIntegral_congr_fun measurableSet_ball fun x _ => ?_
    simp only [sub_sub_sub_cancel_right]; rw [norm_sub_rev]
  linarith

#print axioms FEX5.fluxDecay
