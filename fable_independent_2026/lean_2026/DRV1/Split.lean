import DRV1.Newton
import Mathlib.Analysis.SpecialFunctions.Arsinh

/-!
# DRV1 addendum A4: QUMOND's second solve by a monopole split

Lane DRV1, addendum A4 (criteria FROZEN_CRITERIA_A4.md, origin d68da9d1c2). V = nu(|g|/a0) g (`phantomV`, A3).
Split V(g_N) = V(g_pm) + W, g_pm = -G M x/|x|^3 the point-mass field of the same mass.
* Q1 `Phi0_hasDeriv`, `Phi0_slope`, `radial_grad`, `monopole_gradient`: V(g_pm) = -grad Phi0(|x|) exactly, with
  Phi0(r) = -sqrt(A)/r - sqrt(A + B r^2)/r + sqrt(B) arsinh(r sqrt(B/A)), A = (GM)^2/4, B = a0 G M;
  `Phi0_log_growth`: Phi0(r) - sqrt(a0 G M) log r has a finite limit.
* Q2 `phantomV_lip`: |V(g) - V(h)| <= (1 + 2 sqrt(a0/|g|)) |g - h| for g != 0, all h.
* Q3 `kernel_bound`, `gN_multipole`: rho continuous, supported in the R-ball, centre of mass 0:
  |g_N(x) - g_pm(x)| <= 603 |G| (integral |rho|) R^2 / |x|^4 for |x| >= 2R.
* Q4 `phantom_remainder_decay`: |W(x)| <= E/|x|^4 + 2 sqrt(a0/(GM)) E/|x|^3, E = 603 |G| (integral |rho|) R^2.
* Q5 `growth_class_unique`: equal lap3 and a decaying difference force equality.
RESIDUAL: R1 div W = O(|x|^-4) (needs the derivative of g_N - g_pm and of V); R2 a Newton-potential theorem for
the non-compactly-supported, C^1-only source div W (A3 needs C^2 compact support), hence the existence of Phi_W;
R3 interior field nulls (V Holder-1/2 there); R4 g_N = -grad u (A3's potential) outside the support.
-/

open MeasureTheory Filter Topology Metric

namespace DRV1

/-! ## Q1: the monopole -/

/-- The closed-form monopole potential (A = (GM)^2/4, B = a0 G M). -/
noncomputable def Phi0 (A B r : ℝ) : ℝ :=
  -Real.sqrt A / r - Real.sqrt (A + B * r ^ 2) / r + Real.sqrt B * Real.arsinh (r * Real.sqrt (B / A))

theorem Phi0_hasDeriv {A B r : ℝ} (hA : 0 < A) (hB : 0 < B) (hr : 0 < r) :
    HasDerivAt (Phi0 A B) ((Real.sqrt A + Real.sqrt (A + B * r ^ 2)) / r ^ 2) r := by
  have hS : 0 < A + B * r ^ 2 := by positivity
  set S := Real.sqrt (A + B * r ^ 2) with hSdef
  have hSpos : 0 < S := Real.sqrt_pos.mpr hS
  have hk : 0 < Real.sqrt (B / A) := Real.sqrt_pos.mpr (div_pos hB hA)
  have d1 : HasDerivAt (fun r : ℝ => -Real.sqrt A / r) (Real.sqrt A / r ^ 2) r := by
    have := (hasDerivAt_inv hr.ne').const_mul (-Real.sqrt A)
    have e : (fun r : ℝ => -Real.sqrt A / r) = fun y => -Real.sqrt A * y⁻¹ := by funext t; ring
    rw [e]; exact this.congr_deriv (by rw [neg_mul_neg, div_eq_mul_inv])
  have dq : HasDerivAt (fun r : ℝ => A + B * r ^ 2) (B * (2 * r)) r := by
    simpa using ((hasDerivAt_pow 2 r).const_mul B).const_add A
  have ds : HasDerivAt (fun r : ℝ => Real.sqrt (A + B * r ^ 2)) (B * (2 * r) / (2 * S)) r :=
    dq.sqrt hS.ne'
  have d2 : HasDerivAt (fun r : ℝ => Real.sqrt (A + B * r ^ 2) / r)
      ((B * (2 * r) / (2 * S) * r - S * 1) / r ^ 2) r :=
    ds.div (hasDerivAt_id r) hr.ne'
  have da : HasDerivAt (fun r : ℝ => Real.sqrt B * Real.arsinh (r * Real.sqrt (B / A)))
      (Real.sqrt B * ((Real.sqrt (1 + (r * Real.sqrt (B / A)) ^ 2))⁻¹ * Real.sqrt (B / A))) r :=
    ((Real.hasDerivAt_arsinh _).comp r ((hasDerivAt_id r).mul_const _)).const_mul _ |>.congr_deriv
      (by simp)
  have e1 : Real.sqrt (1 + (r * Real.sqrt (B / A)) ^ 2) = S / Real.sqrt A := by
    rw [mul_pow, Real.sq_sqrt (div_pos hB hA).le, hSdef, ← Real.sqrt_div' _ hA.le]
    congr 1; field_simp
  have e2 : Real.sqrt B * Real.sqrt (B / A) = B / Real.sqrt A := by
    rw [Real.sqrt_div' _ hA.le, mul_div_assoc', Real.mul_self_sqrt hB.le]
  have hsA : 0 < Real.sqrt A := Real.sqrt_pos.mpr hA
  have hS2 : S ^ 2 = A + B * r ^ 2 := Real.sq_sqrt hS.le
  refine ((d1.sub d2).add da).congr_deriv ?_
  rw [e1, inv_div, show Real.sqrt B * (Real.sqrt A / S * Real.sqrt (B / A)) =
    Real.sqrt A / S * (Real.sqrt B * Real.sqrt (B / A)) by ring, e2]
  field_simp
  nlinarith [hS2]

/-- Phi0's slope is QUMOND's monopole field nu(GM/(a0 r^2)) GM/r^2. -/
theorem Phi0_slope {G M a0 r : ℝ} (hGM : 0 < G * M) (ha : 0 < a0) (hr : 0 < r) :
    (Real.sqrt ((G * M) ^ 2 / 4) + Real.sqrt ((G * M) ^ 2 / 4 + a0 * (G * M) * r ^ 2)) / r ^ 2 =
      nuB (G * M / (a0 * r ^ 2)) * (G * M / r ^ 2) := by
  have hG : G ≠ 0 := left_ne_zero_of_mul hGM.ne'
  have hM : M ≠ 0 := right_ne_zero_of_mul hGM.ne'
  have h1 : Real.sqrt ((G * M) ^ 2 / 4) = G * M / 2 := by
    rw [show (G * M) ^ 2 / 4 = (G * M / 2) ^ 2 by ring, Real.sqrt_sq (by positivity)]
  have h2 : Real.sqrt ((G * M) ^ 2 / 4 + a0 * (G * M) * r ^ 2) =
      Real.sqrt (1 / 4 + 1 / (G * M / (a0 * r ^ 2))) * (G * M) := by
    rw [← Real.sqrt_sq hGM.le, ← Real.sqrt_mul (by positivity), Real.sqrt_sq hGM.le]
    congr 1; field_simp <;> ring
  rw [h1, h2]; unfold nuB; field_simp <;> ring

theorem arsinh_sub_log {k r : ℝ} (hk : 0 < k) (hr : 0 < r) :
    Real.arsinh (r * k) - Real.log r = Real.log (k + Real.sqrt (r⁻¹ ^ 2 + k ^ 2)) := by
  rw [Real.arsinh, ← Real.log_div (by positivity) hr.ne']
  congr 1
  have h : 1 + (r * k) ^ 2 = r ^ 2 * (r⁻¹ ^ 2 + k ^ 2) := by field_simp <;> ring
  rw [h, Real.sqrt_mul (by positivity), Real.sqrt_sq hr.le]
  field_simp <;> ring

/-- Logarithmic growth: Phi0(r) - sqrt(B) log r has a finite limit. -/
theorem Phi0_log_growth {A B : ℝ} (hA : 0 < A) (hB : 0 < B) :
    Tendsto (fun r => Phi0 A B r - Real.sqrt B * Real.log r) atTop
      (𝓝 (-Real.sqrt B + Real.sqrt B * Real.log (2 * Real.sqrt (B / A)))) := by
  set k := Real.sqrt (B / A)
  have hk : 0 < k := Real.sqrt_pos.mpr (div_pos hB hA)
  have hinv : Tendsto (fun r : ℝ => r⁻¹) atTop (𝓝[>] 0) := tendsto_inv_atTop_nhdsGT_zero
  have hinv0 : Tendsto (fun r : ℝ => r⁻¹) atTop (𝓝 0) := tendsto_inv_atTop_zero
  let f : ℝ → ℝ := fun t => -Real.sqrt A * t - Real.sqrt (A * t ^ 2 + B) +
    Real.sqrt B * Real.log (k + Real.sqrt (t ^ 2 + k ^ 2))
  have hf : Continuous f := by
    refine ((continuous_const.mul continuous_id).sub ((continuous_const.mul (continuous_pow 2)).add
      continuous_const).sqrt).add (continuous_const.mul ?_)
    refine Continuous.log ((continuous_const.add ((continuous_pow 2).add continuous_const).sqrt)) ?_
    intro t; positivity
  have hf0 : f 0 = -Real.sqrt B + Real.sqrt B * Real.log (2 * Real.sqrt (B / A)) := by
    simp only [f]
    rw [show (0 : ℝ) ^ 2 + k ^ 2 = k ^ 2 by ring, Real.sqrt_sq hk.le, show A * (0 : ℝ) ^ 2 + B = B by ring,
      show k + k = 2 * k by ring]; ring
  rw [← hf0]
  refine ((hf.tendsto 0).comp hinv0).congr' ?_
  filter_upwards [eventually_gt_atTop 0] with r hr
  simp only [Function.comp, f, Phi0]
  have e1 : Real.sqrt (A + B * r ^ 2) / r = Real.sqrt (A * r⁻¹ ^ 2 + B) := by
    rw [← Real.sqrt_sq hr.le, ← Real.sqrt_div' _ (by positivity), Real.sqrt_sq hr.le]
    congr 1; field_simp
  have e2 := arsinh_sub_log hk hr
  rw [e1, div_eq_mul_inv, ← e2]; ring


/-- Q1(a): a radial function F(|x|) has gradient F'(|x|) x/|x| at x != 0 (a radial field is a gradient). -/
theorem radial_grad {F : ℝ → ℝ} {f : ℝ} {x : E3} (hx : x ≠ 0) (hF : HasDerivAt F f ‖x‖) :
    HasFDerivAt (fun y : E3 => F ‖y‖) ((f / ‖x‖) • innerSL ℝ x) x := by
  have hn : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have h2 : HasFDerivAt (fun y : E3 => ‖y‖ ^ 2) (2 • innerSL ℝ x) x := (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have h3 : HasFDerivAt (fun y : E3 => Real.sqrt (‖y‖ ^ 2)) ((1 / (2 * Real.sqrt (‖x‖ ^ 2))) • (2 • innerSL ℝ x)) x :=
    h2.sqrt (by positivity)
  have e : (fun y : E3 => Real.sqrt (‖y‖ ^ 2)) = fun y => ‖y‖ := by funext y; exact Real.sqrt_sq (norm_nonneg y)
  rw [e, Real.sqrt_sq hn.le] at h3
  have h4 := hF.comp_hasFDerivAt x h3
  refine h4.congr_fderiv ?_
  ext v
  simp only [ContinuousLinearMap.smul_apply, smul_eq_mul, innerSL_apply_apply]
  field_simp; ring

/-- The inverse-square kernel K(x) = x/|x|^3. -/
noncomputable def Kv (x : E3) : E3 := (‖x‖ ^ 3)⁻¹ • x

/-- The point-mass Newtonian field. -/
noncomputable def gpm (G M : ℝ) (x : E3) : E3 := -(G * M) • Kv x

theorem gpm_norm {G M : ℝ} (hGM : 0 < G * M) {x : E3} (hx : x ≠ 0) : ‖gpm G M x‖ = G * M / ‖x‖ ^ 2 := by
  have hn : 0 < ‖x‖ := norm_pos_iff.mpr hx
  rw [gpm, Kv, norm_smul, norm_smul, norm_neg, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos hGM,
    abs_of_pos (by positivity)]
  field_simp

/-- Q1: the monopole's phantom field V(g_pm) is minus the gradient of the closed-form Phi0(|x|). -/
theorem monopole_gradient {G M a0 : ℝ} (hGM : 0 < G * M) (ha : 0 < a0) {x : E3} (hx : x ≠ 0) (v : E3) :
    fderiv ℝ (fun y : E3 => Phi0 ((G * M) ^ 2 / 4) (a0 * (G * M)) ‖y‖) x v =
      -inner ℝ (phantomV a0 (gpm G M x)) v := by
  have hn : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have hd := Phi0_hasDeriv (A := (G * M) ^ 2 / 4) (B := a0 * (G * M)) (by positivity) (by positivity) hn
  rw [Phi0_slope hGM ha hn] at hd
  rw [(radial_grad hx hd).fderiv]
  have hg : gpm G M x ≠ 0 := by
    intro h; have := gpm_norm hGM hx; rw [h, norm_zero] at this
    have : 0 < G * M / ‖x‖ ^ 2 := by positivity
    linarith
  rw [phantomV, if_neg hg, gpm_norm hGM hx, gpm, Kv]
  simp only [ContinuousLinearMap.smul_apply, smul_eq_mul, innerSL_apply_apply, inner_smul_left,
    RCLike.conj_to_real]
  rw [show G * M / ‖x‖ ^ 2 / a0 = G * M / (a0 * ‖x‖ ^ 2) by field_simp]
  field_simp

/-! ## Q2: the nonlinear map V is Lipschitz-type away from g = 0 -/

theorem phantomV_lip {a0 : ℝ} (ha : 0 < a0) {g : E3} (hg : g ≠ 0) (h : E3) :
    ‖phantomV a0 g - phantomV a0 h‖ ≤ (1 + 2 * Real.sqrt (a0 / ‖g‖)) * ‖g - h‖ := by
  have hn : 0 < ‖g‖ := norm_pos_iff.mpr hg
  have hs0 : 0 ≤ Real.sqrt (a0 / ‖g‖) := Real.sqrt_nonneg _
  by_cases hh : h = 0
  · subst hh
    rw [show phantomV a0 0 = 0 by simp [phantomV], sub_zero, sub_zero]
    have hb := phantomV_bound ha g
    have : Real.sqrt (a0 * ‖g‖) = Real.sqrt (a0 / ‖g‖) * ‖g‖ := by
      rw [← Real.sqrt_sq hn.le, ← Real.sqrt_mul (by positivity), Real.sqrt_sq hn.le]
      congr 1; field_simp
    nlinarith
  have hm : 0 < ‖h‖ := norm_pos_iff.mpr hh
  set p := Real.sqrt (1 / 4 + a0 / ‖g‖) with hp
  set q := Real.sqrt (1 / 4 + a0 / ‖h‖) with hq
  have hp0 : 0 < p := Real.sqrt_pos.mpr (by positivity)
  have hq0 : 0 < q := Real.sqrt_pos.mpr (by positivity)
  have hVg : phantomV a0 g = (1 / 2 + p) • g := by
    rw [phantomV, if_neg hg, nuB, hp]; congr 3; field_simp
  have hVh : phantomV a0 h = (1 / 2 + q) • h := by
    rw [phantomV, if_neg hh, nuB, hq]; congr 3; field_simp
  have split : phantomV a0 g - phantomV a0 h = (1 / 2 + p) • (g - h) + (p - q) • h := by
    rw [hVg, hVh, smul_sub]; module
  rw [split]
  have hp_le : p ≤ 1 / 2 + Real.sqrt (a0 / ‖g‖) := by
    rw [hp]
    calc Real.sqrt (1 / 4 + a0 / ‖g‖) ≤ Real.sqrt (1 / 4) + Real.sqrt (a0 / ‖g‖) := by
          rw [Real.sqrt_le_iff]; refine ⟨by positivity, ?_⟩
          have := Real.sq_sqrt (show (0 : ℝ) ≤ 1 / 4 by norm_num)
          have := Real.sq_sqrt (show (0 : ℝ) ≤ a0 / ‖g‖ by positivity)
          nlinarith [Real.sqrt_nonneg (1 / 4 : ℝ)]
      _ = 1 / 2 + Real.sqrt (a0 / ‖g‖) := by
          rw [show (1 / 4 : ℝ) = (1 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have hp_ge : Real.sqrt (a0 / ‖g‖) ≤ p := Real.sqrt_le_sqrt (by linarith)
  have hsq : 0 < Real.sqrt (a0 / ‖g‖) := Real.sqrt_pos.mpr (by positivity)
  -- |p - q| |h| <= sqrt(a0/|g|) |g - h|
  have hpq : |p - q| * ‖h‖ ≤ Real.sqrt (a0 / ‖g‖) * ‖g - h‖ := by
    have hp2 : p ^ 2 = 1 / 4 + a0 / ‖g‖ := Real.sq_sqrt (by positivity)
    have hq2 : q ^ 2 = 1 / 4 + a0 / ‖h‖ := Real.sq_sqrt (by positivity)
    have hdiff : |p - q| * (p + q) = a0 * |‖h‖ - ‖g‖| / (‖g‖ * ‖h‖) := by
      rw [← abs_of_pos (add_pos hp0 hq0), ← abs_mul]
      rw [show (p - q) * (p + q) = a0 * (‖h‖ - ‖g‖) / (‖g‖ * ‖h‖) by
        rw [show (p - q) * (p + q) = p ^ 2 - q ^ 2 by ring, hp2, hq2]; field_simp; ring]
      rw [abs_div, abs_mul, abs_of_pos ha, abs_of_pos (mul_pos hn hm)]
    have hng : |‖h‖ - ‖g‖| ≤ ‖g - h‖ := by
      rw [abs_sub_comm]; exact abs_norm_sub_norm_le g h
    have key : |p - q| * ‖h‖ * (p + q) * ‖g‖ = a0 * |‖h‖ - ‖g‖| := by
      rw [show |p - q| * ‖h‖ * (p + q) * ‖g‖ = (|p - q| * (p + q)) * (‖g‖ * ‖h‖) by ring, hdiff]
      field_simp
    have hs2 : Real.sqrt (a0 / ‖g‖) ^ 2 * ‖g‖ = a0 := by
      rw [Real.sq_sqrt (by positivity)]; field_simp
    -- |p-q||h| (p+q) |g| <= a0 |g-h| and (p+q)|g| >= sqrt(a0/|g|)|g|, a0 = s^2 |g|
    have hX : 0 ≤ |p - q| * ‖h‖ := by positivity
    by_contra hc
    push Not at hc
    have h1 : |p - q| * ‖h‖ * (p + q) * ‖g‖ > Real.sqrt (a0 / ‖g‖) * ‖g - h‖ * (Real.sqrt (a0 / ‖g‖)) * ‖g‖ := by
      have : Real.sqrt (a0 / ‖g‖) ≤ p + q := by linarith
      have hgh : 0 ≤ ‖g - h‖ := norm_nonneg _
      calc Real.sqrt (a0 / ‖g‖) * ‖g - h‖ * Real.sqrt (a0 / ‖g‖) * ‖g‖
          ≤ Real.sqrt (a0 / ‖g‖) * ‖g - h‖ * (p + q) * ‖g‖ := by gcongr
        _ < |p - q| * ‖h‖ * (p + q) * ‖g‖ := by gcongr
    rw [key] at h1
    have : a0 * |‖h‖ - ‖g‖| ≤ a0 * ‖g - h‖ := mul_le_mul_of_nonneg_left hng ha.le
    nlinarith
  calc ‖(1 / 2 + p) • (g - h) + (p - q) • h‖ ≤ ‖(1 / 2 + p) • (g - h)‖ + ‖(p - q) • h‖ := norm_add_le _ _
    _ = (1 / 2 + p) * ‖g - h‖ + |p - q| * ‖h‖ := by
        rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (by positivity)]
    _ ≤ (1 + 2 * Real.sqrt (a0 / ‖g‖)) * ‖g - h‖ := by nlinarith [norm_nonneg (g - h)]


/-! ## Q3: the multipole bound (second order; centre of mass at 0) -/

theorem scalar_taylor {u : ℝ} (hu : 0 < u) (hu2 : u ≤ 2) :
    |u ^ 3 - 1 + 3 / 2 * (1 / u ^ 2 - 1)| ≤ 94 * (1 / u ^ 2 - 1) ^ 2 := by
  set P := 2 * u ^ 3 + 4 * u ^ 2 + 6 * u + 3
  have hP : 0 ≤ P := by positivity
  have hP47 : P ≤ 47 := by
    have : u ^ 2 ≤ 4 := by nlinarith
    have : u ^ 3 ≤ 8 := by nlinarith
    linarith
  have e1 : u ^ 3 - 1 + 3 / 2 * (1 / u ^ 2 - 1) = (u - 1) ^ 2 * (P / (2 * u ^ 2)) := by
    field_simp; ring
  have e2 : (1 / u ^ 2 - 1) ^ 2 = (u - 1) ^ 2 * ((1 + u) ^ 2 / u ^ 4) := by field_simp; ring
  have hk : P / (2 * u ^ 2) ≤ 94 * ((1 + u) ^ 2 / u ^ 4) := by
    rw [mul_div_assoc', div_le_div_iff₀ (by positivity) (by positivity)]
    have hu4 : u ^ 2 ≤ 4 := by nlinarith
    have : P * u ^ 2 ≤ 188 := by nlinarith
    have : (1 : ℝ) ≤ (1 + u) ^ 2 := by nlinarith
    nlinarith [sq_nonneg u, pow_pos hu 2]
  rw [e1, e2, abs_of_nonneg (by positivity)]
  have h0 : 0 ≤ (u - 1) ^ 2 := sq_nonneg _
  calc (u - 1) ^ 2 * (P / (2 * u ^ 2)) ≤ (u - 1) ^ 2 * (94 * ((1 + u) ^ 2 / u ^ 4)) :=
        mul_le_mul_of_nonneg_left hk h0
    _ = 94 * ((u - 1) ^ 2 * ((1 + u) ^ 2 / u ^ 4)) := by ring

theorem kernel_scalar {a b q s : ℝ} (ha : 0 < a) (hq : 0 ≤ q) (hqa : q ≤ a / 2)
    (hb : b ^ 2 = a ^ 2 - 2 * s + q ^ 2) (hs : |s| ≤ a * q) (hb1 : a / 2 ≤ b) (hb2 : b ≤ a + q) :
    |1 / b ^ 3 - 1 / a ^ 3 - 3 * s / a ^ 5| * a + |1 / b ^ 3 - 1 / a ^ 3| * q ≤ 603 * q ^ 2 / a ^ 4 := by
  have hbp : 0 < b := by linarith
  set u := a / b with hu
  have hu0 : 0 < u := div_pos ha hbp
  have hu2 : u ≤ 2 := by rw [hu, div_le_iff₀ hbp]; linarith
  have hu1 : 2 / 3 ≤ u := by rw [hu, le_div_iff₀ hbp]; linarith
  have hT := scalar_taylor hu0 hu2
  have he : 1 / u ^ 2 - 1 = (q ^ 2 - 2 * s) / a ^ 2 := by
    rw [hu]; field_simp; rw [hb]; ring
  have hbinv : 1 / b ^ 3 = u ^ 3 / a ^ 3 := by rw [hu]; field_simp
  -- |e| <= 5/2 q / a
  have hsabs := abs_le.mp hs
  have heb : (1 / u ^ 2 - 1) ^ 2 ≤ 25 / 4 * q ^ 2 / a ^ 2 := by
    rw [he, div_pow, div_le_div_iff₀ (by positivity) (by positivity)]
    have h1 : |q ^ 2 - 2 * s| ≤ 5 / 2 * a * q := by
      rw [abs_le]; constructor <;> nlinarith
    have h2 : (q ^ 2 - 2 * s) ^ 2 ≤ (5 / 2 * a * q) ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) h1 2
    nlinarith [pow_pos ha 2, pow_pos ha 4]
  -- term 1
  have t1e : 1 / b ^ 3 - 1 / a ^ 3 - 3 * s / a ^ 5 =
      ((u ^ 3 - 1 + 3 / 2 * (1 / u ^ 2 - 1)) - 3 / 2 * q ^ 2 / a ^ 2) / a ^ 3 := by
    rw [hbinv, he]; field_simp; ring
  have t1 : |1 / b ^ 3 - 1 / a ^ 3 - 3 * s / a ^ 5| * a ≤ 589 * q ^ 2 / a ^ 4 := by
    rw [t1e, abs_div, abs_of_pos (pow_pos ha 3)]
    have hn : |(u ^ 3 - 1 + 3 / 2 * (1 / u ^ 2 - 1)) - 3 / 2 * q ^ 2 / a ^ 2| ≤ 589 * q ^ 2 / a ^ 2 := by
      calc _ ≤ |u ^ 3 - 1 + 3 / 2 * (1 / u ^ 2 - 1)| + |3 / 2 * q ^ 2 / a ^ 2| := abs_sub _ _
        _ ≤ 94 * (25 / 4 * q ^ 2 / a ^ 2) + 3 / 2 * q ^ 2 / a ^ 2 := by
            rw [abs_of_nonneg (show (0 : ℝ) ≤ 3 / 2 * q ^ 2 / a ^ 2 by positivity)]; linarith
        _ = 589 * q ^ 2 / a ^ 2 := by ring
    calc |(u ^ 3 - 1 + 3 / 2 * (1 / u ^ 2 - 1)) - 3 / 2 * q ^ 2 / a ^ 2| / a ^ 3 * a
        ≤ 589 * q ^ 2 / a ^ 2 / a ^ 3 * a := by gcongr
      _ = 589 * q ^ 2 / a ^ 4 := by field_simp
  -- term 2
  have t2 : |1 / b ^ 3 - 1 / a ^ 3| * q ≤ 14 * q ^ 2 / a ^ 4 := by
    have e : 1 / b ^ 3 - 1 / a ^ 3 = (u - 1) * (u ^ 2 + u + 1) / a ^ 3 := by rw [hbinv]; ring
    have hu1' : |u - 1| ≤ 2 * q / a := by
      have : u - 1 = (a - b) / b := by rw [hu]; field_simp
      rw [this, abs_div, abs_of_pos hbp, div_le_div_iff₀ hbp ha]
      have : |a - b| ≤ q := by rw [abs_le]; constructor <;> nlinarith
      nlinarith [abs_nonneg (a - b)]
    rw [e, abs_div, abs_mul, abs_of_pos (pow_pos ha 3), abs_of_pos (show (0 : ℝ) < u ^ 2 + u + 1 by positivity)]
    have hpoly : u ^ 2 + u + 1 ≤ 7 := by nlinarith
    calc |u - 1| * (u ^ 2 + u + 1) / a ^ 3 * q ≤ (2 * q / a) * 7 / a ^ 3 * q := by gcongr
      _ = 14 * q ^ 2 / a ^ 4 := by field_simp; ring
  have := add_le_add t1 t2
  calc _ ≤ 589 * q ^ 2 / a ^ 4 + 14 * q ^ 2 / a ^ 4 := this
    _ = 603 * q ^ 2 / a ^ 4 := by ring


/-- The linear (dipole) term of the kernel's expansion: K(x - y) ~ K(x) + Lx x y. -/
noncomputable def Lx (x : E3) : E3 →L[ℝ] E3 :=
  (3 / ‖x‖ ^ 5) • ((innerSL ℝ x).smulRight x) - (‖x‖ ^ 3)⁻¹ • ContinuousLinearMap.id ℝ E3

theorem Lx_apply (x y : E3) : Lx x y = (3 / ‖x‖ ^ 5 * inner ℝ x y) • x - (‖x‖ ^ 3)⁻¹ • y := by
  simp [Lx, smul_smul]

/-- Second-order remainder of the kernel, pointwise. -/
theorem kernel_bound {x y : E3} (hx : x ≠ 0) (hy : ‖y‖ ≤ ‖x‖ / 2) :
    ‖Kv (x - y) - Kv x - Lx x y‖ ≤ 603 * ‖y‖ ^ 2 / ‖x‖ ^ 4 := by
  have ha : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have hb1 : ‖x‖ / 2 ≤ ‖x - y‖ := by
    have := norm_sub_norm_le x y; linarith
  have hbp : 0 < ‖x - y‖ := by linarith
  have e : Kv (x - y) - Kv x - Lx x y =
      (1 / ‖x - y‖ ^ 3 - 1 / ‖x‖ ^ 3 - 3 * inner ℝ x y / ‖x‖ ^ 5) • x - (1 / ‖x - y‖ ^ 3 - 1 / ‖x‖ ^ 3) • y := by
    rw [Lx_apply, Kv, Kv]
    simp only [one_div]
    rw [smul_sub]
    have : (3 / ‖x‖ ^ 5 * inner ℝ x y) = 3 * inner ℝ x y / ‖x‖ ^ 5 := by ring
    rw [this]; module
  rw [e]
  have hks := kernel_scalar (a := ‖x‖) (b := ‖x - y‖) (q := ‖y‖) (s := inner ℝ x y) ha (norm_nonneg y) hy
    (norm_sub_sq_real x y) (by
      have := abs_real_inner_le_norm x y; exact this) hb1 (norm_sub_le x y)
  calc _ ≤ ‖(1 / ‖x - y‖ ^ 3 - 1 / ‖x‖ ^ 3 - 3 * inner ℝ x y / ‖x‖ ^ 5) • x‖ +
        ‖(1 / ‖x - y‖ ^ 3 - 1 / ‖x‖ ^ 3) • y‖ := norm_sub_le _ _
    _ = _ := by rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs]
    _ ≤ _ := hks

/-- The Newtonian field of a density, as an integral. -/
noncomputable def gN (G : ℝ) (rho : E3 → ℝ) (x : E3) : E3 := -G • ∫ y, rho y • Kv (x - y)

theorem Kv_continuousAt {z : E3} (hz : z ≠ 0) : ContinuousAt Kv z := by
  unfold Kv
  exact ((continuous_norm.pow 3).continuousAt.inv₀ (pow_ne_zero 3 (norm_ne_zero_iff.mpr hz))).smul
    continuousAt_id

/-- Q3: for rho continuous, supported in the ball of radius R, with centre of mass at 0, the Newtonian field
differs from the point-mass field by at most 603 |G| (integral |rho|) R^2 / |x|^4 for |x| >= 2R. -/
theorem gN_multipole {G R : ℝ} {rho : E3 → ℝ} (hr : Continuous rho) (hR : 0 < R)
    (hsupp : tsupport rho ⊆ closedBall 0 R) (hcom : ∫ y, rho y • y = 0) {x : E3} (hx : 2 * R ≤ ‖x‖) :
    ‖gN G rho x - gpm G (∫ y, rho y) x‖ ≤ 603 * |G| * (∫ y, |rho y|) * R ^ 2 / ‖x‖ ^ 4 := by
  have hxpos : 0 < ‖x‖ := by linarith
  have hx0 : x ≠ 0 := norm_pos_iff.mp hxpos
  have hc : HasCompactSupport rho := (isCompact_closedBall 0 R).of_isClosed_subset (isClosed_tsupport _) hsupp
  have hxs : x ∉ tsupport rho := by
    intro h; have := hsupp h; rw [mem_closedBall, dist_zero_right] at this; linarith
  have hI1 : Integrable (fun y => rho y • Kv (x - y)) := by
    refine Continuous.integrable_of_hasCompactSupport ?_ (hc.smul_right)
    rw [continuous_iff_continuousAt]; intro y0
    by_cases hy0 : x - y0 = 0
    · have hy : y0 = x := (sub_eq_zero.mp hy0).symm
      subst hy
      have hev : (fun y => rho y • Kv (y0 - y)) =ᶠ[𝓝 y0] fun _ => 0 := by
        filter_upwards [notMem_tsupport_iff_eventuallyEq.mp hxs] with y hy
        simp [hy]
      exact continuousAt_const.congr hev.symm
    · exact hr.continuousAt.smul ((Kv_continuousAt hy0).comp (continuousAt_const.sub continuousAt_id))
  have hI0 : Integrable rho := hr.integrable_of_hasCompactSupport hc
  have hI2 : Integrable (fun y => rho y • Kv x) := hI0.smul_const _
  have hI3 : Integrable (fun y => rho y • y) :=
    (hr.smul continuous_id).integrable_of_hasCompactSupport hc.smul_right
  have hI4 : Integrable (fun y => rho y • Lx x y) := by
    have := (Lx x).integrable_comp hI3
    refine this.congr (Eventually.of_forall fun y => ?_)
    simp [map_smul]
  have hlin : ∫ y, rho y • Lx x y = 0 := by
    have := (Lx x).integral_comp_comm hI3
    simp only [map_smul] at this
    rw [this, hcom, map_zero]
  set D := ∫ y, rho y • (Kv (x - y) - Kv x - Lx x y)
  have hD : D = (∫ y, rho y • Kv (x - y)) - (∫ y, rho y) • Kv x := by
    have e : (fun y => rho y • (Kv (x - y) - Kv x - Lx x y)) =
        fun y => (rho y • Kv (x - y) - rho y • Kv x) - rho y • Lx x y := by
      funext y; rw [smul_sub, smul_sub]
    simp only [D]
    have h12 : Integrable (fun y => rho y • Kv (x - y) - rho y • Kv x) := hI1.sub hI2
    rw [e, integral_sub h12 hI4, integral_sub hI1 hI2, hlin, sub_zero, integral_smul_const]
  have hdiff : gN G rho x - gpm G (∫ y, rho y) x = -G • D := by
    rw [hD, gN, gpm, smul_sub, smul_smul]; module
  rw [hdiff, norm_smul, norm_neg, Real.norm_eq_abs]
  have hbnd : ‖D‖ ≤ ∫ y, |rho y| * (603 * R ^ 2 / ‖x‖ ^ 4) := by
    refine norm_integral_le_of_norm_le ((hI0.abs).mul_const _) (Eventually.of_forall fun y => ?_)
    rw [norm_smul, Real.norm_eq_abs]
    by_cases h0 : rho y = 0
    · simp [h0]
    · apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
      have hs : y ∈ closedBall (0 : E3) R := hsupp (subset_tsupport _ h0)
      rw [mem_closedBall, dist_zero_right] at hs
      calc _ ≤ 603 * ‖y‖ ^ 2 / ‖x‖ ^ 4 := kernel_bound hx0 (by linarith)
        _ ≤ 603 * R ^ 2 / ‖x‖ ^ 4 := by gcongr
  rw [integral_mul_const] at hbnd
  calc |G| * ‖D‖ ≤ |G| * ((∫ y, |rho y|) * (603 * R ^ 2 / ‖x‖ ^ 4)) := by gcongr
    _ = 603 * |G| * (∫ y, |rho y|) * R ^ 2 / ‖x‖ ^ 4 := by ring


/-! ## Q4: the remainder W = V(g_N) - V(g_pm) decays like |x|^-3 -/

theorem phantom_remainder_decay {G R a0 : ℝ} {rho : E3 → ℝ} (hr : Continuous rho) (hR : 0 < R)
    (hsupp : tsupport rho ⊆ closedBall 0 R) (hcom : ∫ y, rho y • y = 0) (ha : 0 < a0)
    (hGM : 0 < G * ∫ y, rho y) {x : E3} (hx : 2 * R ≤ ‖x‖) :
    ‖phantomV a0 (gN G rho x) - phantomV a0 (gpm G (∫ y, rho y) x)‖ ≤
      603 * |G| * (∫ y, |rho y|) * R ^ 2 / ‖x‖ ^ 4 +
        2 * Real.sqrt (a0 / (G * ∫ y, rho y)) * (603 * |G| * (∫ y, |rho y|) * R ^ 2) / ‖x‖ ^ 3 := by
  set M := ∫ y, rho y
  have hxpos : 0 < ‖x‖ := by linarith
  have hx0 : x ≠ 0 := norm_pos_iff.mp hxpos
  have hgn := gpm_norm hGM hx0
  have hg0 : gpm G M x ≠ 0 := by
    intro h; rw [h, norm_zero] at hgn
    have : 0 < G * M / ‖x‖ ^ 2 := by positivity
    linarith
  have hL := phantomV_lip ha hg0 (gN G rho x)
  have hQ := gN_multipole (G := G) hr hR hsupp hcom hx
  rw [norm_sub_rev] at hL hQ
  rw [norm_sub_rev] at hQ
  have hs : Real.sqrt (a0 / ‖gpm G M x‖) = Real.sqrt (a0 / (G * M)) * ‖x‖ := by
    rw [hgn, ← Real.sqrt_sq hxpos.le, ← Real.sqrt_mul (by positivity), Real.sqrt_sq hxpos.le]
    congr 1; field_simp
  rw [hs] at hL
  set E := 603 * |G| * (∫ y, |rho y|) * R ^ 2
  have hE : 0 ≤ E := by positivity
  rw [norm_sub_rev] at hQ
  calc _ ≤ (1 + 2 * (Real.sqrt (a0 / (G * M)) * ‖x‖)) * ‖gpm G M x - gN G rho x‖ := hL
    _ ≤ (1 + 2 * (Real.sqrt (a0 / (G * M)) * ‖x‖)) * (E / ‖x‖ ^ 4) := by
        apply mul_le_mul_of_nonneg_left _ (by positivity)
        exact hQ
    _ = E / ‖x‖ ^ 4 + 2 * Real.sqrt (a0 / (G * M)) * E / ‖x‖ ^ 3 := by field_simp

/-! ## Q5: uniqueness in the growth class -/

/-- Two C^2 potentials with the same lap3 whose difference tends to 0 at infinity are equal (A3's maximum
principle); in particular Phi_0(|x|) + Phi_W is unique within its growth class. -/
theorem growth_class_unique {u v : E3 → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hlap : ∀ x, lap3 u x = lap3 v x) (hdec : Tendsto (fun x => u x - v x) (cocompact E3) (𝓝 0)) :
    u = v := by
  have hz := harmonic_decay_zero (h := fun y => u y - v y) (hu.sub hv)
    (fun x => by rw [lap3_sub hu hv, hlap, sub_self]) hdec
  funext x
  have := congrFun hz x
  simp at this; linarith

end DRV1
