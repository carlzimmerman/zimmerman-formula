import ELV1.Variation3
import DRV1.Law
import Mathlib.Analysis.Calculus.FDeriv.Extend
import Mathlib.Analysis.Calculus.Deriv.Abs

/-!
# ELV1.FormB3 — form B's static functional on a box: stationary iff div(mu grad phi) = 4 pi G rho (addendum A1e)

Lane ELV1, addendum A1. Carl's decision (2026-12-10). Information only; kappa = 1/2 and 5.41 FITTED.

Form B's density in s = |grad phi|^2 is a0^2/(8 pi G) F(s/a0^2) with DRV1's F (P1). F is not differentiable at 0
as a function on R (sqrt), so the density is extended to s < 0 by F(|s|) (`Fabs`). Since |grad psi|^2 >= 0 the
functional does not change (`stationary_lit_iff`). The extension is C^1 on R: `Fabs_hasDeriv`,
`FdB_continuous`, with Fabs'(s) = s / (sqrt|s| + |s|), which is F'(s) = sqrt s/(1 + sqrt s) for s > 0.

* `flux_eq`: where grad phi != 0, the flux of A1 is J_i = mu(|grad phi|/a0) d_i phi / (4 pi G), mu(x) = x/(1+x) =
  F'(x^2) (DRV1 S3). The 2 from d|grad phi|^2 / d grad phi turns 8 pi G into 4 pi G; no other factor.
* `formB_stationary3_iff` (A1e): for phi C^2 with grad phi != 0 on the closed box and rho continuous there, phi is
  stationary for form B's functional iff div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho at every point of the open
  box: the AQUAL / QUMOND field equation.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

open DRV1

/-- DRV1's F extended evenly: F(|s|) -/
noncomputable def Fabs (s : ℝ) : ℝ := F |s|

/-- its derivative, s / (sqrt|s| + |s|) -/
noncomputable def FdB (s : ℝ) : ℝ := s / (Real.sqrt |s| + |s|)

theorem F_continuous : Continuous F := by
  unfold F
  have hs : Continuous fun s : ℝ => Real.sqrt s := Real.continuous_sqrt
  exact (continuous_id.sub (continuous_const.mul hs)).add (continuous_const.mul
    ((continuous_const.add hs).log (fun s => (by positivity : (0 : ℝ) < 1 + Real.sqrt s).ne')))

theorem FdB_pos {s : ℝ} (hs : 0 < s) : FdB s = Real.sqrt s / (1 + Real.sqrt s) := by
  unfold FdB; rw [abs_of_pos hs]
  have hq : 0 < Real.sqrt s := Real.sqrt_pos.2 hs
  have h2 := Real.mul_self_sqrt hs.le
  rw [div_eq_div_iff (by positivity) (by positivity)]
  linear_combination -h2

theorem FdB_neg {s : ℝ} (hs : s < 0) : FdB s = Real.sqrt (-s) / (1 + Real.sqrt (-s)) * -1 := by
  unfold FdB; rw [abs_of_neg hs]
  have hq : 0 < Real.sqrt (-s) := Real.sqrt_pos.2 (by linarith)
  have h2 := Real.mul_self_sqrt (by linarith : (0 : ℝ) ≤ -s)
  have hd : 0 < Real.sqrt (-s) + -s := by linarith
  rw [mul_neg_one, eq_neg_iff_add_eq_zero, div_add_div _ _ hd.ne' (by positivity), div_eq_zero_iff]
  left
  linear_combination h2

theorem FdB_bound (s : ℝ) : ‖FdB s‖ ≤ Real.sqrt |s| := by
  rcases eq_or_ne s 0 with rfl | hs
  · simp [FdB]
  have ha : 0 < |s| := abs_pos.2 hs
  have hq : 0 < Real.sqrt |s| := Real.sqrt_pos.2 ha
  have h2 := Real.mul_self_sqrt ha.le
  unfold FdB
  rw [Real.norm_eq_abs, abs_div, abs_of_pos (by positivity : 0 < Real.sqrt |s| + |s|),
    div_le_iff₀ (by positivity)]
  nlinarith [mul_pos hq ha]

theorem FdB_continuous : Continuous FdB := by
  rw [continuous_iff_continuousAt]
  intro s
  rcases eq_or_ne s 0 with rfl | hs
  · have h0 : FdB 0 = 0 := by simp [FdB]
    rw [ContinuousAt, h0]
    have ht : Tendsto (fun s : ℝ => Real.sqrt |s|) (𝓝 0) (𝓝 0) := by
      have := ((Real.continuous_sqrt.comp continuous_abs).tendsto 0)
      simpa [Function.comp_def] using this
    exact squeeze_zero_norm FdB_bound ht
  · have ha : 0 < |s| := abs_pos.2 hs
    have hd : Real.sqrt |s| + |s| ≠ 0 := by positivity
    unfold FdB
    exact continuousAt_id.div ((Real.continuous_sqrt.comp continuous_abs).continuousAt.add
      continuous_abs.continuousAt) hd

theorem Fabs_continuous : Continuous Fabs := F_continuous.comp continuous_abs

/-- form B's density extended evenly is C^1 on R -/
theorem Fabs_hasDeriv (s : ℝ) : HasDerivAt Fabs (FdB s) s := by
  have hne : ∀ y, y ≠ 0 → HasDerivAt Fabs (FdB y) y := by
    intro y hy
    rcases lt_or_gt_of_ne hy with hlt | hgt
    · have h := (F_hasDeriv (neg_pos.2 hlt)).comp y (hasDerivAt_neg y)
      rw [← FdB_neg hlt] at h
      refine h.congr_of_eventuallyEq ?_
      filter_upwards [gt_mem_nhds hlt] with z hz
      simp [Fabs, abs_of_neg hz]
    · have h := F_hasDeriv hgt
      rw [← FdB_pos hgt] at h
      refine h.congr_of_eventuallyEq ?_
      filter_upwards [lt_mem_nhds hgt] with z hz
      simp [Fabs, abs_of_pos hz]
  by_cases hs : s = 0
  · subst hs
    exact hasDerivAt_of_hasDerivAt_of_ne hne Fabs_continuous.continuousAt
      FdB_continuous.continuousAt
  · exact hne s hs

/-- form B's density in s = |grad phi|^2, extended evenly -/
noncomputable def LB (G a0 s : ℝ) : ℝ := a0 ^ 2 / (8 * Real.pi * G) * Fabs (s / a0 ^ 2)

/-- its derivative -/
noncomputable def LB' (G a0 s : ℝ) : ℝ := FdB (s / a0 ^ 2) / (8 * Real.pi * G)

theorem LB_hasDeriv {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) (s : ℝ) :
    HasDerivAt (LB G a0) (LB' G a0 s) s := by
  have h := ((Fabs_hasDeriv (s / a0 ^ 2)).comp s ((hasDerivAt_id s).div_const (a0 ^ 2))).const_mul
    (a0 ^ 2 / (8 * Real.pi * G))
  unfold LB LB'
  refine h.congr_deriv ?_
  have hpi := Real.pi_pos
  field_simp

theorem LB'_continuous (G a0 : ℝ) : Continuous (LB' G a0) :=
  (FdB_continuous.comp (continuous_id.div_const _)).div_const _

theorem gsq_nonneg {n : ℕ} (ψ : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) : 0 ≤ gsq ψ x :=
  Finset.sum_nonneg fun i _ => sq_nonneg _

/-- the literal functional (DRV1's F) and the extended one are the same functional -/
theorem action_lit_eq {G a0 : ℝ} (ρ : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ)
    (ψ : (Fin (n + 1) → ℝ) → ℝ) :
    action3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ a b ψ = action3 (LB G a0) ρ a b ψ := by
  unfold action3 LB Fabs
  congr 1; funext x
  rw [abs_of_nonneg (div_nonneg (gsq_nonneg ψ x) (sq_nonneg a0))]

theorem stationary_lit_iff {G a0 : ℝ} (ρ : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ)
    (φ : (Fin (n + 1) → ℝ) → ℝ) :
    Stationary3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ a b φ ↔
      Stationary3 (LB G a0) ρ a b φ := by
  unfold Stationary3
  simp only [action_lit_eq]

/-- where grad phi != 0: J_i = mu(|grad phi|/a0) d_i phi / (4 pi G) -/
theorem flux_eq {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {φ : (Fin (n + 1) → ℝ) → ℝ}
    {x : Fin (n + 1) → ℝ} (hx : 0 < gsq φ x) (i : Fin (n + 1)) :
    flux (LB' G a0) φ i x =
      1 / (4 * Real.pi * G) * (muB (Real.sqrt (gsq φ x) / a0) * pdi φ i x) := by
  have hs : 0 < gsq φ x / a0 ^ 2 := by positivity
  unfold flux LB'
  rw [FdB_pos hs, Real.sqrt_div' _ (sq_nonneg a0), Real.sqrt_sq ha.le]
  have hq : 0 < Real.sqrt (gsq φ x) := Real.sqrt_pos.2 hx
  have hpi := Real.pi_pos
  unfold muB
  field_simp
  ring

theorem contDiff_pdi {φ : (Fin (n + 1) → ℝ) → ℝ} (hφ : ContDiff ℝ 2 φ) (i : Fin (n + 1)) :
    ContDiff ℝ 1 (pdi φ i) :=
  (hφ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

theorem contDiff_gsq {φ : (Fin (n + 1) → ℝ) → ℝ} (hφ : ContDiff ℝ 2 φ) : ContDiff ℝ 1 (gsq φ) :=
  ContDiff.sum fun i _ => (contDiff_pdi hφ i).pow 2

theorem FdB_contDiffAt {s : ℝ} (hs : s ≠ 0) : ContDiffAt ℝ 1 FdB s := by
  have ha : |s| ≠ 0 := abs_ne_zero.2 hs
  have h1 : ContDiffAt ℝ 1 (fun s : ℝ => |s|) s := contDiffAt_abs hs
  have h2 : ContDiffAt ℝ 1 (fun s : ℝ => Real.sqrt |s|) s := h1.sqrt ha
  have hd : Real.sqrt |s| + |s| ≠ 0 := by
    have := abs_pos.2 hs; positivity
  exact contDiffAt_id.div (h2.add h1) hd

theorem flux_contDiffOn {G a0 : ℝ} (ha : 0 < a0) {φ : (Fin (n + 1) → ℝ) → ℝ} (hφ : ContDiff ℝ 2 φ)
    (i : Fin (n + 1)) : ContDiffOn ℝ 1 (flux (LB' G a0) φ i) {x | 0 < gsq φ x} := by
  intro x hx
  have hs : gsq φ x / a0 ^ 2 ≠ 0 := (div_pos (show 0 < gsq φ x from hx) (by positivity)).ne'
  have h1 : ContDiffAt ℝ 1 (FdB ∘ fun y => gsq φ y / a0 ^ 2) x :=
    (FdB_contDiffAt hs).comp x ((contDiff_gsq hφ).contDiffAt.div_const _)
  have h2 : ContDiffAt ℝ 1 (fun y => 2 * (FdB (gsq φ y / a0 ^ 2) / (8 * Real.pi * G)) * pdi φ i y) x :=
    (contDiffAt_const.mul (h1.div_const _)).mul (contDiff_pdi hφ i).contDiffAt
  exact h2.contDiffWithinAt

/-- A1e: FORM B'S STATIC FUNCTIONAL ON A BOX. For phi C^2 with grad phi != 0 on the closed box and rho continuous
    there: phi is stationary iff div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho at every point of the open box -/
theorem formB_stationary3_iff {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} (hab : a ≤ b) (hφ : ContDiff ℝ 2 φ) (hρ : ContinuousOn ρ (Icc a b))
    (hnz : ∀ x ∈ Icc a b, 0 < gsq φ x) :
    Stationary3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * F (s / a0 ^ 2)) ρ a b φ ↔
      ∀ x ∈ openBox a b,
        divV (fun i y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x = 4 * Real.pi * G * ρ x := by
  have hpi := Real.pi_pos
  have hVo : IsOpen {x | 0 < gsq φ x} := isOpen_lt continuous_const (contDiff_gsq hφ).continuous
  rw [stationary_lit_iff, stationary3_iff hab (LB_hasDeriv hG ha) (LB'_continuous G a0) hρ
    (hφ.of_le (by norm_num)) hVo hnz (flux_contDiffOn ha hφ)]
  have hdiv : ∀ x ∈ openBox a b, divV (flux (LB' G a0) φ) x =
      1 / (4 * Real.pi * G) * divV (fun i y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x := by
    intro x hx
    have hxV : x ∈ {x | 0 < gsq φ x} := hnz x (openBox_subset a b hx)
    unfold divV
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun i _ => ?_)
    have hev : flux (LB' G a0) φ i =ᶠ[𝓝 x]
        fun y => 1 / (4 * Real.pi * G) * (muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) :=
      Filter.eventually_of_mem (hVo.mem_nhds hxV) (fun y hy => flux_eq hG ha hy i)
    have hfd : DifferentiableAt ℝ (flux (LB' G a0) φ i) x :=
      ((flux_contDiffOn ha hφ i).contDiffAt (hVo.mem_nhds hxV)).differentiableAt one_ne_zero
    have hMd : DifferentiableAt ℝ (fun y => muB (Real.sqrt (gsq φ y) / a0) * pdi φ i y) x := by
      have h4 := hfd.const_mul (4 * Real.pi * G)
      refine h4.congr_of_eventuallyEq ?_
      filter_upwards [hev] with y hy
      rw [hy]; field_simp
    rw [hev.fderiv_eq, fderiv_const_mul hMd]
    simp
  constructor
  · intro h x hx
    have := h x hx
    rw [hdiv x hx] at this
    field_simp at this
    linarith
  · intro h x hx
    rw [hdiv x hx, h x hx]
    field_simp

end ELV1.D3
