import DRV1.Hierarchy
import Mathlib.Analysis.Calculus.ContDiff.Convolution
import Mathlib.Analysis.SpecialFunctions.Pow.Integral
import Mathlib.Analysis.Calculus.DerivativeTest
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.JapaneseBracket
import Mathlib.MeasureTheory.Measure.Haar.NormedSpace

/-!
# DRV1.Newton — the Newtonian potential on R^3 (addendum A3, S10c-disc existence)

Lane DRV1, addendum A3 (criteria FROZEN_CRITERIA_A3.md, origin 562d0d9347). E3 = EuclideanSpace R (Fin 3) with
Lebesgue volume; `lap3 h x` = sum over the three axes of the second derivative of h along the axis line through x
(`lap3_eq`: the sum of D_v D_v h with Frechet derivatives).
* N1 `kernel_locInt`; N2 `newtonPot_contDiff`; N3 `convK_line_deriv`, `lap_convK`;
  N4 `lap_kEps` (lap3 (|x|^2 + eps^2)^(-1/2) = -3 eps^2 (|x|^2 + eps^2)^(-5/2)); N5 `mass_source` (4 pi);
  N6 `approx_identity`; N7 `ibp_twice`, `ibp_lap`, `ibp_kEps`; N8 `remove_reg`;
  N9 `kernel_lap_identity` (integral (1/|t|) lap3 psi = -4 pi psi(0)), `newton_poisson`
  (lap3 u = 4 pi G rho everywhere for rho C^2 with compact support);
  N10 `harmonic_decay_zero` (weak maximum principle), `newtonPot_decay`, `poisson_unique_decaying`;
  N11 `phantomV_norm`, `phantomV_bound`, `phantomV_continuous`, `phantomV_far`.
RESIDUAL (QUMOND's second solve): its source div V with V = nu(|g_N|/a0) g_N is not compactly supported (V ~ 1/r)
and V is only Holder-1/2 at field nulls, so N1-N9 do not apply; existence needs the Helmholtz projection (Riesz
transforms on L^p, p > 3) or a weighted-space solve, not in Mathlib. Densities without compact support (an
exponential disc) are outside N2-N9's hypotheses.
-/

open MeasureTheory Filter Topology Metric
open scoped Convolution

namespace DRV1

/-- Euclidean 3-space. -/
abbrev E3 := EuclideanSpace ℝ (Fin 3)

/-- The unit axis vectors. -/
noncomputable def ax (i : Fin 3) : E3 := EuclideanSpace.single i 1

/-- The Laplacian as the sum of second derivatives along the axis lines. -/
noncomputable def lap3 (h : E3 → ℝ) (x : E3) : ℝ :=
  ∑ i : Fin 3, deriv (deriv (fun t : ℝ => h (x + t • ax i))) 0

/-! ## N1, N2: the kernel and the regularity of the potential -/

/-- N1: 1/|x| is locally integrable on R^3. -/
theorem kernel_locInt : LocallyIntegrable (fun x : E3 => ‖x‖⁻¹) volume := by
  refine locallyIntegrable_of_norm_le_rpow (C := 1) (α := 1) (by simp) (by simp) ?_ ?_
  · refine Eventually.of_forall (fun x => ?_)
    rw [Real.rpow_neg_one, one_mul, Real.norm_eq_abs, abs_of_nonneg (inv_nonneg.mpr (norm_nonneg x))]
  · exact (measurable_norm.inv).aestronglyMeasurable

/-- The Newtonian potential u = -G (1/|.|) * rho. -/
noncomputable def newtonPot (G : ℝ) (rho : E3 → ℝ) (x : E3) : ℝ :=
  -G * ((fun t : E3 => ‖t‖⁻¹) ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] rho) x

/-- N2: for rho C^2 with compact support the Newtonian potential is C^2. -/
theorem newtonPot_contDiff (G : ℝ) {rho : E3 → ℝ} (hc : HasCompactSupport rho) (hr : ContDiff ℝ 2 rho) :
    ContDiff ℝ 2 (newtonPot G rho) := by
  have := hc.contDiff_convolution_right (ContinuousLinearMap.lsmul ℝ ℝ) kernel_locInt hr
  exact contDiff_const.mul this

/-! ## N10: decaying harmonic functions vanish (weak maximum principle) -/

/-- The one-variable second-derivative test: at a local maximum of a C^2 function, f'' <= 0. -/
theorem second_deriv_nonpos {f : ℝ → ℝ} (hf : ContDiff ℝ 2 f) (hmax : IsLocalMax f 0) :
    deriv (deriv f) 0 ≤ 0 := by
  by_contra hpos
  push Not at hpos
  have hd : deriv f 0 = 0 := hmax.deriv_eq_zero
  have hmin : IsLocalMin f 0 := isLocalMin_of_deriv_deriv_pos hpos hd hf.continuous.continuousAt
  have hc : f =ᶠ[𝓝 0] fun _ => f 0 := by
    filter_upwards [hmax, hmin] with x h1 h2 using le_antisymm h1 h2
  have h1 : deriv f =ᶠ[𝓝 0] deriv (fun _ : ℝ => f 0) := hc.deriv
  have h2 : deriv (deriv f) 0 = deriv (deriv (fun _ : ℝ => f 0)) 0 := h1.deriv_eq
  simp at h2
  linarith

/-- C^2 on the line: derivative of a C^2 function is differentiable. -/
theorem c2_parts {f : ℝ → ℝ} (hf : ContDiff ℝ 2 f) : Differentiable ℝ f ∧ Differentiable ℝ (deriv f) := by
  have h1 : ContDiff ℝ 1 (deriv f) := by
    have := ContDiff.iterate_deriv' 1 1 (f := f) (by simpa using hf)
    simpa using this
  exact ⟨hf.differentiable (by norm_num), h1.differentiable (by norm_num)⟩

/-- Second derivative of a sum of C^2 functions. -/
theorem deriv2_add {f g : ℝ → ℝ} (hf : ContDiff ℝ 2 f) (hg : ContDiff ℝ 2 g) (s : ℝ) :
    deriv (deriv (fun t => f t + g t)) s = deriv (deriv f) s + deriv (deriv g) s := by
  obtain ⟨hf1, hf2⟩ := c2_parts hf
  obtain ⟨hg1, hg2⟩ := c2_parts hg
  have e : deriv (fun t => f t + g t) = fun t => deriv f t + deriv g t := by
    funext t; exact deriv_add (hf1 t) (hg1 t)
  rw [e]; exact deriv_add (hf2 s) (hg2 s)

/-- Second derivative of A + B t + C t^2 is 2 C. -/
theorem deriv2_quad (A B C s : ℝ) : deriv (deriv (fun t : ℝ => A + B * t + C * t ^ 2)) s = 2 * C := by
  have e : deriv (fun t : ℝ => A + B * t + C * t ^ 2) = fun t => B + 2 * C * t := by
    funext t
    have h : HasDerivAt (fun t : ℝ => A + B * t + C * t ^ 2) (B + 2 * C * t) t :=
      ((((hasDerivAt_id t).const_mul B).const_add A).add ((hasDerivAt_pow 2 t).const_mul C)).congr_deriv
        (by simp; ring)
    exact h.deriv
  rw [e]
  have h : HasDerivAt (fun t : ℝ => B + 2 * C * t) (2 * C) s :=
    (((hasDerivAt_id s).const_mul (2 * C)).const_add B).congr_deriv (by simp)
  exact h.deriv

theorem ax_norm (i : Fin 3) : ‖ax i‖ = 1 := by simp [ax]

/-- The quadratic along an axis line. -/
theorem quad_line (c x : E3) (i : Fin 3) (t : ℝ) :
    ‖x + t • ax i - c‖ ^ 2 = ‖x - c‖ ^ 2 + (2 * inner ℝ (x - c) (ax i)) * t + 1 * t ^ 2 := by
  have : x + t • ax i - c = (x - c) + t • ax i := by abel
  rw [this, norm_add_sq_real, norm_smul, mul_pow, ax_norm, inner_smul_right]
  simp; ring

/-- N10: a C^2 function on R^3 with lap3 h = 0 that tends to 0 at infinity is <= 0 everywhere. -/
theorem harmonic_decay_nonpos {h : E3 → ℝ} (hh : ContDiff ℝ 2 h) (hlap : ∀ x, lap3 h x = 0)
    (hdec : Tendsto h (cocompact E3) (𝓝 0)) (x0 : E3) : h x0 ≤ 0 := by
  by_contra hpos
  push Not at hpos
  set c := h x0
  -- far away |h| < c/4
  have hev : ∀ᶠ x in cocompact E3, h x < c / 4 :=
    hdec.eventually (gt_mem_nhds (by linarith))
  obtain ⟨K, hK, hKc⟩ := (hasBasis_cocompact.eventually_iff).mp hev
  obtain ⟨R0, hR0⟩ := hK.isBounded.subset_closedBall 0
  set R := max R0 0 + ‖x0‖ + 1 with hRdef
  have hmx : 0 ≤ max R0 0 := le_max_right _ _
  have hRpos : 0 < R := by positivity
  have hfar : ∀ x : E3, ‖x‖ = R → h x < c / 4 := by
    intro x hx
    apply hKc
    intro hxK
    have := hR0 hxK
    rw [mem_closedBall, dist_zero_right] at this
    have : R0 ≤ max R0 0 := le_max_left _ _
    linarith [norm_nonneg x0]
  set δ := c / (16 * R ^ 2) with hδ
  have hδpos : 0 < δ := by positivity
  set w : E3 → ℝ := fun x => h x + δ * ‖x - x0‖ ^ 2 with hw
  have hwc : Continuous w := hh.continuous.add (continuous_const.mul ((continuous_id.sub continuous_const).norm.pow 2))
  obtain ⟨xs, hxs, hmax⟩ := (isCompact_closedBall (0 : E3) R).exists_isMaxOn
    ⟨x0, by rw [mem_closedBall, dist_zero_right]; linarith [norm_nonneg x0]⟩ hwc.continuousOn
  have hx0in : x0 ∈ closedBall (0 : E3) R := by rw [mem_closedBall, dist_zero_right]; linarith
  have hwx0 : w x0 = c := by simp [hw, c]
  have hge : c ≤ w xs := hwx0 ▸ hmax hx0in
  -- xs is interior
  have hint : ‖xs‖ < R := by
    rw [mem_closedBall, dist_zero_right] at hxs
    rcases lt_or_eq_of_le hxs with h1 | h1
    · exact h1
    · exfalso
      have hb := hfar xs h1
      have hd : ‖xs - x0‖ ≤ 2 * R := by
        calc ‖xs - x0‖ ≤ ‖xs‖ + ‖x0‖ := norm_sub_le _ _
          _ ≤ 2 * R := by linarith
      have hq : δ * ‖xs - x0‖ ^ 2 ≤ c / 4 := by
        have : ‖xs - x0‖ ^ 2 ≤ (2 * R) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hd 2
        calc δ * ‖xs - x0‖ ^ 2 ≤ δ * (2 * R) ^ 2 := mul_le_mul_of_nonneg_left this hδpos.le
          _ = c / 4 := by rw [hδ]; field_simp; ring
      have : w xs < c := by simp only [hw]; linarith
      linarith
  have hloc : IsLocalMax w xs := by
    have : closedBall (0 : E3) R ∈ 𝓝 xs := by
      apply closedBall_mem_nhds_of_mem
      rw [mem_ball, dist_zero_right]; exact hint
    exact hmax.isLocalMax this
  -- along each axis line the second derivative is <= 0
  have hline : ∀ i : Fin 3, deriv (deriv (fun t : ℝ => h (xs + t • ax i))) 0 + 2 * δ ≤ 0 := by
    intro i
    have hcont : Continuous (fun t : ℝ => xs + t • ax i) := continuous_const.add (continuous_id.smul continuous_const)
    have hl : IsLocalMax (fun t : ℝ => w (xs + t • ax i)) 0 := by
      have hl0 : IsLocalMax w ((fun t : ℝ => xs + t • ax i) 0) := by
        rw [show (fun t : ℝ => xs + t • ax i) 0 = xs by simp]; exact hloc
      exact IsLocalMax.comp_continuous (g := fun t : ℝ => xs + t • ax i) hl0 hcont.continuousAt
    have hhl : ContDiff ℝ 2 (fun t : ℝ => h (xs + t • ax i)) :=
      hh.comp (contDiff_const.add (contDiff_id.smul contDiff_const))
    have hql : ContDiff ℝ 2 (fun t : ℝ => δ * (‖xs - x0‖ ^ 2 + (2 * inner ℝ (xs - x0) (ax i)) * t + 1 * t ^ 2)) := by
      fun_prop
    have heq : (fun t : ℝ => w (xs + t • ax i))
        = fun t => h (xs + t • ax i) + δ * (‖xs - x0‖ ^ 2 + (2 * inner ℝ (xs - x0) (ax i)) * t + 1 * t ^ 2) := by
      funext t; simp only [hw]; rw [quad_line]
    have hwc2 : ContDiff ℝ 2 (fun t : ℝ => w (xs + t • ax i)) := by rw [heq]; exact hhl.add hql
    have h2 := second_deriv_nonpos hwc2 hl
    rw [heq, deriv2_add hhl hql] at h2
    have hq2 : deriv (deriv (fun t : ℝ => δ * (‖xs - x0‖ ^ 2 + (2 * inner ℝ (xs - x0) (ax i)) * t + 1 * t ^ 2))) 0
        = 2 * δ := by
      have e : (fun t : ℝ => δ * (‖xs - x0‖ ^ 2 + (2 * inner ℝ (xs - x0) (ax i)) * t + 1 * t ^ 2))
          = fun t => δ * ‖xs - x0‖ ^ 2 + (δ * (2 * inner ℝ (xs - x0) (ax i))) * t + δ * t ^ 2 := by
        funext t; ring
      rw [e, deriv2_quad]
    linarith
  have hsum := hlap xs
  unfold lap3 at hsum
  rw [Fin.sum_univ_three] at hsum
  have := hline 0; have := hline 1; have := hline 2
  linarith

/-- N10: a C^2 function on R^3 with lap3 h = 0 that tends to 0 at infinity is identically 0. -/
theorem harmonic_decay_zero {h : E3 → ℝ} (hh : ContDiff ℝ 2 h) (hlap : ∀ x, lap3 h x = 0)
    (hdec : Tendsto h (cocompact E3) (𝓝 0)) : h = 0 := by
  funext x0
  have h1 := harmonic_decay_nonpos hh hlap hdec x0
  have hneg : ∀ x, lap3 (fun y => -h y) x = 0 := by
    intro x
    have e : ∀ i : Fin 3, deriv (deriv (fun t : ℝ => -h (x + t • ax i))) 0
        = -deriv (deriv (fun t : ℝ => h (x + t • ax i))) 0 := by
      intro i
      have e1 : deriv (fun t : ℝ => -h (x + t • ax i)) = fun t => -deriv (fun t : ℝ => h (x + t • ax i)) t := by
        funext t; exact deriv.neg
      rw [e1]; exact deriv.neg
    unfold lap3; simp only [e]; rw [Finset.sum_neg_distrib]
    have := hlap x; unfold lap3 at this; rw [this, neg_zero]
  have h2 := harmonic_decay_nonpos (h := fun y => -h y) hh.neg hneg (by simpa using hdec.neg) x0
  simp at h2
  simp; linarith


/-! ## N4: the regularized kernel -/

/-- The regularized kernel k_eps(x) = (|x|^2 + eps^2)^(-1/2). -/
noncomputable def kEps (eps : ℝ) (x : E3) : ℝ := (‖x‖ ^ 2 + eps ^ 2) ^ (-(1 : ℝ) / 2)

/-- One line: Q t = a + b t + t^2 > 0 everywhere; the second derivative of Q^(-1/2) at 0. -/
theorem line_rpow_deriv2 (a b : ℝ) (hQ : ∀ t : ℝ, 0 < a + b * t + t ^ 2) :
    deriv (deriv (fun t : ℝ => (a + b * t + t ^ 2) ^ (-(1 : ℝ) / 2))) 0
      = -(a ^ (-(3 : ℝ) / 2)) + 3 / 4 * b ^ 2 * a ^ (-(5 : ℝ) / 2) := by
  have hQd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => a + b * t + t ^ 2) (b + 2 * t) t := fun t =>
    ((((hasDerivAt_id t).const_mul b).const_add a).add (hasDerivAt_pow 2 t)).congr_deriv (by simp)
  have e1 : deriv (fun t : ℝ => (a + b * t + t ^ 2) ^ (-(1 : ℝ) / 2))
      = fun t => (b + 2 * t) * (-(1 : ℝ) / 2) * (a + b * t + t ^ 2) ^ (-(3 : ℝ) / 2) := by
    funext t
    have h := (hQd t).rpow_const (p := -(1 : ℝ) / 2) (Or.inl (hQ t).ne')
    rw [h.deriv]; norm_num
  rw [e1]
  have h3 := (hQd 0).rpow_const (p := -(3 : ℝ) / 2) (Or.inl (hQ 0).ne')
  have hl : HasDerivAt (fun t : ℝ => (b + 2 * t) * (-(1 : ℝ) / 2)) (2 * (-(1 : ℝ) / 2)) 0 :=
    ((((hasDerivAt_id (0 : ℝ)).const_mul 2).const_add b).mul_const (-(1 : ℝ) / 2)).congr_deriv (by simp)
  rw [(show HasDerivAt (fun t : ℝ => (b + 2 * t) * (-(1 : ℝ) / 2) * (a + b * t + t ^ 2) ^ (-(3 : ℝ) / 2)) _ 0
    from hl.mul h3).deriv]
  simp only [mul_zero, add_zero, zero_pow two_ne_zero]
  norm_num
  ring

/-- Sum over the axes of the squared components. -/
theorem sum_inner_ax_sq (x : E3) : ∑ i : Fin 3, (inner ℝ x (ax i)) ^ 2 = ‖x‖ ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq]
  simp [ax, EuclideanSpace.inner_single_right]

/-- N4: lap3 k_eps = -3 eps^2 (|x|^2 + eps^2)^(-5/2). -/
theorem lap_kEps {eps : ℝ} (he : 0 < eps) (x : E3) :
    lap3 (kEps eps) x = -3 * eps ^ 2 * (‖x‖ ^ 2 + eps ^ 2) ^ (-(5 : ℝ) / 2) := by
  set A := ‖x‖ ^ 2 + eps ^ 2 with hA
  have hApos : 0 < A := by positivity
  have hline : ∀ i : Fin 3, deriv (deriv (fun t : ℝ => kEps eps (x + t • ax i))) 0
      = -(A ^ (-(3 : ℝ) / 2)) + 3 / 4 * (2 * inner ℝ x (ax i)) ^ 2 * A ^ (-(5 : ℝ) / 2) := by
    intro i
    have e : (fun t : ℝ => kEps eps (x + t • ax i))
        = fun t => (A + (2 * inner ℝ x (ax i)) * t + t ^ 2) ^ (-(1 : ℝ) / 2) := by
      funext t; unfold kEps
      have := quad_line 0 x i t
      simp only [sub_zero] at this
      rw [this, hA]; ring_nf
    rw [e]
    apply line_rpow_deriv2
    intro t
    have hc : (inner ℝ x (ax i)) ^ 2 ≤ ‖x‖ ^ 2 := by
      have := abs_real_inner_le_norm x (ax i)
      rw [ax_norm, mul_one] at this
      have h2 := sq_le_sq' (abs_le.mp this).1 (abs_le.mp this).2
      exact h2
    nlinarith [sq_nonneg (t + inner ℝ x (ax i)), sq_nonneg eps, he]
  unfold lap3
  simp only [hline]
  rw [Fin.sum_univ_three]
  have hs := sum_inner_ax_sq x
  rw [Fin.sum_univ_three] at hs
  have e35 : A ^ (-(3 : ℝ) / 2) = A * A ^ (-(5 : ℝ) / 2) := by
    rw [show (-(3 : ℝ) / 2) = 1 + (-(5 : ℝ) / 2) by norm_num, Real.rpow_add hApos, Real.rpow_one]
  rw [e35]
  have : A = ‖x‖ ^ 2 + eps ^ 2 := hA
  linear_combination (3 * A ^ (-(5 : ℝ) / 2)) * hs - 3 * A ^ (-(5 : ℝ) / 2) * this


/-! ## N5: the mass of the regularized source -/

/-- The antiderivative F(y) = y^3 (1 + y^2)^(-3/2), F' = 3 y^2 (1 + y^2)^(-5/2). -/
theorem massF_deriv (y : ℝ) :
    HasDerivAt (fun y : ℝ => y ^ 3 * (1 + y ^ 2) ^ (-(3 : ℝ) / 2))
      (y ^ 2 * (3 * (1 + y ^ 2) ^ (-(5 : ℝ) / 2))) y := by
  have hp : 0 < 1 + y ^ 2 := by positivity
  have hq : HasDerivAt (fun y : ℝ => 1 + y ^ 2) (2 * y) y :=
    ((hasDerivAt_pow 2 y).const_add 1).congr_deriv (by simp)
  have h := (hasDerivAt_pow 3 y).mul (hq.rpow_const (p := -(3 : ℝ) / 2) (Or.inl hp.ne'))
  refine h.congr_deriv ?_
  have e : (1 + y ^ 2) ^ (-(3 : ℝ) / 2) = (1 + y ^ 2) * (1 + y ^ 2) ^ (-(5 : ℝ) / 2) := by
    rw [show (-(3 : ℝ) / 2) = 1 + (-(5 : ℝ) / 2) by norm_num, Real.rpow_add hp, Real.rpow_one]
  rw [show (-(3 : ℝ) / 2 - 1) = -(5 : ℝ) / 2 by norm_num, e]
  push_cast; ring

theorem massF_tendsto :
    Tendsto (fun y : ℝ => y ^ 3 * (1 + y ^ 2) ^ (-(3 : ℝ) / 2)) atTop (𝓝 1) := by
  have h1 : Tendsto (fun y : ℝ => y ^ 2 / (1 + y ^ 2)) atTop (𝓝 1) := by
    have h : Tendsto (fun y : ℝ => 1 - 1 / (1 + y ^ 2)) atTop (𝓝 (1 - 0)) := by
      apply tendsto_const_nhds.sub
      apply Tendsto.div_atTop tendsto_const_nhds
      exact tendsto_atTop_add_const_left _ _ (tendsto_pow_atTop two_ne_zero)
    rw [sub_zero] at h
    refine h.congr (fun y => ?_)
    have : (1 : ℝ) + y ^ 2 ≠ 0 := by positivity
    field_simp; ring
  have h2 : Tendsto (fun y : ℝ => (y ^ 2 / (1 + y ^ 2)) ^ ((3 : ℝ) / 2)) atTop (𝓝 1) := by
    simpa using h1.rpow_const (p := (3 : ℝ) / 2) (Or.inl one_ne_zero)
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with y hy
  have hp : 0 < 1 + y ^ 2 := by positivity
  rw [Real.div_rpow (by positivity) hp.le, show (-(3 : ℝ) / 2) = -((3 : ℝ) / 2) by ring,
    Real.rpow_neg hp.le, div_eq_mul_inv]
  congr 1
  rw [← Real.rpow_natCast y 2, ← Real.rpow_mul hy.le]; norm_num

/-- The radial integral: integral over (0, oo) of y^2 * 3 (1 + y^2)^(-5/2) is 1. -/
theorem mass_radial : ∫ y in Set.Ioi (0 : ℝ), y ^ 2 * (3 * (1 + y ^ 2) ^ (-(5 : ℝ) / 2)) = 1 := by
  have hint : IntegrableOn (fun y : ℝ => y ^ 2 * (3 * (1 + y ^ 2) ^ (-(5 : ℝ) / 2))) (Set.Ioi 0) :=
    integrableOn_Ioi_deriv_of_nonneg (massF_deriv 0).continuousAt.continuousWithinAt
      (fun y _ => massF_deriv y) (fun y _ => by positivity) massF_tendsto
  have := integral_Ioi_of_hasDerivAt_of_tendsto (massF_deriv 0).continuousAt.continuousWithinAt
    (fun y _ => massF_deriv y) hint massF_tendsto
  rw [this]; simp

/-- N5: the integral over R^3 of 3 (1 + |s|^2)^(-5/2) is 4 pi. -/
theorem mass_source : ∫ s : E3, 3 * (1 + ‖s‖ ^ 2) ^ (-(5 : ℝ) / 2) = 4 * Real.pi := by
  have h := integral_fun_norm_addHaar (volume : Measure E3) (fun y : ℝ => 3 * (1 + y ^ 2) ^ (-(5 : ℝ) / 2))
  rw [h]
  simp only [finrank_euclideanSpace_fin, smul_eq_mul]
  rw [show (3 - 1 : ℕ) = 2 by rfl, mass_radial]
  rw [Measure.real, EuclideanSpace.volume_ball_fin_three]
  rw [ENNReal.toReal_mul, ENNReal.toReal_pow, ENNReal.toReal_ofReal zero_le_one,
    ENNReal.toReal_ofReal (by positivity)]
  push_cast; ring


/-! ## The Laplacian through Frechet derivatives -/

/-- Directional derivative D_v g = fderiv g . v. -/
noncomputable def Dv (g : E3 → ℝ) (v : E3) : E3 → ℝ := fun y => fderiv ℝ g y v

theorem Dv_contDiff {g : E3 → ℝ} {m : ℕ} (hg : ContDiff ℝ (m + 1) g) (v : E3) : ContDiff ℝ m (Dv g v) :=
  (hg.contDiff_fderiv_apply le_rfl).comp (contDiff_id.prodMk contDiff_const)

theorem Dv_compact {g : E3 → ℝ} (hc : HasCompactSupport g) (v : E3) : HasCompactSupport (Dv g v) :=
  (hc.fderiv (𝕜 := ℝ)).comp_left (g := fun L : E3 →L[ℝ] ℝ => L v) (by simp)

/-- The line derivative of a differentiable function. -/
theorem line_deriv {g : E3 → ℝ} (hg : Differentiable ℝ g) (x v : E3) :
    deriv (fun t : ℝ => g (x + t • v)) = fun s => Dv g v (x + s • v) := by
  funext s
  have hl : HasDerivAt (fun t : ℝ => x + t • v) v s :=
    ((hasDerivAt_id s).smul_const v).const_add x |>.congr_deriv (by simp)
  exact ((hg (x + s • v)).hasFDerivAt.comp_hasDerivAt s hl).deriv

/-- lap3 through Frechet derivatives: sum over the axes of D_v D_v h. -/
theorem lap3_eq {h : E3 → ℝ} (hh : ContDiff ℝ 2 h) (x : E3) :
    lap3 h x = ∑ i : Fin 3, Dv (Dv h (ax i)) (ax i) x := by
  unfold lap3
  refine Finset.sum_congr rfl (fun i _ => ?_)
  rw [line_deriv (hh.differentiable (by norm_num)) x (ax i)]
  have h1 : ContDiff ℝ 1 (Dv h (ax i)) := Dv_contDiff (m := 1) (hh.of_le (by norm_num)) (ax i)
  have := congrFun (line_deriv (h1.differentiable (by norm_num)) x (ax i)) 0
  simpa using this

/-! ## N7: integration by parts against the regularized kernel -/

theorem kEps_contDiff {eps : ℝ} (he : 0 < eps) : ContDiff ℝ 2 (kEps eps) := by
  unfold kEps
  apply ContDiff.rpow_const_of_ne ((contDiff_norm_sq ℝ).add contDiff_const)
  intro x; positivity

/-- One direction, twice by parts: integral k D_v D_v psi = integral (D_v D_v k) psi. -/
theorem ibp_twice {k psi : E3 → ℝ} (hk : ContDiff ℝ 2 k) (hp : ContDiff ℝ 2 psi) (hc : HasCompactSupport psi)
    (v : E3) :
    ∫ t, k t * Dv (Dv psi v) v t = ∫ t, Dv (Dv k v) v t * psi t := by
  have hk1 : ContDiff ℝ 1 (Dv k v) := Dv_contDiff (m := 1) (hk.of_le (by norm_num)) v
  have hp1 : ContDiff ℝ 1 (Dv psi v) := Dv_contDiff (m := 1) (hp.of_le (by norm_num)) v
  have hk0 : ContDiff ℝ 0 (Dv (Dv k v) v) := Dv_contDiff (m := 0) (by simpa using hk1) v
  have hp0 : ContDiff ℝ 0 (Dv (Dv psi v) v) := Dv_contDiff (m := 0) (by simpa using hp1) v
  have hc1 : HasCompactSupport (Dv psi v) := Dv_compact hc v
  have hc2 : HasCompactSupport (Dv (Dv psi v) v) := Dv_compact hc1 v
  have I : ∀ {a b : E3 → ℝ}, Continuous a → Continuous b → HasCompactSupport b →
      Integrable (fun t => a t * b t) := fun ha hb hcb =>
    (ha.mul hb).integrable_of_hasCompactSupport (hcb.mul_left)
  have step1 : ∫ t, k t * Dv (Dv psi v) v t = -∫ t, Dv k v t * Dv psi v t :=
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (f := k) (g := Dv psi v) (v := v)
      (I hk1.continuous hp1.continuous hc1) (I hk.continuous hp0.continuous hc2)
      (I hk.continuous hp1.continuous hc1)
      (fun x _ => (hk.differentiable (by norm_num)) x) (fun x _ => (hp1.differentiable (by norm_num)) x)
  have step2 : ∫ t, Dv k v t * Dv psi v t = -∫ t, Dv (Dv k v) v t * psi t :=
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (f := Dv k v) (g := psi) (v := v)
      (I hk0.continuous hp.continuous hc) (I hk1.continuous hp1.continuous hc1)
      (I hk1.continuous hp.continuous hc)
      (fun x _ => (hk1.differentiable (by norm_num)) x) (fun x _ => (hp.differentiable (by norm_num)) x)
  rw [step1, step2, neg_neg]

/-- N7 (generic C^2 kernel): integral k lap psi = integral (lap k) psi. -/
theorem ibp_lap {k psi : E3 → ℝ} (hk : ContDiff ℝ 2 k) (hp : ContDiff ℝ 2 psi) (hc : HasCompactSupport psi) :
    ∫ t, k t * lap3 psi t = ∫ t, lap3 k t * psi t := by
  have hp1 : ∀ i, ContDiff ℝ 1 (Dv psi (ax i)) := fun i => Dv_contDiff (m := 1) (hp.of_le (by norm_num)) (ax i)
  have hk1 : ∀ i, ContDiff ℝ 1 (Dv k (ax i)) := fun i => Dv_contDiff (m := 1) (hk.of_le (by norm_num)) (ax i)
  have I1 : ∀ i : Fin 3, Integrable (fun t => k t * Dv (Dv psi (ax i)) (ax i) t) := fun i =>
    (hk.continuous.mul (Dv_contDiff (m := 0) (by simpa using hp1 i) (ax i)).continuous).integrable_of_hasCompactSupport
      ((Dv_compact (Dv_compact hc (ax i)) (ax i)).mul_left)
  have I2 : ∀ i : Fin 3, Integrable (fun t => Dv (Dv k (ax i)) (ax i) t * psi t) := fun i =>
    ((Dv_contDiff (m := 0) (by simpa using hk1 i) (ax i)).continuous.mul hp.continuous).integrable_of_hasCompactSupport
      (hc.mul_left)
  simp_rw [lap3_eq hp, lap3_eq hk, Finset.mul_sum, Finset.sum_mul]
  rw [integral_finsetSum _ (fun i _ => I1 i), integral_finsetSum _ (fun i _ => I2 i)]
  exact Finset.sum_congr rfl (fun i _ => ibp_twice hk hp hc (ax i))

/-- N7: integral k_eps lap psi = -3 eps^2 integral (|t|^2 + eps^2)^(-5/2) psi. -/
theorem ibp_kEps {eps : ℝ} (he : 0 < eps) {psi : E3 → ℝ} (hp : ContDiff ℝ 2 psi) (hc : HasCompactSupport psi) :
    ∫ t, kEps eps t * lap3 psi t
      = -∫ t, 3 * eps ^ 2 * (‖t‖ ^ 2 + eps ^ 2) ^ (-(5 : ℝ) / 2) * psi t := by
  rw [ibp_lap (kEps_contDiff he) hp hc, ← integral_neg]
  congr 1; funext t; rw [lap_kEps he]; ring


/-! ## N6: the regularized source is an approximate identity -/

theorem ae_ne_zero : ∀ᵐ t : E3, t ≠ 0 := by
  rw [ae_iff]; simp

/-- Scaling: for eps > 0 the source's integral is the integral of 3 (1 + |s|^2)^(-5/2) psi(eps s). -/
theorem source_scale {eps : ℝ} (he : 0 < eps) (psi : E3 → ℝ) :
    ∫ t, 3 * eps ^ 2 * (‖t‖ ^ 2 + eps ^ 2) ^ (-(5 : ℝ) / 2) * psi t
      = ∫ s, 3 * (1 + ‖s‖ ^ 2) ^ (-(5 : ℝ) / 2) * psi (eps • s) := by
  set g : E3 → ℝ := fun t => 3 * eps ^ 2 * (‖t‖ ^ 2 + eps ^ 2) ^ (-(5 : ℝ) / 2) * psi t
  have hs := Measure.integral_comp_smul (volume : Measure E3) g eps
  simp only [finrank_euclideanSpace_fin, smul_eq_mul] at hs
  have he3 : |(eps ^ 3)⁻¹| = (eps ^ 3)⁻¹ := abs_of_pos (by positivity)
  rw [he3] at hs
  have hg : ∫ t, g t = eps ^ 3 * ∫ s, g (eps • s) := by
    rw [hs]; field_simp
  rw [hg, ← integral_const_mul]
  congr 1; funext s
  simp only [g]
  have hp : 0 < 1 + ‖s‖ ^ 2 := by positivity
  have e1 : ‖eps • s‖ ^ 2 + eps ^ 2 = eps ^ 2 * (1 + ‖s‖ ^ 2) := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos he]; ring
  have e2 : (eps ^ 2) ^ (-(5 : ℝ) / 2) = (eps ^ 5)⁻¹ := by
    rw [← Real.rpow_natCast eps 2, ← Real.rpow_mul he.le, show ((2 : ℕ) : ℝ) * (-(5 : ℝ) / 2) = -(5 : ℝ) by norm_num,
      Real.rpow_neg he.le]
    norm_cast
  rw [e1, Real.mul_rpow (by positivity) hp.le, e2]
  field_simp

/-- N6: as eps -> 0+, the integral of 3 eps^2 (|t|^2 + eps^2)^(-5/2) psi(t) tends to 4 pi psi(0)
(psi continuous with compact support). -/
theorem approx_identity {psi : E3 → ℝ} (hp : Continuous psi) (hc : HasCompactSupport psi) :
    Tendsto (fun eps => ∫ t, 3 * eps ^ 2 * (‖t‖ ^ 2 + eps ^ 2) ^ (-(5 : ℝ) / 2) * psi t) (𝓝[>] 0)
      (𝓝 (4 * Real.pi * psi 0)) := by
  obtain ⟨C, hC⟩ := hc.exists_bound_of_continuous hp
  have hint : Integrable (fun s : E3 => (1 + ‖s‖ ^ 2) ^ (-(5 : ℝ) / 2)) :=
    integrable_rpow_neg_one_add_norm_sq (E := E3) (μ := volume) (r := 5) (by simp; norm_num)
  have hlim : Tendsto (fun eps : ℝ => ∫ s : E3, 3 * (1 + ‖s‖ ^ 2) ^ (-(5 : ℝ) / 2) * psi (eps • s)) (𝓝[>] 0)
      (𝓝 (∫ s : E3, 3 * (1 + ‖s‖ ^ 2) ^ (-(5 : ℝ) / 2) * psi 0)) := by
    apply tendsto_integral_filter_of_dominated_convergence (fun s => 3 * (1 + ‖s‖ ^ 2) ^ (-(5 : ℝ) / 2) * C)
    · refine Eventually.of_forall (fun eps => ?_)
      have hcont : Continuous (fun a : E3 => 3 * (1 + ‖a‖ ^ 2) ^ (-(5 : ℝ) / 2) * psi (eps • a)) := by
        refine (continuous_const.mul ?_).mul (hp.comp (continuous_const_smul eps))
        exact (continuous_const.add (continuous_norm.pow 2)).rpow_const
          (fun x => Or.inl (ne_of_gt (by show (0 : ℝ) < 1 + ‖x‖ ^ 2; positivity)))
      exact hcont.aestronglyMeasurable
    · refine Eventually.of_forall (fun eps => Eventually.of_forall (fun s => ?_))
      rw [Real.norm_eq_abs, abs_mul, abs_of_pos (by positivity : (0 : ℝ) < 3 * (1 + ‖s‖ ^ 2) ^ (-(5 : ℝ) / 2))]
      exact mul_le_mul_of_nonneg_left (by simpa using hC (eps • s)) (by positivity)
    · exact (hint.const_mul 3).mul_const C
    · refine Eventually.of_forall (fun s => ?_)
      apply Tendsto.const_mul
      have : Tendsto (fun eps : ℝ => eps • s) (𝓝[>] 0) (𝓝 ((0 : ℝ) • s)) :=
        (tendsto_id.smul_const s).mono_left nhdsWithin_le_nhds
      rw [zero_smul] at this
      exact (hp.tendsto 0).comp this
  rw [integral_mul_const, mass_source] at hlim
  refine hlim.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with eps he
  exact (source_scale he psi).symm

/-! ## N8: removing the regularization -/

theorem kEps_le {eps : ℝ} (he : 0 < eps) {t : E3} (ht : t ≠ 0) : kEps eps t ≤ ‖t‖⁻¹ := by
  have hn : 0 < ‖t‖ := norm_pos_iff.mpr ht
  have e : ‖t‖⁻¹ = (‖t‖ ^ 2) ^ (-(1 : ℝ) / 2) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hn.le, show ((2 : ℕ) : ℝ) * (-(1 : ℝ) / 2) = -1 by norm_num,
      Real.rpow_neg_one]
  rw [e]; unfold kEps
  exact Real.rpow_le_rpow_of_nonpos (by positivity) (by nlinarith) (by norm_num)

theorem kEps_tendsto {t : E3} (ht : t ≠ 0) : Tendsto (fun eps => kEps eps t) (𝓝[>] 0) (𝓝 ‖t‖⁻¹) := by
  have hn : 0 < ‖t‖ := norm_pos_iff.mpr ht
  have hc : ContinuousAt (fun eps : ℝ => (‖t‖ ^ 2 + eps ^ 2) ^ (-(1 : ℝ) / 2)) 0 :=
    ((continuous_const.add (continuous_pow 2)).continuousAt).rpow_const (Or.inl (by show ‖t‖ ^ 2 + (0 : ℝ) ^ 2 ≠ 0; positivity))
  have e : ‖t‖⁻¹ = (‖t‖ ^ 2 + (0 : ℝ) ^ 2) ^ (-(1 : ℝ) / 2) := by
    rw [zero_pow two_ne_zero, add_zero, ← Real.rpow_natCast, ← Real.rpow_mul hn.le,
      show ((2 : ℕ) : ℝ) * (-(1 : ℝ) / 2) = -1 by norm_num, Real.rpow_neg_one]
  rw [e]; exact hc.tendsto.mono_left nhdsWithin_le_nhds

/-- N8: integral k_eps phi -> integral (1/|t|) phi (phi continuous with compact support). -/
theorem remove_reg {phi : E3 → ℝ} (hp : Continuous phi) (hc : HasCompactSupport phi) :
    Tendsto (fun eps => ∫ t, kEps eps t * phi t) (𝓝[>] 0) (𝓝 (∫ t, ‖t‖⁻¹ * phi t)) := by
  have hbound : Integrable (fun t : E3 => ‖t‖⁻¹ * |phi t|) := by
    have := kernel_locInt.integrable_smul_right_of_hasCompactSupport hp.abs hc.abs
    simpa using this
  apply tendsto_integral_filter_of_dominated_convergence (fun t => ‖t‖⁻¹ * |phi t|)
  · filter_upwards [self_mem_nhdsWithin] with eps he
    unfold kEps
    have he' : (0 : ℝ) < eps := he
    exact (((continuous_norm.pow 2).add continuous_const).rpow_const
      (fun x => Or.inl (ne_of_gt (add_pos_of_nonneg_of_pos (sq_nonneg _) (pow_pos he' 2)))) |>.mul hp).aestronglyMeasurable
  · filter_upwards [self_mem_nhdsWithin] with eps he
    filter_upwards [ae_ne_zero] with t ht
    have hk0 : 0 ≤ kEps eps t := by unfold kEps; positivity
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg hk0]
    exact mul_le_mul_of_nonneg_right (kEps_le he ht) (abs_nonneg _)
  · exact hbound
  · filter_upwards [ae_ne_zero] with t ht
    exact (kEps_tendsto ht).mul_const _


/-! ## N3: differentiating under the convolution -/

/-- The kernel K(t) = 1/|t|. -/
noncomputable def Kn (t : E3) : ℝ := ‖t‖⁻¹

/-- K * phi with scalar multiplication. -/
noncomputable def convK (phi : E3 → ℝ) : E3 → ℝ := Kn ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] phi

theorem convK_apply (phi : E3 → ℝ) (x : E3) : convK phi x = ∫ t, Kn t * phi (x - t) := by
  simp [convK, convolution_def, smul_eq_mul]

/-- Along a line, the derivative of K * phi is K * D_v phi (phi C^1 with compact support). -/
theorem convK_line_deriv {phi : E3 → ℝ} (hp : ContDiff ℝ 1 phi) (hc : HasCompactSupport phi) (x v : E3) :
    deriv (fun t : ℝ => convK phi (x + t • v)) = fun s => convK (Dv phi v) (x + s • v) := by
  funext s
  set L := ContinuousLinearMap.lsmul ℝ ℝ (E := ℝ)
  have hF := hc.hasFDerivAt_convolution_right L kernel_locInt hp (x + s • v)
  have hl : HasDerivAt (fun t : ℝ => x + t • v) v s :=
    ((hasDerivAt_id s).smul_const v).const_add x |>.congr_deriv (by simp)
  have h := hF.comp_hasDerivAt s hl
  have e := convolution_precompR_apply L kernel_locInt (hc.fderiv (𝕜 := ℝ))
    (hp.continuous_fderiv one_ne_zero) (x + s • v) v
  unfold convK Kn
  exact h.deriv.trans e

/-- N3: lap3 (K * rho) = K * lap3 rho for rho C^2 with compact support. -/
theorem lap_convK {rho : E3 → ℝ} (hr : ContDiff ℝ 2 rho) (hc : HasCompactSupport rho) (x : E3) :
    lap3 (convK rho) x = convK (lap3 rho) x := by
  have hD : ∀ i, deriv (deriv (fun t : ℝ => convK rho (x + t • ax i))) 0
      = convK (Dv (Dv rho (ax i)) (ax i)) x := by
    intro i
    rw [convK_line_deriv (hr.of_le (by norm_num)) hc x (ax i)]
    have h1 : ContDiff ℝ 1 (Dv rho (ax i)) := Dv_contDiff (m := 1) (hr.of_le (by norm_num)) (ax i)
    have := congrFun (convK_line_deriv h1 (Dv_compact hc (ax i)) x (ax i)) 0
    simpa using this
  have hI : ∀ i : Fin 3, Integrable (fun t => Kn t * Dv (Dv rho (ax i)) (ax i) (x - t)) := by
    intro i
    have h1 : ContDiff ℝ 1 (Dv rho (ax i)) := Dv_contDiff (m := 1) (hr.of_le (by norm_num)) (ax i)
    have h0 : ContDiff ℝ 0 (Dv (Dv rho (ax i)) (ax i)) := Dv_contDiff (m := 0) (by simpa using h1) (ax i)
    have := (Dv_compact (Dv_compact hc (ax i)) (ax i)).convolutionExists_right
      (ContinuousLinearMap.lsmul ℝ ℝ (E := ℝ)) kernel_locInt h0.continuous x
    simpa [ConvolutionExistsAt, Kn, smul_eq_mul] using this
  have hsum : lap3 (convK rho) x = ∑ i : Fin 3, convK (Dv (Dv rho (ax i)) (ax i)) x :=
    Finset.sum_congr rfl (fun i _ => hD i)
  rw [hsum]
  simp only [convK_apply]
  rw [← integral_finsetSum _ (fun i _ => hI i)]
  congr 1; funext t
  rw [lap3_eq hr, Finset.mul_sum]

/-! ## N9: Poisson's equation for the Newtonian potential -/

theorem newtonPot_eq (G : ℝ) (rho : E3 → ℝ) : newtonPot G rho = fun x => -G * convK rho x := rfl

theorem lap3_const_mul (c : ℝ) (F : E3 → ℝ) (x : E3) : lap3 (fun y => c * F y) x = c * lap3 F x := by
  unfold lap3
  simp only [deriv_const_mul_field']
  rw [Finset.mul_sum]

/-- The reflected density psi(t) = rho(x - t) has lap3 psi t = lap3 rho (x - t). -/
theorem lap3_reflect (rho : E3 → ℝ) (x t : E3) : lap3 (fun u => rho (x - u)) t = lap3 rho (x - t) := by
  unfold lap3
  refine Finset.sum_congr rfl (fun i _ => ?_)
  set f : ℝ → ℝ := fun u => rho ((x - t) + u • ax i)
  have e : (fun s : ℝ => rho (x - (t + s • ax i))) = fun s => f (-s) := by
    funext s; simp only [f]; congr 1; rw [neg_smul]; abel
  rw [e]
  have e1 : deriv (fun s => f (-s)) = fun s => -deriv f (-s) := by funext s; exact deriv_comp_neg (f := f) (x := s)
  rw [e1]
  have : deriv (fun s => -deriv f (-s)) 0 = -deriv (fun s => deriv f (-s)) 0 :=
    deriv.neg (f := fun s : ℝ => deriv f (-s)) (x := (0 : ℝ))
  rw [this, deriv_comp_neg (f := deriv f) (x := (0 : ℝ)), neg_neg, neg_zero]

/-- The core identity: integral of (1/|t|) lap3 psi = -4 pi psi(0) for psi C^2 with compact support. -/
theorem kernel_lap_identity {psi : E3 → ℝ} (hp : ContDiff ℝ 2 psi) (hc : HasCompactSupport psi) :
    ∫ t, ‖t‖⁻¹ * lap3 psi t = -(4 * Real.pi * psi 0) := by
  have hD0 : ∀ i, ContDiff ℝ 0 (Dv (Dv psi (ax i)) (ax i)) := fun i =>
    Dv_contDiff (m := 0) (by simpa using (Dv_contDiff (m := 1) (hp.of_le (by norm_num)) (ax i))) (ax i)
  have hDc : ∀ i, HasCompactSupport (Dv (Dv psi (ax i)) (ax i)) := fun i => Dv_compact (Dv_compact hc (ax i)) (ax i)
  have hlap : lap3 psi = fun x => Dv (Dv psi (ax 0)) (ax 0) x + Dv (Dv psi (ax 1)) (ax 1) x
      + Dv (Dv psi (ax 2)) (ax 2) x := by
    funext x; rw [lap3_eq hp x, Fin.sum_univ_three]
  have hlc : Continuous (lap3 psi) := by
    rw [hlap]; exact (((hD0 0).continuous.add (hD0 1).continuous).add (hD0 2).continuous)
  have hlcs : HasCompactSupport (lap3 psi) := by
    rw [hlap]; exact (((hDc 0).add (hDc 1)).add (hDc 2))
  have h1 := remove_reg hlc hlcs
  have h2 : Tendsto (fun eps => ∫ t, kEps eps t * lap3 psi t) (𝓝[>] 0) (𝓝 (-(4 * Real.pi * psi 0))) := by
    have := (approx_identity hp.continuous hc).neg
    refine this.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with eps he
    exact (ibp_kEps he hp hc).symm
  exact tendsto_nhds_unique h1 h2

/-- N9: the Newtonian potential of a C^2 compactly supported density solves lap3 u = 4 pi G rho everywhere. -/
theorem newton_poisson (G : ℝ) {rho : E3 → ℝ} (hr : ContDiff ℝ 2 rho) (hc : HasCompactSupport rho) (x : E3) :
    lap3 (newtonPot G rho) x = 4 * Real.pi * G * rho x := by
  rw [newtonPot_eq, lap3_const_mul, lap_convK hr hc, convK_apply]
  have hpsi : ContDiff ℝ 2 (fun u => rho (x - u)) := hr.comp (contDiff_const.sub contDiff_id)
  have hpsic : HasCompactSupport (fun u => rho (x - u)) := by
    have := hc.comp_homeomorph ((Homeomorph.neg E3).trans (Homeomorph.addLeft x))
    convert this using 1
    funext u; simp [sub_eq_add_neg]
  have key := kernel_lap_identity hpsi hpsic
  have e : (fun t => Kn t * lap3 rho (x - t)) = fun t => ‖t‖⁻¹ * lap3 (fun u => rho (x - u)) t := by
    funext t; rw [lap3_reflect]; rfl
  rw [e, key]; simp; ring


/-! ## Decay of the potential and uniqueness of the decaying solution (N10 applied) -/

/-- The Newtonian potential of a continuous compactly supported density tends to 0 at infinity. -/
theorem newtonPot_decay (G : ℝ) {rho : E3 → ℝ} (hr : Continuous rho) (hc : HasCompactSupport rho) :
    Tendsto (newtonPot G rho) (cocompact E3) (𝓝 0) := by
  obtain ⟨R0, hR0⟩ := hc.isCompact.isBounded.subset_closedBall (0 : E3)
  set R := max R0 0
  set M := ∫ t, |rho t|
  have hrefl : ∀ x : E3, HasCompactSupport (fun t => |rho (x - t)|) := fun x => by
    have h0 : HasCompactSupport (fun u => rho (x - u)) := by
      have := hc.comp_homeomorph ((Homeomorph.neg E3).trans (Homeomorph.addLeft x))
      convert this using 1
      funext u; simp [sub_eq_add_neg]
    exact h0.abs
  have hbound : ∀ x : E3, 2 * R + 1 ≤ ‖x‖ → |newtonPot G rho x| ≤ |G| * (2 * M / ‖x‖) := by
    intro x hx
    have hxpos : 0 < ‖x‖ := by have : 0 ≤ R := le_max_right _ _; linarith
    have hI : Integrable (fun t => 2 / ‖x‖ * |rho (x - t)|) :=
      ((continuous_const.mul (hr.comp (continuous_const.sub continuous_id)).abs)).integrable_of_hasCompactSupport
        ((hrefl x).mul_left)
    have hle : ‖∫ t, ‖t‖⁻¹ * rho (x - t)‖ ≤ ∫ t, 2 / ‖x‖ * |rho (x - t)| := by
      apply norm_integral_le_of_norm_le hI
      refine Eventually.of_forall (fun t => ?_)
      rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (inv_nonneg.mpr (norm_nonneg t))]
      by_cases h0 : rho (x - t) = 0
      · simp [h0]
      · apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
        have hs : x - t ∈ closedBall (0 : E3) R0 := hR0 (subset_tsupport _ h0)
        rw [mem_closedBall, dist_zero_right] at hs
        have hR : R0 ≤ R := le_max_left _ _
        have ht : ‖x‖ / 2 ≤ ‖t‖ := by
          have := norm_add_le t (x - t)
          rw [add_sub_cancel] at this
          have : (0 : ℝ) ≤ R := le_max_right _ _
          linarith
        have htpos : 0 < ‖t‖ := by linarith
        rw [inv_eq_one_div, div_le_div_iff₀ htpos hxpos]
        linarith
    have hM : ∫ t, 2 / ‖x‖ * |rho (x - t)| = 2 * M / ‖x‖ := by
      rw [integral_const_mul, integral_sub_left_eq_self (fun t => |rho t|) volume x]
      ring
    rw [newtonPot, convolution_def]
    simp only [ContinuousLinearMap.lsmul_apply, smul_eq_mul]
    rw [abs_mul, abs_neg]
    apply mul_le_mul_of_nonneg_left _ (abs_nonneg G)
    rw [← hM, ← Real.norm_eq_abs]; exact hle
  have hlim : Tendsto (fun x : E3 => |G| * (2 * M / ‖x‖)) (cocompact E3) (𝓝 0) := by
    have := (tendsto_norm_cocompact_atTop (E := E3)).inv_tendsto_atTop.const_mul (|G| * (2 * M))
    simpa [div_eq_mul_inv, mul_assoc] using this
  apply squeeze_zero_norm' _ hlim
  filter_upwards [(tendsto_norm_cocompact_atTop (E := E3)).eventually (eventually_ge_atTop (2 * R + 1))]
    with x hx
  rw [Real.norm_eq_abs]; exact hbound x hx

/-- lap3 of a difference of C^2 functions. -/
theorem lap3_sub {u v : E3 → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (x : E3) :
    lap3 (fun y => u y - v y) x = lap3 u x - lap3 v x := by
  unfold lap3
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  have hl : ContDiff ℝ 2 (fun t : ℝ => x + t • ax i) := contDiff_const.add (contDiff_id.smul contDiff_const)
  have h := deriv2_add (hu.comp hl) ((hv.comp hl).neg) 0
  simp only [Function.comp_def] at h
  have hn : deriv (deriv (fun t : ℝ => -v (x + t • ax i))) 0 = -deriv (deriv (fun t : ℝ => v (x + t • ax i))) 0 := by
    have e1 : deriv (fun t : ℝ => -v (x + t • ax i)) = fun t => -deriv (fun t : ℝ => v (x + t • ax i)) t := by
      funext t; exact deriv.neg
    rw [e1]; exact deriv.neg
  simp only [sub_eq_add_neg]
  rw [h, hn]

/-- N9 + N10: the Newtonian potential is the unique C^2 solution of lap3 u = 4 pi G rho that tends to 0 at
infinity. -/
theorem poisson_unique_decaying (G : ℝ) {rho : E3 → ℝ} (hr : ContDiff ℝ 2 rho) (hc : HasCompactSupport rho)
    {u : E3 → ℝ} (hu : ContDiff ℝ 2 u) (hlap : ∀ x, lap3 u x = 4 * Real.pi * G * rho x)
    (hdec : Tendsto u (cocompact E3) (𝓝 0)) : u = newtonPot G rho := by
  have hN := newtonPot_contDiff G hc hr
  have hz := harmonic_decay_zero (h := fun y => u y - newtonPot G rho y) (hu.sub hN)
    (fun x => by rw [lap3_sub hu hN, hlap, newton_poisson G hr hc, sub_self])
    (by simpa using hdec.sub (newtonPot_decay G hr.continuous hc))
  funext x
  have := congrFun hz x
  simp at this; linarith

/-! ## N11: QUMOND's phantom source field -/

/-- The phantom source field V(g) = nu(|g|/a0) g, with V(0) = 0. -/
noncomputable def phantomV (a0 : ℝ) (g : E3) : E3 := if g = 0 then 0 else nuB (‖g‖ / a0) • g

/-- Its magnitude: |V| = |g|/2 + sqrt(|g|^2/4 + a0 |g|). -/
theorem phantomV_norm {a0 : ℝ} (ha : 0 < a0) (g : E3) :
    ‖phantomV a0 g‖ = ‖g‖ / 2 + Real.sqrt (‖g‖ ^ 2 / 4 + a0 * ‖g‖) := by
  unfold phantomV
  by_cases hg : g = 0
  · simp [hg]
  · have hn : 0 < ‖g‖ := norm_pos_iff.mpr hg
    rw [if_neg hg, norm_smul, Real.norm_eq_abs]
    have hnu : 0 ≤ nuB (‖g‖ / a0) := by unfold nuB; positivity
    rw [abs_of_nonneg hnu]; unfold nuB
    have e : Real.sqrt (1 / 4 + 1 / (‖g‖ / a0)) * ‖g‖ = Real.sqrt (‖g‖ ^ 2 / 4 + a0 * ‖g‖) := by
      rw [← Real.sqrt_sq hn.le, ← Real.sqrt_mul (by positivity), Real.sqrt_sq hn.le]
      congr 1; field_simp
    rw [add_mul, e]; ring

/-- |V| <= |g| + sqrt(a0 |g|). -/
theorem phantomV_bound {a0 : ℝ} (ha : 0 < a0) (g : E3) : ‖phantomV a0 g‖ ≤ ‖g‖ + Real.sqrt (a0 * ‖g‖) := by
  rw [phantomV_norm ha]
  have h1 : Real.sqrt (‖g‖ ^ 2 / 4 + a0 * ‖g‖) ≤ Real.sqrt (‖g‖ ^ 2 / 4) + Real.sqrt (a0 * ‖g‖) := by
    have ha' : 0 ≤ ‖g‖ ^ 2 / 4 := by positivity
    have hb' : 0 ≤ a0 * ‖g‖ := by positivity
    rw [Real.sqrt_le_iff]
    refine ⟨by positivity, ?_⟩
    have := Real.sq_sqrt ha'; have := Real.sq_sqrt hb'
    nlinarith [Real.sqrt_nonneg (‖g‖ ^ 2 / 4), Real.sqrt_nonneg (a0 * ‖g‖)]
  have h2 : Real.sqrt (‖g‖ ^ 2 / 4) = ‖g‖ / 2 := by
    rw [show ‖g‖ ^ 2 / 4 = (‖g‖ / 2) ^ 2 by ring, Real.sqrt_sq (by positivity)]
  linarith

/-- V is continuous on R^3 (including at g = 0, where it vanishes like sqrt(a0 |g|)). -/
theorem phantomV_continuous {a0 : ℝ} (ha : 0 < a0) : Continuous (phantomV a0) := by
  rw [continuous_iff_continuousAt]
  intro g
  by_cases hg : g = 0
  · subst hg
    rw [ContinuousAt, show phantomV a0 0 = 0 by simp [phantomV]]
    apply squeeze_zero_norm (fun x => phantomV_bound ha x)
    have : Tendsto (fun x : E3 => ‖x‖ + Real.sqrt (a0 * ‖x‖)) (𝓝 0) (𝓝 (‖(0 : E3)‖ + Real.sqrt (a0 * ‖(0 : E3)‖))) :=
      ((continuous_norm.add ((continuous_const.mul continuous_norm).sqrt)).tendsto 0)
    simpa using this
  · have hev : phantomV a0 =ᶠ[𝓝 g] fun x => nuB (‖x‖ / a0) • x := by
      filter_upwards [(isOpen_compl_singleton (x := (0 : E3))).mem_nhds hg] with x hx
      have hx' : x ≠ 0 := hx
      simp [phantomV, hx']
    refine ContinuousAt.congr ?_ hev.symm
    have hn : ‖g‖ / a0 ≠ 0 := div_ne_zero (norm_ne_zero_iff.mpr hg) ha.ne'
    have hc : ContinuousAt (fun x : E3 => nuB (‖x‖ / a0)) g := by
      unfold nuB
      exact continuousAt_const.add ((continuousAt_const.add
        (continuousAt_const.div ((continuous_norm.div_const a0).continuousAt) hn)).sqrt)
    exact hc.smul (continuousAt_id (x := g))

/-- Far field: |g_N| <= C/r^2 gives |V| <= C/r^2 + sqrt(a0 C)/r (r > 0, C >= 0). -/
theorem phantomV_far {a0 C r : ℝ} (ha : 0 < a0) (hr : 0 < r) {g : E3} (hg : ‖g‖ ≤ C / r ^ 2) :
    ‖phantomV a0 g‖ ≤ C / r ^ 2 + Real.sqrt (a0 * C) / r := by
  have h1 := phantomV_bound ha g
  have h2 : Real.sqrt (a0 * ‖g‖) ≤ Real.sqrt (a0 * C) / r := by
    have : Real.sqrt (a0 * ‖g‖) ≤ Real.sqrt (a0 * (C / r ^ 2)) :=
      Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left hg ha.le)
    calc Real.sqrt (a0 * ‖g‖) ≤ Real.sqrt (a0 * (C / r ^ 2)) := this
      _ = Real.sqrt (a0 * C) / r := by
        rw [show a0 * (C / r ^ 2) = (a0 * C) / r ^ 2 by ring, Real.sqrt_div' _ (by positivity),
          Real.sqrt_sq hr.le]
  linarith

end DRV1
