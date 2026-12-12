import ELV1.Witness6

/-!
# ELV1.Hext7 — the exterior logarithmic Hardy inequality for the galaxy medium (addendum A6, item 2: X-a to X-w)

Lane ELV1, addendum A6 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A6.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

s = |x|^2, r = sqrt s, ext(rho) = {rho^2 < s}, g1 = k/((1 + R0^2/rho^2)(a0 + k/(2 R0))) (`gE`).
* X-a `wGal_ext`: on ext(rho), w_gal >= g1/r.
* X-b `divV_FE`, `FE_sq`: F = x mE(s), mE(s) = -g1/(log(s/rho^2) s r), has div F = 2 g1/(log(s/rho^2)^2 s r) and
  |F|^2 = (g1/r) Q with Q = g1/(log(s/rho^2)^2 s r).
* X-c `galaxy_exterior`: for psi C^1 with compact support in ext(rho),
  int g1 psi^2/(4 r^3 log(r/rho)^2) <= int G_gal grad psi . grad psi.
  The weight is the critical two-dimensional one; A4's NO-GO (`galaxy_hardy_fails`) shows no weight survives when
  the support may reach r <= rho.
* X-w `psiX_test`, `psiX_ne_zero`: a radial bump in 2 rho^2 < s < 3 rho^2 is a non-zero member of the class.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- the exterior r > rho -/
def ext3 (ρ : ℝ) : Set (Fin 3 → ℝ) := {x | ρ ^ 2 < sq3 x}

theorem isOpen_ext3 (ρ : ℝ) : IsOpen (ext3 ρ) := isOpen_lt continuous_const continuous_sq3

/-- g1 -/
noncomputable def gE (a0 k R0 ρ : ℝ) : ℝ := k / ((1 + R0 ^ 2 / ρ ^ 2) * (a0 + k / (2 * R0)))

theorem gE_pos {a0 k R0 ρ : ℝ} (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) : 0 < gE a0 k R0 ρ := by
  unfold gE; positivity

/-- X-a: w_gal >= g1/r on the exterior -/
theorem wGal_ext {a0 k R0 ρ : ℝ} (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (hρ : 0 < ρ) {x : Fin 3 → ℝ}
    (hx : x ∈ ext3 ρ) : gE a0 k R0 ρ / Real.sqrt (sq3 x) ≤ wGal a0 k R0 x := by
  have hs : ρ ^ 2 < sq3 x := hx
  set r := Real.sqrt (sq3 x)
  have hr2 : r ^ 2 = sq3 x := Real.sq_sqrt (sq3_nonneg x)
  have hr : ρ < r := by
    calc ρ = Real.sqrt (ρ ^ 2) := (Real.sqrt_sq hρ.le).symm
      _ < r := Real.sqrt_lt_sqrt (by positivity) hs
  have hr0 : 0 < r := hρ.trans hr
  have hd : 0 < R0 ^ 2 + sq3 x := by have := sq3_nonneg x; positivity
  set g := gGal k R0 x
  have hg : g = k * r / (R0 ^ 2 + sq3 x) := rfl
  have hgu : g ≤ k / (2 * R0) := by
    rw [hg, div_le_div_iff₀ hd (by positivity)]
    nlinarith [sq_nonneg (r - R0), mul_pos hk hR0]
  have hgl : k / ((1 + R0 ^ 2 / ρ ^ 2) * r) ≤ g := by
    rw [hg, div_le_div_iff₀ (by positivity) hd]
    have h1 : R0 ^ 2 + sq3 x ≤ (1 + R0 ^ 2 / ρ ^ 2) * r * r := by
      have e : (1 + R0 ^ 2 / ρ ^ 2) * r * r = r ^ 2 + R0 ^ 2 * (r ^ 2 / ρ ^ 2) := by ring
      rw [e, hr2]
      have : 1 ≤ sq3 x / ρ ^ 2 := by rw [le_div_iff₀ (by positivity)]; linarith
      nlinarith [sq_nonneg R0]
    nlinarith [mul_le_mul_of_nonneg_left h1 hk.le]
  have hg0 : 0 ≤ g := gGal_nonneg hk.le x
  unfold wGal
  rw [show gGal k R0 x = g from rfl, gE, div_div, le_div_iff₀ (by positivity)]
  have h2 : k / ((1 + R0 ^ 2 / ρ ^ 2) * r) ≤ g := hgl
  have e : k / ((1 + R0 ^ 2 / ρ ^ 2) * (a0 + k / (2 * R0)) * r) * (a0 + g) ≤
      k / ((1 + R0 ^ 2 / ρ ^ 2) * (a0 + k / (2 * R0)) * r) * (a0 + k / (2 * R0)) :=
    mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  have e2 : k / ((1 + R0 ^ 2 / ρ ^ 2) * (a0 + k / (2 * R0)) * r) * (a0 + k / (2 * R0)) =
      k / ((1 + R0 ^ 2 / ρ ^ 2) * r) := by
    field_simp
  linarith

/-! ## X-b: the field -/

/-- mE(s) = -g1/(log(s/rho^2) s sqrt s) -/
noncomputable def mE (g ρ s : ℝ) : ℝ := -g / (Real.log (s / ρ ^ 2) * (s * Real.sqrt s))

/-- the field F_i = x_i mE(s) -/
noncomputable def FE (g ρ : ℝ) (i : Fin 3) (x : Fin 3 → ℝ) : ℝ := x i * mE g ρ (sq3 x)

/-- Q = g1/(log(s/rho^2)^2 s sqrt s) -/
noncomputable def QE (g ρ : ℝ) (x : Fin 3 → ℝ) : ℝ :=
  g / (Real.log (sq3 x / ρ ^ 2) ^ 2 * (sq3 x * Real.sqrt (sq3 x)))

/-- w = g1/r -/
noncomputable def wE (g : ℝ) (x : Fin 3 → ℝ) : ℝ := g / Real.sqrt (sq3 x)

/-- the derivative of mE -/
noncomputable def mE' (g ρ s : ℝ) : ℝ := -g * (-((1 / ρ ^ 2) / (s / ρ ^ 2) * (s * Real.sqrt s) +
      Real.log (s / ρ ^ 2) * (1 * Real.sqrt s + s * (1 / (2 * Real.sqrt s)))) /
        (Real.log (s / ρ ^ 2) * (s * Real.sqrt s)) ^ 2)

section Field

variable {g ρ s : ℝ}

theorem log_pos_ext (hρ : 0 < ρ) (hs : ρ ^ 2 < s) : 0 < Real.log (s / ρ ^ 2) :=
  Real.log_pos (by rw [one_lt_div (by positivity)]; exact hs)

theorem mE_hasDeriv (hρ : 0 < ρ) (hs : ρ ^ 2 < s) : HasDerivAt (mE g ρ) (mE' g ρ s) s := by
  have hs0 : 0 < s := (by positivity : (0 : ℝ) < ρ ^ 2).trans hs
  have hq : s / ρ ^ 2 ≠ 0 := by positivity
  have hl := ((hasDerivAt_id s).div_const (ρ ^ 2)).log hq
  have hsq := Real.hasDerivAt_sqrt hs0.ne'
  have hD := hl.mul ((hasDerivAt_id s).mul hsq)
  have hDne : Real.log (s / ρ ^ 2) * (s * Real.sqrt s) ≠ 0 := by
    have := log_pos_ext hρ hs; have := Real.sqrt_pos.2 hs0; positivity
  have h2 := (hD.inv hDne).const_mul (-g)
  refine (h2.congr_of_eventuallyEq (Eventually.of_forall fun y => ?_)).congr_deriv ?_
  · simp [mE, div_eq_mul_inv]
  · simp [mE', div_eq_mul_inv]

theorem contDiffAt_mE (hρ : 0 < ρ) (hs : ρ ^ 2 < s) : ContDiffAt ℝ 1 (mE g ρ) s := by
  have hs0 : 0 < s := (by positivity : (0 : ℝ) < ρ ^ 2).trans hs
  have hq : s / ρ ^ 2 ≠ 0 := by positivity
  have hDne : Real.log (s / ρ ^ 2) * (s * Real.sqrt s) ≠ 0 := by
    have := log_pos_ext hρ hs; have := Real.sqrt_pos.2 hs0; positivity
  unfold mE
  refine contDiffAt_const.div ?_ hDne
  exact ((Real.contDiffAt_log.2 hq).comp s (contDiffAt_id.div_const _)).mul
    (contDiffAt_id.mul (Real.contDiffAt_sqrt hs0.ne'))

end Field

theorem pdi_comp_real {n : ℕ} {h : ℝ → ℝ} {h' : ℝ} {f : (Fin (n + 1) → ℝ) → ℝ} {x : Fin (n + 1) → ℝ}
    (hh : HasDerivAt h h' (f x)) (hf : DifferentiableAt ℝ f x) (i : Fin (n + 1)) :
    pdi (fun y => h (f y)) i x = h' * pdi f i x := by
  unfold pdi
  rw [show (fun y => h (f y)) = h ∘ f from rfl, (hh.comp_hasFDerivAt x hf.hasFDerivAt).fderiv]
  simp [smul_eq_mul]

theorem sq3_eq_sum (x : Fin 3 → ℝ) : sq3 x = x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 := by
  simp [sq3, Fin.sum_univ_three]

/-- X-b: the divergence of the field on the exterior -/
theorem divV_FE {g ρ : ℝ} (hρ : 0 < ρ) {x : Fin 3 → ℝ} (hx : x ∈ ext3 ρ) :
    divV (FE g ρ) x = 2 * g / (Real.log (sq3 x / ρ ^ 2) ^ 2 * (sq3 x * Real.sqrt (sq3 x))) := by
  have hs : ρ ^ 2 < sq3 x := hx
  have hs0 : 0 < sq3 x := (by positivity : (0 : ℝ) < ρ ^ 2).trans hs
  have hd := mE_hasDeriv (g := g) hρ hs
  have hsq : DifferentiableAt ℝ sq3 x := (contDiff_sq3.differentiable one_ne_zero) x
  have hmd : DifferentiableAt ℝ (fun y => mE g ρ (sq3 y)) x := hd.differentiableAt.comp x hsq
  have hpi : ∀ i, pdi (FE g ρ i) i x = mE g ρ (sq3 x) + x i * (mE' g ρ (sq3 x) * (2 * x i)) := fun i => by
    have e : FE g ρ i = fun y => y i * mE g ρ (sq3 y) := rfl
    rw [e, pdi_mul (differentiableAt_apply i x) hmd, pdi_coord, pdi_comp_real hd hsq, pdi_sq3]
    simp
  have e : divV (FE g ρ) x = ∑ i, pdi (FE g ρ i) i x := rfl
  rw [e, Fin.sum_univ_three, hpi, hpi, hpi]
  have key : ∀ a d : ℝ, (a + x 0 * (d * (2 * x 0))) + (a + x 1 * (d * (2 * x 1))) +
      (a + x 2 * (d * (2 * x 2))) = 3 * a + 2 * d * sq3 x := by
    intro a d; rw [sq3_eq_sum]; ring
  rw [key]
  unfold mE mE'
  have hl : 0 < Real.log (sq3 x / ρ ^ 2) := log_pos_ext hρ hs
  have hr0 : 0 < Real.sqrt (sq3 x) := Real.sqrt_pos.2 hs0
  have hr2 : Real.sqrt (sq3 x) ^ 2 = sq3 x := Real.sq_sqrt hs0.le
  have hρ2 : 0 < ρ ^ 2 := by positivity
  generalize Real.log (sq3 x / ρ ^ 2) = ℓ at hl ⊢
  generalize Real.sqrt (sq3 x) = r at hr0 hr2 ⊢
  rw [← hr2]
  field_simp
  ring

/-- X-b: |F|^2 = Q w on the exterior -/
theorem FE_sq {g ρ : ℝ} (hρ : 0 < ρ) {x : Fin 3 → ℝ} (hx : x ∈ ext3 ρ) :
    ∑ i, FE g ρ i x ^ 2 = QE g ρ x * wE g x := by
  have hs : ρ ^ 2 < sq3 x := hx
  have hs0 : 0 < sq3 x := (by positivity : (0 : ℝ) < ρ ^ 2).trans hs
  have hl : 0 < Real.log (sq3 x / ρ ^ 2) := log_pos_ext hρ hs
  have hr0 : 0 < Real.sqrt (sq3 x) := Real.sqrt_pos.2 hs0
  have hr2 : Real.sqrt (sq3 x) ^ 2 = sq3 x := Real.sq_sqrt hs0.le
  simp only [FE, mE, QE, wE, Fin.sum_univ_three]
  have hx2 := sq3_eq_sum x
  have e : (x 0 * (-g / (Real.log (sq3 x / ρ ^ 2) * (sq3 x * Real.sqrt (sq3 x))))) ^ 2 +
      (x 1 * (-g / (Real.log (sq3 x / ρ ^ 2) * (sq3 x * Real.sqrt (sq3 x))))) ^ 2 +
      (x 2 * (-g / (Real.log (sq3 x / ρ ^ 2) * (sq3 x * Real.sqrt (sq3 x))))) ^ 2 =
      sq3 x * (-g / (Real.log (sq3 x / ρ ^ 2) * (sq3 x * Real.sqrt (sq3 x)))) ^ 2 := by
    rw [hx2]; ring
  rw [e]
  generalize Real.log (sq3 x / ρ ^ 2) = ℓ at hl ⊢
  generalize Real.sqrt (sq3 x) = r at hr0 hr2 ⊢
  rw [← hr2]
  field_simp

theorem contDiffOn_FE {g ρ : ℝ} (hρ : 0 < ρ) (i : Fin 3) : ContDiffOn ℝ 1 (FE g ρ i) (ext3 ρ) :=
  fun x hx => ((contDiff_apply ℝ ℝ i).contDiffAt.mul
    ((contDiffAt_mE (g := g) hρ hx).comp x contDiff_sq3.contDiffAt)).contDiffWithinAt

theorem continuousOn_wE {g ρ : ℝ} (hρ : 0 < ρ) : ContinuousOn (wE g) (ext3 ρ) := fun x hx => by
  have hs0 : 0 < sq3 x := (by positivity : (0 : ℝ) < ρ ^ 2).trans hx
  exact (continuousAt_const.div (Real.continuous_sqrt.comp continuous_sq3).continuousAt
    (Real.sqrt_pos.2 hs0).ne').continuousWithinAt

theorem continuousOn_QE {g ρ : ℝ} (hρ : 0 < ρ) : ContinuousOn (QE g ρ) (ext3 ρ) := fun x hx => by
  have hs : ρ ^ 2 < sq3 x := hx
  have hs0 : 0 < sq3 x := (by positivity : (0 : ℝ) < ρ ^ 2).trans hs
  have hl : 0 < Real.log (sq3 x / ρ ^ 2) := log_pos_ext hρ hs
  have hr0 : 0 < Real.sqrt (sq3 x) := Real.sqrt_pos.2 hs0
  have hq : sq3 x / ρ ^ 2 ≠ 0 := by positivity
  have hne : Real.log (sq3 x / ρ ^ 2) ^ 2 * (sq3 x * Real.sqrt (sq3 x)) ≠ 0 := by positivity
  exact (continuousAt_const.div ((((continuous_sq3.div_const _).continuousAt.log hq).pow 2).mul
    ((continuous_sq3.mul (Real.continuous_sqrt.comp continuous_sq3)).continuousAt)) hne).continuousWithinAt

/-- X-c: THE EXTERIOR LOGARITHMIC HARDY INEQUALITY FOR THE GALAXY MEDIUM -/
theorem galaxy_exterior {a0 k R0 ρ : ℝ} (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (hρ : 0 < ρ)
    {ψ : (Fin 3 → ℝ) → ℝ} (hψ : IsTestU (ext3 ρ) ψ) :
    ∫ x, gE a0 k R0 ρ / (4 * Real.sqrt (sq3 x) ^ 3 * Real.log (Real.sqrt (sq3 x) / ρ) ^ 2) * ψ x ^ 2 ≤
      ∫ x, ∑ i, ∑ j, galG a0 k R0 i j x * pdi ψ i x * pdi ψ j x := by
  set g := gE a0 k R0 ρ
  have hg : 0 < g := gE_pos ha hk hR0
  have H := hardy_field_medium (subset_refl _) (isOpen_ext3 ρ) hψ (F := FE g ρ) (contDiffOn_FE hρ)
    (w := wE g) (Q := QE g ρ) (continuousOn_wE hρ) (continuousOn_QE hρ)
    (fun x _ => div_nonneg hg.le (Real.sqrt_nonneg _))
    (fun x _ => div_nonneg hg.le (mul_nonneg (sq_nonneg _) (mul_nonneg (sq3_nonneg x) (Real.sqrt_nonneg _))))
    (fun x hx => (FE_sq hρ hx).le) (G := galG a0 k R0) (continuous_galG ha hR0)
    (fun x hx v => (mul_le_mul_of_nonneg_right (wGal_ext ha hk hR0 hρ hx)
      (Finset.sum_nonneg fun _ _ => sq_nonneg _)).trans (galG_lower ha hk.le hR0 x v))
  refine le_of_eq_of_le (integral_congr_ae (Eventually.of_forall fun x => ?_)) H
  by_cases hx : x ∈ ext3 ρ
  · have hs : ρ ^ 2 < sq3 x := hx
    have hs0 : 0 < sq3 x := (by positivity : (0 : ℝ) < ρ ^ 2).trans hs
    have hr0 : 0 < Real.sqrt (sq3 x) := Real.sqrt_pos.2 hs0
    have hr2 : Real.sqrt (sq3 x) ^ 2 = sq3 x := Real.sq_sqrt hs0.le
    have hl : 0 < Real.log (sq3 x / ρ ^ 2) := log_pos_ext hρ hs
    have hL : Real.log (sq3 x / ρ ^ 2) = 2 * Real.log (Real.sqrt (sq3 x) / ρ) := by
      have := Real.log_pow (Real.sqrt (sq3 x) / ρ) 2
      rw [div_pow, hr2] at this
      rw [this]; norm_num
    simp only
    rw [divV_FE hρ hx, QE]
    have hL' : Real.log (Real.sqrt (sq3 x) / ρ) = Real.log (sq3 x / ρ ^ 2) / 2 := by rw [hL]; ring
    rw [hL']
    generalize Real.log (sq3 x / ρ ^ 2) = ℓ at hl ⊢
    generalize Real.sqrt (sq3 x) = r at hr0 hr2 ⊢
    rw [← hr2]
    field_simp
    ring
  · have h0 : ψ x = 0 := image_eq_zero_of_notMem_tsupport fun h => hx (hψ.2.2 h)
    simp [h0]

/-! ## X-w: a non-zero member of the class -/

/-- a radial bump in 2 rho^2 < s < 3 rho^2 -/
noncomputable def psiX (ρ : ℝ) (x : Fin 3 → ℝ) : ℝ := phiW (sq3 x / ρ ^ 2 - 2)

theorem psiX_test {ρ : ℝ} (hρ : 0 < ρ) : IsTestU (ext3 ρ) (psiX ρ) := by
  have hρ2 : 0 < ρ ^ 2 := by positivity
  set S : Set (Fin 3 → ℝ) := {x | 2 * ρ ^ 2 ≤ sq3 x} ∩ {x | sq3 x ≤ 3 * ρ ^ 2}
  have hSc : IsClosed S :=
    (isClosed_le continuous_const continuous_sq3).inter (isClosed_le continuous_sq3 continuous_const)
  have hsupp : Function.support (psiX ρ) ⊆ S := Function.support_subset_iff'.2 fun x hx => by
    simp only [S, Set.mem_inter_iff, Set.mem_ofPred_eq, not_and_or, not_le] at hx
    unfold psiX
    rcases hx with h | h
    · apply phiW_zero_of_nonpos
      have : sq3 x / ρ ^ 2 < 2 := by rw [div_lt_iff₀ hρ2]; linarith
      linarith
    · apply phiW_zero_of_one_le
      have : 3 < sq3 x / ρ ^ 2 := by rw [lt_div_iff₀ hρ2]; linarith
      linarith
  have hts : tsupport (psiX ρ) ⊆ S := closure_minimal hsupp hSc
  refine ⟨(contDiff_phiW (n := 1)).comp ((contDiff_sq3.div_const _).sub contDiff_const), ?_, ?_⟩
  · exact IsCompact.of_isClosed_subset (isCompact_sq3_le (3 * ρ ^ 2)) (isClosed_tsupport _)
      (hts.trans fun x hx => hx.2)
  · exact hts.trans fun x hx => by
      show ρ ^ 2 < sq3 x
      have := hx.1
      simp only [Set.mem_ofPred_eq] at this
      linarith

theorem psiX_ne_zero {ρ : ℝ} (hρ : 0 < ρ) : psiX ρ ≠ 0 := by
  intro h
  have := congrFun h (fun i => if i = 0 then ρ * Real.sqrt (5 / 2) else 0)
  have hs : sq3 (fun i : Fin 3 => if i = 0 then ρ * Real.sqrt (5 / 2) else 0) = ρ ^ 2 * (5 / 2) := by
    rw [sq3_eq_sum]
    simp only [Fin.isValue, ite_true, show (1 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 0 by decide, ite_false]
    rw [mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5 / 2)]; ring
  simp only [psiX, Pi.zero_apply] at this
  rw [hs, show ρ ^ 2 * (5 / 2) / ρ ^ 2 - 2 = 1 / 2 by field_simp; ring] at this
  exact phiW_half_pos.ne' this

end ELV1.D3
