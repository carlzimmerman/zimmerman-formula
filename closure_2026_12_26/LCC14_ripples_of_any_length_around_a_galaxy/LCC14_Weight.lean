import LCC14_Flat
import LCC14_Statement
/-! S2: how a function weighs near a place against its slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1

lemma grad_norm (F : Space → ℝ) (x : Space) : ‖gradient F x‖ = ‖fderiv ℝ F x‖ := by unfold gradient; exact (InnerProductSpace.toDual ℝ Space).symm.norm_map _
lemma grad_ip (F : Space → ℝ) (x v : Space) : ⟪gradient F x, v⟫ = fderiv ℝ F x v := by unfold gradient; exact InnerProductSpace.toDual_symm_apply
lemma grad_meas (F : Space → ℝ) : Measurable fun x => gradient F x := by
  unfold gradient; exact (InnerProductSpace.toDual ℝ Space).symm.continuous.measurable.comp (measurable_fderiv ℝ F)
/-- slopes squared of a function that changes no faster than distance and is zero far away have a sum -/
lemma grad_sq_int {F : Space → ℝ} {q : ℝ≥0} (h : LipschitzWith q F) (hc : HasCompactSupport F) : Integrable fun x => ‖gradient F x‖ ^ 2 := by
  have cs : HasCompactSupport fun x => ‖gradient F x‖ ^ 2 := by
    refine HasCompactSupport.intro hc.isCompact fun x hx => ?_
    have : F =ᶠ[𝓝 x] fun _ => 0 := notMem_tsupport_iff_eventuallyEq.1 hx
    rw [grad_norm, this.fderiv_eq]; simp
  have i : IntegrableOn (fun x => ‖gradient F x‖ ^ 2) (tsupport fun x => ‖gradient F x‖ ^ 2) := IntegrableOn.of_bound (cs.isCompact.measure_lt_top (μ := volume)) ((grad_meas F).norm.pow_const 2).aestronglyMeasurable (q ^ 2)
    (Eventually.of_forall fun x => by rw [Real.norm_of_nonneg (by positivity), grad_norm]; exact pow_le_pow_left₀ (norm_nonneg _) (norm_fderiv_le_of_lipschitz ℝ h) 2)
  exact (integrableOn_iff_integrable_of_support_subset (subset_tsupport _)).1 i

section
variable (x0 : Space) {q : ℝ} (hq : 0 < q)
include hq
lemma soft_pos (x : Space) : 0 < q ^ 2 + ‖x - x0‖ ^ 2 := by positivity
lemma soft_sq (x : Space) : ((√(q ^ 2 + ‖x - x0‖ ^ 2))⁻¹) ^ 2 = (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹ := by rw [inv_pow, Real.sq_sqrt (soft_pos x0 hq x).le]
lemma arrow_d (i : Fin 3) (x : Space) : HasFDerivAt (fun x : Space => (x i - x0 i) * (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹)
    ((x i - x0 i) • (-((q ^ 2 + ‖x - x0‖ ^ 2) ^ 2)⁻¹ • ((2 : ℝ) • innerSL ℝ (x - x0))) + (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹ • (EuclideanSpace.proj i : Space →L[ℝ] ℝ)) x := by
  have a : HasFDerivAt (fun x : Space => x i - x0 i) (EuclideanSpace.proj i : Space →L[ℝ] ℝ) x := ((EuclideanSpace.proj i : Space →L[ℝ] ℝ).hasFDerivAt (x := x)).sub_const (x0 i)
  have b : HasFDerivAt (fun x : Space => q ^ 2 + ‖x - x0‖ ^ 2) ((2 : ℝ) • innerSL ℝ (x - x0)) x := by
    have h := ((hasFDerivAt_id (𝕜 := ℝ) x).sub_const x0).norm_sq.const_add (q ^ 2)
    refine (HasFDerivAt.congr_fderiv h ?_)
    ext v; simp
  have c : HasFDerivAt (fun x : Space => (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹) (-((q ^ 2 + ‖x - x0‖ ^ 2) ^ 2)⁻¹ • ((2 : ℝ) • innerSL ℝ (x - x0))) x := (hasDerivAt_inv (soft_pos x0 hq x).ne').comp_hasFDerivAt x b
  exact a.mul c
/-- the weight w^2 and the arrow (x - x0) w^2, which spreads by w^2 or more -/
lemma arrow_spread (x : Space) : (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹ ≤ ∑ i : Fin 3, fderiv ℝ (fun x : Space => (x i - x0 i) * (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹) x (EuclideanSpace.single i 1) := by
  have p := soft_pos x0 hq x
  have s : ‖x - x0‖ ^ 2 = ∑ i : Fin 3, (x i - x0 i) ^ 2 := by rw [EuclideanSpace.norm_sq_eq]; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs]; rfl
  have e : ∀ i : Fin 3, fderiv ℝ (fun x : Space => (x i - x0 i) * (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹) x (EuclideanSpace.single i 1) = (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹ - 2 * ((q ^ 2 + ‖x - x0‖ ^ 2) ^ 2)⁻¹ * (x i - x0 i) ^ 2 := fun i => by
    rw [(arrow_d x0 hq i x).fderiv]
    simp [EuclideanSpace.inner_single_right]; ring
  rw [Finset.sum_congr rfl fun i _ => e i, Finset.sum_sub_distrib, ← Finset.mul_sum, ← s]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  have : 2 * ((q ^ 2 + ‖x - x0‖ ^ 2) ^ 2)⁻¹ * ‖x - x0‖ ^ 2 ≤ 2 * (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹ := by
    rw [mul_assoc]; refine mul_le_mul_of_nonneg_left ?_ zero_le_two
    rw [inv_mul_le_iff₀ (by positivity), sq (q ^ 2 + ‖x - x0‖ ^ 2), mul_assoc, mul_inv_cancel₀ p.ne', mul_one]; linarith [sq_nonneg q]
  push_cast; linarith

theorem s2a : Holds fun x => (√(q ^ 2 + ‖x - x0‖ ^ 2))⁻¹ := by
  refine ⟨?_, fun x => inv_pos.2 (Real.sqrt_pos.2 (soft_pos x0 hq x)), fun F ⟨K, hF⟩ hc => ?_⟩
  · exact Continuous.inv₀ (by fun_prop) fun x => (Real.sqrt_pos.2 (soft_pos x0 hq x)).ne'
  set W : Space → ℝ := fun x => (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹ with hW
  have cW : Continuous W := Continuous.inv₀ (by fun_prop) fun x => (soft_pos x0 hq x).ne'
  have e1 : (fun x => ((√(q ^ 2 + ‖x - x0‖ ^ 2))⁻¹ * F x) ^ 2) = fun x => W x * F x ^ 2 := by funext x; rw [mul_pow, soft_sq x0 hq]
  rw [e1]
  have cF := hF.continuous
  have iF : Integrable fun x => W x * F x ^ 2 := (cW.mul (cF.pow 2)).integrable_of_hasCompactSupport (by simp only [sq]; exact (hc.mul_right (f' := F)).mul_left)
  have iG := grad_sq_int hF hc
  -- the arrow times F^2
  have cd : ∀ i : Fin 3, ContDiff ℝ 1 fun x : Space => (x i - x0 i) * W x := fun i => by
    refine ContDiff.mul (by fun_prop) (ContDiff.inv ?_ fun x => (soft_pos x0 hq x).ne')
    exact contDiff_const.add ((contDiff_id.sub contDiff_const).norm_sq ℝ)
  have ll : ∀ i : Fin 3, LocallyLipschitz fun x => (x i - x0 i) * W x * F x ^ 2 := fun i => by
    have a := (cd i).locallyLipschitz
    have b : LocallyLipschitz fun x => F x ^ 2 := (contDiff_id.pow 2 : ContDiff ℝ 1 fun y : ℝ => y ^ 2).locallyLipschitz.comp hF.locallyLipschitz
    exact (contDiff_mul (𝕜 := ℝ) (𝔸 := ℝ) (n := 1)).locallyLipschitz.comp (a.prodMk b)
  have cs : ∀ i : Fin 3, HasCompactSupport fun x => (x i - x0 i) * W x * F x ^ 2 := fun i => by simp only [sq]; exact (hc.mul_right (f' := F)).mul_left
  have z := fun i : Fin 3 => flat volume (ll i) (cs i) (EuclideanSpace.single i 1)
  have ii : ∀ i : Fin 3, Integrable fun x => fderiv ℝ (fun x => (x i - x0 i) * W x * F x ^ 2) x (EuclideanSpace.single i 1) := fun i => by
    obtain ⟨k, hk⟩ := lips (ll i) (cs i)
    have c := (cs i).fderiv_apply (𝕜 := ℝ) (EuclideanSpace.single i 1)
    exact (integrableOn_iff_integrable_of_support_subset (subset_tsupport _)).1 (IntegrableOn.of_bound (c.isCompact.measure_lt_top (μ := volume)) (measurable_fderiv_apply_const ℝ _ _).aestronglyMeasurable (k * ‖(EuclideanSpace.single i 1 : Space)‖)
      (Eventually.of_forall fun x => ((fderiv ℝ _ x).le_opNorm _).trans (mul_le_mul_of_nonneg_right (norm_fderiv_le_of_lipschitz ℝ hk) (norm_nonneg _))))
  have s0 : ∫ x, ∑ i : Fin 3, fderiv ℝ (fun x => (x i - x0 i) * W x * F x ^ 2) x (EuclideanSpace.single i 1) = 0 := by
    rw [integral_finsetSum _ fun i _ => ii i]; exact Finset.sum_eq_zero fun i _ => z i
  have le : ∫ x, (W x * F x ^ 2 - 2 * ‖gradient F x‖ ^ 2 - 1 / 2 * (W x * F x ^ 2)) ≤ ∫ x, ∑ i : Fin 3, fderiv ℝ (fun x => (x i - x0 i) * W x * F x ^ 2) x (EuclideanSpace.single i 1) := by
    refine integral_mono_ae ((iF.sub (iG.const_mul 2)).sub (iF.const_mul _)) (integrable_finsetSum _ fun i _ => ii i) ?_
    filter_upwards [hF.ae_differentiableAt (μ := volume)] with x hx
    have p := soft_pos x0 hq x
    have w0 : 0 < W x := inv_pos.2 p
    have d : ∀ i : Fin 3, fderiv ℝ (fun x => (x i - x0 i) * W x * F x ^ 2) x (EuclideanSpace.single i 1) = fderiv ℝ (fun x : Space => (x i - x0 i) * (q ^ 2 + ‖x - x0‖ ^ 2)⁻¹) x (EuclideanSpace.single i 1) * F x ^ 2 + 2 * F x * W x * ((x i - x0 i) * gradient F x i) := fun i => by
      have a := (arrow_d x0 hq i x).differentiableAt.hasFDerivAt.mul (hx.hasFDerivAt.pow 2)
      have g : gradient F x i = fderiv ℝ F x (EuclideanSpace.single i 1) := by rw [← grad_ip, EuclideanSpace.inner_single_right]; simp
      have a' : HasFDerivAt (fun x => (x i - x0 i) * W x * F x ^ 2) _ x := a
      rw [a'.fderiv, g]; simp [hW]; ring
    simp only [d]
    rw [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum]
    have s := arrow_spread x0 hq x
    have g : ∑ i : Fin 3, (x i - x0 i) * gradient F x i = ⟪gradient F x, x - x0⟫ := by rw [PiLp.inner_apply]; exact Finset.sum_congr rfl fun i _ => by simp
    rw [g]
    have c := abs_real_inner_le_norm (gradient F x) (x - x0)
    have n1 : W x * ‖x - x0‖ ^ 2 ≤ 1 := by rw [hW]; simp only; rw [inv_mul_le_one₀ p]; linarith [sq_nonneg q]
    have y : |2 * F x * W x * ⟪gradient F x, x - x0⟫| ≤ 1 / 2 * (W x * F x ^ 2) + 2 * ‖gradient F x‖ ^ 2 := by
      rw [abs_mul, abs_mul, abs_mul, abs_of_pos w0, abs_two]
      have h1 : 2 * |F x| * W x * |⟪gradient F x, x - x0⟫| ≤ 2 * |F x| * W x * (‖gradient F x‖ * ‖x - x0‖) := by gcongr
      have h2 := mul_nonneg w0.le (sq_nonneg (|F x| / 1 - 2 * ‖gradient F x‖ * ‖x - x0‖))
      have h3 := mul_le_mul_of_nonneg_left n1 (sq_nonneg ‖gradient F x‖)
      have h4 : |F x| ^ 2 = F x ^ 2 := sq_abs _
      nlinarith
    have m := mul_le_mul_of_nonneg_right s (sq_nonneg (F x))
    have := (abs_le.1 y).1
    change W x * F x ^ 2 ≤ _ at m
    linarith
  have j1 : ∫ x, (W x * F x ^ 2 - 2 * ‖gradient F x‖ ^ 2) = (∫ x, W x * F x ^ 2) - 2 * ∫ x, ‖gradient F x‖ ^ 2 := by rw [← integral_const_mul]; exact integral_sub iF (iG.const_mul 2)
  have j2 : ∫ x, (W x * F x ^ 2 - 2 * ‖gradient F x‖ ^ 2 - 1 / 2 * (W x * F x ^ 2)) = (∫ x, (W x * F x ^ 2 - 2 * ‖gradient F x‖ ^ 2)) - 1 / 2 * ∫ x, W x * F x ^ 2 := by rw [← integral_const_mul]; exact integral_sub (iF.sub (iG.const_mul 2)) (iF.const_mul _)
  rw [s0, j2, j1] at le
  linarith
end

theorem s2 : S2 := ⟨fun x0 q hq => s2a x0 hq, fun w w' t ⟨c, p, h⟩ ⟨c', p', h'⟩ t0 t1 => by
  have r : ∀ x, 0 ≤ t * w x ^ 2 + (1 - t) * w' x ^ 2 := fun x => add_nonneg (mul_nonneg t0 (sq_nonneg _)) (mul_nonneg (by linarith) (sq_nonneg _))
  refine ⟨by fun_prop, fun x => Real.sqrt_pos.2 ?_, fun F hF hc => ?_⟩
  · rcases t0.eq_or_lt with rfl | t2
    · have := p' x; simp; positivity
    · have := p x; have : 0 < t * w x ^ 2 := by positivity
      linarith [mul_nonneg (by linarith : 0 ≤ 1 - t) (sq_nonneg (w' x))]
  · have cF := hF.choose_spec.continuous
    have i : ∀ {u : Space → ℝ}, Continuous u → Integrable fun x => (u x * F x) ^ 2 := fun hu => ((hu.mul cF).pow 2).integrable_of_hasCompactSupport (by simp only [sq]; exact (hc.mul_left).mul_left)
    have e : (fun x => (√(t * w x ^ 2 + (1 - t) * w' x ^ 2) * F x) ^ 2) = fun x => t * (w x * F x) ^ 2 + (1 - t) * (w' x * F x) ^ 2 := by
      funext x; rw [mul_pow, Real.sq_sqrt (r x)]; ring
    rw [e, integral_add ((i c).const_mul t) ((i c').const_mul _), integral_const_mul, integral_const_mul]
    have a := mul_le_mul_of_nonneg_left (h F hF hc) t0
    have b := mul_le_mul_of_nonneg_left (h' F hF hc) (by linarith : 0 ≤ 1 - t)
    linarith⟩
end LCC14
