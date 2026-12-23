import Minimum
import Gradients
import WeakTest
import LocalL2

/-! The spatial Form B problem on Euclidean three-space with Lebesgue volume.
The background p may have infinite energy. H is the vector source correction.
The conclusion is a weak equation for a field in the closure of gradients. -/
noncomputable section
open MeasureTheory Filter Topology
open scoped ContDiff
namespace Astra63.Gap
variable {K : SOB1.Coef} {p H q z : Space → Space}

theorem compact_source (hh : Continuous H) (hc : HasCompactSupport H) :
    Source volume H := by
  refine ⟨hh.aestronglyMeasurable,hh.norm.integrable_of_hasCompactSupport ?_,
    (hh.norm.pow 2).integrable_of_hasCompactSupport ?_⟩
  · exact hc.comp_left (norm_zero (E := Space))
  · have hs : HasCompactSupport (fun x => ‖H x‖) := hc.comp_left (norm_zero (E := Space))
    simp only [pow_two]
    exact hs.mul_left

lemma test_product (hp : Continuous p) (hz : z ∈ gradients) :
    Integrable (fun x => ‖p x‖ * ‖z x‖) volume := by
  obtain ⟨h,c⟩ := grad_reg z hz
  apply (hp.norm.mul h.norm).integrable_of_hasCompactSupport
  have hs : HasCompactSupport (fun x => ‖z x‖) := c.comp_left (norm_zero (E := Space))
  exact hs.mul_left

lemma test_meas (z : Space → Space) (hz : z ∈ gradients) :
    AEStronglyMeasurable z volume := (grad_reg z hz).1.aestronglyMeasurable

/-- The flux tested here is integrable. The integral cannot be zero
merely because Lean defaults to zero for a nonintegrable integrand. -/
theorem Minimizer.weak (hm : Minimizer K volume gradients p H q)
    (hp : Continuous p) (hh : Source volume H) (hz : z ∈ gradients) :
    Integrable (fun x => inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (z x)) volume ∧
    (∫ x, inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (z x)) = 0 := by
  have hq := hm.1.meas
  have he := hm.1.finite
  have hzm := test_meas z hz
  have hs := compact_source (grad_reg z hz).1 (grad_reg z hz).2
  have hpz := test_product hp hz
  have hqz : Integrable (fun x => ‖q x‖ * ‖z x‖) volume := by
    simp_rw [mul_comm ‖q _‖]
    exact norm_product K hs hq he
  have hhz : Integrable (fun x => ‖H x‖ * ‖z x‖) volume := by
    apply (hh.second.add hs.second).mono' (hh.measurable.norm.mul hzm.norm)
    refine Eventually.of_forall fun x => ?_
    change ‖‖H x‖ * ‖z x‖‖ ≤ ‖H x‖^2 + ‖z x‖^2
    rw [Real.norm_of_nonneg (by positivity)]
    nlinarith [sq_nonneg (‖H x‖ - ‖z x‖)]
  constructor
  · let d := 2 * K.c / K.a0 ^ 2
    have hd : 0 ≤ d := by unfold d; positivity [K.c_pos,K.a0_pos]
    have hpm := hp.aestronglyMeasurable (μ := volume)
    have hD := K.Df_continuous (E := Space)
    have hm' := (((hD.comp_aestronglyMeasurable (hpm.add hq)).sub
      (hD.comp_aestronglyMeasurable hpm)).sub hh.measurable)
    apply ((((hpz.add hqz).add hpz).const_mul d).add hhz).mono' (hm'.inner hzm)
    refine Eventually.of_forall fun x => ?_
    have h : ‖K.Df (p x + q x) - K.Df (p x) - H x‖ ≤
        d * (‖p x‖ + ‖q x‖) + d * ‖p x‖ + ‖H x‖ :=
      (norm_sub_le _ _).trans (add_le_add_left
        ((norm_sub_le _ _).trans (add_le_add
          ((K.Df_bound _).trans (mul_le_mul_of_nonneg_left (norm_add_le _ _) hd))
          (K.Df_bound _))) _)
    refine (norm_inner_le_norm _ _).trans ((mul_le_mul_of_nonneg_right h (norm_nonneg _)).trans ?_)
    change _ ≤ d * (‖p x‖ * ‖z x‖ + ‖q x‖ * ‖z x‖ + ‖p x‖ * ‖z x‖) + ‖H x‖ * ‖z x‖
    exact le_of_eq (by ring)
  · apply weak_test K hp.aestronglyMeasurable hq hh.measurable hzm he
      (pairing_int K hh hq he) hpz hqz hhz hs.second
    intro t hi _
    exact hm.2 _ ⟨hq.add (hzm.const_smul t),hm.1.approx.add_test hz t,hi⟩

/-- A unique minimizing correction (up to equality almost everywhere),
locally square integrable and satisfying every compact weak test. -/
theorem whole_space (K : SOB1.Coef) (hp : Continuous p) (hh : Source volume H) :
    ∃ q, Minimizer K volume gradients p H q ∧
      (∀ r, Minimizer K volume gradients p H r → q =ᵐ[volume] r) ∧
      (∀ S, volume S < ⊤ → IntegrableOn (fun x => ‖q x‖^2) S volume) ∧
      ∀ φ : Space → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
        Integrable (fun x => inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x)) volume ∧
        (∫ x, inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x)) = 0 := by
  obtain ⟨q,hq⟩ := exists_minimizer K hp.aestronglyMeasurable hh test_meas
  exact ⟨q,hq,fun _ hr => hq.unique hr hp.aestronglyMeasurable hh test_meas,
    fun _ hs => local_L2 K hs hq.1.meas hq.1.finite,fun _ hf hc => hq.weak hp hh (of_test hf hc)⟩

#print axioms compact_source
#print axioms Minimizer.weak
#print axioms whole_space
end Astra63.Gap
