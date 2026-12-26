import LES1_Statement
import LCC1_Tools
/-! LES1: smooth moves, where the charge brought can be written down (L6). -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LES1
open LCC1 LCC1.Par

lemma part_test {Q : Space → Space} (h : Test Q) (i : Fin 3) : Test (fun x => Q x i) :=
  ⟨(EuclideanSpace.proj i : Space →L[ℝ] ℝ).contDiff.comp h.1, h.2.comp_left (g := fun v : Space => v i) rfl⟩

lemma part_line {Q : Space → Space} (h : Test Q) (i : Fin 3) (x : Space) : lineDeriv ℝ (fun x => Q x i) x (EuclideanSpace.single i 1) = fderiv ℝ Q x (EuclideanSpace.single i 1) i := by
  have d := (h.diff x).hasFDerivAt
  have : HasFDerivAt (fun x => Q x i) ((EuclideanSpace.proj i : Space →L[ℝ] ℝ).comp (fderiv ℝ Q x)) x := (EuclideanSpace.proj i : Space →L[ℝ] ℝ).hasFDerivAt.comp x d
  rw [this.hasLineDerivAt _ |>.lineDeriv]; rfl

lemma test_lip {f : Space → ℝ} (h : Test f) : ∃ K, LipschitzWith K f := h.1.lipschitzWith_of_hasCompactSupport h.2 (by simp)

lemma brought_cont {Q : Space → Space} (h : Test Q) (i : Fin 3) : Continuous fun x => fderiv ℝ Q x (EuclideanSpace.single i 1) i :=
  (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous.comp ((h.1.continuous_fderiv (by simp)).clm_apply continuous_const)

lemma brought_supp {Q : Space → Space} (h : Test Q) (i : Fin 3) : HasCompactSupport fun x => fderiv ℝ Q x (EuclideanSpace.single i 1) i :=
  (h.2.fderiv ℝ).comp_left (g := fun L : Space →L[ℝ] Space => L (EuclideanSpace.single i 1) i) rfl

/-- charge brought times a potential is the move along the potential's slope -/
lemma parts {Q : Space → Space} (h : Test Q) {U : Space → ℝ} {K : NNReal} (hU : LipschitzWith K U) :
    ∫ x, ⟪Q x, gradient U x⟫ = ∫ x, brought Q x * U x := by
  have a : ∀ᵐ x, ⟪Q x, gradient U x⟫ = ∑ i : Fin 3, lineDeriv ℝ U x (EuclideanSpace.single i 1) * Q x i := by
    filter_upwards [hU.ae_differentiableAt] with x hx
    rw [real_inner_comm]
    have : ⟪gradient U x, Q x⟫ = fderiv ℝ U x (Q x) := InnerProductSpace.toDual_symm_apply
    rw [this]
    conv_lhs => rw [← (EuclideanSpace.basisFun (Fin 3) ℝ).sum_repr (Q x)]
    rw [map_sum]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [map_smul, smul_eq_mul, mul_comm, hx.lineDeriv_eq_fderiv]; simp
  have il : ∀ i : Fin 3, Integrable fun x => lineDeriv ℝ U x (EuclideanSpace.single i 1) * Q x i := fun i => by
    have t := part_test h i
    refine ((t.1.continuous.integrable_of_hasCompactSupport t.2).bdd_mul (c := K * ‖(EuclideanSpace.single i 1 : Space)‖) (measurable_lineDeriv hU.continuous).aestronglyMeasurable (ae_of_all _ fun x => ?_))
    exact norm_lineDeriv_le_of_lipschitz ℝ hU
  have ir : ∀ i : Fin 3, Integrable fun x => fderiv ℝ Q x (EuclideanSpace.single i 1) i * U x := fun i =>
    ((brought_cont h i).mul hU.continuous).integrable_of_hasCompactSupport (brought_supp h i).mul_right
  rw [integral_congr_ae a, integral_finsetSum _ fun i _ => il i]
  have e : ∀ i : Fin 3, ∫ x, lineDeriv ℝ U x (EuclideanSpace.single i 1) * Q x i = -∫ x, fderiv ℝ Q x (EuclideanSpace.single i 1) i * U x := fun i => by
    have t := part_test h i
    obtain ⟨D, hD⟩ := test_lip t
    rw [hU.integral_lineDeriv_mul_eq hD t.2, ← integral_neg]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    simp only [lineDeriv_neg, part_line h, neg_mul]
  rw [Finset.sum_congr rfl fun i _ => e i, Finset.sum_neg_distrib, ← integral_finsetSum _ fun i _ => ir i, ← integral_neg]
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  simp only [brought, neg_mul, Finset.sum_mul]

/-- a move makes no charge -/
lemma none_made {Q : Space → Space} (h : Test Q) : ∫ x, brought Q x = 0 := by
  have := parts h (LipschitzWith.const (1 : ℝ))
  have g : ∀ x : Space, gradient (fun _ : Space => (1 : ℝ)) x = 0 := fun x => gradient_const x (1:ℝ)
  simp only [g, inner_zero_right, integral_zero, mul_one] at this; exact this.symm

lemma brought_int {Q : Space → Space} (h : Test Q) {U : Space → ℝ} (hU : Continuous U) : Integrable fun x => brought Q x * U x := by
  have : (fun x => brought Q x * U x) = fun x => ∑ i : Fin 3, -(fderiv ℝ Q x (EuclideanSpace.single i 1) i * U x) := by
    funext x; simp only [brought, neg_mul, Finset.sum_mul, Finset.sum_neg_distrib]
  rw [this]; exact integrable_finsetSum _ fun i _ => (((brought_cont h i).mul hU).integrable_of_hasCompactSupport (brought_supp h i).mul_right).neg

theorem l6 : L6 := by
  rintro c phi chi P Q ⟨K, hK⟩ ⟨K', hK'⟩ hQ
  exact ⟨by rw [gain, parts hQ hK, parts hQ hK'], none_made hQ⟩

end LES1
