import ELV1.Domain3

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3
open DRV1

variable {n : ℕ}

theorem ibpU_mutant {U V : Set (Fin (n + 1) → ℝ)} (hUV : U ⊆ V) (hV : IsOpen V)
    {η : (Fin (n + 1) → ℝ) → ℝ} (hη : ContDiff ℝ 1 η ∧ HasCompactSupport η) {J : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ}
    (hJ : ∀ i, ContDiffOn ℝ 1 (J i) V) :
    ∫ x in U, ∑ i, J i x * pdi η i x = - ∫ x in U, η x * divV J x := by
  set K := tsupport η with hKdef
  have hK : IsCompact K := hη.2.1
  have hKV : K ⊆ V := hη.2.2.trans hUV
  have hηc := hη.1.continuous
  have hgη := continuous_pdi hη.1
  have hηd := hη.1.differentiable one_ne_zero
  have hJc : ∀ i, ContinuousOn (J i) K := fun i => (hJ i).continuousOn.mono hKV
  have hDJ : ∀ i, ContinuousOn (fun x => fderiv ℝ (J i) x (Pi.single i 1)) K := fun i =>
    (((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const).mono hKV
  have hJd : ∀ i, ∀ x ∈ K, DifferentiableAt ℝ (J i) x := fun i x hx =>
    ((hJ i).differentiableOn one_ne_zero x (hKV hx)).differentiableAt (hV.mem_nhds (hKV hx))
  have iA : ∀ i, Integrable (fun x => J i x * pdi η i x) :=
    fun i => integrable_of_zero_off hK ((hJc i).mul (hgη i).continuousOn)
      (fun x hx => by rw [pdi_zero_off hx, mul_zero])
  have iB : ∀ i, Integrable (fun x => fderiv ℝ (J i) x (Pi.single i 1) * η x) :=
    fun i => integrable_of_zero_off hK ((hDJ i).mul hηc.continuousOn)
      (fun x hx => by rw [testU_zero_off hx, mul_zero])
  have iC : ∀ i, Integrable (fun x => J i x * η x) :=
    fun i => integrable_of_zero_off hK ((hJc i).mul hηc.continuousOn)
      (fun x hx => by rw [testU_zero_off hx, mul_zero])
  have hibp : ∀ i, ∫ x, J i x * fderiv ℝ η x (Pi.single i 1) =
      - ∫ x, fderiv ℝ (J i) x (Pi.single i 1) * η x := fun i =>
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (iB i) (iA i) (iC i)
      (fun x hx => hJd i x hx) (fun x _ => hηd x)
  have hL : (∫ x in U, ∑ i, J i x * pdi η i x) = ∫ x, ∑ i, J i x * pdi η i x := by
    refine setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => ?_)
    have hxK : x ∉ K := fun h => hx (hη.2.2 h)
    exact Finset.sum_eq_zero fun i _ => by rw [pdi_zero_off hxK, mul_zero]
  have hR : (∫ x in U, η x * divV J x) = ∫ x, η x * divV J x := by
    refine setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => ?_)
    rw [testU_zero_off (fun h => hx (hη.2.2 h)), zero_mul]
  rw [hL, hR, integral_finsetSum _ (fun i _ => iA i)]
  have hdv : (fun x => η x * divV J x) = fun x => ∑ i, fderiv ℝ (J i) x (Pi.single i 1) * η x := by
    funext x; unfold divV; rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  rw [hdv, integral_finsetSum _ (fun i _ => iB i), ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => hibp i

end ELV1.D3
