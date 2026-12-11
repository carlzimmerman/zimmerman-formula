import ELV1.Integrate5
import ELV1.IdentityG5
import ELV1.NoGo5

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}

theorem hardy_field_control {U V : Set (Fin 3 → ℝ)} (hUV : U ⊆ V) (hV : IsOpen V) {ψ : (Fin 3 → ℝ) → ℝ}
    (hψ : IsTestU U ψ) {F : Fin 3 → (Fin 3 → ℝ) → ℝ} (hF : ∀ i, ContDiffOn ℝ 1 (F i) V)
    {w Q : (Fin 3 → ℝ) → ℝ} (hw : ContinuousOn w V) (hQ : ContinuousOn Q V)
    (hw0 : ∀ x ∈ V, 0 ≤ w x) (hQ0 : ∀ x ∈ V, 0 ≤ Q x)
    (hFQ : ∀ x ∈ V, ∑ i, F i x ^ 2 ≤ Q x * w x) :
    ∫ x, (divV F x - Q x) * ψ x ^ 2 ≤ ∫ x, w x * gsq ψ x := by
  set K := tsupport ψ with hKdef
  have hK : IsCompact K := hψ.2.1
  have hKV : K ⊆ V := hψ.2.2.trans hUV
  have hψc := hψ.1.continuous
  have hψd := hψ.1.differentiable one_ne_zero
  have hgp := continuous_pdi hψ.1
  have hz : ∀ x, x ∉ K → ψ x = 0 := fun x hx => testU_zero_off hx
  have hη := isTestU_sq hψ
  have hibp := ibpU hUV hV hη hF
  have hpη : ∀ i x, pdi (fun x => ψ x ^ 2) i x = 2 * ψ x * pdi ψ i x := fun i x => pdi_pow2 (hψd x) i
  have hL : (∫ x in U, ∑ i, F i x * pdi (fun x => ψ x ^ 2) i x) = ∫ x, 2 * ψ x * ∑ i, F i x * pdi ψ i x := by
    refine (setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => ?_)).trans ?_
    · have hxK : x ∉ K := fun h => hx (hψ.2.2 h)
      simp [hpη, hz x hxK]
    · congr 1; funext x; simp only [hpη, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have hR : (∫ x in U, ψ x ^ 2 * divV F x) = ∫ x, ψ x ^ 2 * divV F x :=
    setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => by
      rw [hz x (fun h => hx (hψ.2.2 h))]; ring)
  have key : ∫ x, 2 * ψ x * ∑ i, F i x * pdi ψ i x = -∫ x, ψ x ^ 2 * divV F x :=
    hL.symm.trans (hibp.trans (congrArg Neg.neg hR))
  -- continuity on K
  have hFc : ∀ i, ContinuousOn (F i) K := fun i => (hF i).continuousOn.mono hKV
  have hdiv : ContinuousOn (divV F) K := by
    unfold divV
    exact continuousOn_finset_sum _ fun i _ =>
      (((hF i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const).mono hKV
  have i1 : Integrable fun x => 2 * ψ x * ∑ i, F i x * pdi ψ i x :=
    integrable_of_zero_off hK (((continuousOn_const.mul hψc.continuousOn).mul
      (continuousOn_finset_sum _ fun i _ => (hFc i).mul (hgp i).continuousOn)))
      (fun x hx => by rw [hz x hx]; ring)
  have i2 : Integrable fun x => ψ x ^ 2 * divV F x :=
    integrable_of_zero_off hK ((hψc.continuousOn.pow 2).mul hdiv) (fun x hx => by rw [hz x hx]; ring)
  have i3 : Integrable fun x => Q x * ψ x ^ 2 :=
    integrable_of_zero_off hK ((hQ.mono hKV).mul (hψc.continuousOn.pow 2)) (fun x hx => by rw [hz x hx]; ring)
  have i4 : Integrable fun x => w x * gsq ψ x :=
    integrable_of_zero_off hK ((hw.mono hKV).mul (continuousOn_finset_sum _ fun i _ => (hgp i).continuousOn.pow 2))
      (fun x hx => by simp [gsq, pdi_zero_off hx])
  -- pointwise
  have hpt : ∀ x, -(w x * gsq ψ x + Q x * ψ x ^ 2) ≤ 2 * ψ x * ∑ i, F i x * pdi ψ i x := by
    intro x
    by_cases hx : x ∈ K
    · exact field_pointwise (hw0 x (hKV hx)) (hQ0 x (hKV hx)) (hFQ x (hKV hx))
    · simp [hz x hx, gsq, pdi_zero_off hx]
  have hint : ∫ x, -(w x * gsq ψ x + Q x * ψ x ^ 2) ≤ ∫ x, 2 * ψ x * ∑ i, F i x * pdi ψ i x :=
    integral_mono (i4.add i3).neg i1 hpt
  rw [integral_neg, integral_add i4 i3, key] at hint
  have e : ∫ x, (divV F x - Q x) * ψ x ^ 2 = (∫ x, ψ x ^ 2 * divV F x) - ∫ x, Q x * ψ x ^ 2 := by
    rw [← integral_sub i2 i3]; congr 1; funext x; ring
  calc ∫ x, (divV F x - Q x) * ψ x ^ 2 = (∫ x, ψ x ^ 2 * divV F x) - ∫ x, Q x * ψ x ^ 2 := e
    _ ≤ ∫ x, w x * gsq ψ x := by linarith

end ELV1.D3
