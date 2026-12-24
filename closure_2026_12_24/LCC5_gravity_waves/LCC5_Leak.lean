import LCC5_Statement
import LCC4_Weak
/-! What flows into a box of space-time must flow out of it: if nothing passes its faces and what is inside can only shrink, there is nothing inside. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

lemma leak {U : Set Event} {lo hi : Event} (hle : lo ≤ hi) (hI : Icc lo hi ⊆ U) {W : Fin 4 → Event → ℝ} (cW : ∀ c, ∀ e ∈ U, ContDiffAt ℝ 1 (W c) e)
    (face : ∀ c e, e ∈ Icc lo hi → (e c = lo c ∨ e c = hi c) → W c e = 0) {q : Event → ℝ} (q0 : ∀ e ∈ Icc lo hi, 0 ≤ q e) (hq : ∀ e ∈ Icc lo hi, ∑ c, D c (W c) e ≤ -q e) :
    ∀ e, (∀ c, lo c < e c ∧ e c < hi c) → q e = 0 := by
  have cS : ContinuousOn (fun e => ∑ c, D c (W c) e) (Icc lo hi) := fun e he => by
    have D1 := fun c => (((cW c e (hI he)).fderiv_right (m := 0) (by simp)).clm_apply contDiffAt_const).continuousAt (f := fun x => fderiv ℝ (W c) x (Pi.single c 1))
    have : ContinuousAt (fun e => ∑ c, D c (W c) e) e := tendsto_finsetSum _ fun c _ => D1 c
    exact this.continuousWithinAt
  have iS : IntegrableOn (fun e => ∑ c, D c (W c) e) (Icc lo hi) := cS.integrableOn_compact isCompact_Icc
  have inn : (Set.pi univ fun i => Ioo (lo i) (hi i)) ⊆ Icc lo hi := fun e he => ⟨fun c => (he c trivial).1.le, fun c => (he c trivial).2.le⟩
  have total : ∫ e in Icc lo hi, ∑ c, D c (W c) e = 0 := by
    have := integral_divergence_of_hasFDerivAt_off_countable' lo hi hle W (fun c e => fderiv ℝ (W c) e) ∅ countable_empty (fun c e he => (cW c e (hI he)).continuousAt.continuousWithinAt)
      (fun e he c => ((cW c e (hI (inn he.1))).differentiableAt (by simp)).hasFDerivAt) iS
    refine this.trans (Finset.sum_eq_zero fun c _ => ?_)
    rw [setIntegral_eq_zero_of_forall_eq_zero fun x hx => ?_, setIntegral_eq_zero_of_forall_eq_zero fun x hx => ?_, sub_zero]
    · exact face c _ (Fin.insertNth_mem_Icc.2 ⟨⟨le_rfl, hle c⟩, hx⟩) (Or.inl (by simp))
    · exact face c _ (Fin.insertNth_mem_Icc.2 ⟨⟨hle c, le_rfl⟩, hx⟩) (Or.inr (by simp))
  have le0 : ∀ e ∈ Icc lo hi, 0 ≤ -∑ c, D c (W c) e := fun e he => by linarith [q0 e he, hq e he]
  have ae0 := (setIntegral_eq_zero_iff_of_nonneg_ae ((ae_restrict_iff' measurableSet_Icc).2 (ae_of_all _ le0)) iS.neg).1 (by rw [integral_neg, total, neg_zero])
  have oO : IsOpen (Set.pi univ fun i => Ioo (lo i) (hi i)) := isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo
  have ae1 := ae_restrict_of_ae_restrict_of_subset inn ae0
  have zero := Measure.eqOn_open_of_ae_eq ae1 oO (cS.neg.mono inn) continuousOn_const
  intro e he
  have m : e ∈ Set.pi univ fun i => Ioo (lo i) (hi i) := fun c _ => he c
  have z := zero m
  simp only [Pi.zero_apply] at z
  linarith [q0 e (inn m), hq e (inn m)]
end LCC5
