import ELV1.Morawetz4

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

theorem energy_conserved_mutant {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ}
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (hK : ContDiff ℝ 1 K) (hG : ∀ i j, ContDiff ℝ 1 (G i j))
    (hK0 : ∀ z, pdi K 0 z = 0) (hG0 : ∀ i j z, pdi (G i j) 0 z = 0) (hsym : ∀ i j z, G i j z = G j i z)
    (hwave : ∀ z, K z * pdi (pdi ψ 0) 0 z = -∑ j : Fin 3, pdi (gflux G ψ j) j.succ z)
    (hsupp : ∀ t0 : ℝ, ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧
      ∀ t ∈ Metric.ball t0 1, ∀ y, y ∉ Ks → ψ (emb t y) = 0) :
    ∀ t s, energy K G ψ t = energy K G ψ s := by
  have hp : ∀ μ, ContDiff ℝ 1 (pdi ψ μ) := contDiff_pdi hψ
  have hGd : ∀ i j, Differentiable ℝ (G i j) := fun i j => (hG i j).differentiable one_ne_zero
  have heC : ContDiff ℝ 1 (eDen K G ψ) := by unfold eDen; fun_prop
  have hcC : ∀ j, ContDiff ℝ 1 (ecur G ψ j) := by intro j; unfold ecur gflux; fun_prop
  have heD := heC.differentiable one_ne_zero
  have hdec : Continuous (pdi (eDen K G ψ) 0) := continuous_pdi heC 0
  have hderiv : ∀ t0, HasDerivAt (energy K G ψ) 0 t0 := by
    intro t0
    obtain ⟨Ks, hKs, hz⟩ := hsupp t0
    set W : Set (Fin 4 → ℝ) := {z | z 0 ∈ Metric.ball t0 1 ∧ Fin.tail z ∉ Ks}
    have hW : IsOpen W := by
      have hct : Continuous fun z : Fin 4 → ℝ => (Fin.tail z : Fin 3 → ℝ) :=
        continuous_pi fun j => continuous_apply _
      exact (Metric.isOpen_ball.preimage (continuous_apply 0)).inter
        (hKs.isClosed.isOpen_compl.preimage hct)
    have hembW : ∀ t ∈ Metric.ball t0 1, ∀ y, y ∉ Ks → emb t y ∈ W := fun t ht y hy =>
      ⟨by simpa [emb] using ht, by simpa [emb, Fin.tail] using hy⟩
    have hψW : ∀ z ∈ W, ψ z = 0 := by
      intro z hz'
      have := hz (z 0) hz'.1 (Fin.tail z) hz'.2
      rwa [show emb (z 0) (Fin.tail z) = z from Fin.cons_self_tail z] at this
    have hpW : ∀ μ, ∀ z ∈ W, pdi ψ μ z = 0 := fun μ => pdi_zero_on hW hψW μ
    have heW : ∀ z ∈ W, eDen K G ψ z = 0 := by
      intro z hz'; simp [eDen, hpW _ z hz']
    have hcW : ∀ j, ∀ z ∈ W, ecur G ψ j z = 0 := by
      intro j z hz'; simp [ecur, hpW _ z hz']
    have hdeW : ∀ z ∈ W, pdi (eDen K G ψ) 0 z = 0 := pdi_zero_on hW heW 0
    -- domination
    set Q : Set (ℝ × (Fin 3 → ℝ)) := Metric.closedBall t0 1 ×ˢ Ks
    have hQ : IsCompact Q := (isCompact_closedBall _ _).prod hKs
    obtain ⟨C, hC⟩ := hQ.exists_bound_of_continuousOn
      ((hdec.comp continuous_emb2).continuousOn (s := Q))
    have hFt : ∀ t ∈ Metric.ball t0 1, Integrable fun y => eDen K G ψ (emb t y) := fun t ht =>
      integrable_of_zero_off hKs (heC.continuous.comp (continuous_emb2.comp
        (Continuous.prodMk continuous_const continuous_id))).continuousOn
        (fun y hy => heW _ (hembW t ht y hy))
    have hbound : Integrable (Ks.indicator fun _ => C) :=
      (integrableOn_const (hKs.measure_lt_top.ne)).integrable_indicator hKs.isClosed.measurableSet
    have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (x₀ := t0)
      (s := Metric.ball t0 1) (bound := Ks.indicator fun _ => C)
      (F := fun t y => eDen K G ψ (emb t y)) (F' := fun t y => pdi (eDen K G ψ) 0 (emb t y))
      (Metric.ball_mem_nhds t0 one_pos)
      (eventually_of_mem (Metric.ball_mem_nhds t0 one_pos) fun t ht => (hFt t ht).aestronglyMeasurable)
      (hFt t0 (Metric.mem_ball_self one_pos))
      ((hdec.comp (continuous_emb2.comp (Continuous.prodMk continuous_const continuous_id))).aestronglyMeasurable)
      (Eventually.of_forall fun y t ht => by
        by_cases hy : y ∈ Ks
        · rw [indicator_of_mem hy]
          exact hC (t, y) ⟨Metric.ball_subset_closedBall ht, hy⟩
        · rw [indicator_of_notMem hy, hdeW _ (hembW t ht y hy), norm_zero])
      hbound
      (Eventually.of_forall fun y t _ => hasDerivAt_time (heD _))
    have hzero : ∫ y, pdi (eDen K G ψ) 0 (emb t0 y) = 0 := by
      have hloc : ∀ y, pdi (eDen K G ψ) 0 (emb t0 y) =
          ∑ j : Fin 3, pdi (fun y => ecur G ψ j (emb t0 y)) j y := by
        intro y
        rw [local_conservation (hψ.contDiffAt) (hK.differentiable one_ne_zero _)
          (fun i j => hGd i j _) (hK0 _) (fun i j => hG0 i j _) (fun i j => hsym i j _) (hwave _)]
        exact Finset.sum_congr rfl fun j _ =>
          (pdi_slice (((hcC j).differentiable one_ne_zero) _) j).symm
      simp only [hloc]
      have hsl : ∀ j, ContDiff ℝ 1 fun y => ecur G ψ j (emb t0 y) := fun j =>
        (hcC j).comp ((contDiff_emb t0).of_le (by norm_num))
      rw [integral_finsetSum _ (fun j _ => integrable_of_zero_off hKs
        (continuous_pdi (hsl j) j).continuousOn
        (fun y hy => pdi_zero_on hKs.isClosed.isOpen_compl
          (fun z hz' => hcW j _ (hembW t0 (Metric.mem_ball_self one_pos) z hz')) j y hy))]
      exact Finset.sum_eq_zero fun j _ => integral_pdi_zero (hsl j) hKs
        (fun y hy => hcW j _ (hembW t0 (Metric.mem_ball_self one_pos) y hy)) j
    have := key.2
    rw [hzero] at this
    exact this
  intro t s
  have hc := is_const_of_deriv_eq_zero (fun t => (hderiv t).differentiableAt)
    (fun t => (hderiv t).deriv)
  exact hc t s

end ELV1.D3
