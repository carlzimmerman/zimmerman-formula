import ELV1.Slice5

/-!
# ELV1.Slice6 — slice calculus on a time window (addendum A5, W-a, W-b)

Lane ELV1, addendum A5 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A5.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

`SuppKI I Ks f`: f vanishes at every point with time in I and space off Ks. Unlike A4's `SuppK` (one compact for
all t, a class NVA1 showed holds only the zero wave), the compact here is asked only on a time window I.
* W-a: `hasDerivAt_sliceIntI`, `sliceInt_pdi_succI`, `continuousOn_sliceIntI` for t in an open I.
* W-b: `energy_conservedW`: E(t) = E(s) for t, s in an open interval I, with the wave equation asked only in I.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- f vanishes off I x Ks -/
def SuppKI (I : Set ℝ) (Ks : Set (Fin 3 → ℝ)) (f : (Fin 4 → ℝ) → ℝ) : Prop :=
  ∀ z : Fin 4 → ℝ, z 0 ∈ I → (Fin.tail z : Fin 3 → ℝ) ∉ Ks → f z = 0

theorem isOpen_offKI {I : Set ℝ} (hI : IsOpen I) {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) :
    IsOpen {z : Fin 4 → ℝ | z 0 ∈ I ∧ (Fin.tail z : Fin 3 → ℝ) ∉ Ks} :=
  (hI.preimage (continuous_apply 0)).inter (isOpen_offK hKs)

theorem emb_zero (t : ℝ) (y : Fin 3 → ℝ) : emb t y 0 = t := rfl

theorem SuppKI.emb {I : Set ℝ} {Ks : Set (Fin 3 → ℝ)} {f : (Fin 4 → ℝ) → ℝ} (h : SuppKI I Ks f) {t : ℝ}
    (ht : t ∈ I) {y : Fin 3 → ℝ} (hy : y ∉ Ks) : f (ELV1.D3.emb t y) = 0 :=
  h _ ht (by rwa [tail_emb])

theorem SuppKI.pdi {I : Set ℝ} (hI : IsOpen I) {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks)
    {f : (Fin 4 → ℝ) → ℝ} (h : SuppKI I Ks f) (μ : Fin 4) : SuppKI I Ks (pdi f μ) := fun z hz hz' =>
  pdi_zero_on (isOpen_offKI hI hKs) (fun w hw => h w hw.1 hw.2) μ z ⟨hz, hz'⟩

theorem suppKI_of_slices {I : Set ℝ} {Ks : Set (Fin 3 → ℝ)} {f : (Fin 4 → ℝ) → ℝ}
    (h : ∀ t ∈ I, ∀ y, y ∉ Ks → f (emb t y) = 0) : SuppKI I Ks f := fun z hz hz' => by
  have := h (z 0) hz (Fin.tail z) hz'
  rwa [show emb (z 0) (Fin.tail z) = z from Fin.cons_self_tail z] at this

theorem integrable_sliceI {I : Set ℝ} {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ}
    (hf : Continuous f) (h : SuppKI I Ks f) {t : ℝ} (ht : t ∈ I) : Integrable fun y => f (emb t y) :=
  integrable_of_zero_off hKs (continuous_slice hf t).continuousOn (fun y hy => h.emb ht hy)

theorem hasDerivAt_sliceIntI {I : Set ℝ} (hI : IsOpen I) {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks)
    {f : (Fin 4 → ℝ) → ℝ} (hf : ContDiff ℝ 1 f) (h : SuppKI I Ks f) {t0 : ℝ} (ht0 : t0 ∈ I) :
    HasDerivAt (fun t => ∫ y, f (emb t y)) (∫ y, pdi f 0 (emb t0 y)) t0 := by
  obtain ⟨δ, hδ, hδI⟩ := Metric.isOpen_iff.1 hI t0 ht0
  have hdc : Continuous (pdi f 0) := continuous_pdi hf 0
  have hd0 := h.pdi hI hKs 0
  set Q : Set (ℝ × (Fin 3 → ℝ)) := Metric.closedBall t0 δ ×ˢ Ks
  have hQ : IsCompact Q := (isCompact_closedBall _ _).prod hKs
  obtain ⟨C, hC⟩ := hQ.exists_bound_of_continuousOn ((hdc.comp continuous_emb2).continuousOn (s := Q))
  have hbound : Integrable (Ks.indicator fun _ => C) :=
    (integrableOn_const (hKs.measure_lt_top.ne)).integrable_indicator hKs.isClosed.measurableSet
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (x₀ := t0)
    (s := Metric.ball t0 δ) (bound := Ks.indicator fun _ => C)
    (F := fun t y => f (emb t y)) (F' := fun t y => pdi f 0 (emb t y))
    (Metric.ball_mem_nhds t0 hδ)
    (eventually_of_mem (Metric.ball_mem_nhds t0 hδ) fun t ht =>
      (integrable_sliceI hKs hf.continuous h (hδI ht)).aestronglyMeasurable)
    (integrable_sliceI hKs hf.continuous h ht0)
    (continuous_slice hdc t0).aestronglyMeasurable
    (Eventually.of_forall fun y t ht => by
      by_cases hy : y ∈ Ks
      · rw [indicator_of_mem hy]
        exact hC (t, y) ⟨Metric.ball_subset_closedBall ht, hy⟩
      · rw [indicator_of_notMem hy, hd0.emb (hδI ht) hy, norm_zero])
    hbound
    (Eventually.of_forall fun y t _ => hasDerivAt_time ((hf.differentiable one_ne_zero) _))
  exact key.2

theorem sliceInt_pdi_succI {I : Set ℝ} {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ}
    (hf : ContDiff ℝ 1 f) (h : SuppKI I Ks f) {t : ℝ} (ht : t ∈ I) (j : Fin 3) :
    ∫ y, pdi f j.succ (emb t y) = 0 := by
  have hsl : ContDiff ℝ 1 fun y => f (emb t y) := hf.comp ((contDiff_emb t).of_le (by norm_num))
  have e : ∀ y, pdi f j.succ (emb t y) = pdi (fun y => f (emb t y)) j y := fun y =>
    (pdi_slice ((hf.differentiable one_ne_zero) _) j).symm
  simp only [e]
  exact integral_pdi_zero hsl hKs (fun y hy => h.emb ht hy) j

/-- the slice integral over Ks is continuous in t everywhere -/
theorem continuous_sliceIntK {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ}
    (hf : Continuous f) : Continuous fun t => ∫ y in Ks, f (emb t y) :=
  continuous_parametric_integral_of_continuous (f := fun t y => f (emb t y)) (hf.comp continuous_emb2) hKs

theorem sliceInt_eq_K {I : Set ℝ} {Ks : Set (Fin 3 → ℝ)} {f : (Fin 4 → ℝ) → ℝ} (h : SuppKI I Ks f) {t : ℝ}
    (ht : t ∈ I) : ∫ y in Ks, f (emb t y) = ∫ y, f (emb t y) :=
  setIntegral_eq_integral_of_forall_compl_eq_zero fun y hy => h.emb ht hy

theorem continuousOn_sliceIntI {I : Set ℝ} {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ}
    (hf : Continuous f) (h : SuppKI I Ks f) : ContinuousOn (fun t => ∫ y, f (emb t y)) I :=
  (continuous_sliceIntK hKs hf).continuousOn.congr fun t ht => (sliceInt_eq_K h ht).symm

/-- W-b: ENERGY CONSERVATION ON A WINDOW. The wave equation and the compact support are asked only for t in the
    open interval I = (a, b) -/
theorem energy_conservedW {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ}
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (hK : ContDiff ℝ 1 K) (hG : ∀ i j, ContDiff ℝ 1 (G i j))
    (hK0 : ∀ z, pdi K 0 z = 0) (hG0 : ∀ i j z, pdi (G i j) 0 z = 0) (hsym : ∀ i j z, G i j z = G j i z)
    {a b : ℝ} (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo a b →
      K z * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux G ψ j) j.succ z)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo a b) Ks ψ) :
    ∀ t ∈ Ioo a b, ∀ s ∈ Ioo a b, energy K G ψ t = energy K G ψ s := by
  have hI : IsOpen (Ioo a b) := isOpen_Ioo
  have hp : ∀ μ, ContDiff ℝ 1 (pdi ψ μ) := contDiff_pdi hψ
  have hGd : ∀ i j, Differentiable ℝ (G i j) := fun i j => (hG i j).differentiable one_ne_zero
  have heC : ContDiff ℝ 1 (eDen K G ψ) := by unfold eDen; fun_prop
  have hcC : ∀ j, ContDiff ℝ 1 (ecur G ψ j) := by intro j; unfold ecur gflux; fun_prop
  have hpS : ∀ μ, SuppKI (Ioo a b) Ks (pdi ψ μ) := fun μ => hS.pdi hI hKs μ
  have heS : SuppKI (Ioo a b) Ks (eDen K G ψ) := fun z hz hz' => by simp [eDen, fun μ => hpS μ z hz hz']
  have hcS : ∀ j, SuppKI (Ioo a b) Ks (ecur G ψ j) := fun j z hz hz' => by
    simp [ecur, fun μ => hpS μ z hz hz']
  have hderiv : ∀ t0 ∈ Ioo a b, HasDerivAt (energy K G ψ) 0 t0 := by
    intro t0 ht0
    have key := hasDerivAt_sliceIntI hI hKs heC heS ht0
    have hzero : ∫ y, pdi (eDen K G ψ) 0 (emb t0 y) = 0 := by
      have hloc : ∀ y, pdi (eDen K G ψ) 0 (emb t0 y) =
          ∑ j : Fin 3, pdi (ecur G ψ j) j.succ (emb t0 y) := by
        intro y
        exact local_conservation (hψ.contDiffAt) (hK.differentiable one_ne_zero _)
          (fun i j => hGd i j _) (hK0 _) (fun i j => hG0 i j _) (fun i j => hsym i j _) (hwave _ ht0)
      simp only [hloc]
      rw [integral_finsetSum _ (fun j _ => integrable_sliceI hKs (continuous_pdi (hcC j) _)
        ((hcS j).pdi hI hKs _) ht0)]
      exact Finset.sum_eq_zero fun j _ => sliceInt_pdi_succI hKs (hcC j) (hcS j) ht0 j
    rw [hzero] at key
    exact key
  intro t ht s hs
  have hmono : ∀ u ∈ Ioo a b, ∀ v ∈ Ioo a b, u ≤ v → energy K G ψ u = energy K G ψ v := by
    intro u hu v hv huv
    have hsub : Icc u v ⊆ Ioo a b := fun w hw => ⟨lt_of_lt_of_le hu.1 hw.1, lt_of_le_of_lt hw.2 hv.2⟩
    have hc : ContinuousOn (energy K G ψ) (Icc u v) := fun w hw =>
      (hderiv w (hsub hw)).continuousAt.continuousWithinAt
    rcases eq_or_lt_of_le huv with h | h
    · rw [h]
    · obtain ⟨w, hw, hw'⟩ := exists_hasDerivAt_eq_slope (energy K G ψ) (fun _ => (0 : ℝ)) h hc
        (fun w hw => hderiv w (hsub (Ioo_subset_Icc_self hw)))
      have hne : v - u ≠ 0 := sub_ne_zero.2 h.ne'
      rw [eq_div_iff hne, zero_mul] at hw'
      linarith
  rcases le_total t s with h | h
  · exact hmono t ht s hs h
  · exact (hmono s hs t ht h).symm

end ELV1.D3
