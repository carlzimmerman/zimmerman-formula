import ELV1.Morawetz4

/-!
# ELV1.Slice5 — integrals over time slices of fields with uniform compact spatial support (addendum A4)

Lane ELV1, addendum A4 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A4.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

`SuppK Ks f`: f vanishes wherever the spatial part of the point lies outside the compact set Ks (for all times).
For such f:
* `hasDerivAt_sliceInt`: t -> int f(t, y) dy is differentiable with derivative int d_t f(t, y) dy (C^1 f);
* `sliceInt_pdi_succ`: int d_j f(t, y) dy = 0 (C^1 f);
* `continuous_sliceInt`: t -> int f(t, y) dy is continuous (continuous f).
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- f vanishes off the slab R x Ks -/
def SuppK (Ks : Set (Fin 3 → ℝ)) (f : (Fin 4 → ℝ) → ℝ) : Prop :=
  ∀ z : Fin 4 → ℝ, (Fin.tail z : Fin 3 → ℝ) ∉ Ks → f z = 0

theorem continuous_tail : Continuous fun z : Fin 4 → ℝ => (Fin.tail z : Fin 3 → ℝ) :=
  continuous_pi fun _ => continuous_apply _

theorem isOpen_offK {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) :
    IsOpen {z : Fin 4 → ℝ | (Fin.tail z : Fin 3 → ℝ) ∉ Ks} :=
  hKs.isClosed.isOpen_compl.preimage continuous_tail

theorem tail_emb (t : ℝ) (y : Fin 3 → ℝ) : (Fin.tail (emb t y) : Fin 3 → ℝ) = y := by
  simp [emb]

theorem SuppK.emb {Ks : Set (Fin 3 → ℝ)} {f : (Fin 4 → ℝ) → ℝ} (h : SuppK Ks f) (t : ℝ) {y : Fin 3 → ℝ}
    (hy : y ∉ Ks) : f (ELV1.D3.emb t y) = 0 := h _ (by rwa [tail_emb])

theorem SuppK.pdi {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ} (h : SuppK Ks f)
    (μ : Fin 4) : SuppK Ks (pdi f μ) := fun z hz =>
  pdi_zero_on (isOpen_offK hKs) (fun w hw => h w hw) μ z hz

theorem suppK_of_slices {Ks : Set (Fin 3 → ℝ)} {f : (Fin 4 → ℝ) → ℝ}
    (h : ∀ t y, y ∉ Ks → f (emb t y) = 0) : SuppK Ks f := fun z hz => by
  have := h (z 0) (Fin.tail z) hz
  rwa [show emb (z 0) (Fin.tail z) = z from Fin.cons_self_tail z] at this

theorem continuous_slice {f : (Fin 4 → ℝ) → ℝ} (hf : Continuous f) (t : ℝ) :
    Continuous fun y => f (emb t y) :=
  hf.comp (continuous_emb2.comp (Continuous.prodMk continuous_const continuous_id))

theorem integrable_slice {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ}
    (hf : Continuous f) (h : SuppK Ks f) (t : ℝ) : Integrable fun y => f (emb t y) :=
  integrable_of_zero_off hKs (continuous_slice hf t).continuousOn (fun y hy => h.emb t hy)

theorem hasDerivAt_sliceInt {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ}
    (hf : ContDiff ℝ 1 f) (h : SuppK Ks f) (t0 : ℝ) :
    HasDerivAt (fun t => ∫ y, f (emb t y)) (∫ y, pdi f 0 (emb t0 y)) t0 := by
  have hdc : Continuous (pdi f 0) := continuous_pdi hf 0
  have hd0 := h.pdi hKs 0
  set Q : Set (ℝ × (Fin 3 → ℝ)) := Metric.closedBall t0 1 ×ˢ Ks
  have hQ : IsCompact Q := (isCompact_closedBall _ _).prod hKs
  obtain ⟨C, hC⟩ := hQ.exists_bound_of_continuousOn ((hdc.comp continuous_emb2).continuousOn (s := Q))
  have hbound : Integrable (Ks.indicator fun _ => C) :=
    (integrableOn_const (hKs.measure_lt_top.ne)).integrable_indicator hKs.isClosed.measurableSet
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (x₀ := t0)
    (s := Metric.ball t0 1) (bound := Ks.indicator fun _ => C)
    (F := fun t y => f (emb t y)) (F' := fun t y => pdi f 0 (emb t y))
    (Metric.ball_mem_nhds t0 one_pos)
    (Eventually.of_forall fun t => (integrable_slice hKs hf.continuous h t).aestronglyMeasurable)
    (integrable_slice hKs hf.continuous h t0)
    (continuous_slice hdc t0).aestronglyMeasurable
    (Eventually.of_forall fun y t ht => by
      by_cases hy : y ∈ Ks
      · rw [indicator_of_mem hy]
        exact hC (t, y) ⟨Metric.ball_subset_closedBall ht, hy⟩
      · rw [indicator_of_notMem hy, hd0.emb t hy, norm_zero])
    hbound
    (Eventually.of_forall fun y t _ => hasDerivAt_time ((hf.differentiable one_ne_zero) _))
  exact key.2

theorem sliceInt_pdi_succ {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ}
    (hf : ContDiff ℝ 1 f) (h : SuppK Ks f) (t : ℝ) (j : Fin 3) :
    ∫ y, pdi f j.succ (emb t y) = 0 := by
  have hsl : ContDiff ℝ 1 fun y => f (emb t y) := hf.comp ((contDiff_emb t).of_le (by norm_num))
  have e : ∀ y, pdi f j.succ (emb t y) = pdi (fun y => f (emb t y)) j y := fun y =>
    (pdi_slice ((hf.differentiable one_ne_zero) _) j).symm
  simp only [e]
  exact integral_pdi_zero hsl hKs (fun y hy => h.emb t hy) j

theorem continuous_sliceInt {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {f : (Fin 4 → ℝ) → ℝ}
    (hf : Continuous f) (h : SuppK Ks f) : Continuous fun t => ∫ y, f (emb t y) := by
  have e : (fun t => ∫ y, f (emb t y)) = fun t => ∫ y in Ks, f (emb t y) := by
    funext t
    exact (setIntegral_eq_integral_of_forall_compl_eq_zero fun y hy => h.emb t hy).symm
  rw [e]
  exact continuous_parametric_integral_of_continuous (f := fun t y => f (emb t y))
    (hf.comp continuous_emb2) hKs

end ELV1.D3
