import LCC21_Null
/-! CHANGING UNDER THE INTEGRAL when the fields are continuous only off the centre, but stay in a compact set, and the matter grows like 1/r. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3
variable {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q]

/-- evenly in all states q of a compact set and all changes d of a compact set, for small s -/
lemma evenly {Φ : Q → ℝ} {A B : Set Q} (cA : IsCompact A) (cB : IsCompact B) (h : ∀ q ∈ A, ContDiffAt ℝ 1 Φ q) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ A, ∀ d ∈ B, ContDiffAt ℝ 1 Φ (q + s • d) ∧ |fderiv ℝ Φ (q + s • d) d| ≤ C := by
  have c0 : ContinuousOn (fun p : Q × Q => fderiv ℝ Φ p.1 p.2) (A ×ˢ B) := fun p hp => by
    have a : ContinuousAt (fun p : Q × Q => fderiv ℝ Φ p.1) p := ContinuousAt.comp (g := fderiv ℝ Φ) (f := Prod.fst) ((h p.1 hp.1).fderiv_right (m := 0) (by simp)).continuousAt continuousAt_fst
    exact (a.clm_apply continuousAt_snd).continuousWithinAt
  obtain ⟨C, hC⟩ := (cA.prod cB).exists_bound_of_continuousOn c0
  refine ⟨|C| + 1, by positivity, ?_⟩
  have key : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ p ∈ A ×ˢ B, ContDiffAt ℝ 1 Φ (p.1 + s • p.2) ∧ |fderiv ℝ Φ (p.1 + s • p.2) p.2| < |C| + 1 := by
    refine (cA.prod cB).eventually_forall_of_forall_eventually fun p hp => ?_
    have m : ContinuousAt (fun z : ℝ × (Q × Q) => z.2.1 + z.1 • z.2.2) (0, p) := by fun_prop
    have m0 : (fun z : ℝ × (Q × Q) => z.2.1 + z.1 • z.2.2) (0, p) = p.1 := by simp
    have k := h p.1 hp.1
    have a : ∀ᶠ z : ℝ × (Q × Q) in 𝓝 (0, p), ContDiffAt ℝ 1 Φ (z.2.1 + z.1 • z.2.2) := by
      have := k.eventually (by simp); rw [← m0] at this; exact m.eventually this
    have b : ContinuousAt (fun z : ℝ × (Q × Q) => |fderiv ℝ Φ (z.2.1 + z.1 • z.2.2) z.2.2|) (0, p) := by
      have b1 : ContinuousAt (fun z : ℝ × (Q × Q) => fderiv ℝ Φ (z.2.1 + z.1 • z.2.2)) (0, p) :=
        ContinuousAt.comp (g := fderiv ℝ Φ) (f := fun z : ℝ × (Q × Q) => z.2.1 + z.1 • z.2.2) (by simp only [zero_smul, add_zero]; exact (k.fderiv_right (m := 0) (by simp)).continuousAt) m
      exact (b1.clm_apply (by fun_prop)).abs
    refine a.and (b.eventually_lt continuousAt_const ?_)
    simp only [zero_smul, add_zero]
    have := (hC p hp).trans (le_abs_self C); rw [Real.norm_eq_abs] at this; linarith
  filter_upwards [key] with s hs q hq d hd
  exact ⟨(hs (q, d) ⟨hq, hd⟩).1, (hs (q, d) ⟨hq, hd⟩).2.le⟩

lemma part_line {Φ : Q → ℝ} {q d : Q} {s : ℝ} (h : ContDiffAt ℝ 1 Φ (q + s • d)) : HasDerivAt (fun s : ℝ => Φ (q + s • d)) (fderiv ℝ Φ (q + s • d) d) s := by
  have l : HasDerivAt (fun s : ℝ => q + s • d) d s := by simpa using ((hasDerivAt_id s).smul_const d).const_add q
  exact HasFDerivAt.comp_hasDerivAt s (h.differentiableAt (by simp)).hasFDerivAt l

/-- the change of a sum with the weight c -/
theorem vary_one {Φ : Q → ℝ} {A B : Set Q} (cA : IsCompact A) (cB : IsCompact B) (h : ∀ q ∈ A, ContDiffAt ℝ 1 Φ q) {S : Set Event} (mS : MeasurableSet S) {q d : Event → Q}
    (hq : ∀ e ∈ S, q e ∈ A) (hd : ∀ e ∈ S, d e ∈ B) (kq : ContinuousOn q S) (kd : ContinuousOn d S) {c : Event → ℝ} (ic : IntegrableOn c S) :
    (∀ᶠ s in 𝓝 (0 : ℝ), IntegrableOn (fun e => c e * (Φ (q e + s • d e) - Φ (q e))) S) ∧ IntegrableOn (fun e => c e * fderiv ℝ Φ (q e) (d e)) S ∧
      HasDerivAt (fun s : ℝ => ∫ e in S, c e * (Φ (q e + s • d e) - Φ (q e))) (∫ e in S, c e * fderiv ℝ Φ (q e) (d e)) 0 := by
  obtain ⟨C, C0, hC⟩ := evenly cA cB h
  obtain ⟨r, r0, hr⟩ := Metric.eventually_nhds_iff_ball.1 hC
  have mc := ic.aestronglyMeasurable
  have pc : ∀ s ∈ Metric.ball (0 : ℝ) r, ContinuousOn (fun e => Φ (q e + s • d e)) S := fun s hs e he =>
    ContinuousAt.comp_continuousWithinAt (g := Φ) (f := fun e => q e + s • d e) ((hr s hs _ (hq e he) _ (hd e he)).1.continuousAt) ((kq e he).add (continuousWithinAt_const.smul (kd e he)))
  have z0 : (0 : ℝ) ∈ Metric.ball (0 : ℝ) r := Metric.mem_ball_self r0
  have p0 : ContinuousOn (fun e => Φ (q e)) S := by simpa using pc 0 z0
  have dc : ContinuousOn (fun e => fderiv ℝ Φ (q e) (d e)) S := fun e he =>
    (ContinuousAt.comp_continuousWithinAt (g := fderiv ℝ Φ) (f := q) ((h _ (hq e he)).fderiv_right (m := 0) (by simp)).continuousAt (kq e he)).clm_apply (kd e he)
  have mF : ∀ s ∈ Metric.ball (0 : ℝ) r, AEStronglyMeasurable (fun e => c e * (Φ (q e + s • d e) - Φ (q e))) (volume.restrict S) := fun s hs =>
    mc.mul (((pc s hs).sub p0).aestronglyMeasurable mS)
  have bd : ∀ᵐ e ∂(volume.restrict S), ∀ s ∈ Metric.ball (0 : ℝ) r, ‖c e * fderiv ℝ Φ (q e + s • d e) (d e)‖ ≤ C * ‖c e‖ := by
    refine (ae_restrict_iff' mS).2 (ae_of_all _ fun e he s hs => ?_)
    rw [norm_mul, mul_comm]; exact mul_le_mul_of_nonneg_right (hr s hs _ (hq e he) _ (hd e he)).2 (norm_nonneg _)
  have df : ∀ᵐ e ∂(volume.restrict S), ∀ s ∈ Metric.ball (0 : ℝ) r, HasDerivAt (fun s : ℝ => c e * (Φ (q e + s • d e) - Φ (q e))) (c e * fderiv ℝ Φ (q e + s • d e) (d e)) s := by
    refine (ae_restrict_iff' mS).2 (ae_of_all _ fun e he s hs => ?_)
    exact ((part_line (hr s hs _ (hq e he) _ (hd e he)).1).sub_const _).const_mul _
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict S) (F := fun s e => c e * (Φ (q e + s • d e) - Φ (q e))) (F' := fun s e => c e * fderiv ℝ Φ (q e + s • d e) (d e)) (x₀ := (0 : ℝ))
    (bound := fun e => C * ‖c e‖) (Metric.ball_mem_nhds 0 r0) (Filter.eventually_of_mem (Metric.ball_mem_nhds 0 r0) mF) (by simp) (by simp only [zero_smul, add_zero]; exact mc.mul (dc.aestronglyMeasurable mS)) bd (ic.norm.const_mul C) df
  simp only [zero_smul, add_zero] at key
  refine ⟨Filter.eventually_of_mem (Metric.ball_mem_nhds 0 r0) fun s hs => ?_, key.1, key.2⟩
  refine (ic.norm.const_mul (C * r)).mono' (mF s hs) ((ae_restrict_iff' mS).2 (ae_of_all _ fun e he => ?_))
  have lip := (convex_ball (0 : ℝ) r).norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun s : ℝ => Φ (q e + s • d e)) (f' := fun s => fderiv ℝ Φ (q e + s • d e) (d e)) (C := C)
    (fun s hs => (part_line (hr s hs _ (hq e he) _ (hd e he)).1).hasDerivWithinAt) (fun s hs => (hr s hs _ (hq e he) _ (hd e he)).2) z0 hs
  simp only [zero_smul, add_zero, sub_zero] at lip
  have sr : ‖s‖ ≤ r := by simpa using (Metric.mem_ball.1 hs).le
  rw [norm_mul]
  calc ‖c e‖ * ‖Φ (q e + s • d e) - Φ (q e)‖ ≤ ‖c e‖ * (C * r) := mul_le_mul_of_nonneg_left (lip.trans (mul_le_mul_of_nonneg_left sr C0)) (norm_nonneg _)
    _ = C * r * ‖c e‖ := mul_comm _ _
end LCC22
