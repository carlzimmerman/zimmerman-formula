import LCC20_Side
/-! `varyX` for a density that is a function of one thing less a sum of functions of others, each with one continuous slope. Calculus only. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20
open LCC1 LCC2 LCC3
variable {E F ι : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F] [Fintype ι]

section two
variable {Φ : E → ℝ} {Λ : ι → F → ℝ} {q : E × (ι → F)}
lemma two_cd (h : ContDiffAt ℝ 1 Φ q.1) (h' : ∀ j, ContDiffAt ℝ 1 (Λ j) (q.2 j)) : ContDiffAt ℝ 1 (fun q : E × (ι → F) => Φ q.1 - ∑ j, Λ j (q.2 j)) q :=
  (ContDiffAt.comp (g := Φ) (f := fun q : E × (ι → F) => q.1) q h contDiffAt_fst).sub (ContDiffAt.sum fun j _ => ContDiffAt.comp (g := Λ j) (f := fun q : E × (ι → F) => q.2 j) q (h' j) (contDiffAt_pi.1 contDiffAt_snd j))
lemma two_d (h : ContDiffAt ℝ 1 Φ q.1) (h' : ∀ j, ContDiffAt ℝ 1 (Λ j) (q.2 j)) (d : E × (ι → F)) :
    fderiv ℝ (fun q : E × (ι → F) => Φ q.1 - ∑ j, Λ j (q.2 j)) q d = fderiv ℝ Φ q.1 d.1 - ∑ j, fderiv ℝ (Λ j) (q.2 j) (d.2 j) := by
  have a : HasFDerivAt (fun q : E × (ι → F) => Φ q.1) ((fderiv ℝ Φ q.1).comp (ContinuousLinearMap.fst ℝ E (ι → F))) q := ((h.differentiableAt (by simp)).hasFDerivAt).comp q hasFDerivAt_fst
  have b : ∀ j, HasFDerivAt (fun q : E × (ι → F) => Λ j (q.2 j)) ((fderiv ℝ (Λ j) (q.2 j)).comp ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : ι => F) j).comp (ContinuousLinearMap.snd ℝ E (ι → F)))) q := fun j =>
    HasFDerivAt.comp (g := Λ j) (f := fun q : E × (ι → F) => q.2 j) q (((h' j).differentiableAt (by simp)).hasFDerivAt) (((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : ι => F) j).comp (ContinuousLinearMap.snd ℝ E (ι → F))).hasFDerivAt)
  have c := a.fun_sub (HasFDerivAt.fun_sum (u := Finset.univ) fun j _ => b j)
  rw [c.fderiv, sub_apply, sum_apply]; rfl
end two

theorem varyS2 {Φ : E → ℝ} {Λ : ι → F → ℝ} {q δ : Event → E} {y ζ : ι → Event → F} {C : Set Event} {Z : Set ℝ} (hC : IsCompact C) (fZ : Z.Finite)
    (cq : ∀ e ∈ C, e 0 ∉ Z → ContinuousAt q e) (cδ : ∀ e ∈ C, ContinuousAt δ e) (cy : ∀ j, ∀ e ∈ C, e 0 ∉ Z → ContinuousAt (y j) e) (cζ : ∀ j, ∀ e ∈ C, ContinuousAt (ζ j) e)
    (l : ∀ a ∈ C, ∀ O, Sid Z (a 0) O → ∃ x, Tendsto q (At O a) (𝓝 x) ∧ ContDiffAt ℝ 1 Φ x)
    (l' : ∀ j, ∀ a ∈ C, ∀ O, Sid Z (a 0) O → ∃ x, Tendsto (y j) (At O a) (𝓝 x) ∧ ContDiffAt ℝ 1 (Λ j) x) :
    IntegrableOn (fun e => fderiv ℝ Φ (q e) (δ e) - ∑ j, fderiv ℝ (Λ j) (y j e) (ζ j e)) C ∧
      HasDerivAt (fun s : ℝ => ∫ e in C, ((Φ (q e + s • δ e) - ∑ j, Λ j (y j e + s • ζ j e)) - (Φ (q e) - ∑ j, Λ j (y j e)))) (∫ e in C, (fderiv ℝ Φ (q e) (δ e) - ∑ j, fderiv ℝ (Λ j) (y j e) (ζ j e))) 0 := by
  let q0 : Event → E × (ι → F) := fun e => (q e, fun j => y j e)
  let d0 : Event → E × (ι → F) := fun e => (δ e, fun j => ζ j e)
  have c0 : ∀ e ∈ C, e 0 ∉ Z → ContinuousAt q0 e := fun e he h => (cq e he h).prodMk (continuousAt_pi.2 fun j => cy j e he h)
  have cd : ∀ e ∈ C, ContinuousAt d0 e := fun e he => (cδ e he).prodMk (continuousAt_pi.2 fun j => cζ j e he)
  have v := varyS (Φ := fun q : E × (ι → F) => Φ q.1 - ∑ j, Λ j (q.2 j)) (X := fun s e => q0 e + s • d0 e) (X' := fun _ e => d0 e) hC fZ
    (fun e _ _ s => by simpa using ((hasDerivAt_id s).smul_const (d0 e)).const_add (q0 e))
    (fun s e he h => (c0 e he h).add ((cd e he).const_smul s)) (fun e he _ => cd e he) fun a ha O hO => by
      obtain ⟨x, hx, cx⟩ := l a ha O hO
      choose u hu cu using fun j => l' j a ha O hO
      refine ⟨(x, u), d0 a, two_cd (q := (x, u)) cx cu, ?_⟩
      have h0 : Tendsto q0 (At O a) (𝓝 (x, u)) := hx.prodMk_nhds (tendsto_pi_nhds.2 hu)
      have hδ : Tendsto d0 (At O a) (𝓝 (d0 a)) := (cd a ha).tendsto.mono_left At_le
      have s0 : Tendsto (fun p : ℝ × Event => p.1) (𝓝 0 ×ˢ At O a) (𝓝 0) := tendsto_fst
      have := (h0.comp tendsto_snd).add (s0.smul (hδ.comp (tendsto_snd (f := 𝓝 (0 : ℝ)))))
      rw [zero_smul, add_zero] at this
      exact this.prodMk_nhds (hδ.comp tendsto_snd)
  -- at the event itself the density is smooth
  have at0 : ∀ e ∈ C, e 0 ∉ Z → ContDiffAt ℝ 1 Φ (q e) ∧ ∀ j, ContDiffAt ℝ 1 (Λ j) (y j e) := fun e he h => by
    have nb : (At univ e).NeBot := by rw [At_univ]; infer_instance
    refine ⟨?_, fun j => ?_⟩
    · obtain ⟨x, hx, cx⟩ := l e he univ (Or.inl ⟨h, rfl⟩); rwa [tendsto_nhds_unique hx ((cq e he h).tendsto.mono_left At_le)] at cx
    · obtain ⟨x, hx, cx⟩ := l' j e he univ (Or.inl ⟨h, rfl⟩); rwa [tendsto_nhds_unique hx ((cy j e he h).tendsto.mono_left At_le)] at cx
  have same : ∀ᵐ e ∂(volume.restrict C : Measure Event), fderiv ℝ (fun q : E × (ι → F) => Φ q.1 - ∑ j, Λ j (q.2 j)) (q0 e + (0 : ℝ) • d0 e) (d0 e) = fderiv ℝ Φ (q e) (δ e) - ∑ j, fderiv ℝ (Λ j) (y j e) (ζ j e) := by
    filter_upwards [ae_restrict_mem hC.measurableSet, ae_restrict_of_ae (ae_off fZ)] with e he hz
    rw [zero_smul, add_zero]; exact two_d (q := q0 e) (at0 e he hz).1 (at0 e he hz).2 (d0 e)
  refine ⟨v.1.congr same, ?_⟩
  have a := v.2
  rw [integral_congr_ae same] at a
  refine a.congr_of_eventuallyEq (Eventually.of_forall fun s => ?_)
  refine integral_congr_ae (ae_of_all _ fun e => ?_)
  show _ = (Φ (q e + s • δ e) - ∑ j, Λ j (y j e + s • ζ j e)) - (Φ (q e + (0 : ℝ) • δ e) - ∑ j, Λ j (y j e + (0 : ℝ) • ζ j e))
  simp only [zero_smul, add_zero]
end LCC20
