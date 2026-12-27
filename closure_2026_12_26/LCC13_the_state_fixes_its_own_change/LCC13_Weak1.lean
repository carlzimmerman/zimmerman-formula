import LCC9_Box
/-! From smooth changes to changes with one continuous slope. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace Convolution
namespace LCC13.Weak
open LCC1 LCC2 LCC3
open LCC9 (Glued cube)

/-- a bounded piece of space-time: times α to β, places up to M from the middle -/
def tube (M α β : ℝ) : Set Event := Icc (Fin.cons α fun _ => -M) (Fin.cons β fun _ => M)
/-- what lies in it -/
lemma mem_tube {M α β : ℝ} {e : Event} : e ∈ tube M α β ↔ e 0 ∈ Icc α β ∧ ∀ i : Fin 3, e i.succ ∈ Icc (-M) M := by
  simp only [tube, mem_Icc, Pi.le_def, Fin.forall_fin_succ (n := 3), Fin.cons_zero, Fin.cons_succ, forall_and]; tauto
/-- it is bounded and closed -/
lemma tube_compact {M α β : ℝ} : IsCompact (tube M α β) := isCompact_Icc

/-- a stretch of times inside J can be made a little longer -/
lemma widen {J : Set ℝ} (hJ : IsOpen J) {α β : ℝ} (h : Icc α β ⊆ J) : ∃ δ > 0, Icc (α - δ) (β + δ) ⊆ J := by
  by_cases hab : α ≤ β
  · obtain ⟨r, r0, hr⟩ := Metric.isOpen_iff.1 hJ α (h ⟨le_rfl, hab⟩)
    obtain ⟨s, s0, hs⟩ := Metric.isOpen_iff.1 hJ β (h ⟨hab, le_rfl⟩)
    have m1 := min_le_left r s; have m2 := min_le_right r s; have m0 : 0 < min r s := lt_min r0 s0
    refine ⟨min r s / 2, by linarith, fun x hx => ?_⟩
    rcases lt_or_ge x α with k | k
    · exact hr (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hx.1])
    · rcases lt_or_ge β x with k' | k'
      · exact hs (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hx.2])
      · exact h ⟨k, k'⟩
  · exact ⟨(α - β) / 4, by linarith, fun x hx => absurd (hx.1.trans hx.2) (by linarith)⟩

/-- sums over space-time of what is zero outside one bounded piece K, stays bounded and has a limit at every place -/
lemma lim {K : Set Event} (hK : IsCompact K) {G : Type*} [NormedAddCommGroup G] [NormedSpace ℝ G] {g : Event → G →L[ℝ] ℝ} (hg : ContinuousOn g K) {u : ℕ → Event → G} {w : Event → G}
    (hu : ∀ n, ContinuousOn (u n) K) (h0 : ∀ n, ∀ e ∉ K, u n e = 0) (hw : ∀ e ∉ K, w e = 0) {C : ℝ} (hC : ∀ n e, ‖u n e‖ ≤ C) (hl : ∀ e, Tendsto (fun n => u n e) atTop (𝓝 (w e))) :
    Tendsto (fun n => ∫ e, g e (u n e)) atTop (𝓝 (∫ e, g e (w e))) := by
  obtain ⟨R, hR⟩ := hK.exists_bound_of_continuousOn hg
  have r : ∀ q : Event → G, (∀ e ∉ K, q e = 0) → ∫ e, g e (q e) = ∫ e in K, g e (q e) := fun q hq =>
    (setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => by rw [hq e he, map_zero]).symm
  simp only [r w hw, fun n => r (u n) (h0 n)]
  have mK := hK.measurableSet
  refine tendsto_integral_of_dominated_convergence (fun _ => R * C) (fun n => ((hg.clm_apply (hu n)).aestronglyMeasurable mK)) (integrableOn_const (hs := hK.measure_lt_top.ne))
    (fun n => (ae_restrict_iff' mK).2 (ae_of_all _ fun e he => ?_)) (ae_of_all _ fun e => ((g e).continuous.tendsto _).comp (hl e))
  exact ((g e).le_opNorm _).trans (mul_le_mul (hR e he) (hC n e) (norm_nonneg _) ((norm_nonneg _).trans (hR e he)))

section
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- outside a closed piece there is no slope either -/
lemma flat_out {F : Event → E} {K : Set Event} (hK : IsClosed K) (h : ∀ e ∉ K, F e = 0) : ∀ e ∉ K, fderiv ℝ F e = 0 := fun e he => by
  have : F =ᶠ[𝓝 e] fun _ => 0 := by filter_upwards [hK.isOpen_compl.mem_nhds he] with z hz using h z hz
  rw [this.fderiv_eq]; simp

/-- smooth changes as near as one likes to a change with a continuous slope, slopes included -/
lemma smooth_near [CompleteSpace E] {F : Event → E} (hF : ContDiff ℝ 1 F) {M α β δ : ℝ} (hδ : 0 < δ) (h0 : ∀ e ∉ tube M α β, F e = 0) :
    ∃ (u : ℕ → Event → E) (C : ℝ), (∀ n, ContDiff ℝ ∞ (u n)) ∧ (∀ n, ∀ e ∉ tube (M + δ) (α - δ) (β + δ), u n e = 0) ∧ (∀ n e, ‖u n e‖ ≤ C ∧ ‖fderiv ℝ (u n) e‖ ≤ C) ∧
      ∀ e, Tendsto (fun n => u n e) atTop (𝓝 (F e)) ∧ Tendsto (fun n => fderiv ℝ (u n) e) atTop (𝓝 (fderiv ℝ F e)) := by
  have cF : HasCompactSupport F := HasCompactSupport.intro tube_compact h0
  have cD : Continuous (fderiv ℝ F) := hF.continuous_fderiv (by simp)
  let ρ : ℕ → ContDiffBump (0 : Event) := fun n => ⟨δ / (n + 1) / 2, δ / (n + 1), by positivity, half_lt_self (by positivity)⟩
  have ρ0 : Tendsto (fun n => (ρ n).rOut) atTop (𝓝 0) := tendsto_const_nhds.div_atTop (tendsto_natCast_atTop_atTop.atTop_add tendsto_const_nhds)
  let u : ℕ → Event → E := fun n => (ρ n).normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] F
  have du : ∀ n, fderiv ℝ (u n) = (ρ n).normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] fderiv ℝ F := fun n => funext fun e => by
    rw [(cF.hasFDerivAt_convolution_right (ContinuousLinearMap.lsmul ℝ ℝ) (ρ n).continuous_normed.locallyIntegrable hF e).fderiv]
    rfl
  obtain ⟨C, hC⟩ := cF.exists_bound_of_continuous hF.continuous
  obtain ⟨C', hC'⟩ := (cF.fderiv ℝ).exists_bound_of_continuous cD
  have near : ∀ {G : Type _} [NormedAddCommGroup G] [NormedSpace ℝ G] [CompleteSpace G] {q : Event → G} {B : ℝ}, Continuous q → (∀ e, ‖q e‖ ≤ B) →
      ∀ n e, ‖((ρ n).normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] q) e‖ ≤ 3 * B := fun {G} _ _ _ {q B} cq hB n e => by
    have k := (ρ n).dist_normed_convolution_le (μ := volume) (x₀ := e) (ε := 2 * B) cq.aestronglyMeasurable fun x _ => (dist_le_norm_add_norm _ _).trans (by linarith [hB x, hB e])
    rw [dist_eq_norm] at k
    have := norm_le_norm_add_norm_sub' (((ρ n).normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] q) e) (q e)
    linarith [hB e]
  refine ⟨u, max (3 * C) (3 * C'), fun n => (ρ n).hasCompactSupport_normed.contDiff_convolution_left _ (ρ n).contDiff_normed hF.continuous.locallyIntegrable, fun n e he => ?_,
    fun n e => ⟨(near hF.continuous hC n e).trans (le_max_left _ _), ?_⟩, fun e => ⟨ContDiffBump.convolution_tendsto_right_of_continuous ρ0 hF.continuous e, ?_⟩⟩
  · by_contra k
    obtain ⟨y, hy, z, hz, rfl⟩ := support_convolution_subset _ (Function.mem_support.2 k)
    rw [(ρ n).support_normed_eq, mem_ball_zero_iff] at hy
    have hz' : z ∈ tube M α β := by by_contra h; exact hz (h0 z h)
    have r1 : ‖y‖ < δ := lt_of_lt_of_le hy (div_le_self hδ.le (by linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]))
    have r2 : ∀ c, |y c| < δ := fun c => lt_of_le_of_lt (norm_le_pi_norm y c) r1
    obtain ⟨t1, t2⟩ := mem_tube.1 hz'
    refine he (mem_tube.2 ⟨?_, fun i => ?_⟩)
    · have := abs_lt.1 (r2 0); simp only [Pi.add_apply]; constructor <;> linarith [t1.1, t1.2, this.1, this.2]
    · have := abs_lt.1 (r2 i.succ); have t := t2 i; simp only [Pi.add_apply]; constructor <;> linarith [t.1, t.2, this.1, this.2]
  · rw [du n]; exact (near cD hC' n e).trans (le_max_right _ _)
  · simp only [du]; exact ContDiffBump.convolution_tendsto_right_of_continuous ρ0 cD e
end

/-- what the action's first change is per event, but for the terms at the places of matter -/
noncomputable def part {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (a : Event → E →L[ℝ] ℝ) (b : Fin 4 → Event → E →L[ℝ] ℝ) (F : Event → E) (e : Event) : ℝ :=
  a e (F e) + ∑ i, b i e (fderiv ℝ F e (Pi.single i 1))

section
variable {k : ℕ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {J : Set ℝ} {A : ℝ}
  {a : Event → E →L[ℝ] ℝ} {b : Fin 4 → Event → E →L[ℝ] ℝ} {c : Fin k → Event → E →L[ℝ] ℝ} {v : Fin k → Event → Space}

/-- a way that fits the box is bounded over a stretch of times -/
lemma far (hA : 0 < A) {v : Event → Space} (cv : ∀ e, e 0 ∈ J → ContinuousAt v e) (gv : Glued A v) {α β : ℝ} (h : Icc α β ⊆ J) : ∃ R, ∀ e, e 0 ∈ Icc α β → ∀ i, |v e i| ≤ R := by
  obtain ⟨R, hR⟩ := (LCC9.brick_compact (L := A) (a := α) (b := β)).exists_bound_of_continuousOn fun e he => (cv e (h (LCC9.mem_brick.1 he).1)).continuousWithinAt
  refine ⟨R, fun e he i => ?_⟩
  have z := (gv.map fun x => max (‖x‖ - R) 0).all hA (t := e 0) (fun z hz hz0 => max_eq_right (by linarith [hR z (LCC9.mem_brick.2 ⟨hz0 ▸ he, hz⟩)])) e rfl
  have z' := (le_max_left (‖v e‖ - R) 0).trans z.le
  exact (PiLp.norm_apply_le (v e) i).trans (by linarith)

/-- the place of the matter that belongs to e goes on with e -/
lemma spot_at {v : Event → Space} {e : Event} (h : ContinuousAt v e) : ContinuousAt (spot v) e := by
  refine continuousAt_pi.2 fun c => ?_
  refine Fin.cases ?_ (fun i => ?_) c
  · exact (continuous_apply 0).continuousAt
  · exact (continuous_apply i.succ).continuousAt.add ((EuclideanSpace.proj (𝕜 := ℝ) i).continuous.continuousAt.comp h)

/-- the action says the same with changes that have just one continuous slope -/
lemma once [CompleteSpace E] (hJ : IsOpen J) (hA : 0 < A)
    (ca : ∀ e, e 0 ∈ J → ContinuousAt a e) (cb : ∀ i e, e 0 ∈ J → ContinuousAt (b i) e) (cc : ∀ j e, e 0 ∈ J → ContinuousAt (c j) e) (cv : ∀ j e, e 0 ∈ J → ContinuousAt (v j) e) (gv : ∀ j, Glued A (v j))
    (W : ∀ f : Event → E, Bump J f → (∫ e, part a b f e) - ∑ j, ∫ e, c j e (f (spot (v j) e)) = 0)
    {F : Event → E} (hF : ContDiff ℝ 1 F) {M α β : ℝ} (hab : Icc α β ⊆ J) (h0 : ∀ e ∉ tube M α β, F e = 0) :
    (∫ e, part a b F e) - ∑ j, ∫ e, c j e (F (spot (v j) e)) = 0 := by
  obtain ⟨δ, δ0, hδ⟩ := widen hJ hab
  obtain ⟨u, C, u1, u2, u3, u4⟩ := smooth_near hF δ0 h0
  have KJ : ∀ e ∈ tube (M + δ) (α - δ) (β + δ), e 0 ∈ J := fun e he => hδ (mem_tube.1 he).1
  have F0 : ∀ e ∉ tube (M + δ) (α - δ) (β + δ), F e = 0 := fun e he => h0 e fun k => he (mem_tube.2
    ⟨⟨by linarith [(mem_tube.1 k).1.1], by linarith [(mem_tube.1 k).1.2]⟩, fun i => ⟨by linarith [((mem_tube.1 k).2 i).1], by linarith [((mem_tube.1 k).2 i).2]⟩⟩)
  have l1 : Tendsto (fun n => ∫ e, part a b (u n) e) atTop (𝓝 (∫ e, part a b F e)) := by
    let g : Event → (E × (Event →L[ℝ] E)) →L[ℝ] ℝ := fun e => (a e).comp (ContinuousLinearMap.fst ℝ E (Event →L[ℝ] E)) +
      ∑ i, (b i e).comp ((ContinuousLinearMap.apply ℝ E (Pi.single i 1 : Event)).comp (ContinuousLinearMap.snd ℝ E (Event →L[ℝ] E)))
    have cg : ∀ e, e 0 ∈ J → ContinuousAt g e := fun e he => ((ca e he).clm_comp continuousAt_const).add (tendsto_finsetSum _ fun i _ => (cb i e he).clm_comp continuousAt_const)
    have eg : ∀ (G : Event → E) e, part a b G e = g e (G e, fderiv ℝ G e) := fun G e => by simp [g, part]
    simp only [eg]
    refine lim (C := C) (tube_compact (M := M + δ) (α := α - δ) (β := β + δ)) (fun e he => (cg e (KJ e he)).continuousWithinAt)
      (fun n => ((u1 n).continuous.prodMk ((u1 n).continuous_fderiv (by simp))).continuousOn)
      (fun n e he => by rw [u2 n e he, flat_out tube_compact.isClosed (u2 n) e he]; rfl) (fun e he => by rw [F0 e he, flat_out tube_compact.isClosed F0 e he]; rfl)
      (fun n e => ?_) fun e => (u4 e).1.prodMk_nhds (u4 e).2
    rw [Prod.norm_def]; exact max_le (u3 n e).1 (u3 n e).2
  have l2 : ∀ j, Tendsto (fun n => ∫ e, c j e (u n (spot (v j) e))) atTop (𝓝 (∫ e, c j e (F (spot (v j) e)))) := fun j => by
    obtain ⟨R, hR⟩ := far hA (cv j) (gv j) hδ
    have KJ' : ∀ e ∈ tube (M + δ + R) (α - δ) (β + δ), e 0 ∈ J := fun e he => hδ (mem_tube.1 he).1
    have out : ∀ e ∉ tube (M + δ + R) (α - δ) (β + δ), spot (v j) e ∉ tube (M + δ) (α - δ) (β + δ) := fun e he k => he (by
      obtain ⟨k1, k2⟩ := mem_tube.1 k
      refine mem_tube.2 ⟨k1, fun i => ?_⟩
      have r := abs_le.1 (hR e k1 i); have k := k2 i
      simp only [spot, Fin.cons_succ] at k
      constructor <;> linarith [r.1, r.2, k.1, k.2])
    exact lim (C := C) (u := fun n e => u n (spot (v j) e)) (tube_compact (M := M + δ + R) (α := α - δ) (β := β + δ)) (fun e he => (cc j e (KJ' e he)).continuousWithinAt)
      (fun n e he => ((u1 n).continuous.continuousAt.comp (spot_at (cv j e (KJ' e he)))).continuousWithinAt) (fun n e he => u2 n _ (out e he)) (fun e he => F0 _ (out e he)) (fun n e => (u3 n _).1) fun e => (u4 _).1
  have l := l1.sub (tendsto_finsetSum Finset.univ fun j _ => l2 j)
  refine tendsto_nhds_unique l ?_
  simp only [fun n => W (u n) ⟨u1 n, HasCompactSupport.intro tube_compact (u2 n), fun e he => KJ e (closure_minimal (fun z hz => by by_contra h; exact hz (u2 n z h)) tube_compact.isClosed he)⟩]
  exact tendsto_const_nhds
end
end LCC13.Weak
