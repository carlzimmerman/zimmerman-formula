import LCC20_Slope
import LCC13_A2
/-! THE VALUES OF ONE SIDE, CARRIED ON WITHOUT A CHANGE. What a field comes to at the moment z along the times O is a function of the place; carried on over all times it has one continuous slope if the field and its slopes in space come to values. Sums over the slices go to the sum of the values. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (Glued cube)

/-- the place of e, at the time z -/
def tl (z : ℝ) (e : Event) : Event := Fin.cons z fun i => e i.succ
/-- the values of f along the times O at the time z, carried on over all times -/
noncomputable def fz (O : Set ℝ) (z : ℝ) (f : Event → ℝ) (e : Event) : ℝ := val O f (tl z e)

section tl
variable {z : ℝ} {e : Event}
@[simp] lemma tl0 : tl z e 0 = z := rfl
@[simp] lemma tls (i : Fin 3) : tl z e i.succ = e i.succ := rfl
lemma tl_of (he : e 0 = z) : tl z e = e := by rw [← he]; exact Fin.cons_self_tail e
lemma tl_cons (s : ℝ) (x : Fin 3 → ℝ) : tl z (Fin.cons s x) = Fin.cons z x := rfl
/-- the slope of `tl`: the part along the slice -/
noncomputable def flat : Event →L[ℝ] Event := ContinuousLinearMap.pi (Fin.cons 0 fun i : Fin 3 => ContinuousLinearMap.proj i.succ)
lemma flat0 (v : Event) : flat v 0 = 0 := rfl
lemma flats (v : Event) (i : Fin 3) : flat v i.succ = v i.succ := rfl
lemma flat_sum (v : Event) : flat v = ∑ c : Fin 3, v c.succ • (Pi.single c.succ 1 : Event) := by
  funext i; refine Fin.cases ?_ (fun j => ?_) i
  · rw [flat0]; simp
  · rw [flats, Finset.sum_apply, Finset.sum_eq_single j]
    · simp
    · intro b _ hb; simp [Fin.succ_inj, hb.symm]
    · intro h; exact absurd (Finset.mem_univ j) h
lemma tl_eq (z : ℝ) : tl z = fun e => flat e + z • (Pi.single 0 1 : Event) := by
  funext e i; refine Fin.cases ?_ (fun j => ?_) i
  · simp [flat0]
  · simp [flats]
lemma tl_slope (z : ℝ) (e : Event) : HasFDerivAt (tl z) flat e := by rw [tl_eq]; exact flat.hasFDerivAt.add_const _
lemma tl_cd (z : ℝ) : ContDiff ℝ ∞ (tl z) := by rw [tl_eq]; exact flat.contDiff.add contDiff_const
lemma tl_cont (z : ℝ) : Continuous (tl z) := (tl_cd z).continuous
end tl

section carry
variable {O : Set ℝ} {z : ℝ} (nO : (𝓝[O] z).NeBot) {f : Event → ℝ}
include nO
lemma fz_at (H : Has O z f) {e : Event} (he : e 0 = z) : Tendsto f (At O e) (𝓝 (fz O z f e)) := by unfold fz; rw [tl_of he]; exact H.val nO he
lemma fz_cont (H : Has O z f) : Continuous (fz O z f) := (H.val_on nO).comp_continuous (tl_cont z) fun _ => rfl
/-- ONE CONTINUOUS SLOPE, and which -/
theorem fz_slope (df : ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → DifferentiableAt ℝ f e) (H : Has O z f) (H' : ∀ c : Fin 3, Has O z (D c.succ f)) :
    ContDiff ℝ 1 (fz O z f) ∧ ∀ e, D 0 (fz O z f) e = 0 ∧ ∀ c : Fin 3, D c.succ (fz O z f) e = fz O z (D c.succ f) e := by
  let G : Event → Event →L[ℝ] ℝ := fun e => ∑ c : Fin 3, fz O z (D c.succ f) e • (ContinuousLinearMap.proj c.succ : Event →L[ℝ] ℝ)
  have cG : Continuous G := continuous_finsetSum _ fun c _ => (fz_cont nO (H' c)).smul continuous_const
  have key : ∀ e, HasFDerivAt (fz O z f) (G e) e := fun e => by
    have cq : Continuous fun p : ℝ × Event => tl p.1 p.2 := continuous_pi fun i => by
      refine Fin.cases ?_ (fun j => ?_) i
      · exact continuous_fst
      · show Continuous fun p : ℝ × Event => p.2 j.succ
        exact (continuous_apply j.succ).comp continuous_snd
    have tq : Tendsto (fun p : ℝ × Event => tl p.1 p.2) (𝓝[O] z ×ˢ 𝓝 e) (At O (tl z e)) := by
      refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
      · exact (cq.tendsto (z, e)).mono_left (by rw [nhds_prod_eq]; exact prod_mono nhdsWithin_le_nhds le_rfl)
      · filter_upwards [tendsto_fst.eventually (self_mem_nhdsWithin (a := z) (s := O))] with p hp; exact hp
    refine hasFDerivAt_of_tendstoUniformlyOnFilter (l := 𝓝[O] z) (f := fun s e => f (tl s e)) (f' := fun s e => ∑ c : Fin 3, D c.succ f (tl s e) • (ContinuousLinearMap.proj c.succ : Event →L[ℝ] ℝ)) (g' := G) ?_ ?_ ?_
    · rw [tendstoUniformlyOnFilter_iff_tendsto]
      refine (Tendsto.prodMk_nhds (x := G e) (y := G e) ((cG.tendsto e).comp tendsto_snd) ?_).mono_right (nhds_le_uniformity _)
      exact tendsto_finsetSum _ fun c _ => (((H' c).val nO (e := tl z e) rfl).comp tq).smul_const _
    · have m : ∀ᶠ p : ℝ × Event in 𝓝[O] z ×ˢ 𝓝 e, ∀ e : Event, e 0 = p.1 → DifferentiableAt ℝ f e := tendsto_fst.eventually df
      filter_upwards [m] with p hp
      have d := (hp (tl p.1 p.2) rfl).hasFDerivAt.comp p.2 (tl_slope p.1 p.2)
      refine d.congr_fderiv ?_
      ext v
      show fderiv ℝ f (tl p.1 p.2) (flat v) = _
      rw [flat_sum, map_sum]
      simp only [map_smul, sum_apply, smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul]
      exact Finset.sum_congr rfl fun c _ => mul_comm _ _
    · refine Eventually.of_forall fun u => ?_
      have : Tendsto (fun s : ℝ => tl s u) (𝓝[O] z) (At O (tl z u)) := cons_at O z fun i => u i.succ
      exact (H.val nO (e := tl z u) rfl).comp this
  refine ⟨contDiff_one_iff_hasFDerivAt.2 ⟨G, cG, key⟩, fun e => ⟨?_, fun c => ?_⟩⟩
  · unfold LCC2.D; rw [(key e).fderiv]
    show (∑ c : Fin 3, fz O z (D c.succ f) e • (ContinuousLinearMap.proj c.succ : Event →L[ℝ] ℝ)) (Pi.single 0 1) = 0
    simp only [sum_apply, smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul]
    exact Finset.sum_eq_zero fun c _ => by simp
  · unfold LCC2.D; rw [(key e).fderiv]
    show (∑ i : Fin 3, fz O z (D i.succ f) e • (ContinuousLinearMap.proj i.succ : Event →L[ℝ] ℝ)) (Pi.single c.succ 1) = _
    simp only [sum_apply, smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul]
    rw [Finset.sum_eq_single c (fun i _ hi => by simp [Fin.succ_inj, hi]) (fun h => absurd (Finset.mem_univ c) h)]; simp; rfl
/-- the box's sides stay glued -/
lemma fz_glue {A : ℝ} (g : Glued A f) (H : Has O z f) : Glued A (fz O z f) := fun e i => by
  have t : tl z (e + A • Pi.single i.succ 1) = tl z e + A • Pi.single i.succ 1 := by
    funext j; refine Fin.cases ?_ (fun l => ?_) j <;> simp
  unfold fz; rw [t]
  have c : ContinuousAt (fun u : Event => u + A • (Pi.single i.succ 1 : Event)) (tl z e) := by fun_prop
  have m := At_map (O := O) c fun u => by simp
  have a := (H.val nO (e := tl z e + A • Pi.single i.succ 1) (by simp)).comp m
  have nb : (At O (tl z e)).NeBot := At_ne (e := tl z e) nO
  exact tendsto_nhds_unique (a.congr fun u => g u i) (H.val nO (e := tl z e) rfl)
omit nO in
/-- SUMS OVER THE SLICES go to the sum of the values -/
theorem sum_lim {A : ℝ} {G G0 : Event → ℝ} (cs : ∀ᶠ s in 𝓝[O] z, Cs s G) (l : ∀ e : Event, e 0 = z → Tendsto G (At O e) (𝓝 (G0 e))) : Tendsto (fun s => Sum A s G) (𝓝[O] z) (𝓝 (Sum A z G0)) := by
  have H : Has O z G := fun e he => ⟨_, l e he⟩
  -- bounded near the slice
  obtain ⟨B, hB⟩ : ∃ B : ℝ, ∀ᶠ s in 𝓝[O] z, ∀ x ∈ cube A, |G (Fin.cons s x)| ≤ B := by
    let p : Set (Fin 3 → ℝ) → Prop := fun C => ∃ B : ℝ, ∀ᶠ s in 𝓝[O] z, ∀ x ∈ C, |G (Fin.cons s x)| ≤ B
    show p (cube A)
    refine (LCC9.cube_compact A).induction_on (p := p) ⟨0, by simp⟩ (fun s t st h => ?_) (fun s t h h' => ?_) fun x hx => ?_
    · obtain ⟨B, h⟩ := h; exact ⟨B, h.mono fun s q x hx => q x (st hx)⟩
    · obtain ⟨B, h⟩ := h; obtain ⟨B', h'⟩ := h'
      refine ⟨max B B', ?_⟩
      filter_upwards [h, h'] with s q q' x hx
      rcases hx with hx | hx
      · exact (q x hx).trans (le_max_left _ _)
      · exact (q' x hx).trans (le_max_right _ _)
    have cq : Continuous fun p : ℝ × (Fin 3 → ℝ) => (Fin.cons p.1 p.2 : Event) := continuous_pi fun i => by
      refine Fin.cases ?_ (fun j => ?_) i
      · exact continuous_fst
      · exact (continuous_apply j).comp continuous_snd
    have tq : Tendsto (fun p : ℝ × (Fin 3 → ℝ) => (Fin.cons p.1 p.2 : Event)) (𝓝[O] z ×ˢ 𝓝 x) (At O (Fin.cons z x)) := by
      refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
      · exact (cq.tendsto (z, x)).mono_left (by rw [nhds_prod_eq]; exact prod_mono nhdsWithin_le_nhds le_rfl)
      · filter_upwards [tendsto_fst.eventually (self_mem_nhdsWithin (a := z) (s := O))] with p hp; exact hp
    have b := ((l (Fin.cons z x) rfl).comp tq).abs.eventually (gt_mem_nhds (lt_add_one |G0 (Fin.cons z x)|))
    obtain ⟨P, hP, Q, hQ, h⟩ := eventually_prod_iff.1 b
    exact ⟨{x | Q x}, mem_nhdsWithin_of_mem_nhds hQ, _, hP.mono fun s hs x hx => (h hs hx).le⟩
  refine tendsto_integral_filter_of_dominated_convergence (fun _ => B) ?_ ?_ (integrableOn_const (LCC9.cube_compact A).measure_lt_top.ne) ?_
  · exact cs.mono fun s hs => hs.cont.aestronglyMeasurable
  · exact hB.mono fun s hs => (ae_restrict_iff' (LCC9.cube_compact A).measurableSet).2 (ae_of_all _ fun x hx => hs x hx)
  · exact ae_of_all _ fun x => (l (Fin.cons z x) rfl).comp (cons_at O z x)
end carry

/-! ### tests carried on -/
section still
variable {A z : ℝ} {φ : Event → ℝ}
/-- a test on the slice z, carried on over all times -/
def still (z : ℝ) (φ : Event → ℝ) (e : Event) : ℝ := φ (tl z e)
lemma still_test (h : Test A z φ) (s : ℝ) : Test A s (still z φ) := by
  refine ⟨fun e _ => ContDiffAt.comp (g := φ) (f := tl z) e (h.c1 _ rfl) ((tl_cd z).contDiffAt.of_le (by simp)), fun e i => ?_⟩
  have t : tl z (e + A • Pi.single i.succ 1) = tl z e + A • Pi.single i.succ 1 := by
    funext j; refine Fin.cases ?_ (fun l => ?_) j <;> simp
  show φ (tl z _) = _; rw [t]; exact h.glue _ i
lemma still_D (h : Test A z φ) (c : Fin 3) (e : Event) : D c.succ (still z φ) e = still z (D c.succ φ) e := by
  have d := (h.d (e := tl z e) rfl).hasFDerivAt.comp e (tl_slope z e)
  show fderiv ℝ (φ ∘ tl z) e (Pi.single c.succ 1) = fderiv ℝ φ (tl z e) (Pi.single c.succ 1)
  rw [d.fderiv]; show fderiv ℝ φ (tl z e) (flat (Pi.single c.succ 1)) = _
  congr 1; funext i; refine Fin.cases ?_ (fun j => ?_) i
  · rw [flat0]; simp
  · rw [flats]
lemma still_at {O : Set ℝ} (h : Test A z φ) {e : Event} (he : e 0 = z) : Tendsto (still z φ) (At O e) (𝓝 (φ e)) := by
  have c : ContinuousAt (still z φ) e := (still_test h z).cs e he
  have := c.tendsto.mono_left (At_le (O := O)); unfold still at this ⊢; rwa [tl_of he] at this
lemma still_dat {O : Set ℝ} (h : Test A z φ) (c : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (D c.succ (still z φ)) (At O e) (𝓝 (D c.succ φ e)) := by
  have q : D c.succ (still z φ) = still z (D c.succ φ) := funext fun e => still_D h c e
  have a : ContinuousAt (still z (D c.succ φ)) e := ContinuousAt.comp (g := D c.succ φ) (f := tl z) (h.ds c.succ _ rfl) (tl_cont z).continuousAt
  rw [q]; have := a.tendsto.mono_left (At_le (O := O)); unfold still at this ⊢; rwa [tl_of he] at this
end still
end LCC20
