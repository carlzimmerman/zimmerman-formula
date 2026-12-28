import LCC20_R2b
/-! THE WORLD PASSES THE MOMENTS (R2). From both sides the same values, and the value at the moment is that from before: so no jump. For places of matter: one continuous slope across the moment. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube door)
open LCC10 (Shape Real3 mix qi up sD)

/-! ### calculus across a moment -/
section across
variable {O : Set ℝ} {A z : ℝ} {f : Event → ℝ}
/-- on the slice the values from before stand, and from after one comes to the same: no jump -/
lemma cont_of {E : Type*} [TopologicalSpace E] [T3Space E] {f : Event → E} (h1 : ∀ e : Event, e 0 = z → Tendsto f (At (Iio z) e) (𝓝 (f e))) (h2 : ∀ e : Event, e 0 = z → Tendsto f (At (Ioi z) e) (𝓝 (f e))) {e : Event} (he : e 0 = z) : ContinuousAt f e := by
  have n1 : (𝓝[Iio z] z).NeBot := inferInstance
  have H : Has (Iio z) z f := fun e he => ⟨_, h1 e he⟩
  have q : ∀ u : Event, u 0 = z → val (Iio z) f u = f u := fun u hu => val_eq n1 hu (h1 u hu)
  have c3 : Tendsto f (𝓝[{u : Event | u 0 = z}] e) (𝓝 (f e)) := by
    have a : Tendsto (val (Iio z) f) (𝓝[{u : Event | u 0 = z}] e) (𝓝 (val (Iio z) f e)) := H.val_on n1 e he
    rw [q e he] at a
    exact a.congr' (by filter_upwards [self_mem_nhdsWithin] with u hu using q u hu)
  have s : 𝓝 e ≤ (At (Iio z) e ⊔ 𝓝[{u : Event | u 0 = z}] e) ⊔ At (Ioi z) e := by
    unfold At; rw [← nhdsWithin_union, ← nhdsWithin_union]
    rw [show (({u : Event | u 0 ∈ Iio z} ∪ {u : Event | u 0 = z}) ∪ {u : Event | u 0 ∈ Ioi z}) = univ from eq_univ_of_forall fun u => by
      rcases lt_trichotomy (u 0) z with h | h | h
      · exact Or.inl (Or.inl h)
      · exact Or.inl (Or.inr h)
      · exact Or.inr h, nhdsWithin_univ]
  exact (((h1 e he).sup c3).sup (h2 e he)).mono_left s
/-- a slope, by its four parts -/
lemma slope_sum (f : Event → ℝ) (u : Event) : fderiv ℝ f u = ∑ c : Fin 4, D c f u • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ) := by
  ext v
  have h : v = ∑ c : Fin 4, v c • (Pi.single c 1 : Event) := by
    funext i; rw [Finset.sum_apply]; simp [Pi.single_apply]
  conv_lhs => rw [h]
  rw [map_sum]
  simp only [map_smul, sum_apply, smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul]
  exact Finset.sum_congr rfl fun c _ => mul_comm _ _
/-- ONE CONTINUOUS SLOPE ACROSS THE MOMENT -/
theorem cd_across (c0 : ∀ e : Event, e 0 = z → ContinuousAt f e) (near : ∀ᶠ s in 𝓝[≠] z, ∀ e : Event, e 0 = s → ContDiffAt ℝ 1 f e) (hm : ∀ c, Has (Iio z) z (D c f)) (hp : ∀ c, Has (Ioi z) z (D c f))
    (q : ∀ (c : Fin 4) (e : Event), e 0 = z → val (Ioi z) (D c f) e = val (Iio z) (D c f) e) : (∀ e : Event, e 0 = z → ContDiffAt ℝ 1 f e) ∧ ∀ (c : Fin 4) (e : Event), e 0 = z → D c f e = val (Iio z) (D c f) e := by
  have n1 : (𝓝[Iio z] z).NeBot := inferInstance
  have n2 : (𝓝[Ioi z] z).NeBot := inferInstance
  obtain ⟨δ, δ0, hδ⟩ := Metric.eventually_nhds_iff.1 (eventually_nhdsWithin_iff.1 near)
  have cd : ∀ u : Event, |u 0 - z| < δ → u 0 ≠ z → ContDiffAt ℝ 1 f u := fun u h1 h2 => hδ (by rwa [Real.dist_eq]) h2 u rfl
  let L : Event → Event →L[ℝ] ℝ := fun e => ∑ c : Fin 4, val (Iio z) (D c f) e • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ)
  -- the slope at the moment
  have key : ∀ e : Event, e 0 = z → HasFDerivAt f (L e) e := fun e he => by
    have t1 : Tendsto (fun u => fderiv ℝ f u) (At (Iio z) e) (𝓝 (L e)) := by
      simp only [slope_sum f]; exact tendsto_finsetSum _ fun c _ => ((hm c).val n1 he).smul_const _
    have t2 : Tendsto (fun u => fderiv ℝ f u) (At (Ioi z) e) (𝓝 (L e)) := by
      simp only [slope_sum f]; exact tendsto_finsetSum _ fun c _ => by rw [← q c e he]; exact ((hp c).val n2 he).smul_const _
    let s1 : Set Event := {u | u 0 ∈ Ioo (z - δ / 2) z}
    let s2 : Set Event := {u | u 0 ∈ Ioo z (z + δ / 2)}
    have ct : Continuous fun u : Event => u 0 := continuous_apply 0
    have cx : ∀ a b : ℝ, Convex ℝ {u : Event | u 0 ∈ Ioo a b} := fun a b => (convex_Ioo a b).is_linear_preimage (LinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).isLinear
    have fc : ∀ u : Event, |u 0 - z| < δ → ContinuousAt f u := fun u hu => by
      by_cases h : u 0 = z
      · exact c0 u h
      · exact (cd u hu h).continuousAt
    have cl : ∀ a b : ℝ, ∀ u ∈ closure {u : Event | u 0 ∈ Ioo a b}, u 0 ∈ Icc a b := fun a b u hu =>
      closure_minimal (s := {u : Event | u 0 ∈ Ioo a b}) (t := {u : Event | u 0 ∈ Icc a b}) (fun u hu => ⟨le_of_lt hu.1, le_of_lt hu.2⟩) (isClosed_Icc.preimage ct) hu
    have h1 : HasFDerivWithinAt f (L e) (closure s1) e := by
      refine hasFDerivWithinAt_closure_of_tendsto_fderiv (fun u hu => ?_) (cx _ _) (isOpen_Ioo.preimage ct) (fun u hu => ?_) (t1.mono_left (nhdsWithin_mono _ fun u hu => hu.2))
      · exact ((cd u (by rw [abs_lt]; constructor <;> linarith [hu.1, hu.2]) hu.2.ne).differentiableAt (by simp)).differentiableWithinAt
      · have := cl _ _ u hu; exact (fc u (by rw [abs_lt]; constructor <;> linarith [this.1, this.2])).continuousWithinAt
    have h2 : HasFDerivWithinAt f (L e) (closure s2) e := by
      refine hasFDerivWithinAt_closure_of_tendsto_fderiv (fun u hu => ?_) (cx _ _) (isOpen_Ioo.preimage ct) (fun u hu => ?_) (t2.mono_left (nhdsWithin_mono _ fun u hu => hu.1))
      · exact ((cd u (by rw [abs_lt]; constructor <;> linarith [hu.1, hu.2]) hu.1.ne').differentiableAt (by simp)).differentiableWithinAt
      · have := cl _ _ u hu; exact (fc u (by rw [abs_lt]; constructor <;> linarith [this.1, this.2])).continuousWithinAt
    refine (h1.union h2).hasFDerivAt ?_
    have o : {u : Event | u 0 ∈ Ioo (z - δ / 2) (z + δ / 2)} ∈ 𝓝 e := (isOpen_Ioo.preimage ct).mem_nhds (by show e 0 ∈ Ioo (z - δ / 2) (z + δ / 2); rw [he]; constructor <;> linarith)
    refine mem_of_superset o fun u hu => ?_
    rcases lt_trichotomy (u 0) z with h | h | h
    · exact Or.inl (subset_closure ⟨hu.1, h⟩)
    · exact Or.inl (clos (O := Ioo (z - δ / 2) z) (right_nhdsWithin_Ioo_neBot (by linarith)) h)
    · exact Or.inr (subset_closure ⟨h, hu.2⟩)
  have sl : ∀ (c : Fin 4) (e : Event), e 0 = z → D c f e = val (Iio z) (D c f) e := fun c e he => by
    unfold LCC2.D; rw [(key e he).fderiv]
    show (∑ c : Fin 4, val (Iio z) (D c f) e • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ)) (Pi.single c 1) = _
    simp only [sum_apply, smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul]
    rw [Finset.sum_eq_single c (fun i _ hi => by simp [hi]) (fun h => absurd (Finset.mem_univ c) h)]; simp; rfl
  refine ⟨fun e he => ?_, sl⟩
  have cs : ∀ (c : Fin 4) (u : Event), u 0 = z → ContinuousAt (D c f) u := fun c u hu => by
    refine cont_of (z := z) (fun e he => ?_) (fun e he => ?_) hu
    · rw [sl c e he]; exact (hm c).val n1 he
    · rw [sl c e he, ← q c e he]; exact (hp c).val n2 he
  refine contDiffAt_one_iff.2 ⟨fderiv ℝ f, {u : Event | |u 0 - z| < δ}, ?_, fun u hu => ?_, fun u hu => ?_⟩
  · have o : IsOpen {u : Event | |u 0 - z| < δ} := isOpen_lt (by fun_prop) continuous_const
    exact o.mem_nhds (by show |e 0 - z| < δ; rw [he, sub_self, abs_zero]; exact δ0)
  · by_cases h : u 0 = z
    · refine ContinuousAt.continuousWithinAt ?_
      have : fderiv ℝ f = fun u => ∑ c : Fin 4, D c f u • (ContinuousLinearMap.proj c : Event →L[ℝ] ℝ) := funext fun u => slope_sum f u
      rw [this]; exact tendsto_finsetSum _ fun c _ => (cs c u h).smul continuousAt_const
    · exact ((cd u hu h).continuousAt_fderiv (by simp)).continuousWithinAt
  · by_cases h : u 0 = z
    · exact (key u h).differentiableAt.hasFDerivAt
    · exact ((cd u hu h).differentiableAt (by simp)).hasFDerivAt
/-- near an event of the slice, along the times O: a piece of the slice, and all times near z -/
lemma tube {p : Event → Prop} {x : Fin 3 → ℝ} (h : ∀ᶠ u in At O (Fin.cons z x : Event), p u) : ∃ U ∈ 𝓝 x, ∀ᶠ s in 𝓝[O] z, ∀ x ∈ U, p (Fin.cons s x) := by
  have cq : Continuous fun p : ℝ × (Fin 3 → ℝ) => (Fin.cons p.1 p.2 : Event) := continuous_pi fun i => by
    refine Fin.cases ?_ (fun j => ?_) i
    · exact continuous_fst
    · exact (continuous_apply j).comp continuous_snd
  have tq : Tendsto (fun p : ℝ × (Fin 3 → ℝ) => (Fin.cons p.1 p.2 : Event)) (𝓝[O] z ×ˢ 𝓝 x) (At O (Fin.cons z x)) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · exact (cq.tendsto (z, x)).mono_left (by rw [nhds_prod_eq]; exact prod_mono nhdsWithin_le_nhds le_rfl)
    · filter_upwards [tendsto_fst.eventually (self_mem_nhdsWithin (a := z) (s := O))] with p hp; exact hp
  obtain ⟨P, hP, Q, hQ, h⟩ := eventually_prod_iff.1 (tq.eventually h)
  exact ⟨{x | Q x}, hQ, hP.mono fun s hs x hx => h hs hx⟩
/-- what the glued box tells and holds on the cube holds on all of the slice -/
lemma from_box (hA : 0 < A) {p : Event → Prop} (g : Glued A p) {s : ℝ} (hs : ∀ x ∈ cube A, p (Fin.cons s x)) : ∀ e : Event, e 0 = s → p e := fun e he =>
  of_eq_true (from_cube hA (f := p) (g := fun _ => True) g (fun _ _ => rfl) (t := s) (fun x hx => eq_true (hs x hx)) e he)
/-- what the glued box tells and holds near each event of the slice, on one side, holds on all of the slices near it -/
lemma all_slice (hA : 0 < A) {p : Event → Prop} (g : Glued A p) (h : ∀ e : Event, e 0 = z → ∀ᶠ u in At O e, p u) : ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → p e := by
  let q : Set (Fin 3 → ℝ) → Prop := fun C => ∀ᶠ s in 𝓝[O] z, ∀ x ∈ C, p (Fin.cons s x)
  have m : q (cube A) := by
    refine (LCC9.cube_compact A).induction_on (p := q) (by simp [q]) (fun s t st h => h.mono fun s q x hx => q x (st hx)) (fun s t h h' => ?_) fun x hx => ?_
    · filter_upwards [h, h'] with s q q' x hx
      rcases hx with hx | hx
      · exact q x hx
      · exact q' x hx
    obtain ⟨U, hU, t⟩ := tube (h (Fin.cons z x) rfl)
    exact ⟨U, mem_nhdsWithin_of_mem_nhds hU, t⟩
  exact m.mono fun s hs => from_box hA g hs
/-- the same with some number below 1, if the larger the number the less is asked: one number for all slices near it -/
lemma some_slice (hA : 0 < A) {p : ℝ → Event → Prop} (mono : ∀ c c' e, c ≤ c' → p c e → p c' e) (g : ∀ c, Glued A (p c)) (h : ∀ e : Event, e 0 = z → ∃ c < 1, ∀ᶠ u in At O e, p c u) :
    ∃ c < 1, ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → p c e := by
  let q : Set (Fin 3 → ℝ) → Prop := fun C => ∃ c < 1, ∀ᶠ s in 𝓝[O] z, ∀ x ∈ C, p c (Fin.cons s x)
  have m : q (cube A) := by
    refine (LCC9.cube_compact A).induction_on (p := q) ⟨0, one_pos, by simp⟩ (fun s t st ⟨c, c1, h⟩ => ⟨c, c1, h.mono fun s q x hx => q x (st hx)⟩) (fun s t ⟨c, c1, h⟩ ⟨c', c1', h'⟩ => ⟨max c c', max_lt c1 c1', ?_⟩) fun x hx => ?_
    · filter_upwards [h, h'] with s q q' x hx
      rcases hx with hx | hx
      · exact mono _ _ _ (le_max_left _ _) (q x hx)
      · exact mono _ _ _ (le_max_right _ _) (q' x hx)
    obtain ⟨c, c1, a⟩ := h (Fin.cons z x) rfl
    obtain ⟨U, hU, t⟩ := tube a
    exact ⟨U, mem_nhdsWithin_of_mem_nhds hU, c, c1, t⟩
  obtain ⟨c, c1, m⟩ := m
  exact ⟨c, c1, m.mono fun s hs => from_box hA (g c) hs⟩
/-- so it is bounded on all slices near it -/
lemma bound_slice (hA : 0 < A) (nO : (𝓝[O] z).NeBot) (g : Glued A f) (H : Has O z f) : ∃ B, ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → |f e| ≤ B := by
  obtain ⟨B, hB⟩ := (LCC9.cube_compact A).exists_bound_of_continuousOn (f := fun x : Fin 3 → ℝ => fz O z f (Fin.cons z x)) ((fz_cont nO H).comp (cons_cont z)).continuousOn
  have gz := fz_glue nO g H
  have b : ∀ e : Event, e 0 = z → |fz O z f e| ≤ B := from_box hA (p := fun e => |fz O z f e| ≤ B) (gz.map fun r => (|r| ≤ B : Prop)) hB
  refine ⟨B + 1, all_slice hA (g.map fun r => (|r| ≤ B + 1 : Prop)) fun e he => ?_⟩
  exact ((fz_at nO H he).abs.eventually (gt_mem_nhds (show |fz O z f e| < B + 1 by linarith [b e he]))).mono fun u hu => hu.le
end across
end LCC20
