import LCC20_FirstV
/-! HOW A CUT-OFF'S SLOPE READS A JUMP. A sum over space-time of two parts, the second with the slope of a cut-off around the moment z: as the cut-off is made narrower, the sum goes to that of the first part plus the jump of the second at z, summed over the slice. If a field and its slope in space come to values from one side of z, then the slope of the values is the value of the slopes. Calculus only. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20
open LCC1 LCC2 LCC3 LCC19.Cut
open LCC4 (HasD D_near)

/-- the value of f that is come to along the times O -/
noncomputable def val (O : Set ℝ) {E : Type*} [TopologicalSpace E] (f : Event → E) (e : Event) : E := extendFrom {u : Event | u 0 ∈ O} f e

lemma cons_cont (z : ℝ) : Continuous fun x : Fin 3 → ℝ => (Fin.cons z x : Event) := continuous_pi fun i => by
  refine Fin.cases ?_ (fun j => ?_) i
  · simpa using continuous_const
  · simpa using continuous_apply j

section vals
variable {O : Set ℝ} {z : ℝ} {E E' : Type*} [TopologicalSpace E] [T2Space E] [TopologicalSpace E'] [T2Space E'] (nO : (𝓝[O] z).NeBot)
include nO
lemma clos {e : Event} (he : e 0 = z) : e ∈ closure {u : Event | u 0 ∈ O} := mem_closure_iff_nhdsWithin_neBot.2 (At_ne (by rwa [he]))
lemma val_eq {f : Event → E} {e : Event} (he : e 0 = z) {a : E} (ha : Tendsto f (At O e) (𝓝 a)) : val O f e = a := extendFrom_eq (clos nO he) ha
lemma Has.val {f : Event → E} (H : Has O z f) {e : Event} (he : e 0 = z) : Tendsto f (At O e) (𝓝 (LCC20.val O f e)) := by
  obtain ⟨a, ha⟩ := H e he; rwa [val_eq nO he ha]
omit [T2Space E] in
lemma Has.val_on [RegularSpace E] {f : Event → E} (H : Has O z f) : ContinuousOn (LCC20.val O f) {e : Event | e 0 = z} := continuousOn_extendFrom (fun _ he => clos nO he) H
omit [T2Space E] in
lemma Has.val_slice [RegularSpace E] {f : Event → E} (H : Has O z f) : Continuous fun x : Fin 3 → ℝ => LCC20.val O f (Fin.cons z x) :=
  (H.val_on nO).comp_continuous (cons_cont z) fun _ => rfl
/-- the values are told by what is near -/
lemma val_congr {f g : Event → E} {e : Event} (he : e 0 = z) (H : Has O z g) (q : f =ᶠ[At O e] g) : LCC20.val O f e = LCC20.val O g e := val_eq nO he ((H.val nO he).congr' q.symm)
lemma val_map {f : Event → E} (H : Has O z f) {g : E → E'} {e : Event} (he : e 0 = z) (cg : ContinuousAt g (LCC20.val O f e)) : LCC20.val O (fun u => g (f u)) e = g (LCC20.val O f e) :=
  val_eq nO he (cg.tendsto.comp (H.val nO he))
end vals
/-- along a line of time through one place -/
lemma cons_at (O : Set ℝ) (z : ℝ) (x : Fin 3 → ℝ) : Tendsto (fun t : ℝ => (Fin.cons t x : Event)) (𝓝[O] z) (At O (Fin.cons z x)) := by
  refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
  · have c : Continuous fun t : ℝ => (Fin.cons t x : Event) := continuous_pi fun i => by
      refine Fin.cases ?_ (fun j => ?_) i
      · simp only [Fin.cons_zero]; exact continuous_id
      · simp only [Fin.cons_succ]; exact continuous_const
    exact (c.tendsto z).mono_left nhdsWithin_le_nhds
  · filter_upwards [self_mem_nhdsWithin] with t ht; exact ht

/-! ### what the slope of a cut-off reads -/
/-- near the moment, something that comes to a value from each side is bounded on a bounded piece -/
lemma bdd_near {B : Event → ℝ} {C : Set Event} {z : ℝ} (cC : IsCompact C) (B0 : ∀ e, e ∉ C → B e = 0) (hm : Has (Iio z) z B) (hp : Has (Ioi z) z B) :
    ∃ δ > 0, ∃ G, 0 ≤ G ∧ ∀ e : Event, |e 0 - z| < δ → e 0 ≠ z → |B e| ≤ G := by
  have cS : IsCompact (C ∩ {e : Event | e 0 = z}) := cC.inter_right (isClosed_eq (continuous_apply 0) continuous_const)
  obtain ⟨G, hG⟩ : ∃ G, ∀ᶠ e in 𝓝ˢ (C ∩ {e : Event | e 0 = z}), e 0 ≠ z → |B e| ≤ G := by
    let p : Set Event → Prop := fun S => ∃ G : ℝ, ∀ᶠ e : Event in 𝓝ˢ S, e 0 ≠ z → |B e| ≤ G
    show p _
    refine cS.induction_on (p := p) ⟨0, by simp⟩ (fun s t st h => ?_) (fun s t h h' => ?_) fun a ha => ?_
    · obtain ⟨G, h⟩ := h; exact ⟨G, h.filter_mono (nhdsSet_mono st)⟩
    · obtain ⟨G, h⟩ := h; obtain ⟨G', h'⟩ := h'
      refine ⟨max G G', ?_⟩
      rw [nhdsSet_union, eventually_sup]
      exact ⟨h.mono fun e q r => (q r).trans (le_max_left _ _), h'.mono fun e q r => (q r).trans (le_max_right _ _)⟩
    have a0 : a 0 = z := ha.2
    obtain ⟨m, tm⟩ := hm a a0; obtain ⟨p, tp⟩ := hp a a0
    have b1 := (tm.abs.eventually (gt_mem_nhds (lt_add_one |m|))); have b2 := (tp.abs.eventually (gt_mem_nhds (lt_add_one |p|)))
    unfold At at b1 b2
    rw [eventually_nhdsWithin_iff] at b1 b2
    obtain ⟨U, hU, oU, aU⟩ := mem_nhds_iff.1 (b1.and b2)
    refine ⟨U, mem_nhdsWithin_of_mem_nhds (oU.mem_nhds aU), max (|m| + 1) (|p| + 1), ?_⟩
    rw [oU.nhdsSet_eq, eventually_principal]
    intro e he ne
    obtain ⟨h1, h2⟩ := hU he
    rcases lt_or_gt_of_ne ne with h | h
    · exact (h1 h).le.trans (le_max_left _ _)
    · exact (h2 h).le.trans (le_max_right _ _)
  obtain ⟨V, oV, sV, hV⟩ := (mem_nhdsSet_iff_exists.1 hG)
  have cR : IsCompact (C \ V) := cC.diff oV
  obtain ⟨δ, δ0, hδ⟩ : ∃ δ > 0, ∀ e ∈ C \ V, δ ≤ |e 0 - z| := by
    rcases (C \ V).eq_empty_or_nonempty with h | h
    · exact ⟨1, one_pos, fun e he => by rw [h] at he; exact absurd he (notMem_empty e)⟩
    · obtain ⟨a, ha, q⟩ := cR.exists_isMinOn h (f := fun e : Event => |e 0 - z|) (by fun_prop)
      refine ⟨|a 0 - z|, abs_pos.2 (sub_ne_zero.2 fun r => ha.2 (sV ⟨ha.1, r⟩)), fun e he => q he⟩
  refine ⟨δ, δ0, max G 0, le_max_right _ _, fun e he ne => ?_⟩
  by_cases h : e ∈ C
  · have : e ∈ V := by by_contra q; exact absurd (hδ e ⟨h, q⟩) (not_le.2 he)
    exact (hV this ne).trans (le_max_left _ _)
  · rw [B0 e h, abs_zero]; exact le_max_right _ _

/-- WHAT IS READ: the jump, summed over the slice -/
theorem read_jump {I B : Event → ℝ} {F : ℕ → Event → ℝ} {C : Set Event} {Y : Set ℝ} {z : ℝ} (cC : IsCompact C) (fY : Y.Finite) (hI : Integrable I) (hF : ∀ n, Integrable (F n))
    (cut : ∀ n e, F n e = cof (((n : ℝ) + 1) * (e 0 - z)) * I e + cs z n (e 0) * B e) (cB : ∀ e : Event, e 0 ∉ Y → ContinuousAt B e) (B0 : ∀ e, e ∉ C → B e = 0)
    (hm : Has (Iio z) z B) (hp : Has (Ioi z) z B) :
    Tendsto (fun n => ∫ e, F n e) atTop (𝓝 ((∫ e, I e) + ∫ x : Fin 3 → ℝ, (val (Ioi z) B (Fin.cons z x) - val (Iio z) B (Fin.cons z x)))) := by
  obtain ⟨δ, δ0, G, G0, hG⟩ := bdd_near cC B0 hm hp
  have n1 : (𝓝[<] z).NeBot := inferInstance
  have n2 : (𝓝[>] z).NeBot := inferInstance
  -- may be summed
  have mB : AEStronglyMeasurable B := by
    have oY := off_open fY
    have h : ContinuousOn B {e : Event | e 0 ∉ Y} := fun e he => (cB e he).continuousWithinAt
    have a := h.aestronglyMeasurable (μ := volume) oY.measurableSet
    rwa [Measure.restrict_eq_self_of_ae_mem (s := {e : Event | e 0 ∉ Y}) (ae_off fY)] at a
  have mc : ∀ n : ℕ, AEStronglyMeasurable fun e : Event => cof (((n : ℝ) + 1) * (e 0 - z)) := fun n => (cof_cd.continuous.comp (by fun_prop)).aestronglyMeasurable
  have i1 : ∀ n : ℕ, Integrable fun e : Event => cof (((n : ℝ) + 1) * (e 0 - z)) * I e := fun n => hI.bdd_mul (c := 1) (mc n) (ae_of_all _ fun e => by rw [Real.norm_eq_abs]; exact cof_le _)
  have i2 : ∀ n : ℕ, Integrable fun e : Event => cs z n (e 0) * B e := fun n => ((hF n).sub (i1 n)).congr (ae_of_all _ fun e => by simp only [Pi.sub_apply, cut n e]; ring)
  have sp : ∀ n : ℕ, ∫ e, F n e = (∫ e, cof (((n : ℝ) + 1) * (e 0 - z)) * I e) + ∫ e, cs z n (e 0) * B e := fun n => by
    rw [← integral_add (i1 n) (i2 n)]; exact integral_congr_ae (ae_of_all _ fun e => cut n e)
  simp only [sp]
  -- the first part
  have t1 : Tendsto (fun n : ℕ => ∫ e, cof (((n : ℝ) + 1) * (e 0 - z)) * I e) atTop (𝓝 (∫ e, I e)) := by
    refine tendsto_integral_of_dominated_convergence (fun e => ‖I e‖) (fun n => (i1 n).1) hI.norm (fun n => ae_of_all _ fun e => ?_) ?_
    · rw [norm_mul]; exact mul_le_of_le_one_left (norm_nonneg _) (by rw [Real.norm_eq_abs]; exact cof_le _)
    · filter_upwards [ae_ne z] with e he
      have d : 0 < |e 0 - z| := abs_pos.2 (sub_ne_zero.2 he)
      obtain ⟨n0, hn0⟩ := exists_nat_gt (2 / |e 0 - z|)
      refine tendsto_const_nhds.congr' ?_
      filter_upwards [eventually_ge_atTop n0] with n hn
      rw [cof_far, one_mul]
      have q : (0 : ℝ) < (n : ℝ) + 1 := by positivity
      rw [abs_mul, abs_of_pos q]
      rw [div_lt_iff₀ d] at hn0; have : (n0 : ℝ) ≤ n := by exact_mod_cast hn
      nlinarith
  refine t1.add ?_
  -- the second part, slice by slice
  let γ : ℝ → ℝ := fun t => ∫ x : Fin 3 → ℝ, B (Fin.cons t x)
  have e2 : ∀ n : ℕ, ∫ e, cs z n (e 0) * B e = ∫ t, cs z n t * γ t := fun n => by
    rw [layers (i2 n)]
    refine integral_congr_ae (ae_of_all _ fun t => ?_)
    simp only [Fin.cons_zero]; exact integral_const_mul _ _
  simp only [e2]
  let T : Set (Fin 3 → ℝ) := (fun e : Event => fun i : Fin 3 => e i.succ) '' C
  have cT : IsCompact T := cC.image (by fun_prop)
  have T0 : ∀ t x, x ∉ T → B (Fin.cons t x) = 0 := fun t x hx => B0 _ fun h => hx ⟨_, h, by funext i; simp⟩
  have bT : ∀ t : ℝ, |t - z| < δ → t ≠ z → ∀ x, ‖B (Fin.cons t x)‖ ≤ T.indicator (fun _ => G) x := fun t ht tz x => by
    by_cases h : x ∈ T
    · rw [indicator_of_mem h, Real.norm_eq_abs]; exact hG _ (by simpa using ht) (by simpa using tz)
    · rw [indicator_of_notMem h, T0 t x h, norm_zero]
  have iT : Integrable (T.indicator fun _ : Fin 3 → ℝ => G) := (integrable_indicator_iff cT.measurableSet).2 (integrableOn_const cT.measure_lt_top.ne)
  have mγ : AEStronglyMeasurable γ := by
    have m := (volume_preserving_piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm
    have ec : ∀ p : ℝ × (Fin 3 → ℝ), (MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0).symm p = (Fin.cons p.1 p.2 : Event) := fun p => by
      rw [show p = (p.1, p.2) from rfl, MeasurableEquiv.piFinSuccAbove_symm_apply, Fin.insertNthEquiv_zero]; rfl
    have a := (mB.comp_measurePreserving m).integral_prod_right'
    refine a.congr (ae_of_all _ fun t => ?_)
    exact integral_congr_ae (ae_of_all _ fun x => congrArg B (ec (t, x)))
  have bd : ∀ t, |t - z| < δ → t ≠ z → |γ t| ≤ ∫ x, T.indicator (fun _ => G) x := fun t ht tz => by
    rw [← Real.norm_eq_abs]; exact norm_integral_le_of_norm_le iT (ae_of_all _ (bT t ht tz))
  have near : ∀ O : Set ℝ, (∀ s ∈ O, s ≠ z) → ∀ᶠ t in 𝓝[O] z, |t - z| < δ ∧ t ≠ z ∧ t ∉ Y := fun O hO => by
    have a : ∀ᶠ t in 𝓝[O] z, |t - z| < δ := nhdsWithin_le_nhds ((Metric.ball_mem_nhds z δ0) |> fun h => by filter_upwards [h] with t ht; rwa [Metric.mem_ball, Real.dist_eq] at ht)
    have b : ∀ᶠ t in 𝓝[O] z, t ∉ Y \ {z} := nhdsWithin_le_nhds (((fY.subset sdiff_subset).isClosed.isOpen_compl).mem_nhds fun h => h.2 rfl)
    filter_upwards [a, b, self_mem_nhdsWithin] with t h1 h2 h3
    exact ⟨h1, hO t h3, fun h => h2 ⟨h, hO t h3⟩⟩
  have lim : ∀ O : Set ℝ, (∀ s ∈ O, s ≠ z) → (𝓝[O] z).NeBot → Has O z B → Tendsto γ (𝓝[O] z) (𝓝 (∫ x, val O B (Fin.cons z x))) := fun O hO nO H => by
    refine tendsto_integral_filter_of_dominated_convergence (T.indicator fun _ => G) ?_ ?_ iT (ae_of_all _ fun x => ?_)
    · filter_upwards [near O hO] with t ht
      refine Continuous.aestronglyMeasurable (continuous_iff_continuousAt.2 fun x => ?_)
      exact ContinuousAt.comp (g := B) (f := fun x : Fin 3 → ℝ => (Fin.cons t x : Event)) (cB _ (by simpa using ht.2.2)) (cons_cont t).continuousAt
    · filter_upwards [near O hO] with t ht using ae_of_all _ (bT t ht.1 ht.2.1)
    · exact (H.val nO (by simp)).comp (cons_at O z x)
  have iv : ∀ O : Set ℝ, (𝓝[O] z).NeBot → Has O z B → Integrable fun x : Fin 3 → ℝ => val O B (Fin.cons z x) := fun O nO H => by
    refine (H.val_slice nO).integrable_of_hasCompactSupport (HasCompactSupport.intro cT fun x hx => ?_)
    refine val_eq nO (by simp) (tendsto_const_nhds.congr' ?_)
    have o : {e : Event | (fun i : Fin 3 => e i.succ) ∈ Tᶜ} ∈ 𝓝 (Fin.cons z x : Event) := (cT.isClosed.isOpen_compl.preimage (by fun_prop)).mem_nhds (by simpa using hx)
    filter_upwards [At_le o] with e he
    exact (B0 e fun h => he ⟨e, h, rfl⟩).symm
  rw [integral_sub (iv _ n2 hp) (iv _ n1 hm)]
  exact pick δ0 mγ bd (lim (Iio z) (fun s hs => (show s < z from hs).ne) n1 hm) (lim (Ioi z) (fun s hs => (show z < s from hs).ne') n2 hp)

/-- something without jumps that gives nothing with any bounded smooth function is nothing -/
lemma none_of {g : (Fin 3 → ℝ) → ℝ} (cg : Continuous g) (h : ∀ φ : (Fin 3 → ℝ) → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∫ x, φ x * g x = 0) (x : Fin 3 → ℝ) : g x = 0 := by
  have a := ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume) (cg.locallyIntegrable) fun φ c s => by simpa only [smul_eq_mul] using h φ c s
  exact congrFun (Measure.eq_of_ae_eq (f := g) (g := fun _ => 0) a cg continuous_const) x

/-! ### the slope of the values is the value of the slopes -/
theorem side_slope {f : Event → ℝ} {O : Set ℝ} {z : ℝ} (nO : (𝓝[O] z).NeBot) (c : Fin 3) (df : ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → DifferentiableAt ℝ f e) (h : Has O z f) (h' : Has O z (D c.succ f)) {e : Event} (he : e 0 = z) :
    HasDerivAt (fun r : ℝ => val O f (e + r • (Pi.single c.succ 1 : Event))) (val O (D c.succ f) e) 0 := by
  -- the event e moved to the time s and by r along the slice
  let q : ℝ → ℝ → Event := fun s r => Function.update e 0 s + r • (Pi.single c.succ 1 : Event)
  have q0 : ∀ s r, q s r 0 = s := fun s r => by simp [q]
  have qz : ∀ r, q z r = e + r • (Pi.single c.succ 1 : Event) := fun r => by show Function.update e 0 z + _ = _; rw [← he, Function.update_eq_self]
  have cq : Continuous fun p : ℝ × ℝ => q p.1 p.2 := Continuous.add (f := fun p : ℝ × ℝ => (Function.update e 0 p.1 : Event)) (g := fun p : ℝ × ℝ => p.2 • (Pi.single c.succ 1 : Event)) (continuous_const.update 0 continuous_fst) (continuous_snd.smul continuous_const)
  have tq : ∀ r : ℝ, Tendsto (fun p : ℝ × ℝ => q p.1 p.2) (𝓝[O] z ×ˢ 𝓝 r) (At O (q z r)) := fun r => by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · exact (cq.tendsto (z, r)).mono_left (by rw [nhds_prod_eq]; exact prod_mono nhdsWithin_le_nhds le_rfl)
    · filter_upwards [tendsto_fst.eventually (self_mem_nhdsWithin (a := z) (s := O))] with p hp; show q p.1 p.2 0 ∈ O; rw [q0]; exact hp
  have a := hasDerivAt_of_tendstoUniformlyOnFilter (l := 𝓝[O] z) (x := (0 : ℝ)) (f := fun s r => f (q s r)) (f' := fun s r => D c.succ f (q s r)) (g := fun r => val O f (e + r • (Pi.single c.succ 1 : Event)))
    (g' := fun r => val O (D c.succ f) (e + r • (Pi.single c.succ 1 : Event))) ?_ ?_ ?_
  · simpa using a
  · rw [tendstoUniformlyOnFilter_iff_tendsto]
    refine (Tendsto.prodMk_nhds (x := val O (D c.succ f) e) (y := val O (D c.succ f) e) ?_ ?_).mono_right (nhds_le_uniformity _)
    · have on := h'.val_on nO e he
      have l : Tendsto (fun r : ℝ => e + r • (Pi.single c.succ 1 : Event)) (𝓝 0) (𝓝[{e : Event | e 0 = z}] e) := by
        refine tendsto_nhdsWithin_iff.2 ⟨?_, Eventually.of_forall fun r => by simp [he]⟩
        have : Continuous fun r : ℝ => e + r • (Pi.single c.succ 1 : Event) := by fun_prop
        have := this.tendsto 0; rwa [zero_smul, add_zero] at this
      exact (on.tendsto.comp l).comp tendsto_snd
    · have := (h'.val nO (e := q z 0) (q0 z 0)).comp (tq 0)
      rw [qz, zero_smul, add_zero] at this; exact this
  · have m : ∀ᶠ p : ℝ × ℝ in 𝓝[O] z ×ˢ 𝓝 0, ∀ e : Event, e 0 = p.1 → DifferentiableAt ℝ f e := tendsto_fst.eventually df
    filter_upwards [m] with p hp
    have d := hp (q p.1 p.2) (q0 _ _)
    have l : HasDerivAt (fun r : ℝ => q p.1 r) (Pi.single c.succ 1 : Event) p.2 := (((hasDerivAt_id p.2).smul_const (Pi.single c.succ 1 : Event)).const_add (Function.update e 0 p.1)).congr_deriv (one_smul _ _)
    exact d.hasFDerivAt.comp_hasDerivAt p.2 l
  · refine Eventually.of_forall fun r => ?_
    have a := (h.val nO (e := q z r) (q0 z r)).comp ((tq r).comp (tendsto_id.prodMk (tendsto_const_nhds (x := r))))
    rw [qz] at a; exact a
/-- if the values from both sides are the same, so are the values of the slopes in space -/
theorem slopes_same {f : Event → ℝ} {O O' : Set ℝ} {z : ℝ} (nO : (𝓝[O] z).NeBot) (nO' : (𝓝[O'] z).NeBot) (c : Fin 3) (df : ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → DifferentiableAt ℝ f e) (df' : ∀ᶠ s in 𝓝[O'] z, ∀ e : Event, e 0 = s → DifferentiableAt ℝ f e)
    (h : Has O z f) (h' : Has O' z f) (s : Has O z (D c.succ f)) (s' : Has O' z (D c.succ f)) (q : ∀ e : Event, e 0 = z → val O f e = val O' f e) {e : Event} (he : e 0 = z) : val O (D c.succ f) e = val O' (D c.succ f) e := by
  have a := side_slope nO c df h s he; have b := side_slope nO' c df' h' s' he
  rw [show (fun r : ℝ => val O f (e + r • (Pi.single c.succ 1 : Event))) = fun r => val O' f (e + r • (Pi.single c.succ 1 : Event)) from funext fun r => q _ (by simp [he])] at a
  exact a.unique b

/-! ### both sides together -/
/-- off the moments, near one of them, is before it or after it -/
lemma joins {J Z : Set ℝ} {f : Event → ℝ} {e : Event} (he : e 0 ∈ J ∩ Z) {y : ℝ} (h1 : Before f e y) (h2 : After f e y) : Tendsto f (𝓝[{u : Event | u 0 ∉ Z}] e) (𝓝 y) := by
  have s : 𝓝[{u : Event | u 0 ∉ Z}] e ≤ 𝓝[{u : Event | u 0 < e 0}] e ⊔ 𝓝[{u : Event | e 0 < u 0}] e := by
    rw [← nhdsWithin_union]; refine nhdsWithin_mono _ fun u hu => ?_
    rcases lt_trichotomy (u 0) (e 0) with h | h | h
    · exact Or.inl h
    · exact absurd (by show u 0 ∈ Z; rw [h]; exact he.2) hu
    · exact Or.inr h
  exact (h1.sup h2).mono_left s
lemma parts {J Z : Set ℝ} (ap : LCC19.Apart J Z) {f : Event → ℝ} {e : Event} (he : e 0 ∈ J) {y : ℝ} (h : Tendsto f (𝓝[{u : Event | u 0 ∉ Z}] e) (𝓝 y)) : Before f e y ∧ After f e y := by
  have key : ∀ T : Set ℝ, (∀ t ∈ T, t ≠ e 0) → 𝓝[{u : Event | u 0 ∈ T}] e ≤ 𝓝[{u : Event | u 0 ∉ Z}] e := fun T hT => by
    refine le_inf nhdsWithin_le_nhds (le_principal_iff.2 ?_)
    have a : ∀ᶠ s in 𝓝[≠] (e 0), s ∉ Z := ap _ he
    have b : Tendsto (fun u : Event => u 0) (𝓝[{u : Event | u 0 ∈ T}] e) (𝓝[≠] (e 0)) := tendsto_nhdsWithin_iff.2 ⟨((continuous_apply (0 : Fin 4)).tendsto e).mono_left nhdsWithin_le_nhds, by filter_upwards [self_mem_nhdsWithin] with u hu using hT _ hu⟩
    exact b.eventually a
  exact ⟨h.mono_left (key (Iio (e 0)) fun t (ht : t < e 0) => ht.ne), h.mono_left (key (Ioi (e 0)) fun t (ht : e 0 < t) => ht.ne')⟩
end LCC20
