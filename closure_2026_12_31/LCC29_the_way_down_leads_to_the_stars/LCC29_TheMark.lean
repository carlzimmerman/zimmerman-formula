import LCC29_Ways

/-!
# LCC29, part 5: one more field can carry it (T5, T6)

A mark is made at the stars, runs up the slope and fades on the way. Where the way down comes to the stars
it is above nil, elsewhere it is nil. With this one field more the rule can be read at the place.
The mark is an addition by hand. It stands in no action.

`F` is any bounded Lipschitz pull, `K` any closed set (the ball of the stars; or the empty set: no stars).

Lean checks mathematics, not nature. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC29
noncomputable section
open Set Filter Topology
open scoped NNReal

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-! ## 1. What a mark is -/

/-- **A mark.** It is 1 at the stars. Along every way down, as long as the stars are not reached, it grows at
the rate `μ`: `d/dt lam = μ lam`. Read up the slope: it fades. And up to the moment of arrival it has no jump.
This is `μ lam = pull · grad lam`, read along the ways (`isMark_of_equation`, `mark_equation`). -/
structure IsMark (F : E → E) (K : Set E) (μ : ℝ) (lam : E → ℝ) : Prop where
  at_stars : ∀ x ∈ K, lam x = 1
  no_jump : ∀ x g, IsWay F x g → ∀ T, 0 ≤ T → (∀ t, 0 ≤ t → t < T → g t ∉ K) →
    ContinuousOn (fun t => lam (g t)) (Icc 0 T)
  runs : ∀ x g, IsWay F x g → ∀ T, 0 < T → (∀ t, 0 ≤ t → t ≤ T → g t ∉ K) →
    HasDerivAt (fun t => lam (g t)) (μ * lam (g T)) T

/-- So along a way down it is an exponential, up to and with the moment of arrival. -/
theorem IsMark.along {F : E → E} {K : Set E} {μ : ℝ} {lam : E → ℝ} (h : IsMark F K μ lam) {x : E}
    {g : ℝ → E} (hg : IsWay F x g) {T : ℝ} (hT : 0 ≤ T) (free : ∀ t, 0 ≤ t → t < T → g t ∉ K) :
    lam (g T) = Real.exp (μ * T) * lam x := by
  rcases hT.eq_or_lt with rfl | hT0
  · simp [hg.start]
  have hc : ContinuousOn (fun t => Real.exp (-(μ * t)) * lam (g t)) (Icc 0 T) :=
    ContinuousOn.mul (by fun_prop) (h.no_jump x g hg T hT free)
  have hd : ∀ t ∈ Ioo 0 T, HasDerivAt (fun t => Real.exp (-(μ * t)) * lam (g t)) 0 t := by
    intro t ht
    have h1 := h.runs x g hg t ht.1 fun u hu hut => free u hu (hut.trans_lt ht.2)
    have h2 : HasDerivAt (fun t => Real.exp (-(μ * t))) (Real.exp (-(μ * t)) * -(μ * 1)) t :=
      (((hasDerivAt_id' t).const_mul μ).fun_neg).exp
    exact (h2.mul h1).congr_deriv (by ring)
  obtain ⟨c, _, hc'⟩ := exists_hasDerivAt_eq_slope _ (fun _ => 0) hT0 hc hd
  have h3 : Real.exp (-(μ * T)) * lam (g T) - Real.exp (-(μ * 0)) * lam (g 0) = 0 := by
    have hne : T - 0 ≠ 0 := by rw [sub_zero]; exact hT0.ne'
    have h4 := hc'.symm
    rw [div_eq_zero_iff] at h4
    exact h4.resolve_right hne
  rw [hg.start, mul_zero, neg_zero, Real.exp_zero, one_mul, sub_eq_zero] at h3
  rw [← h3, ← mul_assoc, ← Real.exp_add]; simp

/-- And what is an exponential along all ways, and 1 at the stars, is a mark. -/
theorem isMark_of_along {F : E → E} {K : Set E} (hK : IsClosed K) {μ : ℝ} {lam : E → ℝ}
    (one : ∀ x ∈ K, lam x = 1)
    (along : ∀ x g, IsWay F x g → ∀ T, 0 ≤ T → (∀ t, 0 ≤ t → t < T → g t ∉ K) →
      lam (g T) = Real.exp (μ * T) * lam x) : IsMark F K μ lam where
  at_stars := one
  no_jump x g hg T hT free := by
    have : ContinuousOn (fun t => Real.exp (μ * t) * lam x) (Icc 0 T) := by fun_prop
    exact this.congr fun t ht => along x g hg t ht.1 fun u hu hut => free u hu (hut.trans_le ht.2)
  runs x g hg T hT free := by
    have h1 : ∀ᶠ t in 𝓝 T, g t ∉ K :=
      (hg.both hT).continuousAt.eventually (hK.isOpen_compl.mem_nhds (free T hT.le (le_refl T)))
    obtain ⟨ε, hε, hb⟩ := Metric.eventually_nhds_iff.1 h1
    have h2 : (fun t => lam (g t)) =ᶠ[𝓝 T] fun t => Real.exp (μ * t) * lam x := by
      filter_upwards [Ioo_mem_nhds hT (show T < T + ε by linarith)] with t ht
      refine along x g hg t ht.1.le fun u hu hut => ?_
      rcases le_total u T with h | h
      · exact free u hu h
      · refine hb ?_
        rw [Real.dist_eq, abs_of_nonneg (by linarith)]; linarith [ht.2]
    have h3 : HasDerivAt (fun t => Real.exp (μ * t) * lam x) (Real.exp (μ * T) * (μ * 1) * lam x) T :=
      (((hasDerivAt_id' T).const_mul μ).exp).mul_const _
    refine (h3.congr_of_eventuallyEq h2).congr_deriv ?_
    rw [along x g hg T hT.le fun u hu hut => free u hu hut.le]; ring

/-- **T5 (e).** A continuous function that is 1 at the stars and outside them has a slope with
`μ lam = pull · grad lam` is a mark. -/
theorem isMark_of_equation {F : E → E} {K : Set E} {μ : ℝ} {lam : E → ℝ} (cont : Continuous lam)
    (one : ∀ x ∈ K, lam x = 1) (slope : ∀ x ∉ K, DifferentiableAt ℝ lam x)
    (equation : ∀ x ∉ K, μ * lam x = fderiv ℝ lam x (F x)) : IsMark F K μ lam where
  at_stars := one
  no_jump x g hg T _ _ := cont.comp_continuousOn (hg.continuousOn.mono fun _ hu => hu.1)
  runs x g hg T hT free := by
    have h0 := free T hT.le (le_refl T)
    rw [equation _ h0]
    exact (slope _ h0).hasFDerivAt.comp_hasDerivAt T (hg.both hT)

/-! ## 2. The time of arrival, and the mark -/

/-- The way down from `x`, if there is one. -/
def wayOf (F : E → E) (x : E) : ℝ → E := by
  classical exact if h : ∃ g, IsWay F x g then h.choose else fun _ => x

/-- **The time of arrival** of the way down from `x` at `K`. -/
def arrival (F : E → E) (K : Set E) (x : E) : ℝ := sInf {t | 0 ≤ t ∧ wayOf F x t ∈ K}

/-- **The mark**: `exp (-μ T)` with `T` the time of arrival; nil where the way down never comes to `K`. -/
def mark (F : E → E) (K : Set E) (μ : ℝ) (x : E) : ℝ := by
  classical exact if ComesTo F x K then Real.exp (-(μ * arrival F K x)) else 0

section complete
variable [CompleteSpace E]

theorem wayOf_isWay {F : E → E} (hF : Tame F) (x : E) : IsWay F x (wayOf F x) := by
  have h := exists_way hF x
  unfold wayOf; rw [dite_eq_left h]; exact h.choose_spec

omit [CompleteSpace E] in
/-- There is a first moment at which the way is in a closed set. -/
theorem first_moment {F : E → E} {K : Set E} (hK : IsClosed K) {x : E} {g : ℝ → E} (hg : IsWay F x g)
    (h : ∃ t, 0 ≤ t ∧ g t ∈ K) : ∃ a, 0 ≤ a ∧ g a ∈ K ∧ ∀ t, 0 ≤ t → t < a → g t ∉ K := by
  set S : Set ℝ := Ici 0 ∩ g ⁻¹' K with hS
  have hSc : IsClosed S := hg.continuousOn.preimage_isClosed_of_isClosed isClosed_Ici hK
  have hSb : BddBelow S := ⟨0, fun t ht => ht.1⟩
  have hSn : S.Nonempty := by obtain ⟨t, h1, h2⟩ := h; exact ⟨t, h1, h2⟩
  have hm := hSc.csInf_mem hSn hSb
  exact ⟨sInf S, hm.1, hm.2, fun t ht hta htK => absurd (csInf_le hSb ⟨ht, htK⟩) (not_le.2 hta)⟩

/-- The time of arrival is what it says: it can be read off any way down from the place. -/
theorem arrival_eq {F : E → E} (hF : Tame F) {K : Set E} {x : E} {g : ℝ → E} (hg : IsWay F x g) {a : ℝ}
    (ha : 0 ≤ a) (hin : g a ∈ K) (free : ∀ t, 0 ≤ t → t < a → g t ∉ K) : arrival F K x = a := by
  have h := wayOf_isWay hF x
  have e : ∀ t, 0 ≤ t → wayOf F x t = g t := fun t ht => h.unique hF hg ht
  refine le_antisymm (csInf_le ⟨0, fun t ht => ht.1⟩ ⟨ha, by rw [e a ha]; exact hin⟩) ?_
  refine le_csInf ⟨a, ha, by rw [e a ha]; exact hin⟩ fun t ht => ?_
  by_contra hlt
  push Not at hlt
  exact free t ht.1 hlt (by rw [← e t ht.1]; exact ht.2)

theorem mark_of_arrival {F : E → E} (hF : Tame F) {K : Set E} {μ : ℝ} {x : E} {g : ℝ → E}
    (hg : IsWay F x g) {a : ℝ} (ha : 0 ≤ a) (hin : g a ∈ K) (free : ∀ t, 0 ≤ t → t < a → g t ∉ K) :
    mark F K μ x = Real.exp (-(μ * a)) := by
  unfold mark
  rw [ite_eq_left ⟨g, hg, a, ha, hin⟩, arrival_eq hF hg ha hin free]

omit [CompleteSpace E] in
theorem mark_of_never {F : E → E} {K : Set E} {μ : ℝ} {x : E} (h : ¬ ComesTo F x K) :
    mark F K μ x = 0 := by
  unfold mark; rw [ite_eq_right h]

/-- The mark along a way down. -/
theorem mark_along {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {μ : ℝ} {x : E} {g : ℝ → E}
    (hg : IsWay F x g) {T : ℝ} (hT : 0 ≤ T) (free : ∀ t, 0 ≤ t → t < T → g t ∉ K) :
    mark F K μ (g T) = Real.exp (μ * T) * mark F K μ x := by
  by_cases h : ∃ t, 0 ≤ t ∧ g t ∈ K
  · obtain ⟨a, ha, hin, hfree⟩ := first_moment hK hg h
    have hTa : T ≤ a := by
      by_contra hlt; push Not at hlt; exact free a ha hlt hin
    have e : T + (a - T) = a := by ring
    have h1 : mark F K μ (g T) = Real.exp (-(μ * (a - T))) := by
      refine mark_of_arrival hF (hg.rest hT) (by linarith) (by rw [e]; exact hin) fun t ht hta => ?_
      exact hfree (T + t) (by linarith) (by linarith)
    rw [h1, mark_of_arrival hF hg ha hin hfree, ← Real.exp_add]
    congr 1; ring
  · have h1 : ¬ ComesTo F x K := fun hc => h ((hg.comesTo_iff hF).1 hc)
    have h2 : ¬ ComesTo F (g T) K := fun hc => by
      obtain ⟨t, ht, h3⟩ := ((hg.rest hT).comesTo_iff hF).1 hc
      exact h ⟨T + t, by linarith, h3⟩
    rw [mark_of_never h1, mark_of_never h2, mul_zero]

/-- **T5 (a): the mark is a mark.** -/
theorem mark_isMark {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) (μ : ℝ) :
    IsMark F K μ (mark F K μ) := by
  refine isMark_of_along hK (fun x hx => ?_) fun x g hg T hT free => mark_along hF hK hg hT free
  have h := wayOf_isWay hF x
  rw [mark_of_arrival hF h (le_refl 0) (by rw [h.start]; exact hx) fun t h0 h1 => absurd h1 (not_lt.2 h0)]
  simp

omit [CompleteSpace E] in
/-- **T5 (c): above nil exactly where the way down comes to the stars.** -/
theorem mark_pos_iff (F : E → E) (K : Set E) (μ : ℝ) (x : E) : 0 < mark F K μ x ↔ ComesTo F x K := by
  by_cases h : ComesTo F x K
  · unfold mark; rw [ite_eq_left h]; exact ⟨fun _ => h, fun _ => Real.exp_pos _⟩
  · rw [mark_of_never h]; exact ⟨fun h0 => absurd h0 (lt_irrefl _), fun h1 => absurd h1 h⟩

theorem mark_between {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {μ : ℝ} (hμ : 0 ≤ μ) (x : E) :
    0 ≤ mark F K μ x ∧ mark F K μ x ≤ 1 := by
  by_cases h : ComesTo F x K
  · have hg := wayOf_isWay hF x
    obtain ⟨a, ha, hin, hfree⟩ := first_moment hK hg ((hg.comesTo_iff hF).1 h)
    rw [mark_of_arrival hF hg ha hin hfree]
    refine ⟨(Real.exp_pos _).le, Real.exp_le_one_iff.2 ?_⟩
    have := mul_nonneg hμ ha; linarith
  · rw [mark_of_never h]; exact ⟨le_refl 0, zero_le_one⟩

/-- **T5 (b): every bounded mark is this one.** -/
theorem IsMark.unique {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {μ : ℝ} (hμ : 0 < μ)
    {lam : E → ℝ} (h : IsMark F K μ lam) {C : ℝ} (bounded : ∀ x, |lam x| ≤ C) : lam = mark F K μ := by
  funext x
  have hg := wayOf_isWay hF x
  by_cases hx : ComesTo F x K
  · obtain ⟨a, ha, hin, hfree⟩ := first_moment hK hg ((hg.comesTo_iff hF).1 hx)
    have h1 := h.along hg ha hfree
    rw [h.at_stars _ hin] at h1
    rw [mark_of_arrival hF hg ha hin hfree, Real.exp_neg]
    exact (eq_inv_of_mul_eq_one_right h1.symm)
  · rw [mark_of_never hx]
    by_contra hne
    have hpos : 0 < |lam x| := abs_pos.2 hne
    have hnever : ∀ t, 0 ≤ t → wayOf F x t ∉ K := fun t ht hin => hx ⟨_, hg, t, ht, hin⟩
    have hC : 0 ≤ C := (abs_nonneg _).trans (bounded x)
    set T := C / (μ * |lam x|) with hT
    have hT0 : 0 ≤ T := by positivity
    have h1 := h.along hg hT0 fun t ht _ => hnever t ht
    have h2 := bounded (wayOf F x T)
    rw [h1, abs_mul, abs_of_pos (Real.exp_pos _)] at h2
    have h3 : μ * T + 1 ≤ Real.exp (μ * T) := Real.add_one_le_exp _
    have h4 : (μ * T + 1) * |lam x| ≤ C := (mul_le_mul_of_nonneg_right h3 hpos.le).trans h2
    have h5 : μ * T * |lam x| = C := by rw [hT]; field_simp
    linarith

omit [CompleteSpace E] in
/-- **T5 (d).** If the pull points inward all over the surface of the star ball, to come to it is to end in
it. -/
theorem comes_iff_leads {F : E → E} {x s : E} {R : ℝ}
    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (F y) (y - s) < 0) :
    ComesTo F x (Metric.closedBall s R) ↔ LeadsTo F x s R := by
  constructor
  · rintro ⟨g, hg, a, ha, hin⟩
    rw [mem_closedBall_iff_norm] at hin
    refine ⟨g, hg, a, ha, fun t hat => ?_⟩
    have h5 := (hg.rest ha).stays hin inward (t := t - a) (by linarith)
    have h6 : a + (t - a) = t := by ring
    simpa only [h6] using h5
  · exact LeadsTo.comesTo

/-- **T5, all together.** `μ > 0`; the pull points inward all over the surface of the star ball. There is one
bounded mark and no other, and at every place: it is above nil if and only if the way down from there leads to
the stars. -/
theorem the_mark_tells {F : E → E} (hF : Tame F) {s : E} {R μ : ℝ} (hμ : 0 < μ)
    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (F y) (y - s) < 0) :
    ∃ lam : E → ℝ, IsMark F (Metric.closedBall s R) μ lam ∧ (∀ x, 0 ≤ lam x ∧ lam x ≤ 1) ∧
      (∀ lam', IsMark F (Metric.closedBall s R) μ lam' → (∃ C, ∀ x, |lam' x| ≤ C) → lam' = lam) ∧
      ∀ x, 0 < lam x ↔ LeadsTo F x s R := by
  have hK : IsClosed (Metric.closedBall s R) := Metric.isClosed_closedBall
  refine ⟨mark F (Metric.closedBall s R) μ, mark_isMark hF hK μ, mark_between hF hK hμ.le, ?_, fun x => ?_⟩
  · rintro lam' h ⟨C, hC⟩; exact h.unique hF hK hμ hC
  · rw [mark_pos_iff, comes_iff_leads inward]

/-- Where the mark has a slope, it obeys the equation `μ lam = pull · grad lam`. -/
theorem mark_equation {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {μ : ℝ} {x : E} (hx : x ∉ K)
    (slope : DifferentiableAt ℝ (mark F K μ) x) : μ * mark F K μ x = fderiv ℝ (mark F K μ) x (F x) := by
  have hg := wayOf_isWay hF x
  set g := wayOf F x with hgd
  have h0 : HasDerivWithinAt g (F x) (Ici 0) 0 := by
    have := hg.down 0 (le_refl 0); rwa [hg.start] at this
  have h1 : HasDerivWithinAt (fun t => mark F K μ (g t)) (fderiv ℝ (mark F K μ) x (F x)) (Ici 0) 0 := by
    have h2 : HasFDerivAt (mark F K μ) (fderiv ℝ (mark F K μ) x) (g 0) := by
      rw [hg.start]; exact slope.hasFDerivAt
    exact h2.comp_hasDerivWithinAt 0 h0
  have h3 : ∀ᶠ t in 𝓝[Ici 0] (0 : ℝ), mark F K μ (g t) = Real.exp (μ * t) * mark F K μ x := by
    have h4 : ∀ᶠ t in 𝓝[Ici 0] (0 : ℝ), g t ∉ K :=
      h0.continuousWithinAt.eventually (hK.isOpen_compl.mem_nhds (by rw [hg.start]; exact hx))
    obtain ⟨ε, hε, hb⟩ := Metric.mem_nhdsWithin_iff.1 h4
    filter_upwards [inter_mem_nhdsWithin (Ici (0 : ℝ)) (Metric.ball_mem_nhds 0 hε)] with t ht
    refine mark_along hF hK hg ht.1 fun u hu hut => hb ⟨?_, hu⟩
    have h5 := ht.2
    rw [Metric.mem_ball, Real.dist_eq, sub_zero] at h5 ⊢
    rw [abs_of_nonneg hu]; exact hut.trans (lt_of_abs_lt h5)
  have h6 : HasDerivWithinAt (fun t => Real.exp (μ * t) * mark F K μ x)
      (Real.exp (μ * 0) * (μ * 1) * mark F K μ x) (Ici 0) 0 :=
    ((((hasDerivAt_id' (0 : ℝ)).const_mul μ).exp).mul_const _).hasDerivWithinAt
  have h7 := h6.congr_of_eventuallyEq h3 (by simp [hg.start])
  have h8 := (uniqueDiffWithinAt_Ici (0 : ℝ)).eq_deriv _ h7 h1
  rw [← h8]; simp

/-! ## 3. In time (T6)

`d u/dt = k (pull · grad u) - ν u` outside `K`, and 1 on `K`. Along a way down, read backward in time, the
left side and the first term on the right together are the change of `u (t - a) (g (k a))` with `a`. -/

/-- A mark that changes with time, `t ≥ 0`. `k > 0`: how fast it runs up the slope. `ν`: how fast it fades. -/
structure IsMarkInTime (F : E → E) (K : Set E) (k ν : ℝ) (u : ℝ → E → ℝ) : Prop where
  at_stars : ∀ t, 0 ≤ t → ∀ x ∈ K, u t x = 1
  no_jump : ∀ x g, IsWay F x g → ∀ t T, 0 ≤ T → T ≤ t → (∀ a, 0 ≤ a → a < T → g (k * a) ∉ K) →
    ContinuousOn (fun a => u (t - a) (g (k * a))) (Icc 0 T)
  runs : ∀ x g, IsWay F x g → ∀ t T, 0 < T → T < t → (∀ a, 0 ≤ a → a ≤ T → g (k * a) ∉ K) →
    HasDerivAt (fun a => u (t - a) (g (k * a))) (ν * u (t - T) (g (k * T))) T

omit [CompleteSpace E] in
theorem IsMarkInTime.along {F : E → E} {K : Set E} {k ν : ℝ} {u : ℝ → E → ℝ} (h : IsMarkInTime F K k ν u)
    {x : E} {g : ℝ → E} (hg : IsWay F x g) {t T : ℝ} (hT : 0 ≤ T) (hTt : T ≤ t)
    (free : ∀ a, 0 ≤ a → a < T → g (k * a) ∉ K) :
    u t x = Real.exp (-(ν * T)) * u (t - T) (g (k * T)) := by
  rcases hT.eq_or_lt with rfl | hT0
  · simp [hg.start]
  have hc : ContinuousOn (fun a => Real.exp (-(ν * a)) * u (t - a) (g (k * a))) (Icc 0 T) :=
    ContinuousOn.mul (by fun_prop) (h.no_jump x g hg t T hT hTt free)
  have hd : ∀ a ∈ Ioo 0 T, HasDerivAt (fun a => Real.exp (-(ν * a)) * u (t - a) (g (k * a))) 0 a := by
    intro a ha
    have h1 := h.runs x g hg t a ha.1 (ha.2.trans_le hTt) fun b hb hba => free b hb (hba.trans_lt ha.2)
    have h2 : HasDerivAt (fun a => Real.exp (-(ν * a))) (Real.exp (-(ν * a)) * -(ν * 1)) a :=
      (((hasDerivAt_id' a).const_mul ν).fun_neg).exp
    exact (h2.mul h1).congr_deriv (by ring)
  obtain ⟨c, _, hc'⟩ := exists_hasDerivAt_eq_slope _ (fun _ => 0) hT0 hc hd
  have h3 : Real.exp (-(ν * T)) * u (t - T) (g (k * T)) - Real.exp (-(ν * 0)) * u (t - 0) (g (k * 0)) = 0 := by
    have hne : T - 0 ≠ 0 := by rw [sub_zero]; exact hT0.ne'
    have h4 := hc'.symm
    rw [div_eq_zero_iff] at h4
    exact h4.resolve_right hne
  simp only [mul_zero, neg_zero, Real.exp_zero, one_mul, sub_zero, hg.start] at h3
  linarith

/-- **T6 (a): where the way down never comes to the stars the mark dies out**, as `exp (-ν t)`. With `K`
empty (the stars are taken away) that is everywhere. -/
theorem dies_out {F : E → E} (hF : Tame F) {K : Set E} {k ν : ℝ} (hk : 0 < k) {u : ℝ → E → ℝ}
    (h : IsMarkInTime F K k ν u) {C : ℝ} (bounded : ∀ x, |u 0 x| ≤ C) {x : E} (never : ¬ ComesTo F x K)
    {t : ℝ} (ht : 0 ≤ t) : |u t x| ≤ C * Real.exp (-(ν * t)) := by
  have hg := wayOf_isWay hF x
  have h1 := h.along hg ht (le_refl t) fun a ha _ hin => never ⟨_, hg, k * a, by positivity, hin⟩
  rw [sub_self] at h1
  rw [h1, abs_mul, abs_of_pos (Real.exp_pos _), mul_comm]
  exact mul_le_mul_of_nonneg_right (bounded _) (Real.exp_pos _).le

/-- **T6 (b): where the way down comes to the stars, the mark is there after a finite time**, and from then on
it is the steady one with `μ = ν / k`. The time is that of the arrival, over `k`. -/
theorem is_there_in_time {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {k ν : ℝ} (hk : 0 < k)
    {u : ℝ → E → ℝ} (h : IsMarkInTime F K k ν u) {x : E} (comes : ComesTo F x K) {t : ℝ}
    (ht : arrival F K x / k ≤ t) : u t x = mark F K (ν / k) x := by
  have hg := wayOf_isWay hF x
  obtain ⟨a, ha, hin, hfree⟩ := first_moment hK hg ((hg.comesTo_iff hF).1 comes)
  rw [arrival_eq hF hg ha hin hfree] at ht
  have e : k * (a / k) = a := by field_simp
  have h1 := h.along hg (T := a / k) (by positivity) ht fun b hb hba =>
    hfree (k * b) (by positivity) (by rw [lt_div_iff₀ hk] at hba; linarith)
  rw [e, h.at_stars _ (by linarith) _ hin, mul_one] at h1
  rw [h1, mark_of_arrival hF hg ha hin hfree]
  congr 1; field_simp

end complete

end
end LCC29
