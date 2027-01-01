import LCC29_TheMark
import LCC29_ToTheStars

/-!
# LCC29, part 6: more on the mark

It has no jump anywhere (with an inward surface of the star ball); without a bound there are others; in time
there is one for every start; round a lone star body it is known in closed form.

Lean checks mathematics, not nature. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC29
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-! ## 1. The mark is a continuous field -/

/-- Inside the star ball, or on its surface, the way is strictly inside at every later time. -/
theorem IsWay.inside_after {F : E → E} {x s : E} {g : ℝ → E} {R : ℝ} (h : IsWay F x g) (h0 : ‖x - s‖ ≤ R)
    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (F y) (y - s) < 0) {t : ℝ} (ht : 0 < t) : ‖g t - s‖ < R := by
  have hR : 0 ≤ R := (norm_nonneg _).trans h0
  refine lt_of_le_of_ne (h.stays h0 inward ht.le) fun he => ?_
  have h1 : HasDerivAt (fun t => ‖g t - s‖ ^ 2) (2 * inner ℝ (F (g t)) (g t - s)) t := by
    have := ((h.both ht).sub_const s).norm_sq
    rwa [real_inner_comm] at this
  have h2 : IsLocalMax (fun t => ‖g t - s‖ ^ 2) t := by
    filter_upwards [Ioi_mem_nhds ht] with u hu
    have h3 := h.stays h0 inward (le_of_lt hu)
    show ‖g u - s‖ ^ 2 ≤ ‖g t - s‖ ^ 2
    rw [he]; exact pow_le_pow_left₀ (norm_nonneg _) h3 2
  have h4 := h2.hasDerivAt_eq_zero h1
  have := inward (g t) he
  linarith

section complete
variable [CompleteSpace E]

/-- Ways down that start close stay close for a while. -/
theorem ways_stay_close {F : E → E} {L : ℝ≥0} (hL : LipschitzWith L F) (hF : Tame F) (x y : E) {t : ℝ}
    (ht : 0 ≤ t) : dist (wayOf F x t) (wayOf F y t) ≤ dist x y * Real.exp (L * t) := by
  have hx := wayOf_isWay hF x
  have hy := wayOf_isWay hF y
  have hc : Icc 0 t ⊆ Ici (0 : ℝ) := fun u hu => hu.1
  have := dist_le_of_trajectories_ODE (v := fun _ q => F q) (K := L) (δ := dist x y) (fun _ => hL)
    (hx.continuousOn.mono hc) (fun u hu => hx.right hu.1) (hy.continuousOn.mono hc)
    (fun u hu => hy.right hu.1) (by rw [hx.start, hy.start]) t ⟨ht, le_refl t⟩
  simpa using this

/-- If a way keeps clear of `K` up to the time `T`, so do the ways that start near it. -/
theorem near_ways_keep_clear {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {x : E} {T : ℝ}
    (clear : ∀ t, 0 ≤ t → t ≤ T → wayOf F x t ∉ K) :
    ∀ᶠ y in 𝓝 x, ∀ t, 0 ≤ t → t ≤ T → wayOf F y t ∉ K := by
  obtain ⟨L, hL⟩ := hF.lip
  have hx := wayOf_isWay hF x
  have hcomp : IsCompact (wayOf F x '' Icc 0 T) :=
    isCompact_Icc.image_of_continuousOn (hx.continuousOn.mono fun u hu => hu.1)
  have hsub : wayOf F x '' Icc 0 T ⊆ Kᶜ := by rintro _ ⟨t, ht, rfl⟩; exact clear t ht.1 ht.2
  obtain ⟨δ, hδ, hthick⟩ := hcomp.exists_thickening_subset_open hK.isOpen_compl hsub
  have hE : 0 < Real.exp (L * T) := Real.exp_pos _
  filter_upwards [Metric.ball_mem_nhds x (div_pos hδ hE)] with y hy t ht htT
  rw [Metric.mem_ball, lt_div_iff₀ hE] at hy
  refine hthick (Metric.mem_thickening_iff.2 ⟨_, ⟨t, ⟨ht, htT⟩, rfl⟩, ?_⟩)
  refine (ways_stay_close hL hF y x ht).trans_lt (lt_of_le_of_lt ?_ hy)
  have h1 : (L : ℝ) * t ≤ L * T := mul_le_mul_of_nonneg_left htT L.2
  exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 h1) dist_nonneg

theorem mark_le_of_clear {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {μ : ℝ} (hμ : 0 ≤ μ) {y : E}
    {T : ℝ} (hT : 0 ≤ T) (clear : ∀ t, 0 ≤ t → t ≤ T → wayOf F y t ∉ K) :
    mark F K μ y ≤ Real.exp (-(μ * T)) := by
  have h1 := mark_along hF hK (μ := μ) (wayOf_isWay hF y) hT fun t ht htT => clear t ht htT.le
  have h2 := (mark_between hF hK hμ (wayOf F y T)).2
  rw [h1] at h2
  rw [Real.exp_neg, ← one_div, le_div_iff₀ (Real.exp_pos _)]; linarith

theorem le_mark_of_in {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {μ : ℝ} (hμ : 0 ≤ μ) {y : E}
    {T : ℝ} (hT : 0 ≤ T) (hin : wayOf F y T ∈ K) : Real.exp (-(μ * T)) ≤ mark F K μ y := by
  have hg := wayOf_isWay hF y
  obtain ⟨a, ha, hain, hfree⟩ := first_moment hK hg ⟨T, hT, hin⟩
  rw [mark_of_arrival hF hg ha hain hfree, Real.exp_le_exp]
  have : a ≤ T := by by_contra hlt; push Not at hlt; exact hfree T hT hlt hin
  have := mul_le_mul_of_nonneg_left this hμ
  linarith

/-- **The mark is a continuous field** on all of space, if the pull points inward all over the surface of the
star ball. Toward the border of the region from which the ways lead to the stars it goes to nil by itself. -/
theorem mark_continuous {F : E → E} (hF : Tame F) {s : E} {R μ : ℝ} (hμ : 0 < μ)
    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (F y) (y - s) < 0) :
    Continuous (mark F (Metric.closedBall s R) μ) := by
  set K := Metric.closedBall s R with hKd
  have hK : IsClosed K := Metric.isClosed_closedBall
  rw [continuous_iff_continuousAt]
  intro x
  have hg := wayOf_isWay hF x
  have hx01 := mark_between hF hK hμ.le x
  refine tendsto_order.2 ⟨fun a hax => ?_, fun b hxb => ?_⟩
  · -- from below
    rcases lt_or_ge a 0 with ha | ha
    · exact Eventually.of_forall fun y => ha.trans_le (mark_between hF hK hμ.le y).1
    have hc : ComesTo F x K := (mark_pos_iff F K μ x).1 (ha.trans_lt hax)
    obtain ⟨τ, hτ, hin, hfree⟩ := first_moment hK hg ((hg.comesTo_iff hF).1 hc)
    rw [mark_of_arrival hF hg hτ hin hfree] at hax
    have hcont : ContinuousAt (fun η : ℝ => Real.exp (-(μ * (τ + η)))) 0 := by fun_prop
    have h1 : ∀ᶠ η in 𝓝 (0 : ℝ), a < Real.exp (-(μ * (τ + η))) := by
      refine hcont.eventually (lt_mem_nhds ?_); simpa using hax
    obtain ⟨ε, hε, hb⟩ := Metric.eventually_nhds_iff.1 h1
    have hη : 0 < ε / 2 := half_pos hε
    have h2 : a < Real.exp (-(μ * (τ + ε / 2))) := hb (by
      rw [Real.dist_eq, sub_zero, abs_of_pos hη]; linarith)
    have hT0 : 0 ≤ τ + ε / 2 := by linarith
    have h3 : ‖wayOf F x (τ + ε / 2) - s‖ < R := by
      rw [hKd, mem_closedBall_iff_norm] at hin
      exact (hg.rest hτ).inside_after hin inward hη
    obtain ⟨L, hL⟩ := hF.lip
    have hE : 0 < Real.exp (L * (τ + ε / 2)) := Real.exp_pos _
    have hgap : 0 < R - ‖wayOf F x (τ + ε / 2) - s‖ := by linarith
    filter_upwards [Metric.ball_mem_nhds x (div_pos hgap hE)] with y hy
    rw [Metric.mem_ball, lt_div_iff₀ hE] at hy
    refine h2.trans_le (le_mark_of_in hF hK hμ.le hT0 ?_)
    rw [hKd, mem_closedBall_iff_norm]
    have h4 := ways_stay_close hL hF y x hT0
    rw [dist_eq_norm] at h4
    have h5 : ‖wayOf F y (τ + ε / 2) - s‖ ≤
        ‖wayOf F y (τ + ε / 2) - wayOf F x (τ + ε / 2)‖ + ‖wayOf F x (τ + ε / 2) - s‖ := by
      have : wayOf F y (τ + ε / 2) - s = (wayOf F y (τ + ε / 2) - wayOf F x (τ + ε / 2))
          + (wayOf F x (τ + ε / 2) - s) := by abel
      rw [this]; exact norm_add_le _ _
    linarith
  · -- from above
    rcases lt_or_ge 1 b with hb | hb
    · exact Eventually.of_forall fun y => (mark_between hF hK hμ.le y).2.trans_lt hb
    have hb0 : 0 < b := hx01.1.trans_lt hxb
    have hlog : Real.log b ≤ 0 := Real.log_nonpos hb0.le hb
    set T0 := -(Real.log b) / μ with hT0
    have hT00 : 0 ≤ T0 := div_nonneg (by linarith) hμ.le
    have e0 : Real.exp (-(μ * T0)) = b := by
      have : -(μ * T0) = Real.log b := by rw [hT0]; field_simp
      rw [this, Real.exp_log hb0]
    have hT : ∃ T, T0 < T ∧ ∀ t, 0 ≤ t → t ≤ T → wayOf F x t ∉ K := by
      by_cases hc : ComesTo F x K
      · obtain ⟨τ, hτ, hin, hfree⟩ := first_moment hK hg ((hg.comesTo_iff hF).1 hc)
        rw [mark_of_arrival hF hg hτ hin hfree, ← e0, gt_iff_lt, Real.exp_lt_exp] at hxb
        have h1 : T0 < τ := by
          by_contra hlt; push Not at hlt
          have := mul_le_mul_of_nonneg_left hlt hμ.le; linarith
        exact ⟨(T0 + τ) / 2, by linarith, fun t ht htT => hfree t ht (by linarith)⟩
      · exact ⟨T0 + 1, by linarith, fun t ht _ hin => hc ⟨_, hg, t, ht, hin⟩⟩
    obtain ⟨T, hT1, hclear⟩ := hT
    have hTn : 0 ≤ T := by linarith
    filter_upwards [near_ways_keep_clear hF hK hclear] with y hy
    refine (mark_le_of_clear hF hK hμ.le hTn hy).trans_lt ?_
    rw [← e0, Real.exp_lt_exp]
    have := mul_lt_mul_of_pos_left hT1 hμ
    linarith

/-! ## 2. Without the bound there are other marks -/

/-- **The bound is needed.** From wherever the way down never comes to the stars, and something pulls: there
is a mark that is 1 there. (It grows without bound on the way to the foot.) -/
theorem other_marks_without_bound {F : E → E} (hF : Tame F) {φ : E → ℝ}
    (hφ : ∀ x, HasGradientAt φ (-(F x)) x) {K : Set E} (hK : IsClosed K) (μ : ℝ) {x0 : E}
    (never : ¬ ComesTo F x0 K) (pulled : F x0 ≠ 0) : ∃ lam, IsMark F K μ lam ∧ lam x0 = 1 := by
  classical
  obtain ⟨L, hL⟩ := hF.lip
  have same : ∀ c c' : ℝ → E, (∀ t, HasDerivAt c (F (c t)) t) → (∀ t, HasDerivAt c' (F (c' t)) t) →
      ∀ t0, c t0 = c' t0 → c = c' := fun c c' h h' t0 h0 =>
    ODE_solution_unique_univ (v := fun _ q => F q) (s := fun _ => univ) (K := L)
      (fun _ => hL.lipschitzOnWith) (fun t => ⟨h t, mem_univ _⟩) (fun t => ⟨h' t, mem_univ _⟩) h0
  have shift : ∀ c : ℝ → E, (∀ t, HasDerivAt c (F (c t)) t) → ∀ a t, HasDerivAt (fun t => c (t + a))
      (F (c (t + a))) t := fun c h a t => (h (t + a)).comp_add_const t a
  obtain ⟨g, hg0, hg⟩ := exists_curve hF x0
  -- something pulls everywhere on the curve
  have hne : ∀ t, F (g t) ≠ 0 := by
    intro t ht
    have h1 : ∀ u, HasDerivAt (fun _ : ℝ => g t) (F ((fun _ : ℝ => g t) u)) u := fun u => by
      simp only [ht]; exact hasDerivAt_const u _
    have h2 := same g (fun _ => g t) hg h1 t rfl
    have h3 : g 0 = g t := congrFun h2 0
    rw [hg0] at h3
    exact pulled (by rw [h3]; exact ht)
  have hinj : Function.Injective g := by
    have h1 : ∀ t, HasDerivAt (fun t => φ (g t)) (-‖F (g t)‖ ^ 2) t := fun t => by
      have h2 := (hφ (g t)).hasFDerivAt.comp_hasDerivAt t (hg t)
      rw [InnerProductSpace.toDual_apply_apply, inner_neg_left, real_inner_self_eq_norm_sq] at h2
      exact h2
    have h3 : StrictAnti (fun t => φ (g t)) := strictAnti_of_deriv_neg fun t => by
      rw [(h1 t).deriv]
      have : 0 < ‖F (g t)‖ := norm_pos_iff.2 (hne t)
      have : 0 < ‖F (g t)‖ ^ 2 := by positivity
      linarith
    exact fun a b hab => h3.injective (by simp only [hab])
  let P : E → Prop := fun y => ∃ t, g t = y ∧ ¬ ComesTo F y K
  let lam : E → ℝ := fun y => if h : P y then Real.exp (μ * h.choose) else mark F K μ y
  have lam_on : ∀ t, ¬ ComesTo F (g t) K → lam (g t) = Real.exp (μ * t) := by
    intro t ht
    have h : P (g t) := ⟨t, rfl, ht⟩
    have h1 : h.choose = t := hinj h.choose_spec.1
    show (if h : P (g t) then Real.exp (μ * h.choose) else mark F K μ (g t)) = _
    rw [dite_eq_left h, h1]
  have lam_off : ∀ y, ¬ P y → lam y = mark F K μ y := fun y hy => by
    show (if h : P y then Real.exp (μ * h.choose) else mark F K μ y) = _
    rw [dite_eq_right hy]
  have inK : ∀ y ∈ K, ComesTo F y K := fun y hy => by
    obtain ⟨c, hc⟩ := exists_way hF y
    exact ⟨c, hc, 0, le_refl 0, by rw [hc.start]; exact hy⟩
  refine ⟨lam, isMark_of_along hK (fun y hy => ?_) (fun x h hh T hT free => ?_), ?_⟩
  · have h1 : ¬ P y := fun ⟨_, _, h2⟩ => h2 (inK y hy)
    rw [lam_off y h1]; exact (mark_isMark hF hK μ).at_stars y hy
  · -- along a way down `h` from `x`
    have later : ComesTo F (h T) K → ComesTo F x K := fun hc => by
      obtain ⟨u, hu, h3⟩ := ((hh.rest hT).comesTo_iff hF).1 hc
      exact ⟨h, hh, T + u, by linarith, h3⟩
    have earlier : ComesTo F x K → ComesTo F (h T) K := fun hc => by
      obtain ⟨u, hu, h3⟩ := (hh.comesTo_iff hF).1 hc
      have hTu : T ≤ u := by by_contra hlt; push Not at hlt; exact free u hu hlt h3
      exact ⟨_, hh.rest hT, u - T, by linarith, by simpa using h3⟩
    by_cases hx : P x
    · obtain ⟨a, ha, hnx⟩ := hx
      have hway : IsWay F x (fun t => g (t + a)) :=
        ⟨by simp only [zero_add]; exact ha, fun t _ => (shift g hg a t).hasDerivWithinAt⟩
      have h1 : h T = g (T + a) := hh.unique hF hway hT
      have h2 : ¬ ComesTo F (g (T + a)) K := by rw [← h1]; exact fun hc => hnx (later hc)
      rw [h1, lam_on _ h2, ← ha, lam_on a (by rw [ha]; exact hnx), ← Real.exp_add]
      congr 1; ring
    · have h1 : ¬ P (h T) := by
        rintro ⟨a, ha, hn⟩
        refine hx ⟨a - T, ?_, fun hc => hn (earlier hc)⟩
        obtain ⟨c, hc0, hc⟩ := exists_curve hF x
        have h2 : c T = h T :=
          (IsWay.unique hF ⟨hc0, fun t _ => (hc t).hasDerivWithinAt⟩ hh hT)
        have h3 := same c (fun t => g (t + (a - T))) hc (shift g hg (a - T)) T (by
          rw [h2, ← ha]; congr 1; ring)
        have h4 := congrFun h3 0
        simp only [zero_add] at h4
        rw [← h4, hc0]
      rw [lam_off _ h1, lam_off _ hx]; exact mark_along hF hK hh hT free
  · have := lam_on 0 (by rw [hg0]; exact never)
    rwa [hg0, mul_zero, Real.exp_zero] at this

/-! ## 3. In time: there is one for every start, and it is the equation -/

/-- The mark in time that starts as `u0` outside the stars. -/
def markInTime (F : E → E) (K : Set E) (k ν : ℝ) (u0 : E → ℝ) (t : ℝ) (x : E) : ℝ := by
  classical exact if ComesTo F x K ∧ arrival F K x ≤ k * t then mark F K (ν / k) x
    else Real.exp (-(ν * t)) * u0 (wayOf F x (k * t))

theorem markInTime_start {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {k ν : ℝ} (u0 : E → ℝ)
    {x : E} (hx : x ∉ K) : markInTime F K k ν u0 0 x = u0 x := by
  have hg := wayOf_isWay hF x
  have h : ¬ (ComesTo F x K ∧ arrival F K x ≤ k * 0) := by
    rintro ⟨hc, ha⟩
    obtain ⟨a, ha0, hin, hfree⟩ := first_moment hK hg ((hg.comesTo_iff hF).1 hc)
    rw [arrival_eq hF hg ha0 hin hfree, mul_zero] at ha
    have : a = 0 := le_antisymm ha ha0
    rw [this, hg.start] at hin; exact hx hin
  unfold markInTime
  rw [ite_eq_right h]; simp [hg.start]

private lemma markInTime_along {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {k ν : ℝ}
    (hk : 0 < k) (u0 : E → ℝ) {x : E} {g : ℝ → E} (hg : IsWay F x g) {t a : ℝ} (ha : 0 ≤ a) (hat : a ≤ t)
    (free : ∀ b, 0 ≤ b → b < a → g (k * b) ∉ K) :
    markInTime F K k ν u0 (t - a) (g (k * a)) = Real.exp (ν * a) * markInTime F K k ν u0 t x := by
  have hka : 0 ≤ k * a := by positivity
  have free' : ∀ u, 0 ≤ u → u < k * a → g u ∉ K := fun u hu hua => by
    have h1 := free (u / k) (by positivity) (by rw [div_lt_iff₀ hk]; linarith)
    have h2 : k * (u / k) = u := by field_simp
    rwa [h2] at h1
  have hr := hg.rest hka
  have key : (ComesTo F (g (k * a)) K ∧ arrival F K (g (k * a)) ≤ k * (t - a)) ↔
      (ComesTo F x K ∧ arrival F K x ≤ k * t) := by
    constructor
    · rintro ⟨hc, h1⟩
      obtain ⟨b, hb, hin, hfree⟩ := first_moment hK hr ((hr.comesTo_iff hF).1 hc)
      rw [arrival_eq hF hr hb hin hfree] at h1
      have h2 : arrival F K x = k * a + b := arrival_eq hF hg (by linarith) hin fun u hu hub => by
        rcases lt_or_ge u (k * a) with h3 | h3
        · exact free' u hu h3
        · have := hfree (u - k * a) (by linarith) (by linarith)
          rwa [show k * a + (u - k * a) = u by ring] at this
      refine ⟨⟨g, hg, k * a + b, by linarith, hin⟩, ?_⟩
      rw [h2]; linarith [show k * (t - a) = k * t - k * a by ring]
    · rintro ⟨hc, h1⟩
      obtain ⟨b, hb, hin, hfree⟩ := first_moment hK hg ((hg.comesTo_iff hF).1 hc)
      have hab : k * a ≤ b := by by_contra hlt; push Not at hlt; exact free' b hb hlt hin
      rw [arrival_eq hF hg hb hin hfree] at h1
      have e : k * a + (b - k * a) = b := by ring
      have h2 : arrival F K (g (k * a)) = b - k * a :=
        arrival_eq hF hr (by linarith) (by rw [e]; exact hin) fun u hu hub =>
          hfree (k * a + u) (by linarith) (by linarith)
      refine ⟨⟨_, hr, b - k * a, by linarith, by rw [e]; exact hin⟩, ?_⟩
      rw [h2]; linarith [show k * (t - a) = k * t - k * a by ring]
  by_cases h : ComesTo F x K ∧ arrival F K x ≤ k * t
  · unfold markInTime
    rw [ite_eq_left h, ite_eq_left (key.2 h), mark_along hF hK hg hka free']
    congr 2; field_simp
  · unfold markInTime
    rw [ite_eq_right h, ite_eq_right fun h' => h (key.1 h')]
    have h1 : wayOf F (g (k * a)) (k * (t - a)) = g (k * a + k * (t - a)) :=
      (wayOf_isWay hF _).unique hF hr (by have : 0 ≤ t - a := by linarith
                                          positivity)
    have h2 : wayOf F x (k * t) = g (k * t) :=
      (wayOf_isWay hF x).unique hF hg (by have : 0 ≤ t := by linarith
                                          positivity)
    rw [h1, h2, show k * a + k * (t - a) = k * t by ring, ← mul_assoc, ← Real.exp_add]
    congr 2; ring

/-- **T6, there is such a mark in time** for every start `u0`. -/
theorem markInTime_is {F : E → E} (hF : Tame F) {K : Set E} (hK : IsClosed K) {k ν : ℝ} (hk : 0 < k)
    (u0 : E → ℝ) : IsMarkInTime F K k ν (markInTime F K k ν u0) where
  at_stars t ht x hx := by
    have hg := wayOf_isWay hF x
    have hin : wayOf F x 0 ∈ K := by rw [hg.start]; exact hx
    have h0 : arrival F K x = 0 :=
      arrival_eq hF hg (le_refl 0) hin fun t h0 h1 => absurd h1 (not_lt.2 h0)
    have h : ComesTo F x K ∧ arrival F K x ≤ k * t :=
      ⟨⟨_, hg, 0, le_refl 0, hin⟩, by rw [h0]; positivity⟩
    unfold markInTime
    rw [ite_eq_left h]; exact (mark_isMark hF hK _).at_stars x hx
  no_jump x g hg t T hT hTt free := by
    have : ContinuousOn (fun a => Real.exp (ν * a) * markInTime F K k ν u0 t x) (Icc 0 T) := by fun_prop
    exact this.congr fun a ha => markInTime_along hF hK hk u0 hg ha.1 (ha.2.trans hTt)
      fun b hb hba => free b hb (hba.trans_le ha.2)
  runs x g hg t T hT hTt free := by
    have h1 : ∀ᶠ a in 𝓝 T, g (k * a) ∉ K := by
      have h2 : ContinuousAt (fun a => g (k * a)) T :=
        ContinuousAt.comp (f := fun a : ℝ => k * a) (hg.both (by positivity : 0 < k * T)).continuousAt
          (by fun_prop)
      exact h2.eventually (hK.isOpen_compl.mem_nhds (free T hT.le (le_refl T)))
    obtain ⟨ε, hε, hb⟩ := Metric.eventually_nhds_iff.1 h1
    have h2 : (fun a => markInTime F K k ν u0 (t - a) (g (k * a))) =ᶠ[𝓝 T]
        fun a => Real.exp (ν * a) * markInTime F K k ν u0 t x := by
      filter_upwards [Ioo_mem_nhds hT (show T < min (T + ε) t from lt_min (by linarith) hTt)] with a ha
      have ha2 := lt_min_iff.1 ha.2
      refine markInTime_along hF hK hk u0 hg ha.1.le ha2.2.le fun b hb0 hba => ?_
      rcases le_total b T with h | h
      · exact free b hb0 h
      · refine hb ?_
        rw [Real.dist_eq, abs_of_nonneg (by linarith)]; linarith [ha2.1]
    have h3 : HasDerivAt (fun a => Real.exp (ν * a) * markInTime F K k ν u0 t x)
        (Real.exp (ν * T) * (ν * 1) * markInTime F K k ν u0 t x) T :=
      (((hasDerivAt_id' T).const_mul ν).exp).mul_const _
    refine (h3.congr_of_eventuallyEq h2).congr_deriv ?_
    rw [markInTime_along hF hK hk u0 hg hT.le hTt.le fun b hb0 hba => free b hb0 hba.le]; ring

omit [CompleteSpace E] in
/-- **The equation in time.** A continuous function of time and place that is 1 at the stars and outside them
has slopes with `d u/dt = k (pull · grad u) - ν u` is a mark in time. -/
theorem isMarkInTime_of_equation {F : E → E} {K : Set E} {k ν : ℝ} (hk : 0 < k) {u : ℝ → E → ℝ}
    (cont : Continuous fun p : ℝ × E => u p.1 p.2) (one : ∀ t, 0 ≤ t → ∀ x ∈ K, u t x = 1)
    (slope : ∀ t x, 0 < t → x ∉ K → DifferentiableAt ℝ (fun p : ℝ × E => u p.1 p.2) (t, x))
    (equation : ∀ t x, 0 < t → x ∉ K → fderiv ℝ (fun p : ℝ × E => u p.1 p.2) (t, x) (1, 0) =
      k * fderiv ℝ (fun p : ℝ × E => u p.1 p.2) (t, x) (0, F x) - ν * u t x) : IsMarkInTime F K k ν u where
  at_stars := one
  no_jump x g hg t T _ _ _ := by
    have h1 : ContinuousOn (fun a : ℝ => g (k * a)) (Icc 0 T) :=
      hg.continuousOn.comp (by fun_prop) fun a ha => by
        have : 0 ≤ k * a := mul_nonneg hk.le ha.1
        exact this
    have h2 : ContinuousOn (fun a : ℝ => (t - a, g (k * a))) (Icc 0 T) :=
      ContinuousOn.prodMk (by fun_prop) h1
    exact cont.comp_continuousOn h2
  runs x g hg t T hT hTt free := by
    have h0 := free T hT.le (le_refl T)
    have h1 : HasDerivAt (fun a : ℝ => g (k * a)) ((k * 1) • F (g (k * T))) T :=
      (hg.both (by positivity : 0 < k * T)).scomp T ((hasDerivAt_id' T).const_mul k)
    have h2 : HasDerivAt (fun a : ℝ => t - a) (-1) T := (hasDerivAt_id' T).const_sub t
    have h3 := (slope (t - T) (g (k * T)) (by linarith) h0).hasFDerivAt.comp_hasDerivAt T (h2.prodMk h1)
    refine h3.congr_deriv ?_
    have e : ((-1 : ℝ), (k * 1) • F (g (k * T))) = (-1 : ℝ) • ((1 : ℝ), (0 : E)) + k • ((0 : ℝ), F (g (k * T))) := by
      simp
    rw [e, map_add, map_smul, map_smul, equation _ _ (by linarith) h0]
    simp only [smul_eq_mul]; ring

omit [CompleteSpace E] in
/-- **A threshold is a time limit.** For `e > 0` the mark is above `e` exactly where the way down comes to `K` before
the time `log (1/e) / μ`. -/
theorem mark_above (F : E → E) (K : Set E) {μ e : ℝ} (hμ : 0 < μ) (he : 0 < e) (x : E) :
    e < mark F K μ x ↔ ComesTo F x K ∧ arrival F K x < Real.log (1 / e) / μ := by
  by_cases h : ComesTo F x K
  · have h1 : mark F K μ x = Real.exp (-(μ * arrival F K x)) := by unfold mark; rw [ite_eq_left h]
    rw [h1, ← Real.log_lt_iff_lt_exp he, lt_div_iff₀ hμ, one_div, Real.log_inv]
    exact ⟨fun h2 => ⟨h, by linarith⟩, fun h2 => by linarith [h2.2]⟩
  · rw [mark_of_never h]
    exact ⟨fun h2 => absurd h2 (not_lt.2 he.le), fun h2 => absurd h2.1 h⟩

/-- **The mark in time is not there before**: with nil at the start outside `K`, it is nil at `x` until the time of
arrival over `k`. -/
theorem not_there_before {F : E → E} (hF : Tame F) {K : Set E} {k ν : ℝ} (hk : 0 < k) {u : ℝ → E → ℝ}
    (h : IsMarkInTime F K k ν u) (start : ∀ y ∉ K, u 0 y = 0) {x : E} {t : ℝ} (ht : 0 ≤ t)
    (early : t < arrival F K x / k) : u t x = 0 := by
  have hg := wayOf_isWay hF x
  have free : ∀ a, 0 ≤ a → a ≤ t → wayOf F x (k * a) ∉ K := fun a ha hat hin => by
    have h1 : arrival F K x ≤ k * a := csInf_le ⟨0, fun t ht => ht.1⟩ ⟨by positivity, hin⟩
    rw [lt_div_iff₀ hk] at early
    have := mul_le_mul_of_nonneg_left hat hk.le
    linarith
  have h1 := h.along hg ht (le_refl t) fun a ha hat => free a ha hat.le
  rw [h1, sub_self, start _ (free t ht (le_refl t)), mul_zero]

end complete

/-! ## 4. How much is left of it far out, and by when it is there -/

/-- In a body whose pieces all lie about `s`, with the mass `m0` inside `R`, the way down from `x` is in the
ball of radius `R` at the time `(r³ - R³) / (3 G m0)` at the latest. -/
theorem round_halo_in_by {G : ℝ} (hG : 0 < G) (b : Body) {s : Space} {R : ℝ} (hR : 0 < R)
    (about : ∀ p ∈ b.stars ++ b.calm, p.c = s) (some_mass : 0 < inside (b.stars ++ b.calm) R) {x : Space}
    (hx : R ≤ ‖x - s‖) : ComesTo (b.pull G) x (Metric.closedBall s R) ∧
      arrival (b.pull G) (Metric.closedBall s R) x ≤
        (‖x - s‖ ^ 3 - R ^ 3) / (3 * (G * inside (b.stars ++ b.calm) R)) := by
  have hT := b.tame hG.le
  have hg := wayOf_isWay hT x
  have e : ∀ y, b.pull G y = pullOf G (b.stars ++ b.calm) y := fun y => by
    rw [pullOf_append]; rfl
  obtain ⟨a, ha, hab, hin⟩ := hg.in_by (s := s) (κ := G * inside (b.stars ++ b.calm) R) (by positivity) hR hx
    (fun y hy => by
      have hr : 0 < ‖y - s‖ := hR.trans_le hy
      have h1 := inside_mono (b.stars ++ b.calm) hR.le hy
      rw [e, pullOf_about G about, kOf_eq_inside, real_inner_smul_left, real_inner_self_eq_norm_sq]
      have h2 : -(G * (inside (b.stars ++ b.calm) ‖y - s‖ / ‖y - s‖ ^ 3)) * ‖y - s‖ ^ 2 * ‖y - s‖ =
          -(G * inside (b.stars ++ b.calm) ‖y - s‖) := by field_simp
      rw [h2]
      have := mul_le_mul_of_nonneg_left h1 hG.le
      linarith)
  have hin' : wayOf (b.pull G) x a ∈ Metric.closedBall s R := mem_closedBall_iff_norm.2 hin
  refine ⟨⟨_, hg, a, ha, hin'⟩, le_trans ?_ hab⟩
  exact csInf_le ⟨0, fun t ht => ht.1⟩ ⟨ha, hin'⟩

/-- **How much of the mark is left far out**: at least `exp (-μ (r³ - R³) / (3 G m0))`. Above nil at every
distance, but small far out unless `μ` is small. -/
theorem mark_far_out {G : ℝ} (hG : 0 < G) (b : Body) {s : Space} {R μ : ℝ} (hR : 0 < R) (hμ : 0 ≤ μ)
    (about : ∀ p ∈ b.stars ++ b.calm, p.c = s) (some_mass : 0 < inside (b.stars ++ b.calm) R) {x : Space}
    (hx : R ≤ ‖x - s‖) :
    Real.exp (-(μ * ((‖x - s‖ ^ 3 - R ^ 3) / (3 * (G * inside (b.stars ++ b.calm) R))))) ≤
      mark (b.pull G) (Metric.closedBall s R) μ x := by
  obtain ⟨hc, ha⟩ := round_halo_in_by hG b hR about some_mass hx
  unfold mark
  rw [ite_eq_left hc, Real.exp_le_exp]
  have := mul_le_mul_of_nonneg_left ha hμ
  linarith

/-- **By when it is there**: in such a halo a mark that starts in any way is the steady one at the time
`(r³ - R³) / (3 k G m0)` at the latest. -/
theorem mark_there_by {G : ℝ} (hG : 0 < G) (b : Body) {s : Space} {R k ν : ℝ} (hR : 0 < R) (hk : 0 < k)
    (about : ∀ p ∈ b.stars ++ b.calm, p.c = s) (some_mass : 0 < inside (b.stars ++ b.calm) R) {x : Space}
    (hx : R ≤ ‖x - s‖) {u : ℝ → Space → ℝ} (h : IsMarkInTime (b.pull G) (Metric.closedBall s R) k ν u) {t : ℝ}
    (ht : (‖x - s‖ ^ 3 - R ^ 3) / (3 * (G * inside (b.stars ++ b.calm) R)) / k ≤ t) :
    u t x = mark (b.pull G) (Metric.closedBall s R) (ν / k) x := by
  obtain ⟨hc, ha⟩ := round_halo_in_by hG b hR about some_mass hx
  exact is_there_in_time (b.tame hG.le) Metric.isClosed_closedBall hk h hc
    ((div_le_div_of_nonneg_right ha hk.le).trans ht)

/-! ## 5. In closed form for a lone star body: the demands of the equations can be met -/

/-- The mark of a lone round star body: `exp (-μ (r³ - R³) / (3 G m))` outside it, 1 inside. -/
def loneMark (G μ : ℝ) (p : Piece) (x : Space) : ℝ :=
  Real.exp (-(μ * (max 0 (‖x - p.c‖ ^ 3 - p.R ^ 3) / (3 * (G * p.mass)))))

/-- It has slopes outside the stars and obeys `μ lam = pull · grad lam` there. -/
theorem loneMark_equation {G μ : ℝ} (hG : 0 < G) (p : Piece) (hm : 0 < p.mass) {x : Space}
    (hx : p.R < ‖x - p.c‖) : DifferentiableAt ℝ (loneMark G μ p) x ∧
      μ * loneMark G μ p x = fderiv ℝ (loneMark G μ p) x ((Body.mk [p] []).pull G x) := by
  have hR := p.edge_pos
  have hr : 0 < ‖x - p.c‖ := hR.trans hx
  have hne : x ≠ p.c := fun h => by rw [h, sub_self, norm_zero] at hr; exact lt_irrefl _ hr
  set f : Space → ℝ := fun y => Real.exp (-(μ * ((‖y - p.c‖ ^ 3 - p.R ^ 3) / (3 * (G * p.mass))))) with hf
  have hloc : loneMark G μ p =ᶠ[𝓝 x] f := by
    have h1 : ∀ᶠ y in 𝓝 x, p.R < ‖y - p.c‖ :=
      (by fun_prop : Continuous fun y : Space => ‖y - p.c‖).continuousAt.eventually (lt_mem_nhds hx)
    filter_upwards [h1] with y hy
    have h2 : 0 ≤ ‖y - p.c‖ ^ 3 - p.R ^ 3 := by have := pow_le_pow_left₀ hR.le hy.le 3; linarith
    show Real.exp _ = Real.exp _
    rw [max_eq_right h2]
  have hd : HasFDerivAt f ((-(μ / (G * p.mass)) * f x * ‖x - p.c‖) • innerSL ℝ (x - p.c)) x := by
    have h1 := (norm_slope hne).pow 3
    have h2 := ((((h1.sub_const (p.R ^ 3)).mul_const ((3 * (G * p.mass))⁻¹)).const_mul μ).fun_neg).exp
    refine (h2.congr_fderiv ?_).congr_of_eventuallyEq (Eventually.of_forall fun y => ?_)
    · ext y
      simp only [hf, smul_apply, smul_eq_mul, nsmul_eq_mul, neg_apply, div_eq_mul_inv]
      push_cast
      field_simp
    · simp only [hf, div_eq_mul_inv]
  have hd' := hd.congr_of_eventuallyEq hloc
  refine ⟨hd'.differentiableAt, ?_⟩
  rw [hd'.fderiv, hloc.self_of_nhds]
  have hp : (Body.mk [p] []).pull G x = p.pull G x := by simp [Body.pull]
  rw [hp, smul_apply, innerSL_apply_apply, smul_eq_mul, real_inner_comm, p.pull_inner_self, p.edge hx.le]
  have hm' : p.M p.R ≠ 0 := hm.ne'
  unfold Piece.mass
  field_simp

theorem loneMark_continuous (G μ : ℝ) (p : Piece) : Continuous (loneMark G μ p) := by
  unfold loneMark; fun_prop

theorem loneMark_one (G μ : ℝ) (p : Piece) {x : Space} (hx : ‖x - p.c‖ ≤ p.R) : loneMark G μ p x = 1 := by
  have h2 : ‖x - p.c‖ ^ 3 - p.R ^ 3 ≤ 0 := by
    have := pow_le_pow_left₀ (norm_nonneg (x - p.c)) hx 3; linarith
  unfold loneMark; rw [max_eq_left h2]; simp

/-- **The mark of a lone round star body in closed form.** So the demands of the equation can be met. -/
theorem mark_of_lone_stars {G μ : ℝ} (hG : 0 < G) (hμ : 0 < μ) (p : Piece) (hm : 0 < p.mass) :
    mark ((Body.mk [p] []).pull G) (Metric.closedBall p.c p.R) μ = loneMark G μ p := by
  have out : ∀ x, x ∉ Metric.closedBall p.c p.R → p.R < ‖x - p.c‖ := fun x hx => by
    rw [mem_closedBall_iff_norm] at hx; exact not_le.1 hx
  refine ((isMark_of_equation (loneMark_continuous G μ p)
    (fun x hx => loneMark_one G μ p (mem_closedBall_iff_norm.1 hx))
    (fun x hx => (loneMark_equation hG p hm (out x hx)).1)
    (fun x hx => (loneMark_equation hG p hm (out x hx)).2)).unique ((Body.mk [p] []).tame hG.le)
    Metric.isClosed_closedBall hμ (C := 1) fun x => ?_).symm
  unfold loneMark
  rw [abs_of_pos (Real.exp_pos _), Real.exp_le_one_iff]
  have h0 := mul_pos hG hm
  have : 0 ≤ μ * (max 0 (‖x - p.c‖ ^ 3 - p.R ^ 3) / (3 * (G * p.mass))) := by positivity
  linarith

/-- The demands of the equation in time can be met too: the same field, standing still, `ν = k μ`. -/
theorem lone_mark_in_time {G μ k : ℝ} (hG : 0 < G) (hk : 0 < k) (p : Piece) (hm : 0 < p.mass) :
    IsMarkInTime ((Body.mk [p] []).pull G) (Metric.closedBall p.c p.R) k (k * μ) (fun _ => loneMark G μ p) := by
  have out : ∀ x, x ∉ Metric.closedBall p.c p.R → p.R < ‖x - p.c‖ := fun x hx => by
    rw [mem_closedBall_iff_norm] at hx; exact not_le.1 hx
  have hd : ∀ (t : ℝ) (x : Space), x ∉ Metric.closedBall p.c p.R → HasFDerivAt (fun q : ℝ × Space => loneMark G μ p q.2)
      ((fderiv ℝ (loneMark G μ p) x).comp (ContinuousLinearMap.snd ℝ ℝ Space)) (t, x) := fun t x hx => by
    exact HasFDerivAt.comp (g := loneMark G μ p) (f := Prod.snd) (t, x)
      (loneMark_equation hG p hm (out x hx)).1.hasFDerivAt hasFDerivAt_snd
  refine isMarkInTime_of_equation hk ((loneMark_continuous G μ p).comp continuous_snd)
    (fun _ _ x hx => loneMark_one G μ p (mem_closedBall_iff_norm.1 hx))
    (fun t x _ hx => (hd t x hx).differentiableAt) fun t x _ hx => ?_
  rw [(hd t x hx).fderiv]
  simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.coe_snd', map_zero]
  rw [← (loneMark_equation hG p hm (out x hx)).2]; ring

/-! ## 6. A galaxy and its torn-off part -/

/-- **One field tells the halo from its torn-off part**, in every body that meets the demands of T2 (f) and of the halo
that stays: above nil within `r₁` of the stars, nil within `ρ` of `p`. -/
theorem the_mark_tells_them_apart {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space}
    {b R r₁ κ ρ : ℝ} (μ : ℝ) (round : ∀ q ∈ stars ++ near, q.c = s) (part : ∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b)
    (hR : 0 < R) (hr : R ≤ r₁) (hκ : 0 < κ) (apart : r₁ + b < ‖p - s‖)
    (stronger : ∀ r, R ≤ r → r ≤ r₁ →
      massOf torn / (‖p - s‖ - r₁ - b) ^ 2 + κ ≤ inside (stars ++ near) r / r ^ 2)
    (hb : 0 < b) (hρ : b ≤ ρ) (clear : ρ + R < ‖p - s‖)
    (bar : inside (stars ++ near) (‖p - s‖ + ρ) * (ρ + b) ^ 3 < massOf torn * (ρ - b) * (‖p - s‖ - ρ) ^ 2) :
    (∀ x, ‖x - s‖ ≤ r₁ → 0 < mark ((Body.mk stars (near ++ torn)).pull G) (Metric.closedBall s R) μ x) ∧
      ∀ x, ‖x - p‖ ≤ ρ → mark ((Body.mk stars (near ++ torn)).pull G) (Metric.closedBall s R) μ x = 0 := by
  refine ⟨fun x hx => ?_, fun x hx => mark_of_never ?_⟩
  · rw [mark_pos_iff]
    exact (halo_that_stays hG round part hR hr hκ apart stronger hx).comesTo
  · rintro ⟨g, hg, t, ht, hin⟩
    rw [mem_closedBall_iff_norm] at hin
    have h := (foot_beside_a_round_galaxy hG round (fun q hq => by
      have h1 := part q hq; have h2 := q.edge_pos; exact ⟨by linarith, by linarith⟩)
      hb.le hρ (by linarith) (by linarith) bar hx hg ht).2
    linarith

end
end LCC29
