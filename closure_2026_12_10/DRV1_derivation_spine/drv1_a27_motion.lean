import Mathlib

/-!
# DRV1 A27, motion: the calculus of the radius of a light ray

Nothing here knows of a metric. `Motion` lists what is used of a light ray: r' = w, w' = L (r - 3M)/r^4,
w^2 = E^2 - (1 - 2M/r) L/r^2, bounds on c = k^T, and that the ray does not end as long as r stays between two positive
numbers and c stays bounded. From this: falling in (`falls`), turning (`turns`), winding down (`winds`), close in (`close`).
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A27
open Filter Set
open scoped Topology

/-- what is used of a light ray: radius r, its rate w, c = k^T; E is the energy, L the square of the angular momentum. -/
structure Motion (M E L : ℝ) (J : Set ℝ) (r w c : ℝ → ℝ) : Prop where
  hM : 0 < M
  hL : 0 ≤ L
  op : IsOpen J
  pc : IsPreconnected J
  h0 : (0:ℝ) ∈ J
  pos : ∀ s ∈ J, 0 < r s
  dr : ∀ s ∈ J, HasDerivAt r (w s) s
  dw : ∀ s ∈ J, HasDerivAt w (L * (r s - 3 * M) / r s ^ 4) s
  en : ∀ s ∈ J, w s ^ 2 = E ^ 2 - (1 - 2 * M / r s) * L / r s ^ 2
  dc : ∀ s ∈ J, ∃ d, HasDerivAt c d s ∧ d ≤ 3 / 2 * (1 + 2 * M / r s) * L / r s ^ 3
  cE : ∀ s ∈ J, 3 * M < r s → c s ≤ 6 * E
  right : ∀ T, 0 < T → Ico 0 T ⊆ J → ∀ r1 r2 C : ℝ, 0 < r1 →
    (∀ s ∈ Ico 0 T, r1 ≤ r s ∧ r s ≤ r2 ∧ c s ≤ C) → T ∈ J
  left : ∀ T, 0 < T → Ioc (-T) 0 ⊆ J → ∀ r1 r2 C : ℝ, 0 < r1 →
    (∀ s ∈ Ioc (-T) 0, r1 ≤ r s ∧ r s ≤ r2 ∧ c s ≤ C) → -T ∈ J

/-! ## helpers -/

lemma up {J : Set ℝ} (hJ : J.OrdConnected) {f f' : ℝ → ℝ} (hf : ∀ t ∈ J, HasDerivAt f (f' t) t) {C a b : ℝ}
    (ha : a ∈ J) (hb : b ∈ J) (hab : a ≤ b) (h : ∀ t ∈ Icc a b, f' t ≤ C) : f b - f a ≤ C * (b - a) := by
  have sub := hJ.out ha hb
  refine (convex_Icc a b).image_sub_le_mul_sub_of_deriv_le
    (fun t ht => (hf t (sub ht)).continuousAt.continuousWithinAt) (fun t ht => ?_) (fun t ht => ?_)
    a (left_mem_Icc.mpr hab) b (right_mem_Icc.mpr hab) hab
  · exact (hf t (sub (interior_subset ht))).differentiableAt.differentiableWithinAt
  · rw [(hf t (sub (interior_subset ht))).deriv]; exact h t (interior_subset ht)

lemma dn {J : Set ℝ} (hJ : J.OrdConnected) {f f' : ℝ → ℝ} (hf : ∀ t ∈ J, HasDerivAt f (f' t) t) {C a b : ℝ}
    (ha : a ∈ J) (hb : b ∈ J) (hab : a ≤ b) (h : ∀ t ∈ Icc a b, C ≤ f' t) : C * (b - a) ≤ f b - f a := by
  have := up hJ (f := fun t => -f t) (f' := fun t => -f' t) (C := -C) (fun t ht => (hf t ht).neg) ha hb hab
    fun t ht => neg_le_neg (h t ht)
  linarith

lemma first_gap {J : Set ℝ} (op : IsOpen J) (h0 : (0:ℝ) ∈ J) {T : ℝ} (hT : 0 ≤ T) (hTJ : T ∉ J) :
    ∃ S, 0 < S ∧ S ≤ T ∧ Ico 0 S ⊆ J ∧ S ∉ J := by
  have hc : IsClosed (Ici 0 ∩ Jᶜ) := isClosed_Ici.inter op.isClosed_compl
  have hb : BddBelow (Ici 0 ∩ Jᶜ) := ⟨0, fun t ht => ht.1⟩
  have hm := hc.csInf_mem ⟨T, hT, hTJ⟩ hb
  refine ⟨sInf (Ici 0 ∩ Jᶜ), lt_of_le_of_ne hm.1 fun e => hm.2 (e ▸ h0), csInf_le hb ⟨hT, hTJ⟩, fun t ht => ?_, hm.2⟩
  by_contra h
  exact notMem_of_lt_csInf ht.2 hb ⟨ht.1, h⟩

lemma first_gap_left {J : Set ℝ} (op : IsOpen J) (h0 : (0:ℝ) ∈ J) {T : ℝ} (hT : 0 ≤ T) (hTJ : -T ∉ J) :
    ∃ S, 0 < S ∧ S ≤ T ∧ Ioc (-S) 0 ⊆ J ∧ -S ∉ J := by
  obtain ⟨S, hS, hST, sub, hSJ⟩ := first_gap (J := Neg.neg ⁻¹' J) (op.preimage continuous_neg) (by simpa using h0) hT hTJ
  refine ⟨S, hS, hST, fun t ht => ?_, hSJ⟩
  have : -(-t) ∈ J := sub (show -t ∈ Ico 0 S from ⟨by linarith [ht.2], by linarith [ht.1]⟩)
  rwa [neg_neg] at this

/-- a function whose rate is at most a continuous multiple of its own size has no zero if it is not zero at 0. -/
lemma no_zero_left {J : Set ℝ} (hJ : J.OrdConnected) (h0 : (0:ℝ) ∈ J) {f f' g : ℝ → ℝ}
    (hf : ∀ t ∈ J, HasDerivAt f (f' t) t) (hg : ContinuousOn g J) (hb : ∀ t ∈ J, |f' t| ≤ g t * |f t|) (hn : f 0 ≠ 0)
    {s : ℝ} (hs : s ∈ J) (hs0 : s ≤ 0) : f s ≠ 0 := by
  intro e
  have sub := hJ.out hs h0
  obtain ⟨C, hC⟩ := isCompact_Icc.exists_bound_of_continuousOn (hg.mono sub)
  refine hn (eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right (K := C) (a := s) (b := 0)
    (fun t ht => (hf t (sub ht)).continuousAt.continuousWithinAt)
    (fun t ht => (hf t (sub (Ico_subset_Icc_self ht))).hasDerivWithinAt) e (fun t ht => ?_) 0 (right_mem_Icc.mpr hs0))
  have ht' := Ico_subset_Icc_self ht
  rw [Real.norm_eq_abs, Real.norm_eq_abs]
  exact (hb t (sub ht')).trans (mul_le_mul_of_nonneg_right ((le_abs_self _).trans (hC t ht')) (abs_nonneg _))

lemma no_zero {J : Set ℝ} (hJ : J.OrdConnected) (h0 : (0:ℝ) ∈ J) {f f' g : ℝ → ℝ}
    (hf : ∀ t ∈ J, HasDerivAt f (f' t) t) (hg : ContinuousOn g J) (hb : ∀ t ∈ J, |f' t| ≤ g t * |f t|) (hn : f 0 ≠ 0) :
    ∀ s ∈ J, f s ≠ 0 := by
  intro s hs
  rcases le_total s 0 with h | h
  · exact no_zero_left hJ h0 hf hg hb hn hs h
  · have := no_zero_left (J := Neg.neg ⁻¹' J) (f := fun t => f (-t)) (f' := fun t => -f' (-t)) (g := fun t => g (-t))
      (hJ.preimage_anti fun a b hab => neg_le_neg hab) (by simpa using h0)
      (fun t ht => by simpa [Function.comp_def] using (hf (-t) ht).scomp t (hasDerivAt_neg t))
      (hg.comp continuous_neg.continuousOn fun t ht => ht) (fun t ht => by simpa using hb (-t) ht) (by simpa using hn)
      (s := -s) (by simpa using hs) (by linarith)
    simpa using this

section
variable {M E L : ℝ} {J : Set ℝ} {r w c : ℝ → ℝ}

lemma Motion.oc (m : Motion M E L J r w c) : J.OrdConnected := m.pc.ordConnected
lemma Motion.cr (m : Motion M E L J r w c) : ContinuousOn r J := fun s hs => (m.dr s hs).continuousAt.continuousWithinAt
lemma Motion.cw (m : Motion M E L J r w c) : ContinuousOn w J := fun s hs => (m.dw s hs).continuousAt.continuousWithinAt

lemma Motion.neg_of_ne (m : Motion M E L J r w c) (h : ∀ s ∈ J, w s ≠ 0) (w0 : w 0 < 0) : ∀ s ∈ J, w s < 0 := by
  intro s hs
  by_contra hn
  obtain ⟨t, ht, e⟩ := m.pc.intermediate_value m.h0 hs m.cw ⟨w0.le, not_lt.mp hn⟩
  exact h t ht e

lemma Motion.above (m : Motion M E L J r w c) (h : ∀ s ∈ J, r s ≠ 3 * M) (far : 3 * M < r 0) : ∀ s ∈ J, 3 * M < r s := by
  intro s hs
  by_contra hn
  obtain ⟨t, ht, e⟩ := m.pc.intermediate_value hs m.h0 m.cr ⟨not_lt.mp hn, far.le⟩
  exact h t ht e

/-- outside 3M the radius changes at most at the rate E. -/
lemma Motion.speed (m : Motion M E L J r w c) (hE : 0 < E) {s : ℝ} (hs : s ∈ J) (h3 : 3 * M < r s) :
    -E ≤ w s ∧ w s ≤ E := by
  have hM := m.hM
  have hr := m.pos s hs
  have h1 : 2 * M / r s ≤ 1 := by rw [div_le_one hr]; linarith
  have h2 : 0 ≤ (1 - 2 * M / r s) * L / r s ^ 2 :=
    div_nonneg (mul_nonneg (by linarith) m.hL) (by positivity)
  exact abs_le.mp (abs_le_of_sq_le_sq (by rw [m.en s hs]; linarith) hE.le)

/-- a ray that stays outside 3M never ends, either way. -/
lemma Motion.whole (m : Motion M E L J r w c) (hE : 0 < E) (far : ∀ s ∈ J, 3 * M < r s) : J = univ := by
  have hM := m.hM
  have hw : ∀ s ∈ J, -E ≤ w s ∧ w s ≤ E := fun s hs => m.speed hE hs (far s hs)
  refine eq_univ_of_forall fun T => ?_
  by_contra hT
  rcases le_total 0 T with h | h
  · obtain ⟨S, hS, -, sub, hSJ⟩ := first_gap m.op m.h0 h hT
    refine hSJ (m.right S hS sub (3 * M) (r 0 + E * S) (6 * E) (by linarith) fun s hs => ?_)
    have hsJ := sub hs
    have := up m.oc m.dr m.h0 hsJ hs.1 fun t ht => (hw t (m.oc.out m.h0 hsJ ht)).2
    exact ⟨(far s hsJ).le, by nlinarith [hs.2], m.cE s hsJ (far s hsJ)⟩
  · obtain ⟨S, hS, -, sub, hSJ⟩ := first_gap_left (T := -T) m.op m.h0 (by linarith) (by rwa [neg_neg])
    refine hSJ (m.left S hS sub (3 * M) (r 0 + E * S) (6 * E) (by linarith) fun s hs => ?_)
    have hsJ := sub hs
    have := dn m.oc m.dr hsJ m.h0 hs.2 fun t ht => (hw t (m.oc.out hsJ m.h0 ht)).1
    exact ⟨(far s hsJ).le, by nlinarith [hs.1], m.cE s hsJ (far s hsJ)⟩

/-- a ray whose radius falls at least at a constant rate ends at the centre. -/
lemma Motion.fall (m : Motion M E L J r w c) {a : ℝ} (ha : 0 < a) (h : ∀ s ∈ J, 0 ≤ s → w s ≤ -a) :
    ∃ S, 0 < S ∧ Ico 0 S ⊆ J ∧ S ∉ J ∧ Tendsto r (𝓝[<] S) (𝓝 0) := by
  have hM := m.hM
  have r0 := m.pos 0 m.h0
  have hT : r 0 / a ∉ J := fun hT => by
    have h1 := up m.oc m.dr m.h0 hT (by positivity) fun t ht => h t (m.oc.out m.h0 hT ht) ht.1
    have h2 := m.pos _ hT
    have h3 : a * (r 0 / a) = r 0 := by field_simp
    nlinarith
  obtain ⟨S, hS, -, sub, hSJ⟩ := first_gap m.op m.h0 (by positivity : 0 ≤ r 0 / a) hT
  have anti : ∀ s1 ∈ Ico 0 S, ∀ s2 ∈ Ico 0 S, s1 ≤ s2 → r s2 ≤ r s1 := fun s1 h1 s2 h2 h12 => by
    have := up m.oc m.dr (sub h1) (sub h2) h12 (C := 0) fun t ht => by
      linarith [h t (m.oc.out (sub h1) (sub h2) ht) (h1.1.trans ht.1)]
    linarith
  have key : ∀ ε > 0, ∃ s1 ∈ Ico 0 S, r s1 < ε := by
    intro ε hε
    by_contra hn
    push Not at hn
    refine hSJ (m.right S hS sub ε (r 0) (c 0 + 3 / 2 * (1 + 2 * M / ε) * L / ε ^ 3 * S) hε fun s hs => ?_)
    refine ⟨hn s hs, anti 0 ⟨le_rfl, hS⟩ s hs hs.1, ?_⟩
    have hd : ∀ t ∈ J, HasDerivAt c (deriv c t) t := fun t ht => by
      obtain ⟨d, hd, -⟩ := m.dc t ht; exact hd.differentiableAt.hasDerivAt
    have h1 := up m.oc hd m.h0 (sub hs) hs.1 (C := 3 / 2 * (1 + 2 * M / ε) * L / ε ^ 3) fun t ht => by
      have ht' : t ∈ Ico 0 S := ⟨ht.1, ht.2.trans_lt hs.2⟩
      obtain ⟨d, hd, hle⟩ := m.dc t (sub ht')
      rw [hd.deriv]
      refine hle.trans ?_
      have hL := m.hL
      have hrt := hn t ht'
      gcongr
    have h2 : 0 ≤ 3 / 2 * (1 + 2 * M / ε) * L / ε ^ 3 := by have := m.hL; positivity
    nlinarith [hs.2]
  refine ⟨S, hS, sub, hSJ, tendsto_order.2 ⟨fun b hb => ?_, fun ε hε => ?_⟩⟩
  · filter_upwards [Ico_mem_nhdsLT hS] with s hs using hb.trans (m.pos s (sub hs))
  · obtain ⟨s1, h1, hlt⟩ := key ε hε
    filter_upwards [Ico_mem_nhdsLT h1.2] with s hs
    exact (anti s1 h1 s ⟨h1.1.trans hs.1, hs.2⟩ hs.1).trans_lt hlt

lemma Motion.anti_on (m : Motion M E L J r w c) {A : Set ℝ} (hA : Convex ℝ A) (sub : A ⊆ J)
    (h : ∀ s ∈ interior A, w s < 0) : StrictAntiOn r A :=
  strictAntiOn_of_deriv_neg hA (m.cr.mono sub) fun s hs => by
    rw [(m.dr s (sub (interior_subset hs))).deriv]; exact h s hs

lemma Motion.mono_on (m : Motion M E L J r w c) {A : Set ℝ} (hA : Convex ℝ A) (sub : A ⊆ J)
    (h : ∀ s ∈ interior A, 0 < w s) : StrictMonoOn r A :=
  strictMonoOn_of_deriv_pos hA (m.cr.mono sub) fun s hs => by
    rw [(m.dr s (sub (interior_subset hs))).deriv]; exact h s hs

/-- if the radius falls at least at the rate a > 0 all through the past, it comes from infinity. -/
lemma Motion.past (m : Motion M E L J r w c) (sub : Iic 0 ⊆ J) {a : ℝ} (ha : 0 < a) (h : ∀ s ≤ 0, w s ≤ -a) :
    Tendsto r atBot atTop := by
  refine tendsto_atTop_mono' _ (f₁ := fun s => r 0 + -a * s) ?_
    (tendsto_atTop_add_const_left _ _ (tendsto_id.const_mul_atBot_of_neg (by linarith)))
  filter_upwards [Iic_mem_atBot (0:ℝ)] with s hs
  have := up m.oc m.dr (sub hs) m.h0 hs fun t ht => h t ht.2
  linarith

/-! ## the four cases -/

/-- below the edge, L < 27 M^2 E^2: the ray comes from infinity, falls all the way and ends at the centre. -/
theorem Motion.falls (m : Motion M E L J r w c) (hE : 0 < E) (h : L < 27 * M ^ 2 * E ^ 2) (far : 3 * M < r 0)
    (w0 : w 0 < 0) : ∃ S, 0 < S ∧ J = Iio S ∧ StrictAntiOn r (Iio S) ∧ Tendsto r atBot atTop ∧
      Tendsto r (𝓝[<] S) (𝓝 0) := by
  have hM := m.hM
  have hL := m.hL
  have hp : 0 < E ^ 2 - L / (27 * M ^ 2) := by
    rw [sub_pos, div_lt_iff₀ (by positivity)]; linarith
  obtain ⟨a, a0, a2⟩ : ∃ a, 0 < a ∧ a ^ 2 = E ^ 2 - L / (27 * M ^ 2) :=
    ⟨_, Real.sqrt_pos.mpr hp, Real.sq_sqrt hp.le⟩
  have hw2 : ∀ s ∈ J, a ^ 2 ≤ w s ^ 2 := fun s hs => by
    have hr := m.pos s hs
    have e : w s ^ 2 - a ^ 2 = L * (r s - 3 * M) ^ 2 * (r s + 6 * M) / (27 * M ^ 2 * r s ^ 3) := by
      rw [m.en s hs, a2]; field_simp; ring
    have : 0 ≤ L * (r s - 3 * M) ^ 2 * (r s + 6 * M) / (27 * M ^ 2 * r s ^ 3) := by positivity
    linarith
  have hneg := m.neg_of_ne (fun s hs e => by have := hw2 s hs; rw [e] at this; nlinarith) w0
  have hle : ∀ s ∈ J, w s ≤ -a := fun s hs => by
    have h1 := abs_le_of_sq_le_sq (hw2 s hs |>.trans_eq (neg_sq (w s)).symm) (by linarith [hneg s hs])
    linarith [le_abs_self a]
  obtain ⟨S, hS, sub, hSJ, lim⟩ := m.fall a0 fun s hs _ => hle s hs
  have past : Iic 0 ⊆ J := by
    intro T hT
    by_contra hTJ
    obtain ⟨S', hS', -, sub', hSJ'⟩ :=
      first_gap_left (T := -T) m.op m.h0 (by linarith [mem_Iic.mp hT]) (by rwa [neg_neg])
    have h3 : ∀ s ∈ J, s ≤ 0 → 3 * M < r s := fun s hs hs0 => by
      have := up m.oc m.dr hs m.h0 hs0 (C := 0) fun t ht => (hneg t (m.oc.out hs m.h0 ht)).le
      linarith
    refine hSJ' (m.left S' hS' sub' (3 * M) (r 0 + E * S') (6 * E) (by linarith) fun s hs => ?_)
    have hsJ := sub' hs
    have h2 := dn m.oc m.dr hsJ m.h0 hs.2 (C := -E) fun t ht => by
      have htJ := m.oc.out hsJ m.h0 ht
      exact (m.speed hE htJ (h3 t htJ ht.2)).1
    exact ⟨(h3 s hsJ hs.2).le, by nlinarith [hs.1], m.cE s hsJ (h3 s hsJ hs.2)⟩
  have hJ : J = Iio S := by
    ext s
    refine ⟨fun hs => ?_, fun hs => ?_⟩
    · by_contra hn
      exact hSJ (m.oc.out m.h0 hs ⟨hS.le, not_lt.mp hn⟩)
    · rcases le_or_gt s 0 with h0 | h0
      · exact past h0
      · exact sub ⟨h0.le, hs⟩
  exact ⟨S, hS, hJ, m.anti_on (convex_Iio S) hJ.ge fun s hs => hneg s (hJ.ge (interior_subset hs)),
    m.past past a0 fun s hs => hle s (past hs), lim⟩

/-- above the edge, L > 27 M^2 E^2: it turns once, outside 3M, and comes from infinity and goes there. -/
theorem Motion.turns (m : Motion M E L J r w c) (hE : 0 < E) (h : 27 * M ^ 2 * E ^ 2 < L) (far : 3 * M < r 0)
    (w0 : w 0 < 0) : J = univ ∧ ∃ s1, 0 < s1 ∧ 3 * M < r s1 ∧ StrictAntiOn r (Iic s1) ∧ StrictMonoOn r (Ici s1) ∧
      Tendsto r atBot atTop ∧ Tendsto r atTop atTop := by
  have hM := m.hM
  have hL : 0 < L := lt_of_le_of_lt (by positivity) h
  have ne3 : ∀ s ∈ J, r s ≠ 3 * M := fun s hs e => by
    have h1 := m.en s hs
    rw [e] at h1
    have h2 : (1 - 2 * M / (3 * M)) * L / (3 * M) ^ 2 = L / (27 * M ^ 2) := by field_simp; ring
    have h3 : E ^ 2 < L / (27 * M ^ 2) := by rw [lt_div_iff₀ (by positivity)]; linarith
    nlinarith [sq_nonneg (w s)]
  have out := m.above ne3 far
  have hJ := m.whole hE out
  subst hJ
  have hu : ∀ s : ℝ, s ∈ (univ : Set ℝ) := mem_univ
  have wmono : StrictMono w := strictMono_of_deriv_pos fun s => by
    rw [(m.dw s (hu s)).deriv]
    have h1 := out s (hu s)
    have hr := m.pos s (hu s)
    exact div_pos (mul_pos hL (by linarith)) (by positivity)
  have ex : ∃ s, 0 < s ∧ 0 ≤ w s := by
    by_contra hn
    push Not at hn
    have r0 := m.pos 0 (hu 0)
    have hle : ∀ s, 0 ≤ s → r s ≤ r 0 := fun s hs => by
      have := up m.oc m.dr m.h0 (hu s) hs (C := 0) fun t ht => by
        rcases eq_or_lt_of_le ht.1 with e | e
        · rw [← e]; exact w0.le
        · exact (hn t e).le
      linarith
    obtain ⟨δ, δ0, hδ⟩ : ∃ δ, 0 < δ ∧ ∀ s, 0 ≤ s → δ ≤ r s - 3 * M := by
      refine ⟨M * (L - 27 * M ^ 2 * E ^ 2) / (E ^ 2 * (27 * M ^ 2 + 9 * M * r 0 + r 0 ^ 2)),
        div_pos (mul_pos hM (by linarith)) (by positivity), fun s hs => ?_⟩
      have h1 := out s (hu s)
      have h2 := hle s hs
      have hr := m.pos s (hu s)
      have h3 : (r s - 2 * M) * L ≤ E ^ 2 * r s ^ 3 := by
        have h4 : 0 ≤ E ^ 2 - (1 - 2 * M / r s) * L / r s ^ 2 := by rw [← m.en s (hu s)]; positivity
        have e : (E ^ 2 - (1 - 2 * M / r s) * L / r s ^ 2) * r s ^ 3 = E ^ 2 * r s ^ 3 - (r s - 2 * M) * L := by
          field_simp
        have := mul_nonneg h4 (pow_pos hr 3).le
        linarith
      rw [div_le_iff₀ (by positivity)]
      have h6 : 0 ≤ r s - 3 * M := by linarith
      have h7 : r s - 3 * M ≤ r 0 := by linarith
      have h5 : M * (L - 27 * M ^ 2 * E ^ 2) ≤
          (r s - 3 * M) * (E ^ 2 * (27 * M ^ 2 + 9 * M * (r s - 3 * M) + (r s - 3 * M) ^ 2)) := by
        nlinarith [mul_nonneg h6 hL.le]
      exact h5.trans (by gcongr)
    have η0 : 0 < L * δ / r 0 ^ 4 := by positivity
    have hs : 0 < -w 0 / (L * δ / r 0 ^ 4) := div_pos (by linarith) η0
    have h1 := dn m.oc m.dw m.h0 (hu _) hs.le (C := L * δ / r 0 ^ 4) fun t ht => by
      have a1 := hδ t ht.1
      have a2 := hle t ht.1
      have a3 := m.pos t (hu t)
      exact div_le_div₀ (mul_nonneg hL.le (by linarith)) (mul_le_mul_of_nonneg_left a1 hL.le) (by positivity)
        (pow_le_pow_left₀ a3.le a2 4)
    have h2 : L * δ / r 0 ^ 4 * (-w 0 / (L * δ / r 0 ^ 4) - 0) = -w 0 := by
      rw [sub_zero]; exact mul_div_cancel₀ _ η0.ne'
    linarith [hn _ hs]
  obtain ⟨s2, hs2, hw2⟩ := ex
  obtain ⟨s1, hs1, e1⟩ := intermediate_value_Icc hs2.le (m.cw.mono (subset_univ _)) ⟨w0.le, hw2⟩
  have s1pos : 0 < s1 := lt_of_le_of_ne hs1.1 fun e => by rw [← e] at e1; linarith
  refine ⟨rfl, s1, s1pos, out s1 (hu s1), m.anti_on (convex_Iic s1) (subset_univ _) fun s hs => ?_,
    m.mono_on (convex_Ici s1) (subset_univ _) fun s hs => ?_,
    m.past (subset_univ _) (neg_pos.mpr w0) fun s hs => ?_, ?_⟩
  · rw [interior_Iic] at hs; rw [← e1]; exact wmono hs
  · rw [interior_Ici] at hs; rw [← e1]; exact wmono hs
  · rw [neg_neg]; exact wmono.monotone hs
  · have p := wmono (lt_add_one s1)
    rw [e1] at p
    refine tendsto_atTop_mono' _ (f₁ := fun s => r (s1 + 1) - w (s1 + 1) * (s1 + 1) + w (s1 + 1) * s) ?_
      (tendsto_atTop_add_const_left _ _ (tendsto_id.const_mul_atTop p))
    filter_upwards [Ici_mem_atTop (s1 + 1)] with s hs
    have := dn m.oc m.dr (hu (s1 + 1)) (hu s) hs (C := w (s1 + 1)) fun t ht => wmono.monotone ht.1
    linarith

/-- at the edge, L = 27 M^2 E^2: it comes closer to 3M for ever and never gets there. -/
theorem Motion.winds (m : Motion M E L J r w c) (hE : 0 < E) (h : L = 27 * M ^ 2 * E ^ 2) (far : 3 * M < r 0)
    (w0 : w 0 < 0) : J = univ ∧ StrictAnti r ∧ (∀ s, 3 * M < r s) ∧ Tendsto r atBot atTop ∧
      Tendsto r atTop (𝓝 (3 * M)) := by
  have hM := m.hM
  have hL : 0 < L := by rw [h]; positivity
  have en2 : ∀ s ∈ J, w s ^ 2 = E ^ 2 * (r s - 3 * M) ^ 2 * ((r s + 6 * M) / r s ^ 3) := fun s hs => by
    have hr := m.pos s hs
    rw [m.en s hs, h]; field_simp; ring
  have ne3 : ∀ s ∈ J, r s ≠ 3 * M := by
    have key := no_zero m.oc m.h0 (f := fun s => r s - 3 * M) (f' := w)
      (g := fun s => E * (1 + (r s + 6 * M) / r s ^ 3)) (fun t ht => (m.dr t ht).sub_const _)
      (continuousOn_const.mul (continuousOn_const.add ((m.cr.add continuousOn_const).div (m.cr.pow 3)
        fun s hs => (pow_pos (m.pos s hs) 3).ne'))) (fun t ht => ?_) (sub_pos.mpr far).ne'
    · exact fun s hs e => key s hs (by simp [e])
    · have hr := m.pos t ht
      have hq : 0 ≤ (r t + 6 * M) / r t ^ 3 := by positivity
      refine abs_le_of_sq_le_sq ?_ (by positivity)
      rw [en2 t ht, mul_pow, sq_abs, mul_pow]
      have h1 : (r t + 6 * M) / r t ^ 3 ≤ (1 + (r t + 6 * M) / r t ^ 3) ^ 2 := by nlinarith
      calc E ^ 2 * (r t - 3 * M) ^ 2 * ((r t + 6 * M) / r t ^ 3)
          ≤ E ^ 2 * (r t - 3 * M) ^ 2 * (1 + (r t + 6 * M) / r t ^ 3) ^ 2 := by gcongr
        _ = E ^ 2 * (1 + (r t + 6 * M) / r t ^ 3) ^ 2 * (r t - 3 * M) ^ 2 := by ring
  have out := m.above ne3 far
  have hJ := m.whole hE out
  subst hJ
  have hu : ∀ s : ℝ, s ∈ (univ : Set ℝ) := mem_univ
  have hneg := fun s => m.neg_of_ne (fun s hs e => by
    have h1 := en2 s hs
    have h2 : 0 < r s - 3 * M := by linarith [out s hs]
    have hr := m.pos s hs
    have h3 : 0 < E ^ 2 * (r s - 3 * M) ^ 2 * ((r s + 6 * M) / r s ^ 3) := by positivity
    rw [e, zero_pow two_ne_zero] at h1; linarith) w0 s (hu s)
  have anti : StrictAnti r := strictAnti_of_deriv_neg fun s => by rw [(m.dr s (hu s)).deriv]; exact hneg s
  have wmono : StrictMono w := strictMono_of_deriv_pos fun s => by
    rw [(m.dw s (hu s)).deriv]
    have h1 := out s (hu s)
    have hr := m.pos s (hu s)
    exact div_pos (mul_pos hL (by linarith)) (by positivity)
  refine ⟨rfl, anti, fun s => out s (hu s), m.past (subset_univ _) (neg_pos.mpr w0) fun s hs => by
      rw [neg_neg]; exact wmono.monotone hs,
    tendsto_order.2 ⟨fun b hb => Eventually.of_forall fun s => hb.trans (out s (hu s)), fun b hb => ?_⟩⟩
  obtain ⟨s1, h2⟩ : ∃ s1, r s1 < b := by
    by_contra hn
    push Not at hn
    have r0 := m.pos 0 (hu 0)
    have hb' : 0 < b - 3 * M := by linarith
    have hp : 0 < E ^ 2 * (b - 3 * M) ^ 2 * (9 * M / r 0 ^ 3) := by positivity
    obtain ⟨a, a0, a2⟩ : ∃ a, 0 < a ∧ a ^ 2 = E ^ 2 * (b - 3 * M) ^ 2 * (9 * M / r 0 ^ 3) :=
      ⟨_, Real.sqrt_pos.mpr hp, Real.sq_sqrt hp.le⟩
    have hle : ∀ s, 0 ≤ s → w s ≤ -a := fun s hs => by
      have hr := m.pos s (hu s)
      have h1 := hn s
      have h3 := out s (hu s)
      have h4 := anti.antitone hs
      have h5 : a ^ 2 ≤ (-w s) ^ 2 := by
        rw [neg_sq, a2, en2 s (hu s)]
        have h6 : 9 * M ≤ r s + 6 * M := by linarith
        gcongr
      have := abs_le_of_sq_le_sq h5 (by linarith [hneg s])
      linarith [le_abs_self a]
    have h1 := up m.oc m.dr m.h0 (hu (r 0 / a)) (by positivity) fun t ht => hle t ht.1
    have h3 := m.pos _ (hu (r 0 / a))
    have h4 : a * (r 0 / a) = r 0 := by field_simp
    nlinarith
  filter_upwards [Ici_mem_atTop s1] with s hs using (anti.antitone hs).trans_lt h2

/-- close in: a ray that moves inward at 3M or nearer falls to the centre, whatever E and L are. -/
theorem Motion.close (m : Motion M E L J r w c) (near : r 0 ≤ 3 * M) (w0 : w 0 < 0) :
    ∃ S, 0 < S ∧ Ico 0 S ⊆ J ∧ StrictAntiOn r (Ico 0 S) ∧ Tendsto r (𝓝[<] S) (𝓝 0) := by
  have hL := m.hL
  have neg : ∀ s ∈ J, 0 ≤ s → w s < 0 := by
    intro s2 hs2 h2
    by_contra hn
    have sub := m.oc.out m.h0 hs2
    have hcl : IsClosed (Icc 0 s2 ∩ w ⁻¹' {0}) :=
      (m.cw.mono sub).preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton
    obtain ⟨z, hz, ez⟩ := intermediate_value_Icc h2 (m.cw.mono sub) ⟨w0.le, not_lt.mp hn⟩
    obtain ⟨s1, ⟨hs1, e1'⟩, least⟩ :=
      (isCompact_Icc.of_isClosed_subset hcl inter_subset_left).exists_isLeast ⟨z, hz, ez⟩
    have e1 : w s1 = 0 := e1'
    have sub1 : Icc 0 s1 ⊆ J := fun t ht => sub ⟨ht.1, ht.2.trans hs1.2⟩
    have wneg : ∀ t ∈ Icc 0 s1, w t ≤ 0 := by
      intro t ht
      by_contra hp
      obtain ⟨y, hy, ey⟩ := intermediate_value_Icc ht.1
        (m.cw.mono fun u hu => sub1 ⟨hu.1, hu.2.trans ht.2⟩) ⟨w0.le, (not_le.mp hp).le⟩
      have h3 : s1 ≤ y := least ⟨⟨hy.1, hy.2.trans (ht.2.trans hs1.2)⟩, ey⟩
      rw [le_antisymm ht.2 (h3.trans hy.2), e1] at hp
      exact hp le_rfl
    have rle : ∀ t ∈ Icc 0 s1, r t ≤ r 0 := fun t ht => by
      have := up m.oc m.dr m.h0 (sub1 ht) ht.1 (C := 0) fun u hu => wneg u ⟨hu.1, hu.2.trans ht.2⟩
      linarith
    have := up m.oc m.dw m.h0 (sub1 ⟨hs1.1, le_rfl⟩) hs1.1 (C := 0) fun t ht => by
      have hr := m.pos t (sub1 ht)
      exact div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonneg_of_nonpos hL (by linarith [rle t ht])) (by positivity)
    linarith
  have rle : ∀ s ∈ J, 0 ≤ s → r s ≤ r 0 := fun s hs h => by
    have := up m.oc m.dr m.h0 hs h (C := 0) fun t ht => (neg t (m.oc.out m.h0 hs ht) ht.1).le
    linarith
  have wle : ∀ s ∈ J, 0 ≤ s → w s ≤ - -w 0 := fun s hs h => by
    have := up m.oc m.dw m.h0 hs h (C := 0) fun t ht => by
      have htJ := m.oc.out m.h0 hs ht
      have hr := m.pos t htJ
      exact div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonneg_of_nonpos hL (by linarith [rle t htJ ht.1])) (by positivity)
    linarith
  obtain ⟨S, hS, sub, -, lim⟩ := m.fall (neg_pos.mpr w0) wle
  exact ⟨S, hS, sub, m.anti_on (convex_Ico 0 S) sub fun s hs =>
    neg s (sub (interior_subset hs)) (interior_subset hs).1, lim⟩

end

end DRV1.A27
end
