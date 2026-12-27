import LCC15_Later1
/-! WHAT RUNS UP OR DOWN THE HEIGHT. A function of time and height that is carried along and changes on its way by no more than G per time is after a while T no larger than G T, if it was zero. And numbers that are all zero at one moment, some changing and some carried, each by no more than a fixed number times the largest of them, stay zero for a while. -/
open Set Filter Topology
namespace LCC18.Later
open LCC15.Later (top top0 le_top top_to)

/-- at the right end of a stretch on which it is largest there, a function does not fall -/
lemma rising {g : ℝ → ℝ} {g' a b : ℝ} (h : a < b) (d : HasDerivAt g g' b) (m : ∀ s ∈ Icc a b, g s ≤ g b) : 0 ≤ g' := by
  have k := (hasDerivWithinAt_iff_tendsto_slope' (s := Iio b) (by simp)).1 (d.hasDerivWithinAt (s := Iio b))
  refine ge_of_tendsto k ?_
  filter_upwards [Ioo_mem_nhdsLT h] with s hs
  rw [slope_def_field]
  exact div_nonneg_of_nonpos (by linarith [m s ⟨hs.1.le, hs.2.le⟩]) (by linarith [hs.2])

/-- upwards in time, from above -/
lemma carried_le {f fs fx c : ℝ → ℝ → ℝ} {A t s1 G : ℝ} (hA : 0 < A) (h : t ≤ s1) (cf : ∀ s ∈ Icc t s1, ∀ x, ContinuousAt (fun q : ℝ × ℝ => f q.1 q.2) (s, x)) (p : ∀ s ∈ Icc t s1, Function.Periodic (f s) A)
    (ds : ∀ s ∈ Icc t s1, ∀ x, HasDerivAt (fun s => f s x) (fs s x) s) (dx : ∀ s ∈ Icc t s1, ∀ x, HasDerivAt (f s) (fx s x) x) (b : ∀ s ∈ Icc t s1, ∀ x, fs s x ≤ c s x * fx s x + G) (f0 : ∀ x, f t x ≤ 0) (x : ℝ) :
    f s1 x ≤ G * (s1 - t) := by
  refine le_of_forall_pos_le_add fun ε' hε' => ?_
  -- a little more than G
  set ε := ε' / (s1 - t + 1) with hε
  have l0 : 0 < s1 - t + 1 := by linarith
  have e0 : 0 < ε := div_pos hε' l0
  let F : ℝ × ℝ → ℝ := fun q => f q.1 q.2 - (G + ε) * (q.1 - t)
  have cF : ContinuousOn F (Icc t s1 ×ˢ Icc 0 A) := fun q hq => ((cf q.1 hq.1 q.2).sub (by fun_prop)).continuousWithinAt
  obtain ⟨⟨s0, x0⟩, m0, hm⟩ := (isCompact_Icc.prod isCompact_Icc).exists_isMaxOn (s := Icc t s1 ×ˢ Icc 0 A) ⟨(t, 0), ⟨left_mem_Icc.2 h, left_mem_Icc.2 hA.le⟩⟩ cF
  have h0 : s0 ∈ Icc t s1 := m0.1
  have all : ∀ s ∈ Icc t s1, ∀ y, F (s, y) ≤ F (s0, x0) := fun s hs y => by
    obtain ⟨y', hy', e⟩ := (p s hs).exists_mem_Ico₀ hA y
    have := hm (show (s, y') ∈ Icc t s1 ×ˢ Icc 0 A from ⟨hs, Ico_subset_Icc_self hy'⟩)
    show f s y - _ ≤ _; rw [e]; exact this
  have top0 : F (s0, x0) ≤ 0 := by
    rcases h0.1.eq_or_lt with q | q
    · show f s0 x0 - (G + ε) * (s0 - t) ≤ 0; rw [← q]; simpa using f0 x0
    · exfalso
      have a1 : fx s0 x0 = 0 := IsLocalMax.hasDerivAt_eq_zero (f := f s0) (Eventually.of_forall fun y => by have := all s0 h0 y; simp only [F] at this; linarith) (dx s0 h0 x0)
      have a2 := rising (g := fun s => F (s, x0)) q ((ds s0 h0 x0).sub ((((hasDerivAt_id' s0).sub_const t).const_mul (G + ε)))) fun s hs => all s ⟨hs.1, hs.2.trans h0.2⟩ x0
      have a3 := b s0 h0 x0
      rw [a1] at a3; linarith
  have := (all s1 (right_mem_Icc.2 h) x).trans top0
  simp only [F] at this
  have q : ε * (s1 - t) ≤ ε' := by
    rw [hε, div_mul_eq_mul_div, div_le_iff₀ l0]; nlinarith
  linarith

/-- up and down, before and after -/
theorem carried {f fs fx c : ℝ → ℝ → ℝ} {A t s1 G : ℝ} (hA : 0 < A) (cf : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, ContinuousAt (fun q : ℝ × ℝ => f q.1 q.2) (s, x)) (p : ∀ s, |s - t| ≤ |s1 - t| → Function.Periodic (f s) A)
    (ds : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (fun s => f s x) (fs s x) s) (dx : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (f s) (fx s x) x)
    (b : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, |fs s x - c s x * fx s x| ≤ G) (f0 : ∀ x, f t x = 0) (x : ℝ) : |f s1 x| ≤ G * |s1 - t| := by
  rcases le_total t s1 with h | h
  · have e : |s1 - t| = s1 - t := abs_of_nonneg (by linarith)
    have i : ∀ s ∈ Icc t s1, |s - t| ≤ |s1 - t| := fun s hs => by rw [e, abs_of_nonneg (by linarith [hs.1])]; linarith [hs.2]
    rw [e, abs_le]
    have u := carried_le hA h (fun s hs => cf s (i s hs)) (fun s hs => p s (i s hs)) (fun s hs => ds s (i s hs)) (fun s hs => dx s (i s hs)) (c := c) (G := G) (fun s hs x => by have := (abs_le.1 (b s (i s hs) x)).2; linarith) (fun x => (f0 x).le) x
    have v := carried_le (f := fun s x => -f s x) (fs := fun s x => -fs s x) (fx := fun s x => -fx s x) (c := c) (G := G) hA h (fun s hs x => (cf s (i s hs) x).neg) (fun s hs x => by simp only [p s (i s hs) x])
      (fun s hs x => (ds s (i s hs) x).neg) (fun s hs x => (dx s (i s hs) x).neg) (fun s hs x => by have := (abs_le.1 (b s (i s hs) x)).1; linarith) (fun x => by rw [f0 x, neg_zero]) x
    constructor <;> linarith
  · have e : |s1 - t| = t - s1 := by rw [abs_sub_comm, abs_of_nonneg (by linarith)]
    have h' : t ≤ 2 * t - s1 := by linarith
    have i : ∀ s ∈ Icc t (2 * t - s1), |2 * t - s - t| ≤ |s1 - t| := fun s hs => by rw [e, abs_sub_comm, abs_of_nonneg (by linarith [hs.1])]; linarith [hs.2]
    have cr : ∀ s ∈ Icc t (2 * t - s1), ∀ x, ContinuousAt (fun q : ℝ × ℝ => f (2 * t - q.1) q.2) (s, x) := fun s hs x =>
      ContinuousAt.comp (g := fun q : ℝ × ℝ => f q.1 q.2) (f := fun q : ℝ × ℝ => (2 * t - q.1, q.2)) (cf _ (i s hs) x) (by fun_prop)
    have dr : ∀ s ∈ Icc t (2 * t - s1), ∀ x, HasDerivAt (fun s => f (2 * t - s) x) (-fs (2 * t - s) x) s := fun s hs x => by
      exact HasDerivAt.comp_const_sub (2 * t) s (ds _ (i s hs) x)
    have t0 : 2 * t - t = t := by ring
    have s0 : 2 * t - (2 * t - s1) = s1 := by ring
    rw [e, abs_le]
    have u := carried_le (f := fun s x => f (2 * t - s) x) (fs := fun s x => -fs (2 * t - s) x) (fx := fun s x => fx (2 * t - s) x) (c := fun s x => -c (2 * t - s) x) (G := G) hA h' cr (fun s hs => p _ (i s hs)) dr (fun s hs => dx _ (i s hs))
      (fun s hs x => by have := (abs_le.1 (b _ (i s hs) x)).1; linarith) (fun x => by simp only [t0]; exact (f0 x).le) x
    have v := carried_le (f := fun s x => -f (2 * t - s) x) (fs := fun s x => - -fs (2 * t - s) x) (fx := fun s x => -fx (2 * t - s) x) (c := fun s x => -c (2 * t - s) x) (G := G) hA h' (fun s hs x => (cr s hs x).neg)
      (fun s hs x => by simp only [p _ (i s hs) x]) (fun s hs x => (dr s hs x).neg) (fun s hs x => (dx _ (i s hs) x).neg) (fun s hs x => by have := (abs_le.1 (b _ (i s hs) x)).2; linarith) (fun x => by simp only [t0]; rw [f0 x, neg_zero]) x
    simp only [s0] at u v
    constructor <;> linarith

variable {L : Type*}
/-- by halving: what a while's largest bounds, it halves -/
lemma halve {f : L → ℝ → ℝ} {t C B δ : ℝ} (C0 : 0 ≤ C) (b : ∀ m s, |s - t| < δ → |f m s| ≤ B)
    (r : ∀ m s y, |s - t| < δ → (∀ u, |u - t| ≤ |s - t| → ∀ n, |f n u| ≤ y) → |f m s| ≤ C * y * |s - t|) : ∀ m s, |s - t| < δ → C * |s - t| ≤ 1 / 2 → f m s = 0 := by
  have key : ∀ (n : ℕ) m s, |s - t| < δ → C * |s - t| ≤ 1 / 2 → |f m s| ≤ B / 2 ^ n := by
    intro n
    induction n with
    | zero => intro m s h _; simpa using b m s h
    | succ n ih =>
      intro m s h h'
      have B0 : 0 ≤ B := (abs_nonneg _).trans (b m s h)
      have k := r m s (B / 2 ^ n) h fun u hu n' => ih n' u (hu.trans_lt h) ((mul_le_mul_of_nonneg_left hu C0).trans h')
      refine k.trans ?_
      have : 0 ≤ B / 2 ^ n := by positivity
      calc C * (B / 2 ^ n) * |s - t| = C * |s - t| * (B / 2 ^ n) := by ring
        _ ≤ 1 / 2 * (B / 2 ^ n) := mul_le_mul_of_nonneg_right h' this
        _ = B / 2 ^ (n + 1) := by rw [pow_succ]; field_simp
  intro m s h h'
  have lim : Tendsto (fun n : ℕ => B / 2 ^ n) atTop (𝓝 0) := by
    have := (tendsto_pow_atTop_nhds_zero_of_lt_one (r := (1 / 2 : ℝ)) (by norm_num) (by norm_num)).const_mul B
    rw [mul_zero] at this
    exact this.congr fun n => by rw [one_div, inv_pow, div_eq_mul_inv]
  exact abs_nonpos_iff.1 (ge_of_tendsto' lim fun n => key n m s h h')

/-- one of the numbers after a while: no larger than C times what bounds them all meanwhile, times that while -/
def Step (f : L → ℝ → ℝ) (t : ℝ) (m : L) (C δ : ℝ) : Prop := ∀ s y, |s - t| < δ → (∀ u, |u - t| ≤ |s - t| → ∀ n, |f n u| ≤ y) → |f m s| ≤ C * y * |s - t|

variable [Nonempty L] {f : L → ℝ → ℝ} {t : ℝ} {J : Set ℝ}
/-- a number that changes at a rate -/
lemma step_rate {m : L} {f' : ℝ → ℝ} {C δ : ℝ} (C0 : 0 ≤ C) (f0 : f m t = 0) (d : ∀ s, |s - t| < δ → HasDerivAt (f m) (f' s) s) (r : ∀ s, |s - t| < δ → |f' s| ≤ C * top f s) : Step f t m C δ := fun s y h hy => by
  have hs : s ∈ Metric.closedBall t |s - t| := by rw [Metric.mem_closedBall, Real.dist_eq]
  have ht : t ∈ Metric.closedBall t |s - t| := Metric.mem_closedBall_self (abs_nonneg _)
  have near : ∀ u ∈ Metric.closedBall t |s - t|, |u - t| ≤ |s - t| := fun u hu => by rwa [Metric.mem_closedBall, Real.dist_eq] at hu
  have k := (convex_closedBall t |s - t|).norm_image_sub_le_of_norm_hasDerivWithin_le (f := f m) (f' := f') (C := C * y) (fun u hu => (d u ((near u hu).trans_lt h)).hasDerivWithinAt)
    (fun u hu => by rw [Real.norm_eq_abs]; exact (r u ((near u hu).trans_lt h)).trans (mul_le_mul_of_nonneg_left (ciSup_le (hy u (near u hu))) C0)) ht hs
  rwa [f0, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs] at k
/-- they stay zero for a while -/
theorem settle (u : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝 t, ∀ m, |f m s| ≤ ε) (r : ∃ C, 0 ≤ C ∧ ∃ δ > 0, ∀ m, Step f t m C δ) : ∀ᶠ s in 𝓝 t, ∀ m, f m s = 0 := by
  obtain ⟨C, C0, δ1, p1, r⟩ := r
  obtain ⟨δ2, p2, h⟩ := Metric.eventually_nhds_iff.1 (u 1 one_pos)
  have k := halve (f := f) (t := t) (B := 1) (δ := min δ1 δ2) C0 (fun m s hs => h (hs.trans_le (min_le_right _ _)) m) (fun m s y hs hy => r m s y (hs.trans_le (min_le_left _ _)) hy)
  refine Metric.eventually_nhds_iff.2 ⟨min (min δ1 δ2) (1 / (2 * C + 2)), lt_min (lt_min p1 p2) (by positivity), fun s hs m => k m s (hs.trans_le (min_le_left _ _)) ?_⟩
  have a : |s - t| ≤ 1 / (2 * C + 2) := (hs.trans_le (min_le_right _ _)).le
  refine (mul_le_mul_of_nonneg_left a C0).trans ?_
  rw [mul_one_div, div_le_div_iff₀ (by positivity) (by norm_num)]; linarith
omit [Nonempty L] in
lemma Step.wider {m : L} {C C' δ δ' : ℝ} (h : Step f t m C δ) (a : C ≤ C') (b : δ' ≤ δ) : Step f t m C' δ' := fun s y hs hy => by
  have y0 : 0 ≤ y := (abs_nonneg _).trans (hy s le_rfl m)
  exact (h s y (hs.trans_le b) hy).trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right a y0) (abs_nonneg _))
end LCC18.Later
