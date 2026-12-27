import LCC18_Run
/-! ACROSS ONE MOMENT AT WHICH NOTHING IS ASKED. What is carried up or down the height and is as small as one likes near one moment, though it need not have a slope in time there, is after a while T no larger than G T, if on its way it changes by no more than G per time; and the same for numbers that change at a rate at all times but that one. Calculus only, after LCC18_Carry and LCC18_Run. -/
open Set Filter Topology
namespace LCC19.Shut
open LCC15.Later (top top0 le_top top_to)
open LCC18.Later (Step carried_le)

/-- upwards in time from just after t, from above -/
lemma up_off {f fs fx c : ℝ → ℝ → ℝ} {A t s1 G : ℝ} (hA : 0 < A) (h : t < s1) (cf : ∀ s ∈ Ioc t s1, ∀ x, ContinuousAt (fun q : ℝ × ℝ => f q.1 q.2) (s, x)) (p : ∀ s ∈ Ioc t s1, Function.Periodic (f s) A)
    (ds : ∀ s ∈ Ioc t s1, ∀ x, HasDerivAt (fun s => f s x) (fs s x) s) (dx : ∀ s ∈ Ioc t s1, ∀ x, HasDerivAt (f s) (fx s x) x) (G0 : 0 ≤ G) (b : ∀ s ∈ Ioc t s1, ∀ x, fs s x ≤ c s x * fx s x + G)
    (f0 : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[>] t, ∀ x, f s x ≤ ε) (x : ℝ) : f s1 x ≤ G * (s1 - t) := by
  refine le_of_forall_pos_le_add fun ε hε => ?_
  obtain ⟨u, hu, hu'⟩ := ((f0 ε hε).and (Ioo_mem_nhdsGT h)).exists
  have i : ∀ s ∈ Icc u s1, s ∈ Ioc t s1 := fun s hs => ⟨hu'.1.trans_le hs.1, hs.2⟩
  have k := carried_le (f := fun s x => f s x - ε) (fs := fs) (fx := fx) (c := c) (G := G) hA hu'.2.le (fun s hs x => (cf s (i s hs) x).sub continuousAt_const) (fun s hs x => by simp only [p s (i s hs) x])
    (fun s hs x => (ds s (i s hs) x).sub_const ε) (fun s hs x => (dx s (i s hs) x).sub_const ε) (fun s hs x => b s (i s hs) x) (fun x => by linarith [hu x]) x
  have : G * (s1 - u) ≤ G * (s1 - t) := mul_le_mul_of_nonneg_left (by linarith [hu'.1]) G0
  linarith

/-- up and down, before and after -/
theorem carried_off {f fs fx c : ℝ → ℝ → ℝ} {A t s1 G : ℝ} (hA : 0 < A) (ne : s1 ≠ t) (cf : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, ContinuousAt (fun q : ℝ × ℝ => f q.1 q.2) (s, x)) (p : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → Function.Periodic (f s) A)
    (ds : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (fun s => f s x) (fs s x) s) (dx : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (f s) (fx s x) x)
    (b : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, |fs s x - c s x * fx s x| ≤ G) (f0 : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[≠] t, ∀ x, |f s x| ≤ ε) (x : ℝ) : |f s1 x| ≤ G * |s1 - t| := by
  have G0 : 0 ≤ G := (abs_nonneg _).trans (b s1 ne le_rfl x)
  rcases ne.lt_or_gt with h | h
  · have e : |s1 - t| = t - s1 := by rw [abs_sub_comm, abs_of_nonneg (by linarith)]
    have h' : t < 2 * t - s1 := by linarith
    have i : ∀ s ∈ Ioc t (2 * t - s1), |2 * t - s - t| ≤ |s1 - t| := fun s hs => by rw [e, abs_sub_comm, abs_of_nonneg (by linarith [hs.1])]; linarith [hs.2]
    have n : ∀ s ∈ Ioc t (2 * t - s1), 2 * t - s ≠ t := fun s hs q => by linarith [hs.1]
    have cr : ∀ s ∈ Ioc t (2 * t - s1), ∀ x, ContinuousAt (fun q : ℝ × ℝ => f (2 * t - q.1) q.2) (s, x) := fun s hs x =>
      ContinuousAt.comp (g := fun q : ℝ × ℝ => f q.1 q.2) (f := fun q : ℝ × ℝ => (2 * t - q.1, q.2)) (cf _ (n s hs) (i s hs) x) (by fun_prop)
    have dr : ∀ s ∈ Ioc t (2 * t - s1), ∀ x, HasDerivAt (fun s => f (2 * t - s) x) (-fs (2 * t - s) x) s := fun s hs x => HasDerivAt.comp_const_sub (2 * t) s (ds _ (n s hs) (i s hs) x)
    have s0 : 2 * t - (2 * t - s1) = s1 := by ring
    have turn : Tendsto (fun s : ℝ => 2 * t - s) (𝓝[>] t) (𝓝[≠] t) := by
      refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
      · have : Continuous fun s : ℝ => 2 * t - s := by fun_prop
        have q := this.tendsto t; rw [show 2 * t - t = t by ring] at q; exact q.mono_left nhdsWithin_le_nhds
      · filter_upwards [self_mem_nhdsWithin] with s hs q
        have : t < s := hs
        have q' : 2 * t - s = t := q
        linarith
    have f1 : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[>] t, ∀ x, |f (2 * t - s) x| ≤ ε := fun ε hε => turn.eventually (f0 ε hε)
    rw [e, abs_le]
    have u := up_off (f := fun s x => f (2 * t - s) x) (fs := fun s x => -fs (2 * t - s) x) (fx := fun s x => fx (2 * t - s) x) (c := fun s x => -c (2 * t - s) x) (G := G) hA h' cr (fun s hs => p _ (n s hs) (i s hs)) dr (fun s hs => dx _ (n s hs) (i s hs)) G0
      (fun s hs x => by have := (abs_le.1 (b _ (n s hs) (i s hs) x)).1; linarith) (fun ε hε => (f1 ε hε).mono fun s h x => (le_abs_self _).trans (h x)) x
    have v := up_off (f := fun s x => -f (2 * t - s) x) (fs := fun s x => - -fs (2 * t - s) x) (fx := fun s x => -fx (2 * t - s) x) (c := fun s x => -c (2 * t - s) x) (G := G) hA h' (fun s hs x => (cr s hs x).neg)
      (fun s hs x => by simp only [p _ (n s hs) (i s hs) x]) (fun s hs x => (dr s hs x).neg) (fun s hs x => (dx _ (n s hs) (i s hs) x).neg) G0 (fun s hs x => by have := (abs_le.1 (b _ (n s hs) (i s hs) x)).2; linarith)
      (fun ε hε => (f1 ε hε).mono fun s h x => (neg_le_abs _).trans (h x)) x
    simp only [s0] at u v
    constructor <;> linarith
  · have e : |s1 - t| = s1 - t := abs_of_nonneg (by linarith)
    have i : ∀ s ∈ Ioc t s1, |s - t| ≤ |s1 - t| := fun s hs => by rw [e, abs_of_nonneg (by linarith [hs.1])]; linarith [hs.2]
    have n : ∀ s ∈ Ioc t s1, s ≠ t := fun s hs => hs.1.ne'
    have f1 : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[>] t, ∀ x, |f s x| ≤ ε := fun ε hε => nhdsWithin_mono t (fun s (hs : t < s) => hs.ne') (f0 ε hε)
    rw [e, abs_le]
    have u := up_off hA h (fun s hs => cf s (n s hs) (i s hs)) (fun s hs => p s (n s hs) (i s hs)) (fun s hs => ds s (n s hs) (i s hs)) (fun s hs => dx s (n s hs) (i s hs)) (c := c) (G := G) G0 (fun s hs x => by have := (abs_le.1 (b s (n s hs) (i s hs) x)).2; linarith)
      (fun ε hε => (f1 ε hε).mono fun s h x => (le_abs_self _).trans (h x)) x
    have v := up_off (f := fun s x => -f s x) (fs := fun s x => -fs s x) (fx := fun s x => -fx s x) (c := c) (G := G) hA h (fun s hs x => (cf s (n s hs) (i s hs) x).neg) (fun s hs x => by simp only [p s (n s hs) (i s hs) x])
      (fun s hs x => (ds s (n s hs) (i s hs) x).neg) (fun s hs x => (dx s (n s hs) (i s hs) x).neg) G0 (fun s hs x => by have := (abs_le.1 (b s (n s hs) (i s hs) x)).1; linarith) (fun ε hε => (f1 ε hε).mono fun s h x => (neg_le_abs _).trans (h x)) x
    constructor <;> linarith

/-- WHAT RUNS, across a moment t at which nothing is asked but that P and b V are as small as one likes near it -/
theorem run_off {P V Pt Vt Px Vx β βt βx c : ℝ → ℝ → ℝ} {A t s1 G1 G2 G3 : ℝ} (hA : 0 < A) (ne : s1 ≠ t) (σ : ℝ) (hσ : |σ| = 1)
    (cP : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, ContinuousAt (fun q : ℝ × ℝ => P q.1 q.2) (s, x)) (cV : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, ContinuousAt (fun q : ℝ × ℝ => V q.1 q.2) (s, x)) (cb : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, ContinuousAt (fun q : ℝ × ℝ => β q.1 q.2) (s, x))
    (pP : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → Function.Periodic (P s) A) (pV : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → Function.Periodic (V s) A) (pb : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → Function.Periodic (β s) A)
    (dPt : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (fun s => P s x) (Pt s x) s) (dVt : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (fun s => V s x) (Vt s x) s) (dbt : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (fun s => β s x) (βt s x) s)
    (dPx : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (P s) (Px s x) x) (dVx : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (V s) (Vx s x) x) (dbx : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, HasDerivAt (β s) (βx s x) x)
    (h1 : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, |Pt s x - c s x * β s x * Vx s x| ≤ G1) (h2 : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, |β s x * Vt s x - c s x * Px s x| ≤ G2) (h3 : ∀ s, s ≠ t → |s - t| ≤ |s1 - t| → ∀ x, |βt s x * V s x| + |c s x * βx s x * V s x| ≤ G3)
    (P0 : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[≠] t, ∀ x, |P s x + σ * (β s x * V s x)| ≤ ε) (x : ℝ) : |P s1 x + σ * (β s1 x * V s1 x)| ≤ (G1 + G2 + G3) * |s1 - t| := by
  have σ2 : σ * σ = 1 := by have := abs_mul_abs_self σ; rw [hσ] at this; linarith
  refine carried_off (f := fun s x => P s x + σ * (β s x * V s x)) (fs := fun s x => Pt s x + σ * (βt s x * V s x + β s x * Vt s x)) (fx := fun s x => Px s x + σ * (βx s x * V s x + β s x * Vx s x)) (c := fun s x => σ * c s x) hA ne
    (fun s n hs x => (cP s n hs x).add (continuousAt_const.mul ((cb s n hs x).mul (cV s n hs x)))) (fun s n hs x => by simp only [pP s n hs x, pV s n hs x, pb s n hs x])
    (fun s n hs x => (dPt s n hs x).add (((dbt s n hs x).mul (dVt s n hs x)).const_mul σ)) (fun s n hs x => (dPx s n hs x).add (((dbx s n hs x).mul (dVx s n hs x)).const_mul σ))
    (fun s n hs x => ?_) P0 x
  have e : Pt s x + σ * (βt s x * V s x + β s x * Vt s x) - σ * c s x * (Px s x + σ * (βx s x * V s x + β s x * Vx s x))
      = (Pt s x - c s x * β s x * Vx s x) + σ * (β s x * Vt s x - c s x * Px s x) + (σ * (βt s x * V s x) - c s x * βx s x * V s x) := by linear_combination -(c s x * (βx s x * V s x + β s x * Vx s x)) * σ2
  rw [e]
  have a := h1 s n hs x; have b := h2 s n hs x; have d := h3 s n hs x
  have b' : |σ * (β s x * Vt s x - c s x * Px s x)| ≤ G2 := by rw [abs_mul, hσ, one_mul]; exact b
  have d' : |σ * (βt s x * V s x) - c s x * βx s x * V s x| ≤ G3 := (abs_sub _ _).trans (by rw [abs_mul, hσ, one_mul]; exact d)
  calc _ ≤ |Pt s x - c s x * β s x * Vx s x| + |σ * (β s x * Vt s x - c s x * Px s x)| + |σ * (βt s x * V s x) - c s x * βx s x * V s x| := (abs_add_le _ _).trans (add_le_add_left (abs_add_le _ _) _)
    _ ≤ _ := by linarith

variable {L : Type*} [Nonempty L] {g : L → ℝ → ℝ} {t : ℝ}
/-- numbers told at all times but t, set to zero at t -/
noncomputable def fill0 (g : L → ℝ → ℝ) (t : ℝ) : L → ℝ → ℝ := fun n => Function.update (g n) t 0
omit [Nonempty L] in
lemma fill0_ne {s : ℝ} (h : s ≠ t) (n : L) : fill0 g t n s = g n s := Function.update_of_ne h _ _
omit [Nonempty L] in
lemma fill0_at (n : L) : fill0 g t n t = 0 := Function.update_self _ _ _
omit [Nonempty L] in
lemma top_fill {s : ℝ} (h : s ≠ t) : top (fill0 g t) s = top g s := by unfold LCC15.Later.top; simp only [fill0_ne h]
omit [Nonempty L] in
lemma fill0_u (u : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝[≠] t, ∀ m, |g m s| ≤ ε) (ε : ℝ) (hε : 0 < ε) : ∀ᶠ s in 𝓝 t, ∀ m, |fill0 g t m s| ≤ ε := by
  filter_upwards [eventually_nhdsWithin_iff.1 (u ε hε)] with s h m
  by_cases q : s = t
  · rw [q, fill0_at, abs_zero]; exact hε.le
  · rw [fill0_ne q]; exact h q m
/-- a number that changes at a rate at all times but t and has no jump there -/
lemma step_off {m : L} {f' : ℝ → ℝ} {C δ : ℝ} (C0 : 0 ≤ C) (c0 : Tendsto (g m) (𝓝[≠] t) (𝓝 0)) (d : ∀ s, s ≠ t → |s - t| < δ → HasDerivAt (g m) (f' s) s) (r : ∀ s, s ≠ t → |s - t| < δ → |f' s| ≤ C * top g s) : Step (fill0 g t) t m C δ := fun s y h hy => by
  by_cases q : s = t
  · rw [q, fill0_at]; simp
  have dF : ∀ u, u ≠ t → |u - t| < δ → HasDerivAt (fill0 g t m) (f' u) u := fun u n hu =>
    (d u n hu).congr_of_eventuallyEq ((isOpen_compl_singleton.eventually_mem n).mono fun v hv => fill0_ne hv m)
  have cF : ∀ u, |u - t| < δ → ContinuousAt (fill0 g t m) u := fun u hu => by
    by_cases n : u = t
    · rw [n]; exact continuousAt_update_same.2 c0
    · exact (dF u n hu).continuousAt
  have bd : ∀ u, u ≠ t → |u - t| ≤ |s - t| → |f' u| ≤ C * y := fun u n hu => (r u n (hu.trans_lt h)).trans (mul_le_mul_of_nonneg_left (ciSup_le fun m => by have := hy u hu m; rwa [fill0_ne n] at this) C0)
  rcases lt_or_gt_of_ne q with l | l
  · have e : |s - t| = t - s := by rw [abs_sub_comm, abs_of_nonneg (by linarith)]
    have i : ∀ u ∈ Icc s t, |u - t| ≤ |s - t| := fun u hu => by rw [e, abs_sub_comm, abs_of_nonneg (by linarith [hu.2])]; linarith [hu.1]
    obtain ⟨c, hc, k⟩ := exists_hasDerivAt_eq_slope (fill0 g t m) f' l (fun u hu => (cF u ((i u hu).trans_lt h)).continuousWithinAt) fun u hu => dF u hu.2.ne ((i u (Ioo_subset_Icc_self hu)).trans_lt h)
    have b := bd c hc.2.ne (i c (Ioo_subset_Icc_self hc))
    rw [k, fill0_at, zero_sub, abs_div, abs_neg, abs_of_pos (by linarith : 0 < t - s), div_le_iff₀ (by linarith)] at b
    rw [e]; exact b
  · have e : |s - t| = s - t := abs_of_nonneg (by linarith)
    have i : ∀ u ∈ Icc t s, |u - t| ≤ |s - t| := fun u hu => by rw [e, abs_of_nonneg (by linarith [hu.1])]; linarith [hu.2]
    obtain ⟨c, hc, k⟩ := exists_hasDerivAt_eq_slope (fill0 g t m) f' l (fun u hu => (cF u ((i u hu).trans_lt h)).continuousWithinAt) fun u hu => dF u hu.1.ne' ((i u (Ioo_subset_Icc_self hu)).trans_lt h)
    have b := bd c hc.1.ne' (i c (Ioo_subset_Icc_self hc))
    rw [k, fill0_at, sub_zero, abs_div, abs_of_pos (by linarith : 0 < s - t), div_le_iff₀ (by linarith)] at b
    rw [e]; exact b
end LCC19.Shut
