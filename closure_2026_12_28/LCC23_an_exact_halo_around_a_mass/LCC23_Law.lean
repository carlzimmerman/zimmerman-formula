import LCC23_Push
/-! THE PUSH IN THE STRETCH THAT GIVES THE LAW OF GALAXIES, and the store in units of a0. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC21 LCC22

/-- e = eps, d = the threshold -/
structure Nums (e d : ℝ) : Prop where
  e0 : 0 < e
  d0 : 0 < d
  d1 : d ≤ 1 / 8
  ed : 8 * e ≤ d
/-- the flux that belongs to a push Z in the law's stretch, and its slope -/
noncomputable def Op (e Z : ℝ) : ℝ := Z / (1 + Z) + e * Z
noncomputable def Oq (e Z : ℝ) : ℝ := 1 / (1 + Z) ^ 2 + e
/-- the store of the push up to the flux x, in units of a0 -/
noncomputable def st (d e x : ℝ) : ℝ := ∫ s in (0 : ℝ)..x, push d e s
lemma Op_D (e : ℝ) {Z : ℝ} (h : 0 ≤ Z) : HasDerivAt (Op e) (Oq e Z) Z := by
  have a := ((hasDerivAt_id Z).fun_div ((hasDerivAt_id Z).const_add 1) (by simp only [id_eq]; positivity)).fun_add ((hasDerivAt_id Z).const_mul e)
  refine HasDerivAt.congr_deriv (f := Op e) a ?_
  unfold Oq; simp only [id_eq]; field_simp; ring
section
variable {e d : ℝ} (n : Nums e d)
include n
/-- THE LAW'S STRETCH: from d (1 + Z) = Z on -/
lemma push_law {Z : ℝ} (h0 : 0 ≤ Z) (h : d * (1 + Z) ≤ Z) : push d e (Op e Z) = Z := by
  have Z0 : 0 < Z := lt_of_lt_of_le (by have := n.d0; positivity) h
  refine push_unique n.e0 (push_spec n.d0 n.e0 _) ⟨h0, fun z => absurd z Z0.ne', fun _ => ?_⟩
  unfold flux Op; rw [max_eq_right]; rw [le_div_iff₀ (by linarith)]; exact h
lemma push_nn (x : ℝ) : 0 ≤ push d e x := (push_spec n.d0 n.e0 x).1
lemma push_mono : Monotone (push d e) := fun _ _ h => (push_step n.e0 (push_spec n.d0 n.e0 _) (push_spec n.d0 n.e0 _) h).1
lemma push_zero {x : ℝ} (h : x ≤ d) : push d e x = 0 := push_unique n.e0 (push_spec n.d0 n.e0 _) ⟨le_rfl, fun _ => h, fun q => absurd q (lt_irrefl _)⟩
/-- what the push says of the flux, in either stretch -/
lemma push_cases {x : ℝ} (h : 0 < push d e x) : (d * (1 + push d e x) ≤ push d e x ∧ x = Op e (push d e x)) ∨ (push d e x < d * (1 + push d e x) ∧ x = d + e * push d e x) := by
  have a := (push_spec n.d0 n.e0 x).2.2 h
  generalize push d e x = Z at *
  rcases le_or_gt (d * (1 + Z)) Z with q | q
  · exact Or.inl ⟨q, by rw [a]; unfold flux Op; rw [max_eq_right]; rw [le_div_iff₀ (by linarith)]; exact q⟩
  · exact Or.inr ⟨q, by rw [a]; unfold flux; rw [max_eq_left]; rw [div_le_iff₀ (by linarith)]; exact q.le⟩
lemma pushc : Continuous (push d e) := push_c n.d0 n.e0
lemma st_D (x : ℝ) : HasDerivAt (st d e) (push d e x) x := ((pushc n).integral_hasStrictDerivAt 0 x).hasDerivAt
lemma st_c : Continuous (st d e) := continuous_iff_continuousAt.2 fun x => (st_D n x).continuousAt
lemma st_cd : ContDiff ℝ 1 (st d e) := contDiff_one_iff_deriv.2 ⟨fun x => (st_D n x).differentiableAt, by rw [show deriv (st d e) = push d e from funext fun x => (st_D n x).deriv]; exact pushc n⟩
lemma st_nn {x : ℝ} (h : 0 ≤ x) : 0 ≤ st d e x := intervalIntegral.integral_nonneg h fun _ _ => push_nn n _
lemma st_le {x : ℝ} (h : 0 ≤ x) : st d e x ≤ x * push d e x := by
  have a := intervalIntegral.integral_mono_on h ((pushc n).intervalIntegrable 0 x) (Continuous.intervalIntegrable (μ := volume) (show Continuous fun _ : ℝ => push d e x from continuous_const) 0 x) fun s hs => push_mono n hs.2
  rwa [intervalIntegral.integral_const, sub_zero, smul_eq_mul] at a
lemma st_low {x : ℝ} (h0 : 0 ≤ x) (h : x ≤ d) : st d e x = 0 := le_antisymm (by have := st_le n h0; rwa [push_zero n h, mul_zero] at this) (st_nn n h0)
/-- two times the stress across less that along: what bends the pull away from Newton's -/
lemma Op_pos {Z : ℝ} (h : 0 ≤ Z) : 0 ≤ Op e Z := by have := n.e0; unfold Op; positivity
lemma Oq_pos {Z : ℝ} (h : 0 ≤ Z) : 0 < Oq e Z := by have := n.e0; unfold Oq; positivity
end
/-- the store of the action, in these units -/
lemma Wr_st (c : Par) (d p : ℝ) : Wr c d p = c.a0 / kk c * st d c.eps (kk c * p) := by
  have k := kk_pos c
  have a := intervalIntegral.integral_comp_mul_left (f := fun s => push d c.eps s) (a := 0) (b := p) k.ne'
  rw [mul_zero, smul_eq_mul] at a
  show ∫ s in (0 : ℝ)..p, c.a0 * push d c.eps (4 * Real.pi * c.G * s / c.a0) = _
  rw [show (fun s => c.a0 * push d c.eps (4 * Real.pi * c.G * s / c.a0)) = fun s => c.a0 * push d c.eps (kk c * s) from funext fun s => by unfold kk; congr 2; ring,
    intervalIntegral.integral_const_mul, a]
  unfold st; field_simp

/-! ### a differential equation that covers the centre -/
/-- a function with one continuous slope on a box is Lipschitz there -/
lemma box_lip {G : ℝ × ℝ → ℝ} {a b s1 s2 : ℝ} (h : ∀ q ∈ Icc a b ×ˢ Icc s1 s2, ContDiffAt ℝ 1 G q) : ∃ K : ℝ, 0 ≤ K ∧ ∀ t ∈ Icc a b, ∀ s ∈ Icc s1 s2, ∀ s' ∈ Icc s1 s2, |G (t, s) - G (t, s')| ≤ K * |s - s'| := by
  have cK : IsCompact (Icc a b ×ˢ Icc s1 s2) := isCompact_Icc.prod isCompact_Icc
  have c : ContinuousOn (fderiv ℝ G) (Icc a b ×ˢ Icc s1 s2) := fun q hq => ((h q hq).continuousAt_fderiv (by simp)).continuousWithinAt
  obtain ⟨K, hK⟩ := cK.exists_bound_of_continuousOn c
  refine ⟨|K|, abs_nonneg _, fun t ht s hs s' hs' => ?_⟩
  have := ((convex_Icc a b).prod (convex_Icc s1 s2)).norm_image_sub_le_of_norm_hasFDerivWithin_le (f := G) (f' := fderiv ℝ G) (C := |K|)
    (fun q hq => (((h q hq).differentiableAt (by simp)).hasFDerivAt).hasFDerivWithinAt) (fun q hq => (hK q hq).trans (le_abs_self _)) (x := (t, s')) (y := (t, s)) ⟨ht, hs'⟩ ⟨ht, hs⟩
  rw [Real.norm_eq_abs] at this
  refine this.trans (le_of_eq ?_)
  rw [Prod.mk_sub_mk, sub_self, Prod.norm_mk, norm_zero, Real.norm_eq_abs, max_eq_right (abs_nonneg _)]
/-- kept between two numbers -/
noncomputable def kept (s1 s2 x : ℝ) : ℝ := max s1 (min x s2)
lemma kept_mem {s1 s2 : ℝ} (h : s1 ≤ s2) (x : ℝ) : kept s1 s2 x ∈ Icc s1 s2 := ⟨le_max_left _ _, max_le h (min_le_right _ _)⟩
lemma kept_id {s1 s2 x : ℝ} (h : x ∈ Icc s1 s2) : kept s1 s2 x = x := by unfold kept; rw [min_eq_left h.2, max_eq_right h.1]
lemma kept_lip (s1 s2 x y : ℝ) : |kept s1 s2 x - kept s1 s2 y| ≤ |x - y| := by
  unfold kept
  have a := abs_max_sub_max_le_max s1 (min x s2) s1 (min y s2)
  have b := abs_min_sub_min_le_max x s2 y s2
  rw [sub_self, abs_zero, max_eq_right (abs_nonneg (min x s2 - min y s2))] at a
  rw [sub_self, abs_zero, max_eq_left (abs_nonneg (x - y))] at b
  exact a.trans b
lemma kept_c (s1 s2 : ℝ) : Continuous (kept s1 s2) := continuous_const.max (continuous_id.min continuous_const)
/-- THERE IS A SOLUTION p of p' = t^2 G(t, p/t^2), as long as p/t^2 keeps between s1 and s2, from any start on, the centre included; and p moves by at most C t^3/3 -/
theorem ode_ex {G : ℝ × ℝ → ℝ} {t0 T p0 s1 s2 C : ℝ} (h0 : 0 ≤ t0) (hT : t0 ≤ T) (h12 : s1 ≤ s2) (hC0 : 0 ≤ C) (h : ∀ q ∈ Icc 0 T ×ˢ Icc s1 s2, ContDiffAt ℝ 1 G q) (hC : ∀ q ∈ Icc 0 T ×ˢ Icc s1 s2, |G q| ≤ C) :
    ∃ p : ℝ → ℝ, p t0 = p0 ∧ ContinuousOn p (Icc t0 T) ∧ (∀ t ∈ Ioo t0 T, HasDerivAt p (t ^ 2 * G (t, kept s1 s2 (p t / t ^ 2))) t) ∧ ∀ t ∈ Icc t0 T, |p t - p0| ≤ C * (t ^ 3 - t0 ^ 3) / 3 := by
  obtain ⟨K, K0, hK⟩ := box_lip h
  have T0 : 0 ≤ T := h0.trans hT
  set f : ℝ → ℝ → ℝ := fun t x => t ^ 2 * G (t, kept s1 s2 (x / t ^ 2)) with hf
  have mem : ∀ t ∈ Icc t0 T, ∀ x : ℝ, (t, kept s1 s2 (x / t ^ 2)) ∈ Icc 0 T ×ˢ Icc s1 s2 := fun t ht x => ⟨⟨h0.trans ht.1, ht.2⟩, kept_mem h12 _⟩
  have bd : ∀ t ∈ Icc t0 T, ∀ x : ℝ, |f t x| ≤ C * t ^ 2 := fun t ht x => by
    rw [hf]; show |t ^ 2 * _| ≤ _
    rw [abs_mul, abs_of_nonneg (sq_nonneg t), mul_comm]; exact mul_le_mul_of_nonneg_right (hC _ (mem t ht x)) (sq_nonneg t)
  have L0 : 0 ≤ C * T ^ 2 := by positivity
  have pl : IsPicardLindelof f (⟨t0, ⟨le_rfl, hT⟩⟩ : Icc t0 T) p0 (C * T ^ 2 * (T - t0)).toNNReal 0 (C * T ^ 2).toNNReal K.toNNReal := by
    refine ⟨fun t ht => LipschitzOnWith.of_dist_le_mul fun x _ y _ => ?_, fun x _ t ht => ?_, fun t ht x _ => ?_, ?_⟩
    · rw [Real.dist_eq, Real.dist_eq, Real.coe_toNNReal _ K0]
      show |t ^ 2 * _ - t ^ 2 * _| ≤ _
      rcases (h0.trans ht.1).eq_or_lt with z | z
      · rw [← z]; simp; positivity
      · rw [← mul_sub, abs_mul, abs_of_nonneg (sq_nonneg t)]
        have a := hK t ⟨h0.trans ht.1, ht.2⟩ _ (kept_mem h12 (x / t ^ 2)) _ (kept_mem h12 (y / t ^ 2))
        have b := kept_lip s1 s2 (x / t ^ 2) (y / t ^ 2)
        have c : |x / t ^ 2 - y / t ^ 2| = |x - y| / t ^ 2 := by rw [← sub_div, abs_div, abs_of_nonneg (sq_nonneg t)]
        rw [c] at b
        calc t ^ 2 * _ ≤ t ^ 2 * (K * (|x - y| / t ^ 2)) := mul_le_mul_of_nonneg_left (a.trans (mul_le_mul_of_nonneg_left b K0)) (sq_nonneg t)
          _ = _ := by field_simp
    · rcases (h0.trans ht.1).eq_or_lt with z | z
      · have f0 : f t x = 0 := by rw [hf]; show t ^ 2 * _ = 0; rw [← z]; ring
        have : Tendsto (fun s => f s x) (𝓝[Icc t0 T] t) (𝓝 0) := by
          refine squeeze_zero_norm' (a := fun s => C * s ^ 2) (by filter_upwards [self_mem_nhdsWithin] with s hs using bd s hs x) ?_
          have c : Continuous fun s : ℝ => C * s ^ 2 := by fun_prop
          have q : Tendsto (fun s : ℝ => C * s ^ 2) (𝓝[Icc t0 T] t) (𝓝 (C * t ^ 2)) := (c.tendsto t).mono_left nhdsWithin_le_nhds
          rwa [show C * t ^ 2 = 0 by rw [← z]; ring] at q
        show Tendsto _ _ (𝓝 (f t x)); rw [f0]; exact this
      · have a : ContinuousAt G (t, kept s1 s2 (x / t ^ 2)) := (h _ (mem t ht x)).continuousAt
        have b : ContinuousAt (fun s : ℝ => (s, kept s1 s2 (x / s ^ 2))) t := continuousAt_id.prodMk ((kept_c s1 s2).continuousAt.comp (continuousAt_const.div (continuousAt_id.pow 2) (pow_ne_zero 2 z.ne')))
        exact ((continuousAt_id.pow 2).mul (ContinuousAt.comp (g := G) (f := fun s : ℝ => (s, kept s1 s2 (x / s ^ 2))) a b)).continuousWithinAt
    · rw [Real.norm_eq_abs, Real.coe_toNNReal _ L0]
      exact (bd t ht x).trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (h0.trans ht.1) ht.2 2) hC0)
    · rw [Real.coe_toNNReal _ L0, Real.coe_toNNReal _ (mul_nonneg L0 (sub_nonneg.2 hT))]
      show C * T ^ 2 * max (T - t0) (t0 - t0) ≤ _
      rw [sub_self, max_eq_left (sub_nonneg.2 hT)]; simp
  obtain ⟨p, p1, p2⟩ := pl.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  have pc : ContinuousOn p (Icc t0 T) := fun t ht => (p2 t ht).continuousWithinAt
  refine ⟨p, p1, pc, fun t ht => (p2 t ⟨ht.1.le, ht.2.le⟩).hasDerivAt (Icc_mem_nhds ht.1 ht.2), fun t ht => ?_⟩
  have key := image_norm_le_of_norm_deriv_right_le_deriv_boundary (f := fun t => p t - p0) (f' := fun t => f t (p t)) (a := t0) (b := T) (B := fun t => C * (t ^ 3 - t0 ^ 3) / 3) (B' := fun t => C * t ^ 2)
    (pc.sub continuousOn_const) (fun s hs => ((p2 s ⟨hs.1, hs.2.le⟩).mono_of_mem_nhdsWithin (Icc_mem_nhdsGE_of_mem hs)).sub_const p0) (by simp [show p t0 = p0 from p1])
    (fun s => ((((hasDerivAt_id s).fun_pow 3).sub_const (t0 ^ 3)).const_mul C |>.div_const 3).congr_deriv (by simp; ring)) (fun s hs => bd s ⟨hs.1, hs.2.le⟩ _)
  exact key ht
end LCC23
