import LCC7_Tools
import LCC7_Law
/-! S7: a ring of cells. -/
open Set Filter Topology
open scoped NNReal
namespace LCC7
open LCC1

/-! ### every start runs for a while -/

section start
variable {E : Type*} [NormedAddCommGroup E]

/-- does not change faster than some number, near u -/
def Calm {G : Type*} [PseudoMetricSpace G] (f : E → G) (u : E) : Prop := ∃ K : ℝ≥0, ∃ s ∈ 𝓝 u, LipschitzOnWith K f s

lemma Calm.cont {f : E → ℝ} {u : E} (h : Calm f u) : ContinuousAt f u := by
  obtain ⟨K, s, hs, l⟩ := h; exact l.continuousOn.continuousAt hs

lemma Calm.const (a : ℝ) (u : E) : Calm (fun _ : E => a) u := ⟨0, univ, univ_mem, (LipschitzWith.const a).lipschitzOnWith⟩

lemma Calm.add {f g : E → ℝ} {u : E} (hf : Calm f u) (hg : Calm g u) : Calm (fun x => f x + g x) u := by
  obtain ⟨K, s, hs, l⟩ := hf; obtain ⟨K', s', hs', l'⟩ := hg
  exact ⟨K + K', s ∩ s', inter_mem hs hs', (l.mono inter_subset_left).add (l'.mono inter_subset_right)⟩

lemma Calm.mul {f g : E → ℝ} {u : E} (hf : Calm f u) (hg : Calm g u) : Calm (fun x => f x * g x) u := by
  have bf : ∀ᶠ x in 𝓝 u, |f x| ≤ |f u| + 1 := (hf.cont.abs.eventually_lt continuousAt_const (lt_add_one _)).mono fun _ h => h.le
  have bg : ∀ᶠ x in 𝓝 u, |g x| ≤ |g u| + 1 := (hg.cont.abs.eventually_lt continuousAt_const (lt_add_one _)).mono fun _ h => h.le
  obtain ⟨K, s, hs, l⟩ := hf; obtain ⟨K', s', hs', l'⟩ := hg
  refine ⟨Real.toNNReal ((|f u| + 1) * K' + (|g u| + 1) * K), s ∩ s' ∩ ({x | |f x| ≤ |f u| + 1} ∩ {x | |g x| ≤ |g u| + 1}), inter_mem (inter_mem hs hs') (inter_mem bf bg), ?_⟩
  refine LipschitzOnWith.of_dist_le_mul fun x hx y hy => ?_
  rw [Real.coe_toNNReal _ (by positivity)]
  have a := l.dist_le_mul x hx.1.1 y hy.1.1
  have a' := l'.dist_le_mul x hx.1.2 y hy.1.2
  have b : |f x| ≤ |f u| + 1 := hx.2.1
  have b' : |g y| ≤ |g u| + 1 := hy.2.2
  rw [Real.dist_eq] at a a' ⊢
  have e : f x * g x - f y * g y = f x * (g x - g y) + g y * (f x - f y) := by ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul, add_mul, mul_assoc, mul_assoc]
  exact add_le_add (mul_le_mul b a' (abs_nonneg _) (by positivity)) (mul_le_mul b' a (abs_nonneg _) (by positivity))

lemma Calm.neg {f : E → ℝ} {u : E} (hf : Calm f u) : Calm (fun x => -f x) u := by simpa using (Calm.const (-1) u).mul hf
lemma Calm.sub {f g : E → ℝ} {u : E} (hf : Calm f u) (hg : Calm g u) : Calm (fun x => f x - g x) u := by simpa [sub_eq_add_neg] using hf.add hg.neg

lemma Calm.comp {p : ℝ → ℝ} {f : E → ℝ} {u : E} (hf : Calm f u) (hp : Calm p (f u)) : Calm (fun x => p (f x)) u := by
  have c := hf.cont
  obtain ⟨K, s, hs, l⟩ := hf; obtain ⟨K', s', hs', l'⟩ := hp
  exact ⟨K' * K, s ∩ f ⁻¹' s', inter_mem hs (c hs'), l'.comp (l.mono inter_subset_left) fun x hx => hx.2⟩

lemma Calm.pi {n : ℕ} {f : E → Fin n → ℝ} {u : E} (h : ∀ i, Calm (fun x => f x i) u) : Calm f u := by
  choose K s hs l using h
  refine ⟨∑ i, K i, ⋂ i, s i, (Filter.iInter_mem).2 hs, LipschitzOnWith.of_dist_le_mul fun x hx y hy => ?_⟩
  refine (dist_pi_le_iff (by positivity)).2 fun i => ((l i).dist_le_mul x (mem_iInter.1 hx i) y (mem_iInter.1 hy i)).trans ?_
  refine mul_le_mul_of_nonneg_right ?_ dist_nonneg
  exact_mod_cast Finset.single_le_sum (f := K) (fun _ _ => zero_le) (Finset.mem_univ i)

lemma Calm.pair {n : ℕ} {f g : E → Fin n → ℝ} {u : E} (hf : Calm f u) (hg : Calm g u) : Calm (fun x => (f x, g x)) u := by
  obtain ⟨K, s, hs, l⟩ := hf; obtain ⟨K', s', hs', l'⟩ := hg
  exact ⟨max K K', s ∩ s', inter_mem hs hs', (l.mono inter_subset_left).prodMk (l'.mono inter_subset_right)⟩

lemma runs_a_while [NormedSpace ℝ E] [CompleteSpace E] {f : E → E} {u : E} (h : Calm f u) : ∃ r > 0, ∃ x : ℝ → E, x 0 = u ∧ ∀ t ∈ Ioo (-r) r, HasDerivAt x (f (x t)) t := by
  obtain ⟨K, s, hs, l⟩ := h
  obtain ⟨a, a0, ha⟩ := Metric.nhds_basis_closedBall.mem_iff.1 hs
  have hl := l.mono ha
  have L0 : 0 < K * a + ‖f u‖ + 1 := by positivity
  have b : ∀ x ∈ Metric.closedBall u a, ‖f x‖ ≤ K * a + ‖f u‖ + 1 := fun x hx => by
    have h1 := hl.dist_le_mul x hx u (Metric.mem_closedBall_self a0.le)
    have h2 : (K : ℝ) * dist x u ≤ K * a := mul_le_mul_of_nonneg_left hx K.2
    rw [dist_eq_norm] at h1
    have := norm_le_norm_sub_add (f x) (f u)
    linarith
  set r := a / (K * a + ‖f u‖ + 1) with hr
  have r0 : 0 < r := div_pos a0 L0
  have P : IsPicardLindelof (fun _ => f) (tmin := -r) (tmax := r) ⟨0, by constructor <;> linarith⟩ u ⟨a, a0.le⟩ 0 ⟨K * a + ‖f u‖ + 1, L0.le⟩ K := by
    refine IsPicardLindelof.of_time_independent b hl ?_
    have e : (K * a + ‖f u‖ + 1) * r = a := by rw [hr]; field_simp
    show (K * a + ‖f u‖ + 1) * max (r - 0) (0 - -r) ≤ a - 0
    rw [sub_zero, sub_zero, zero_sub, neg_neg, max_self, e]
  obtain ⟨x, x0, hx⟩ := P.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  exact ⟨r, r0, x, x0, fun t ht => (hx t (Ioo_subset_Icc_self ht)).hasDerivAt (Icc_mem_nhds ht.1 ht.2)⟩
end start

/-! ### sums round the ring -/

section ring
variable {n : ℕ} [NeZero n]

lemma sum_next (f : Fin n → ℝ) : ∑ i, f (i + 1) = ∑ i, f i := Equiv.sum_comp (Equiv.addRight (1 : Fin n)) f
lemma sum_prev (f : Fin n → ℝ) : ∑ i, f (i - 1) = ∑ i, f i := Equiv.sum_comp (Equiv.subRight (1 : Fin n)) f

/-- by parts, round the ring -/
lemma parts (a g : Fin n → ℝ) : ∑ i, a i * (g i - g (i - 1)) = -∑ i, g i * (a (i + 1) - a i) := by
  have : ∑ i, a i * g (i - 1) = ∑ i, a (i + 1) * g i := by rw [← sum_next fun i => a i * g (i - 1)]; simp
  simp only [mul_sub, Finset.sum_sub_distrib]
  rw [this]; simp only [mul_comm]; ring

/-- from cell 0 to any cell the steps add up to at most all steps -/
lemma walk (a : Fin n → ℝ) (i : Fin n) : |a i - a 0| ≤ ∑ j, |a (j + 1) - a j| := by
  have h : ∀ k : ℕ, |a (Fin.ofNat n k) - a 0| ≤ ∑ j ∈ Finset.range k, |a (Fin.ofNat n j + 1) - a (Fin.ofNat n j)| := fun k => by
    induction k with
    | zero => simp
    | succ k ih =>
      have e : (Fin.ofNat n (k + 1) : Fin n) = Fin.ofNat n k + 1 := by ext; simp [Fin.val_add]
      rw [Finset.sum_range_succ, e]
      calc _ = |(a (Fin.ofNat n k) - a 0) + (a (Fin.ofNat n k + 1) - a (Fin.ofNat n k))| := by congr 1; ring
        _ ≤ _ := (abs_add_le _ _).trans (add_le_add ih le_rfl)
  have e : ∀ j : Fin n, Fin.ofNat n (j : ℕ) = j := fun j => by ext; simp
  have := h i
  rw [e] at this
  refine this.trans ?_
  have s : ∑ j, |a (j + 1) - a j| = ∑ j ∈ Finset.range n, |a (Fin.ofNat n j + 1) - a (Fin.ofNat n j)| := by
    rw [← Fin.sum_univ_eq_sum_range (fun j => |a (Fin.ofNat n j + 1) - a (Fin.ofNat n j)|)]; simp only [e]
  rw [s]
  exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_subset_range.2 i.2.le) fun _ _ _ => abs_nonneg _

lemma climb_eq (x th : Fin n → ℝ) : climb x th = ∑ i, th i * x i - (∑ j, th j) * (∑ j, x j) / n := by
  have n0 : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.2 (NeZero.ne n)
  unfold climb
  simp only [sub_mul, mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.mul_sum, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp; ring

variable {p : ℝ → ℝ} {K Q h : ℝ} {I : Set ℝ} {x th : ℝ → Fin n → ℝ} {t : ℝ}

/-- the rate of the quantity: two sums, neither negative -/
lemma cell_rate (hK : 0 < K) (hQ : 0 < Q) (c : Cells p K Q h I x th) (ht : t ∈ I) :
    HasDerivAt (fun r => climb (x r) (th r)) ((-∑ i, (Q / p (x t (i + 1)) - Q / p (x t i)) * (x t (i + 1) - x t i)) / h ^ 2
      + K / Q * (∑ i, Q / p (x t i) * (Q / p (x t (i + 1))) * (th t (i + 1) - th t i) ^ 2) / h ^ 2) t ∧
    HasDerivAt (fun r => ∑ i, x r i) 0 t ∧ HasDerivAt (fun r => ∑ i, th r i) 0 t := by
  set A : Fin n → ℝ := fun i => Q / p (x t i) with hA
  set g : Fin n → ℝ := fun i => A i * A (i + 1) * (th t (i + 1) - th t i) with hg
  have dx : ∀ i, HasDerivAt (fun r => x r i) (-(K / Q / h ^ 2) * (g i - g (i - 1))) t := fun i =>
    (c.slope t ht i).congr_deriv (by simp only [hg, hA, sub_add_cancel]; ring)
  have dt : ∀ i, HasDerivAt (fun r => th r i) (((A (i + 1) - A i) - (A (i - 1 + 1) - A (i - 1))) / h ^ 2) t := fun i =>
    (c.spread t ht i).congr_deriv (by simp only [hA, sub_add_cancel]; ring)
  have sx : HasDerivAt (fun r => ∑ i, x r i) 0 t := (HasDerivAt.fun_sum fun i _ => dx i).congr_deriv (by
    rw [← Finset.mul_sum, Finset.sum_sub_distrib, sum_prev g, sub_self, mul_zero])
  have st : HasDerivAt (fun r => ∑ i, th r i) 0 t := (HasDerivAt.fun_sum fun i _ => dt i).congr_deriv (by
    rw [← Finset.sum_div, Finset.sum_sub_distrib, sum_prev fun i => A (i + 1) - A i, sub_self, zero_div])
  refine ⟨?_, sx, st⟩
  have e : (fun r => climb (x r) (th r)) = fun r => ∑ i, th r i * x r i - (∑ j, th r j) * (∑ j, x r j) / n := funext fun r => climb_eq _ _
  rw [e]
  refine ((HasDerivAt.fun_sum fun i _ => (dt i).mul (dx i)).sub ((st.mul sx).div_const _)).congr_deriv ?_
  have e1 := parts (fun i => x t i) (fun i => A (i + 1) - A i)
  have e2 := parts (fun i => th t i) g
  have f1 : ∑ i, ((A (i + 1) - A i) - (A (i - 1 + 1) - A (i - 1))) / h ^ 2 * x t i = (-∑ i, (A (i + 1) - A i) * (x t (i + 1) - x t i)) / h ^ 2 := by
    rw [← e1, Finset.sum_div]; exact Finset.sum_congr rfl fun i _ => by ring
  have f2 : ∑ i, th t i * (-(K / Q / h ^ 2) * (g i - g (i - 1))) = K / Q * (∑ i, A i * A (i + 1) * (th t (i + 1) - th t i) ^ 2) / h ^ 2 := by
    have : ∑ i, th t i * (-(K / Q / h ^ 2) * (g i - g (i - 1))) = -(K / Q / h ^ 2) * ∑ i, th t i * (g i - g (i - 1)) := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [this, e2]
    have : ∑ i, g i * (th t (i + 1) - th t i) = ∑ i, A i * A (i + 1) * (th t (i + 1) - th t i) ^ 2 := Finset.sum_congr rfl fun i _ => by simp only [hg]; ring
    rw [this]; ring
  rw [Finset.sum_add_distrib, f1, f2]; ring

lemma cell_signs (hp : Rule p) (hQ : 0 < Q) (c : Cells p K Q h I x th) (ht : t ∈ I) :
    (∀ i, 0 < Q / p (x t i)) ∧ ∀ i j, (Q / p (x t i) - Q / p (x t j)) * (x t i - x t j) ≤ 0 ∧ ((Q / p (x t i) - Q / p (x t j)) * (x t i - x t j) = 0 → x t i = x t j) := by
  have pp := fun i => hp.pos _ (c.pulls t ht i)
  refine ⟨fun i => div_pos hQ (pp i), fun i j => ?_⟩
  have down : ∀ i j, x t i < x t j → Q / p (x t j) < Q / p (x t i) := fun i j hh => div_lt_div_of_pos_left hQ (pp i) (hp.up (c.pulls t ht i) (c.pulls t ht j) hh)
  rcases lt_trichotomy (x t i) (x t j) with hh | hh | hh
  · have := mul_neg_of_pos_of_neg (sub_pos.2 (down i j hh)) (sub_neg.2 hh)
    exact ⟨this.le, fun e => absurd e this.ne⟩
  · simp [hh]
  · have := mul_neg_of_neg_of_pos (sub_neg.2 (down j i hh)) (sub_pos.2 hh)
    exact ⟨this.le, fun e => absurd e this.ne⟩

/-- (c) and (d) of S7 in one: with the quantity where it was the cells were at rest, and above zero it runs into its bound -/
lemma cells_both (hp : Rule p) (hK : 0 < K) (hQ : 0 < Q) (hh : 0 < h) {t0 t1 : ℝ} (c : Cells p K Q h (Icc t0 t1) x th) :
    (t0 < t1 → climb (x t1) (th t1) = climb (x t0) (th t0) → ∀ t ∈ Icc t0 t1, ∀ i, x t i = x t0 0 ∧ th t i = th t0 0) ∧
    (t0 ≤ t1 → 0 < climb (x t0) (th t0) → t1 - t0 < 4 * (∑ i, x t0 i) ^ 2 * n * h ^ 2 * p (∑ i, x t0 i) ^ 2 / (K * Q * climb (x t0) (th t0))) := by
    have n0 : (0 : ℝ) < n := Nat.cast_pos.2 (NeZero.pos n)
    have R := fun t ht => cell_rate hK hQ c (t := t) ht
    have G := fun t ht => cell_signs hp hQ c (t := t) ht
    have a0 : ∀ t ∈ Icc t0 t1, 0 ≤ -∑ i, (Q / p (x t (i + 1)) - Q / p (x t i)) * (x t (i + 1) - x t i) := fun t ht =>
      neg_nonneg.2 (Finset.sum_nonpos fun i _ => ((G t ht).2 (i + 1) i).1)
    have b0 : ∀ t ∈ Icc t0 t1, 0 ≤ ∑ i, Q / p (x t i) * (Q / p (x t (i + 1))) * (th t (i + 1) - th t i) ^ 2 := fun t ht =>
      Finset.sum_nonneg fun i _ => mul_nonneg (mul_pos ((G t ht).1 i) ((G t ht).1 (i + 1))).le (sq_nonneg _)
    have kq : 0 < K / Q := div_pos hK hQ
    have h2 : 0 < h ^ 2 := by positivity
    have sX : ∀ t ∈ Icc t0 t1, ∑ i, x t i = ∑ i, x t0 i := constant_of_has_deriv_right_zero (fun t ht => (R t ht).2.1.continuousAt.continuousWithinAt) fun t ht => (R t (Ico_subset_Icc_self ht)).2.1.hasDerivWithinAt
    have sT : ∀ t ∈ Icc t0 t1, ∑ i, th t i = ∑ i, th t0 i := constant_of_has_deriv_right_zero (fun t ht => (R t ht).2.2.continuousAt.continuousWithinAt) fun t ht => (R t (Ico_subset_Icc_self ht)).2.2.hasDerivWithinAt
    have ring_same : ∀ a : Fin n → ℝ, (∀ i, a (i + 1) - a i = 0) → ∀ i, a i = a 0 := fun a ha i => by
      have := walk a i; simp only [ha, abs_zero, Finset.sum_const_zero] at this
      exact sub_eq_zero.1 (abs_nonpos_iff.1 this)
    have even : ∀ a : Fin n → ℝ, (∀ i, a i = a 0) → ∀ i, a i = (∑ j, a j) / n := fun a ha i => by
      rw [Finset.sum_congr rfl fun j _ => ha j, ha i]; simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; field_simp
    constructor
    · intro h01 same
      have mono : MonotoneOn (fun r => climb (x r) (th r)) (Icc t0 t1) := by
        refine monotoneOn_of_deriv_nonneg (convex_Icc _ _) (fun t ht => (R t ht).1.continuousAt.continuousWithinAt) (fun t ht => (R t (interior_subset ht)).1.differentiableAt.differentiableWithinAt) fun t ht => ?_
        have ht := interior_subset ht
        rw [(R t ht).1.deriv]; exact add_nonneg (div_nonneg (a0 t ht) h2.le) (div_nonneg (mul_nonneg kq.le (b0 t ht)) h2.le)
      have l := left_mem_Icc.2 h01.le
      have r := right_mem_Icc.2 h01.le
      have flat : ∀ t ∈ Icc t0 t1, climb (x t) (th t) = climb (x t0) (th t0) := fun t ht => by
        have h1 := mono ht r ht.2; have h2 := mono l ht ht.1
        simp only at h1 h2; exact le_antisymm (h1.trans same.le) h2
      have all : ∀ t ∈ Icc t0 t1, (∀ i, x t i = x t 0) ∧ ∀ i, th t i = th t 0 := fun t ht => by
        have d := (R t ht).1.hasDerivWithinAt (s := Icc t0 t1)
        have d' : HasDerivWithinAt (fun r => climb (x r) (th r)) 0 (Icc t0 t1) t := (hasDerivWithinAt_const t _ (climb (x t0) (th t0))).congr flat (flat t ht)
        have e := (uniqueDiffOn_Icc h01 t ht).eq_deriv _ d d'
        have p1 := div_nonneg (a0 t ht) h2.le
        have p2 := div_nonneg (mul_nonneg kq.le (b0 t ht)) h2.le
        have e1 : (-∑ i, (Q / p (x t (i + 1)) - Q / p (x t i)) * (x t (i + 1) - x t i)) / h ^ 2 = 0 := by linarith
        have e2 : K / Q * (∑ i, Q / p (x t i) * (Q / p (x t (i + 1))) * (th t (i + 1) - th t i) ^ 2) / h ^ 2 = 0 := by linarith
        have e1' := neg_eq_zero.1 ((div_eq_zero_iff.1 e1).resolve_right h2.ne')
        have e2' := (mul_eq_zero.1 ((div_eq_zero_iff.1 e2).resolve_right h2.ne')).resolve_left kq.ne'
        have z1 := (Finset.sum_eq_zero_iff_of_nonpos fun i _ => ((G t ht).2 (i + 1) i).1).1 e1'
        have z2 := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => mul_nonneg (mul_pos ((G t ht).1 i) ((G t ht).1 (i + 1))).le (sq_nonneg _)).1 e2'
        refine ⟨ring_same _ fun i => sub_eq_zero.2 (((G t ht).2 (i + 1) i).2 (z1 i (Finset.mem_univ i))), ring_same _ fun i => ?_⟩
        have := (mul_eq_zero.1 (z2 i (Finset.mem_univ i))).resolve_left (mul_pos ((G t ht).1 i) ((G t ht).1 (i + 1))).ne'
        exact pow_eq_zero_iff (two_ne_zero) |>.1 this
      intro t ht i
      exact ⟨by rw [even _ (all t ht).1 i, even _ (all t0 l).1 0, sX t ht], by rw [even _ (all t ht).2 i, even _ (all t0 l).2 0, sT t ht]⟩
    · intro h01 up
      have l := left_mem_Icc.2 h01
      set X := ∑ i, x t0 i with hX
      have X0 : 0 < X := Finset.sum_pos (fun i _ => c.pulls t0 l i) Finset.univ_nonempty
      have pX := hp.pos X X0
      have C0 : 0 < 4 * X ^ 2 * n * h ^ 2 * p X ^ 2 / (K * Q) := by positivity
      have key : ∀ t ∈ Icc t0 t1, climb (x t) (th t) ^ 2 / (4 * X ^ 2 * n * h ^ 2 * p X ^ 2 / (K * Q)) ≤ (-∑ i, (Q / p (x t (i + 1)) - Q / p (x t i)) * (x t (i + 1) - x t i)) / h ^ 2
          + K / Q * (∑ i, Q / p (x t i) * (Q / p (x t (i + 1))) * (th t (i + 1) - th t i) ^ 2) / h ^ 2 := fun t ht => by
        set W := ∑ j, |th t (j + 1) - th t j| with hW
        set D := ∑ j, (th t (j + 1) - th t j) ^ 2 with hD
        have W2 : W ^ 2 ≤ n * D := by
          have := sq_sum_le_card_mul_sum_sq (s := (Finset.univ : Finset (Fin n))) (f := fun j => |th t (j + 1) - th t j|)
          simpa only [sq_abs, Finset.card_univ, Fintype.card_fin] using this
        have W0 : 0 ≤ W := Finset.sum_nonneg fun _ _ => abs_nonneg _
        have ce : climb (x t) (th t) = ∑ i, (th t i - th t 0) * (x t i - X / n) := by
          rw [climb_eq, sX t ht]
          simp only [sub_mul, mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.mul_sum, sX t ht, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
          field_simp; ring
        have sa : ∑ i, |x t i - X / n| ≤ 2 * X := by
          have : ∑ i, (x t i + X / n) = 2 * X := by
            rw [Finset.sum_add_distrib, sX t ht]; simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; field_simp; ring
          rw [← this]
          refine Finset.sum_le_sum fun i _ => ?_
          have h1 := c.pulls t ht i; have h2 := div_pos X0 n0
          rw [abs_le]; constructor <;> linarith
        have c1 : |climb (x t) (th t)| ≤ W * (2 * X) := by
          rw [ce]
          refine (Finset.abs_sum_le_sum_abs _ _).trans (le_trans ?_ (mul_le_mul_of_nonneg_left sa W0))
          rw [Finset.mul_sum]
          exact Finset.sum_le_sum fun i _ => by rw [abs_mul]; exact mul_le_mul_of_nonneg_right (walk _ i) (abs_nonneg _)
        have c2 : climb (x t) (th t) ^ 2 ≤ 4 * X ^ 2 * n * D := by
          calc _ = |climb (x t) (th t)| ^ 2 := (sq_abs _).symm
            _ ≤ (W * (2 * X)) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) c1 2
            _ = W ^ 2 * (4 * X ^ 2) := by ring
            _ ≤ n * D * (4 * X ^ 2) := mul_le_mul_of_nonneg_right W2 (by positivity)
            _ = _ := by ring
        have low : ∀ i, Q / p X ≤ Q / p (x t i) := fun i => by
          refine div_le_div_of_nonneg_left hQ.le (hp.pos _ (c.pulls t ht i)) (hp.up.monotoneOn (c.pulls t ht i) X0 ?_)
          rw [← sX t ht]; exact Finset.single_le_sum (f := fun i => x t i) (fun j _ => (c.pulls t ht j).le) (Finset.mem_univ i)
        have c3 : (Q / p X) ^ 2 * D ≤ ∑ i, Q / p (x t i) * (Q / p (x t (i + 1))) * (th t (i + 1) - th t i) ^ 2 := by
          rw [hD, Finset.mul_sum]
          refine Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
          rw [sq]; exact mul_le_mul (low i) (low (i + 1)) (div_pos hQ pX).le ((G t ht).1 i).le
        have c4 : K / Q * ((Q / p X) ^ 2 * D) / h ^ 2 ≤ K / Q * (∑ i, Q / p (x t i) * (Q / p (x t (i + 1))) * (th t (i + 1) - th t i) ^ 2) / h ^ 2 :=
          div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left c3 kq.le) h2.le
        have p1 := div_nonneg (a0 t ht) h2.le
        refine le_trans ?_ (le_add_of_nonneg_left p1)
        refine le_trans ?_ c4
        rw [div_le_iff₀ C0]
        refine c2.trans (le_of_eq ?_)
        field_simp
      have := (ends_soon C0 h01 (fun t ht => (R t ht).1) key).1 up
      rwa [div_div] at this

theorem s7 : S7 := by
  refine ⟨fun c b hb => ⟨rule_along c b, fun P x hx e => along_eq c hb hx e⟩, ?_⟩
  intro n _ p K Q h hp hK hQ hh
  constructor
  · intro x0 th0 pos
    let A : Fin n → (Fin n → ℝ) × (Fin n → ℝ) → ℝ := fun i u => Q / p (u.1 i)
    let f : (Fin n → ℝ) × (Fin n → ℝ) → (Fin n → ℝ) × (Fin n → ℝ) := fun u =>
      (fun i => -(K / Q * (A i u * A (i + 1) u * (u.2 (i + 1) - u.2 i) - A (i - 1) u * A i u * (u.2 i - u.2 (i - 1))) / h ^ 2), fun i => (A (i + 1) u - 2 * A i u + A (i - 1) u) / h ^ 2)
    have c1 : ∀ i, Calm (fun u : (Fin n → ℝ) × (Fin n → ℝ) => u.1 i) (x0, th0) := fun i => ⟨1, univ, univ_mem, ((LipschitzWith.eval i).comp LipschitzWith.prod_fst |>.weaken (by simp)).lipschitzOnWith⟩
    have c2 : ∀ i, Calm (fun u : (Fin n → ℝ) × (Fin n → ℝ) => u.2 i) (x0, th0) := fun i => ⟨1, univ, univ_mem, ((LipschitzWith.eval i).comp LipschitzWith.prod_snd |>.weaken (by simp)).lipschitzOnWith⟩
    have cA : ∀ i, Calm (A i) (x0, th0) := fun i => by
      have cp : Calm p (x0 i) := by
        obtain ⟨k, s, hs, l⟩ := hp.lip (pos i)
        exact ⟨k, s, by rwa [nhdsWithin_eq_nhds.2 (Ioi_mem_nhds (pos i))] at hs, l⟩
      have ci : Calm (fun r : ℝ => r⁻¹) (p (x0 i)) := (contDiffAt_inv ℝ (hp.pos _ (pos i)).ne' : ContDiffAt ℝ 1 _ _).exists_lipschitzOnWith
      simpa only [A, div_eq_mul_inv] using (Calm.const Q _).mul (((c1 i).comp cp).comp (p := fun r => r⁻¹) ci)
    have cf : Calm f (x0, th0) := by
      refine Calm.pair (Calm.pi fun i => ?_) (Calm.pi fun i => ?_)
      · have := (((Calm.const (K / Q) _).mul ((((cA i).mul (cA (i + 1))).mul ((c2 (i + 1)).sub (c2 i))).sub (((cA (i - 1)).mul (cA i)).mul ((c2 i).sub (c2 (i - 1)))))).mul (Calm.const (h ^ 2)⁻¹ _)).neg
        simpa only [div_eq_mul_inv] using this
      · have := (((cA (i + 1)).sub ((Calm.const 2 _).mul (cA i))).add (cA (i - 1))).mul (Calm.const (h ^ 2)⁻¹ _)
        simpa only [div_eq_mul_inv] using this
    obtain ⟨r, r0, u, u0, du⟩ := runs_a_while cf
    have cu : ContinuousAt u 0 := (du 0 ⟨by linarith, r0⟩).continuousAt
    have ev : ∀ᶠ t in 𝓝 (0 : ℝ), ∀ i, 0 < (u t).1 i := by
      refine eventually_all.2 fun i => ?_
      have : ContinuousAt (fun t => (u t).1 i) 0 := by fun_prop
      exact this.eventually_const_lt (by simp only [u0]; exact pos i)
    obtain ⟨e, e0, he⟩ := Metric.eventually_nhds_iff.1 ev
    have sub : Ioo (-min r e) (min r e) ⊆ Ioo (-r) r := Ioo_subset_Ioo (neg_le_neg (min_le_left _ _)) (min_le_left _ _)
    refine ⟨min r e, lt_min r0 e0, fun t => (u t).1, fun t => (u t).2, by simp [u0], by simp [u0], ⟨fun t ht i => he ?_ i, fun t ht i => ?_, fun t ht i => ?_⟩⟩
    · rw [Real.dist_eq, sub_zero, abs_lt]; exact ⟨(neg_le_neg (min_le_right r e)).trans_lt ht.1, ht.2.trans_le (min_le_right _ _)⟩
    · exact (hasDerivAt_pi.1 (du t (sub ht)).fst) i
    · exact (hasDerivAt_pi.1 (du t (sub ht)).snd) i
  · intro x th t0 t1 c
    have B := cells_both hp hK hQ hh c
    exact ⟨fun h01 ex et => B.1 h01 (by rw [ex, et]), B.2⟩
end ring
end LCC7
