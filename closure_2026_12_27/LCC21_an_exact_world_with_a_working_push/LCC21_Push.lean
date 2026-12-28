import LCC13_Law
/-! The push's energy on the first stretch of its rule, where the flux is the threshold plus eps times the push: in closed form, and its slopes in threshold, lengths and flux together. And the cut-off max(u, 0)^(m+1), which has m continuous slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC10 (Shape Real3)

/-! ### the cut-off -/
lemma cut_slope (m : ℕ) (u : ℝ) : HasDerivAt (fun u : ℝ => max u 0 ^ (m + 2)) ((m + 2) * max u 0 ^ (m + 1)) u := by
  rcases lt_trichotomy u 0 with h | h | h
  · rw [max_eq_right h.le]
    refine ((hasDerivAt_const u (0 : ℝ)).congr_of_eventuallyEq ?_).congr_deriv (by simp)
    filter_upwards [Iio_mem_nhds h] with x hx using by rw [max_eq_right (le_of_lt hx)]; simp
  · subst h
    have l : HasDerivWithinAt (fun u : ℝ => max u 0 ^ (m + 2)) 0 (Iic 0) 0 := (hasDerivWithinAt_const (0 : ℝ) (Iic 0) (0 : ℝ)).congr (fun x hx => by rw [max_eq_right hx]; simp) (by simp)
    have r : HasDerivWithinAt (fun u : ℝ => max u 0 ^ (m + 2)) 0 (Ici 0) 0 := (((hasDerivAt_pow (m + 2) (0 : ℝ)).congr_deriv (by simp)).hasDerivWithinAt).congr (fun x hx => by rw [max_eq_left hx]) (by simp)
    have q := l.union r
    rw [Iic_union_Ici, hasDerivWithinAt_univ] at q
    exact q.congr_deriv (by simp)
  · rw [max_eq_left h.le]
    refine ((hasDerivAt_pow (m + 2) u).congr_of_eventuallyEq ?_).congr_deriv (by push_cast; simp)
    filter_upwards [Ioi_mem_nhds h] with x hx using by rw [max_eq_left (le_of_lt hx)]
lemma cut_cd (m : ℕ) : ContDiff ℝ m fun u : ℝ => max u 0 ^ (m + 1) := by
  induction m with
  | zero => exact contDiff_zero.2 (by fun_prop)
  | succ m ih =>
    rw [show ((m + 1 : ℕ) : WithTop ℕ∞) = (m : WithTop ℕ∞) + 1 by push_cast; rfl, contDiff_succ_iff_deriv]
    refine ⟨fun u => (cut_slope m u).differentiableAt, fun h => absurd h (by simp), ?_⟩
    rw [show deriv (fun u : ℝ => max u 0 ^ (m + 1 + 1)) = fun u => ((m : ℝ) + 2) * max u 0 ^ (m + 1) from funext fun u => (cut_slope m u).deriv]
    exact contDiff_const.mul ih

/-! ### the push on its first stretch -/
lemma push_first {d eps D : ℝ} (hd : 0 < d) (he : 0 < eps) (h : D ≤ d + eps * d) : push d eps D = max (D - d) 0 / eps := by
  refine LCC1.push_unique he (push_spec hd he D) ⟨by positivity, fun z => ?_, fun z => ?_⟩
  · have : max (D - d) 0 = 0 := by rcases div_eq_zero_iff.1 z with h | h; exacts [h, absurd h he.ne']
    linarith [le_max_left (D - d) 0]
  · have p : 0 < D - d := by
      by_contra n; rw [max_eq_right (not_lt.1 n)] at z; simp at z
    rw [max_eq_left p.le] at z ⊢
    have l : (D - d) / eps ≤ d := by rw [div_le_iff₀ he]; linarith
    have q : (D - d) / eps / (1 + (D - d) / eps) ≤ d := (div_le_self z.le (by linarith)).trans l
    rw [flux, max_eq_left q]; field_simp; ring

/-- k = 4 pi G/a0 -/
noncomputable def kk (c : Par) : ℝ := 4 * Real.pi * c.G / c.a0
lemma kk_pos (c : Par) : 0 < kk c := div_pos (mul_pos (mul_pos four_pos Real.pi_pos) c.hG) c.ha
/-- the push's energy on that stretch -/
lemma Wr_first (c : Par) {d p : ℝ} (hd : 0 < d) (hp : 0 ≤ p) (h : kk c * p ≤ d + c.eps * d) : Wr c d p = c.a0 / (2 * kk c * c.eps) * max (kk c * p - d) 0 ^ 2 := by
  have k := kk_pos c; have e := c.he
  have D : ∀ s : ℝ, HasDerivAt (fun s : ℝ => c.a0 / (2 * kk c * c.eps) * max (kk c * s - d) 0 ^ 2) (c.a0 * (max (kk c * s - d) 0 / c.eps)) s := fun s => by
    have a := (cut_slope 0 (kk c * s - d)).comp s (((hasDerivAt_id s).const_mul (kk c)).sub_const d)
    refine (a.const_mul (c.a0 / (2 * kk c * c.eps))).congr_deriv ?_
    simp; field_simp
  have E : EqOn (fun s : ℝ => c.a0 * push d c.eps (4 * Real.pi * c.G * s / c.a0)) (fun s => c.a0 * (max (kk c * s - d) 0 / c.eps)) (uIcc 0 p) := fun s hs => by
    rw [uIcc_of_le hp] at hs
    show c.a0 * push d c.eps (4 * Real.pi * c.G * s / c.a0) = _
    rw [show 4 * Real.pi * c.G * s / c.a0 = kk c * s by unfold kk; ring, push_first hd e ((mul_le_mul_of_nonneg_left hs.2 k.le).trans h)]
  rw [Wr, intervalIntegral.integral_congr E, intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => D s) (Continuous.intervalIntegrable (by fun_prop) _ _)]
  simp [max_eq_right (by linarith : -d ≤ 0)]

/-- its slope along a line of thresholds and flux sizes, where these have slopes -/
lemma Wr_line (c : Par) {d P : ℝ → ℝ} {d' P' : ℝ} (hd : HasDerivAt d d' 0) (hP : HasDerivAt P P' 0) (h0 : 0 < d 0) (p0 : 0 < P 0) (h : kk c * P 0 < d 0 + c.eps * d 0) :
    HasDerivAt (fun s => Wr c (d s) (P s)) (c.a0 * max (kk c * P 0 - d 0) 0 / c.eps * (P' - d' / kk c)) 0 := by
  have k := kk_pos c; have e := c.he
  have a := ((cut_slope 0 (kk c * P 0 - d 0)).comp (0 : ℝ) ((hP.const_mul (kk c)).sub hd)).const_mul (c.a0 / (2 * kk c * c.eps))
  refine (a.congr_of_eventuallyEq ?_).congr_deriv (by simp; field_simp)
  filter_upwards [hd.continuousAt.eventually (lt_mem_nhds h0), hP.continuousAt.eventually (lt_mem_nhds p0),
    ((hP.continuousAt.const_mul (kk c)).eventually_lt (hd.continuousAt.add (hd.continuousAt.const_mul c.eps)) h)] with s h1 h2 h3
  exact Wr_first c h1 h2.le h3.le
/-- and below the threshold it is flat -/
lemma Wr_flat (c : Par) {d P : ℝ → ℝ} (hd : ContinuousAt d 0) (hP : ContinuousAt P 0) (h0 : 0 < d 0) (p0 : ∀ s, 0 ≤ P s) (h : kk c * P 0 < d 0) : HasDerivAt (fun s => Wr c (d s) (P s)) 0 0 := by
  have e := c.he
  refine (hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq ?_
  filter_upwards [hd.eventually (lt_mem_nhds h0), (hP.const_mul (kk c)).eventually_lt hd h] with s h1 h2
  rw [Wr_first c h1 (p0 s) (by nlinarith), max_eq_right (by linarith)]; simp

/-- THE PUSH'S ENERGY about a resting sheet: the lengths change by H, the flux (P, 0, 0) by V, the mean charge by m. The push is a0 max(k sqrt(X) |P| - threshold, 0)/eps -/
noncomputable def pul (c : Par) (d X P : ℝ) : ℝ := c.a0 * max (kk c * (√X * |P|) - d) 0 / c.eps
lemma W_line (w : Law) {mu tau X Z P : ℝ} (ht : HasDerivAt w.thr tau mu) (hX : 0 < X) (h : kk w.c * (√X * |P|) < w.thr mu + w.c.eps * w.thr mu) (H : Fin 3 → Fin 3 → ℝ) (V : Space) (m : ℝ) :
    HasDerivAt (fun s : ℝ => Wr w.c (w.thr (mu + s * m)) √(LCC13.sq (fun i j => (if i = j then ![X, Z, Z] i else 0) + s * H i j) ((EuclideanSpace.single 0 P : Space) + s • V)))
      (pul w.c (w.thr mu) X P * ((H 0 0 * P ^ 2 / 2 + X * P * V 0) / (√X * |P|) - tau * m / kk w.c)) 0 := by
  have h0 := w.pos mu
  have lt : HasDerivAt (fun s : ℝ => w.thr (mu + s * m)) (tau * m) 0 := by
    have a : HasDerivAt (fun s : ℝ => mu + s * m) m 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const m).const_add mu
    exact HasDerivAt.comp (h₂ := w.thr) (0 : ℝ) (by simpa using ht) a
  have ln : ∀ x y : ℝ, HasDerivAt (fun s : ℝ => x + s * y) y 0 := fun x y => by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const y).const_add x
  have t : ∀ i j : Fin 3, HasDerivAt (fun s : ℝ => ((if i = j then ![X, Z, Z] i else 0) + s * H i j) * ((EuclideanSpace.single 0 P : Space) + s • V) i * ((EuclideanSpace.single 0 P : Space) + s • V) j)
      ((H i j * (EuclideanSpace.single 0 P : Space) i + (if i = j then ![X, Z, Z] i else 0) * V i) * (EuclideanSpace.single 0 P : Space) j + (if i = j then ![X, Z, Z] i else 0) * (EuclideanSpace.single 0 P : Space) i * V j) 0 := fun i j =>
    (((ln _ (H i j)).fun_mul (ln _ (V i))).fun_mul (ln _ (V j))).congr_deriv (by simp)
  have q : HasDerivAt (fun s : ℝ => LCC13.sq (fun i j => (if i = j then ![X, Z, Z] i else 0) + s * H i j) ((EuclideanSpace.single 0 P : Space) + s • V)) (H 0 0 * P ^ 2 + 2 * (X * P * V 0)) 0 := by
    refine (HasDerivAt.fun_sum fun i _ => HasDerivAt.fun_sum fun j _ => t i j).congr_deriv ?_
    simp only [Fin.sum_univ_three]; simp; ring
  have v : LCC13.sq (fun i j => (if i = j then ![X, Z, Z] i else 0) + (0 : ℝ) * H i j) ((EuclideanSpace.single 0 P : Space) + (0 : ℝ) • V) = X * P ^ 2 := by
    unfold LCC13.sq; simp only [Fin.sum_univ_three]; simp; ring
  have r : √(X * P ^ 2) = √X * |P| := by rw [Real.sqrt_mul hX.le, Real.sqrt_sq_eq_abs]
  have m0 : mu + 0 * m = mu := by ring
  by_cases hP : P = 0
  · subst hP
    refine (Wr_flat w.c lt.continuousAt q.continuousAt.sqrt (by simpa using h0) (fun s => Real.sqrt_nonneg _) (by rw [v]; simpa using h0)).congr_deriv ?_
    unfold pul; simp [max_eq_right (neg_nonpos.2 h0.le)]
  · have pp : 0 < X * P ^ 2 := by positivity
    refine (Wr_line w.c lt (q.sqrt (by rw [v]; exact pp.ne')) (by simpa using h0) (by rw [v]; exact Real.sqrt_pos.2 pp) (by rw [v, r, m0]; exact h)).congr_deriv ?_
    rw [v, r, m0]
    have x0 : √X * |P| ≠ 0 := by rw [← r]; exact (Real.sqrt_pos.2 pp).ne'
    unfold pul; field_simp
end LCC21
