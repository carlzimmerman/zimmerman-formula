import LCC22_Push
/-! THE PUSH'S RULE IN FULL, in both of its stretches: the push at a flux, and the first change of the push's store under any change of the flux and of the threshold. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC21 LCC22

/-- the push has no jumps -/
lemma push_c {d eps : ℝ} (hd : 0 < d) (he : 0 < eps) : Continuous (push d eps) := by
  have key : ∀ D D' : ℝ, |push d eps D' - push d eps D| ≤ 1 / eps * |D' - D| := fun D D' => by
    rw [one_div, ← div_eq_inv_mul, le_div_iff₀ he]
    rcases le_total D D' with h | h
    · obtain ⟨u, v⟩ := push_step he (push_spec hd he D) (push_spec hd he D') h; rw [abs_of_nonneg (sub_nonneg.2 u), abs_of_nonneg (sub_nonneg.2 h)]; linarith
    · obtain ⟨u, v⟩ := push_step he (push_spec hd he D') (push_spec hd he D) h; rw [abs_of_nonpos (sub_nonpos.2 u), abs_of_nonpos (sub_nonpos.2 h)]; linarith
  exact (LipschitzWith.of_dist_le_mul (K := (1 / eps).toNNReal) fun D' D => by
    rw [Real.dist_eq, Real.dist_eq, Real.coe_toNNReal _ (by positivity)]; exact key D D').continuous
/-- the push at a flux of size q -/
noncomputable def pg (c : Par) (d q : ℝ) : ℝ := c.a0 * push d c.eps (kk c * q)
/-- the slope of the store in the threshold -/
noncomputable def wd (c : Par) (d q : ℝ) : ℝ := fderiv ℝ (fun z : ℝ × ℝ => Wr c z.1 z.2) (d, q) (1, 0)
lemma Wr_p (c : Par) {d : ℝ} (hd : 0 < d) (p : ℝ) : HasDerivAt (fun p => Wr c d p) (pg c d p) p := by
  have k : Continuous fun s : ℝ => c.a0 * push d c.eps (4 * Real.pi * c.G * s / c.a0) := continuous_const.mul ((push_c hd c.he).comp (by fun_prop))
  refine (k.integral_hasStrictDerivAt 0 p).hasDerivAt.congr_deriv ?_
  unfold pg kk; congr 2; ring
lemma Wr_d (c : Par) {d : ℝ} (hd : 0 < d) (p : ℝ) : DifferentiableAt ℝ (fun z : ℝ × ℝ => Wr c z.1 z.2) (d, p) := (Wr_c1 c hd p).differentiableAt (by simp)
lemma Wr_go (c : Par) {d P : ℝ → ℝ} {d' P' : ℝ} (hd : HasDerivAt d d' 0) (hP : HasDerivAt P P' 0) (h0 : 0 < d 0) :
    HasDerivAt (fun s => Wr c (d s) (P s)) (pg c (d 0) (P 0) * P' + wd c (d 0) (P 0) * d') 0 := by
  have D := (Wr_d c h0 (P 0)).hasFDerivAt
  have a := D.comp_hasDerivAt (0 : ℝ) (hd.prodMk hP)
  have b : fderiv ℝ (fun z : ℝ × ℝ => Wr c z.1 z.2) (d 0, P 0) (0, 1) = pg c (d 0) (P 0) := (D.comp_hasDerivAt (P 0) ((hasDerivAt_const (P 0) (d 0)).prodMk (hasDerivAt_id (P 0)))).unique (Wr_p c h0 (P 0))
  refine a.congr_deriv ?_
  rw [show ((d', P') : ℝ × ℝ) = d' • ((1, 0) : ℝ × ℝ) + P' • ((0, 1) : ℝ × ℝ) by simp, map_add, map_smul, map_smul, b]
  unfold wd; simp only [smul_eq_mul]; ring
/-- store and slope have no jumps -/
lemma Wr_cont (c : Par) {d : ℝ} (hd : 0 < d) : Continuous fun p => Wr c d p := continuous_iff_continuousAt.2 fun p => (Wr_p c hd p).continuousAt
lemma wd_cont (c : Par) {d : ℝ} (hd : 0 < d) : Continuous fun p => wd c d p := continuous_iff_continuousAt.2 fun p => by
  have a : ContinuousAt (fun z : ℝ × ℝ => fderiv ℝ (fun z : ℝ × ℝ => Wr c z.1 z.2) z) (d, p) := (Wr_c1 c hd p).continuousAt_fderiv (by simp)
  exact ((ContinuousAt.comp (f := fun p : ℝ => (d, p)) a (by fun_prop)).clm_apply continuousAt_const)
/-- the first change of the store: the metric X times one, changed by H; the flux P, not zero, changed by V; the threshold's number changed by m -/
lemma W_go (w : Law) {mu tau X : ℝ} {P : Space} (ht : HasDerivAt w.thr tau mu) (hX : 0 < X) (hP : 0 < P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2) (H : Fin 3 → Fin 3 → ℝ) (V : Space) (m : ℝ) :
    HasDerivAt (fun s : ℝ => Wr w.c (w.thr (mu + s * m)) √(LCC13.sq (fun i j => (if i = j then X else 0) + s * H i j) (P + s • V)))
      (pg w.c (w.thr mu) √(X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2)) * (((∑ i, ∑ j, H i j * P i * P j) / 2 + X * ∑ i, P i * V i) / √(X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2))) + wd w.c (w.thr mu) √(X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2)) * (tau * m)) 0 := by
  have h0 := w.pos mu
  have ln : ∀ x y : ℝ, HasDerivAt (fun s : ℝ => x + s * y) y 0 := fun x y => by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const y).const_add x
  have lt : HasDerivAt (fun s : ℝ => w.thr (mu + s * m)) (tau * m) 0 := HasDerivAt.comp (h₂ := w.thr) (0 : ℝ) (by simpa using ht) (ln mu m)
  have q : HasDerivAt (fun s : ℝ => LCC13.sq (fun i j => (if i = j then X else 0) + s * H i j) (P + s • V)) ((∑ i, ∑ j, H i j * P i * P j) + 2 * (X * ∑ i, P i * V i)) 0 := by
    refine (HasDerivAt.fun_sum (u := Finset.univ) fun i _ => HasDerivAt.fun_sum (u := Finset.univ) fun j _ => ((ln (if i = j then X else 0) (H i j)).fun_mul (ln (P i) (V i))).fun_mul (ln (P j) (V j))).congr_deriv ?_
    simp only [Fin.sum_univ_three]; simp; ring
  have v : LCC13.sq (fun i j => (if i = j then X else 0) + (0 : ℝ) * H i j) (P + (0 : ℝ) • V) = X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2) := by
    unfold LCC13.sq; simp only [Fin.sum_univ_three]; simp; ring
  have pp : 0 < X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2) := mul_pos hX hP
  have m0 : mu + 0 * m = mu := by ring
  refine (Wr_go w.c lt (q.sqrt (by rw [v]; exact pp.ne')) (by simpa using h0)).congr_deriv ?_
  rw [v, m0]
  have := (Real.sqrt_pos.2 pp).ne'
  field_simp
end LCC23
