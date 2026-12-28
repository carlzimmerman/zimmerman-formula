import LCC21_Push
/-! THE PUSH'S RULE on the whole of its first stretch (as long as the push E, in units of a0, keeps E/(1+E) at or below the threshold), and the first change of the push's store there, the flux in any direction. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3 LCC13 LCC21
open LCC10 (Shape Real3)

/-- the end of the first stretch, said of a push E1 -/
def Low (d E1 : ℝ) : Prop := 0 ≤ E1 ∧ E1 ≤ d * (1 + E1)
lemma Low.le {d E1 u : ℝ} (hd : 0 < d) (h : Low d E1) (u0 : 0 ≤ u) (hu : u ≤ E1) : u ≤ d * (1 + u) := by
  rcases le_or_gt 1 d with q | q
  · nlinarith
  · nlinarith [h.2]
lemma push_low {d eps D E1 : ℝ} (hd : 0 < d) (he : 0 < eps) (l : Low d E1) (h : D ≤ d + eps * E1) : push d eps D = max (D - d) 0 / eps := by
  refine LCC1.push_unique he (push_spec hd he D) ⟨by positivity, fun z => ?_, fun z => ?_⟩
  · have : max (D - d) 0 = 0 := by rcases div_eq_zero_iff.1 z with h | h; exacts [h, absurd h he.ne']
    linarith [le_max_left (D - d) 0]
  · have p : 0 < D - d := by
      by_contra n; rw [max_eq_right (not_lt.1 n)] at z; simp at z
    rw [max_eq_left p.le] at z ⊢
    have u : (D - d) / eps ≤ E1 := by rw [div_le_iff₀ he]; linarith
    have q : (D - d) / eps / (1 + (D - d) / eps) ≤ d := by rw [div_le_iff₀ (by linarith)]; exact l.le hd z.le u
    rw [flux, max_eq_left q]; field_simp; ring
lemma Wr_low (c : Par) {d p E1 : ℝ} (hd : 0 < d) (l : Low d E1) (hp : 0 ≤ p) (h : kk c * p ≤ d + c.eps * E1) : Wr c d p = c.a0 / (2 * kk c * c.eps) * max (kk c * p - d) 0 ^ 2 := by
  have k := kk_pos c; have e := c.he
  have D : ∀ s : ℝ, HasDerivAt (fun s : ℝ => c.a0 / (2 * kk c * c.eps) * max (kk c * s - d) 0 ^ 2) (c.a0 * (max (kk c * s - d) 0 / c.eps)) s := fun s => by
    have a := (cut_slope 0 (kk c * s - d)).comp s (((hasDerivAt_id s).const_mul (kk c)).sub_const d)
    refine (a.const_mul (c.a0 / (2 * kk c * c.eps))).congr_deriv ?_
    simp; field_simp
  have E : EqOn (fun s : ℝ => c.a0 * push d c.eps (4 * Real.pi * c.G * s / c.a0)) (fun s => c.a0 * (max (kk c * s - d) 0 / c.eps)) (uIcc 0 p) := fun s hs => by
    rw [uIcc_of_le hp] at hs
    show c.a0 * push d c.eps (4 * Real.pi * c.G * s / c.a0) = _
    rw [show 4 * Real.pi * c.G * s / c.a0 = kk c * s by unfold kk; ring, push_low hd e l ((mul_le_mul_of_nonneg_left hs.2 k.le).trans h)]
  rw [Wr, intervalIntegral.integral_congr E, intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => D s) (Continuous.intervalIntegrable (by fun_prop) _ _)]
  simp [max_eq_right (by linarith : -d ≤ 0)]
/-- the push at a flux of size q -/
noncomputable def pu (c : Par) (d q : ℝ) : ℝ := c.a0 * max (kk c * q - d) 0 / c.eps
lemma Wr_go (c : Par) {d P : ℝ → ℝ} {d' P' E1 : ℝ} (hd : HasDerivAt d d' 0) (hP : HasDerivAt P P' 0) (h0 : 0 < d 0) (l : 0 < E1 ∧ E1 < d 0 * (1 + E1)) (p0 : 0 < P 0) (h : kk c * P 0 < d 0 + c.eps * E1) :
    HasDerivAt (fun s => Wr c (d s) (P s)) (pu c (d 0) (P 0) * (P' - d' / kk c)) 0 := by
  have k := kk_pos c; have e := c.he
  have a := ((cut_slope 0 (kk c * P 0 - d 0)).comp (0 : ℝ) ((hP.const_mul (kk c)).sub hd)).const_mul (c.a0 / (2 * kk c * c.eps))
  refine (a.congr_of_eventuallyEq ?_).congr_deriv (by unfold pu; simp; field_simp)
  filter_upwards [hd.continuousAt.eventually (lt_mem_nhds h0), hP.continuousAt.eventually (lt_mem_nhds p0),
    ((hP.continuousAt.const_mul (kk c)).eventually_lt (hd.continuousAt.add continuousAt_const) h), (continuousAt_const.eventually_lt (hd.continuousAt.mul continuousAt_const) l.2 : ∀ᶠ s in 𝓝 0, E1 < d s * (1 + E1))] with s h1 h2 h3 h4
  exact Wr_low c h1 ⟨l.1.le, h4.le⟩ h2.le h3.le
/-- the first change of the store: the metric X times one, changed by H; the flux P, not zero, changed by V; the threshold's number changed by m -/
lemma W_go (w : Law) {mu tau X E1 : ℝ} {P : Space} (ht : HasDerivAt w.thr tau mu) (hX : 0 < X) (hP : 0 < P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2) (l : 0 < E1 ∧ E1 < w.thr mu * (1 + E1))
    (h : kk w.c * √(X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2)) < w.thr mu + w.c.eps * E1) (H : Fin 3 → Fin 3 → ℝ) (V : Space) (m : ℝ) :
    HasDerivAt (fun s : ℝ => Wr w.c (w.thr (mu + s * m)) √(LCC13.sq (fun i j => (if i = j then X else 0) + s * H i j) (P + s • V)))
      (pu w.c (w.thr mu) √(X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2)) * (((∑ i, ∑ j, H i j * P i * P j) / 2 + X * ∑ i, P i * V i) / √(X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2)) - tau * m / kk w.c)) 0 := by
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
  refine (Wr_go w.c lt (q.sqrt (by rw [v]; exact pp.ne')) (by simpa using h0) (by rw [m0]; exact l) (by rw [v]; exact Real.sqrt_pos.2 pp) (by rw [v, m0]; exact h)).congr_deriv ?_
  rw [v, m0]
  have := (Real.sqrt_pos.2 pp).ne'
  field_simp
end LCC22
