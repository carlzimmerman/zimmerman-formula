import LCC23_Glue
import LCC23_Far
import LCC23_Eqs
/-! THE WORLD, given the action's numbers and the three edges: where the push ends, how heavy it looks from outside, and that size and distance fit together. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC3 LCC21 LCC22
open LCC2 hiding far
open LCC13 hiding far
section
variable (d e c1 c3 : ℝ) (Zc Zh : ℝ → ℝ) (t2 : ℝ)
/-- the size where the push ends; twice the mass seen from outside, in units of size -/
noncomputable def T4 : ℝ := √(Pb e c3 Zh / d)
noncomputable def A4 : ℝ := T4 d e c3 Zh - Vv d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) (T4 d e c3 Zh)
noncomputable def wj (v : ℝ) : ℝ := ws d e c1 c3 Zc Zh t2 (max v 0) / wS d e c1 c3 Zc Zh t2 (max v 0)
/-- the world as data -/
noncomputable def wd4 (lam : ℝ) (τ : ℝ → ℝ) : Dat where
  S := wS d e c1 c3 Zc Zh t2
  X := wX d e c1 c3 Zc Zh t2
  s := ws d e c1 c3 Zc Zh t2
  Z := wZ d e c1 c3 Zc Zh t2
  O := wO e c1 c3 Zc Zh t2
  p := wp d e c1 c3 Zc Zh t2
  q := wq d e c1 c3 Zc Zh t2
  τ := τ
  t4 := T4 d e c3 Zh
  lam := lam
  C := CT (wj d e c1 c3 Zc Zh t2) (A4 d e c3 Zh) (T4 d e c3 Zh) lam
end
section
variable {d e c1 c3 : ℝ} {Zc Zh : ℝ → ℝ} {t2 : ℝ} (n : Nums e d) (h : Parts d e c1 c3 Zc Zh t2)
include n h
lemma T4_sq : T4 d e c3 Zh ^ 2 = Pb e c3 Zh / d := Real.sq_sqrt (div_pos (V3 n h).P0 n.d0).le
/-- the flux at the halo's edge is above the threshold -/
lemma O3_gt : d < Op e (Zh c3) := by
  have f := Fh3 h; have Z0 := f.Z0
  have a : d ≤ Zh c3 / (1 + Zh c3) := by rw [le_div_iff₀ (by linarith)]; exact f.law
  have := mul_pos n.e0 Z0; unfold Op; linarith
lemma T4_gt : c3 < T4 d e c3 Zh := by
  refine Real.lt_sqrt_of_sq_lt ?_
  rw [lt_div_iff₀ n.d0]; unfold Pb; exact mul_lt_mul_of_pos_left (O3_gt n h) (pow_pos (c30 h) 2)
lemma T40 : 0 < T4 d e c3 Zh := (c30 h).trans (T4_gt n h)
/-- beyond its end there is no push -/
lemma no_push {t : ℝ} (ht : T4 d e c3 Zh ≤ t) : Pb e c3 Zh / t ^ 2 ≤ d := by
  have t0 := (T40 n h).trans_le ht
  rw [div_le_iff₀ (pow_pos t0 2)]
  have a := pow_le_pow_left₀ (T40 n h).le ht 2
  rw [T4_sq n h, div_le_iff₀ n.d0] at a; linarith
lemma yes_push {t : ℝ} (t0 : 0 < t) (ht : t < T4 d e c3 Zh) : d < Pb e c3 Zh / t ^ 2 := by
  rw [lt_div_iff₀ (pow_pos t0 2)]
  have a := pow_lt_pow_left₀ ht t0.le two_ne_zero
  rw [T4_sq n h, lt_div_iff₀ n.d0] at a; linarith
lemma V_out {t : ℝ} (ht : T4 d e c3 Zh ≤ t) : Vv d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) t = t - A4 d e c3 Zh := by
  have D : ∀ v, T4 d e c3 Zh ≤ v → HasDerivAt (fun v => Vv d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) v - v) 0 v := fun v hv => by
    refine ((Vv_D n (V3 n h) v).fun_sub (hasDerivAt_id v)).congr_deriv ?_
    rw [wv_eq ((T4_gt n h).le.trans hv), st_low n (div_pos (V3 n h).P0 (pow_pos ((T40 n h).trans_le hv) 2)).le (no_push n h hv)]; ring
  have k := constant_of_has_deriv_right_zero (a := T4 d e c3 Zh) (b := t) (f := fun v => Vv d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) v - v)
    (fun x hx => (D x hx.1).continuousAt.continuousWithinAt) (fun x hx => (D x hx.1).hasDerivWithinAt) t ⟨ht, le_refl t⟩
  have k : Vv d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) t - t = Vv d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) (T4 d e c3 Zh) - T4 d e c3 Zh := k
  unfold A4; linarith
lemma Sb_lt : Sb d e c3 Zh < 1 := by
  have f := Fh3 h; have o := one_z n f; have s := (S_bd n f).1; have c0 := c30 h
  have w := st_nn n (Op_pos n f.Z0.le)
  unfold Sb; generalize Sz d e 1 c3 (Zh c3) = S at *
  have a : 0 < S * c3 * (Zh c3 / 1) := mul_pos (mul_pos (by linarith) c0) (div_pos f.Z0 one_pos)
  have b := mul_nonneg (pow_pos c0 2).le w
  nlinarith
lemma A4_pos : 0 < A4 d e c3 Zh := by
  have a := (Vv_bd n (V3 n h) (T4_gt n h).le).2
  have s := Sb_lt n h; have s1 := (V3 n h).S1
  have : c3 * Sb d e c3 Zh ^ 2 < c3 := mul_lt_of_lt_one_right (c30 h) (by nlinarith)
  unfold A4; linarith
lemma A4_lt : A4 d e c3 Zh < T4 d e c3 Zh := by
  have a := (V_bd n (V3 n h) (T4_gt n h).le).1; have := T40 n h; unfold A4; linarith
lemma wj_c : Continuous (wj d e c1 c3 Zc Zh t2) := by
  have p := prof_w n h
  exact (p.cs.comp (continuous_id.max continuous_const)).div (p.cS.comp (continuous_id.max continuous_const)) fun v => (p.S0 _ (le_max_right v 0)).ne'
lemma wj_nn (v : ℝ) : 0 ≤ wj d e c1 c3 Zc Zh t2 v := div_nonneg ((prof_w n h).s0 _ (le_max_right v 0)) ((prof_w n h).S0 _ (le_max_right v 0)).le
lemma wj_eq {t : ℝ} (t0 : 0 < t) : wj d e c1 c3 Zc Zh t2 t * (t * wS d e c1 c3 Zc Zh t2 t) = 1 - wS d e c1 c3 Zc Zh t2 t := by
  have a := (prof_w n h).sS t t0.le; have b := ((prof_w n h).S0 t t0.le).ne'
  unfold wj; rw [max_eq_left t0.le]
  rw [show ws d e c1 c3 Zc Zh t2 t / wS d e c1 c3 Zc Zh t2 t * (t * wS d e c1 c3 Zc Zh t2 t) = t * ws d e c1 c3 Zc Zh t2 t by field_simp]; linarith
lemma beyond {lam : ℝ} (l0 : 0 < lam) : Beyond (wS d e c1 c3 Zc Zh t2) (wj d e c1 c3 Zc Zh t2) (A4 d e c3 Zh) (T4 d e c3 Zh) lam where
  A0 := A4_pos n h
  AT := A4_lt n h
  l0 := l0
  S0 := (prof_w n h).S0
  cj := wj_c n h
  je := fun _ t0 => wj_eq n h t0
  fa := fun t ht => by
    rw [(val4 n h ((T4_gt n h).le.trans ht)).1]; unfold Su
    rw [V_out n h ht, sub_div, div_self ((T40 n h).trans_le ht).ne']
end
theorem fit_ex {w : Law} {mu0 c1 c3 : ℝ} {Zc Zh : ℝ → ℝ} {t2 : ℝ} (n : Nums w.c.eps (w.thr mu0)) (h : Parts (w.thr mu0) w.c.eps c1 c3 Zc Zh t2) (h0 : w.Lam = 0) (ht : ContDiffAt ℝ 1 w.thr mu0) :
    ∃ τ : ℝ → ℝ, Fit w mu0 (wd4 (w.thr mu0) w.c.eps c1 c3 Zc Zh t2 w.c.a0 τ) {c1, t2, c3} (deriv (wS (w.thr mu0) w.c.eps c1 c3 Zc Zh t2)) (deriv (wX (w.thr mu0) w.c.eps c1 c3 Zc Zh t2)) (deriv (wO w.c.eps c1 c3 Zc Zh t2)) := by
  have b := beyond n h w.c.ha
  obtain ⟨τ, c, m, l, l', p, D⟩ := size_at (wj_c n h) (wj_nn n h) (CT_pos b)
  exact ⟨τ, ⟨prof_w n h, h0, ht, w.c.ha, CT_pos b, rfl, T40 n h, c, m, l', l, p, fun r hr => D (wS (w.thr mu0) w.c.eps c1 c3 Zc Zh t2) r hr ((prof_w n h).S0 _ ((p r).2 hr).le) (wj_eq n h ((p r).2 hr))⟩⟩
end LCC23
