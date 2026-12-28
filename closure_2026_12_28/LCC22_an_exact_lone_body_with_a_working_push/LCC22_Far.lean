import LCC22_Glue
import LCC22_Eqs
/-! BEYOND THE PUSH'S EDGE: there the profile is Schwarzschild's, and the distance fits its usual even coordinate. The constant in the distance is chosen for that. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3
noncomputable def t2n (e d : ℝ) : ℝ := √(Qn e d)
/-- the ball as data -/
noncomputable def dat (e d lam C : ℝ) (τ : ℝ → ℝ) : Dat where
  S := gS e d
  X := gX e d
  s := gs e d
  Z := gZ e d
  O := gO e d
  p := pm e d
  q := qm e d
  τ := τ
  t1 := d
  t2 := t2n e d
  lam := lam
  C := C
noncomputable def jn (e d v : ℝ) : ℝ := gs e d (max v 0) / gS e d (max v 0)
/-- twice the mass seen from outside, in units of size -/
noncomputable def An (e d : ℝ) : ℝ := al e d (t2n e d)
/-- the distance of the push's edge -/
noncomputable def r2 (e d lam : ℝ) : ℝ := (t2n e d - An e d / 2 + √(t2n e d ^ 2 - An e d * t2n e d)) / (2 * lam)
noncomputable def Cn (e d lam : ℝ) : ℝ := r2 e d lam / (t2n e d * Real.exp (Jt (jn e d) (t2n e d)))
/-- the size at distance r in Schwarzschild's world of mass m -/
noncomputable def tS (lam m r : ℝ) : ℝ := lam * r * (1 + m / (2 * r)) ^ 2
section
variable {e d : ℝ} (n : Num e d)
include n
lemma t2_d : d < t2n e d := t2_gt n
lemma t2_0 : 0 < t2n e d := n.d0.trans (t2_d n)
lemma t2_sq : t2n e d ^ 2 = Qn e d := Real.sq_sqrt (Qn_pos n).le
lemma zo_far {t : ℝ} (h : t2n e d ≤ t) : zo e d t = 0 ∧ Zo e d t = 0 := by
  have t0 := (t2_0 n).trans_le h
  have q : Qn e d ≤ t ^ 2 := by rw [← t2_sq n]; exact pow_le_pow_left₀ (t2_0 n).le h 2
  have a : zo e d t = 0 := by unfold zo; rw [max_eq_right, zero_div]; rw [sub_nonpos, div_le_iff₀ t0]; nlinarith
  exact ⟨a, by unfold Zo; rw [max_eq_right, zero_div]; rw [sub_nonpos, div_le_one (by positivity)]; exact q⟩
lemma al_far {t : ℝ} (h : t2n e d ≤ t) : al e d t = An e d := by
  have c : Continuous fun v => e * zo e d (max v d) ^ 2 := continuous_const.mul ((zo_c n).pow 2)
  have a : al e d t - An e d = ∫ v in (t2n e d)..t, e * zo e d (max v d) ^ 2 := by
    unfold An al; rw [add_sub_add_left_eq_sub]; exact intervalIntegral.integral_interval_sub_left (c.intervalIntegrable _ _) (c.intervalIntegrable _ _)
  have b : ∫ v in (t2n e d)..t, e * zo e d (max v d) ^ 2 = ∫ v in (t2n e d)..t, (0 : ℝ) := intervalIntegral.integral_congr fun v hv => by
    rw [uIcc_of_le h] at hv
    show e * zo e d (max v d) ^ 2 = 0
    rw [max_eq_left ((t2_d n).le.trans hv.1), (zo_far n hv.1).1]; ring
  rw [b, intervalIntegral.integral_zero] at a; linarith
lemma An_pos : 0 < An e d := by
  have hK := Kn_ok n
  have a := hy_sq d; have b := hy_pos d; have x := xx_one hK d
  have s0 : 0 < si (Kn e d) d := by
    have : d / (1 + hy d) < 1 := by rw [div_lt_one (by positivity)]; nlinarith
    unfold si; linarith
  have s1 : Si (Kn e d) d < 1 := by rw [Si_si]; have := mul_pos n.d0 s0; linarith
  have s2 := Si_d n
  have c : 0 ≤ ∫ v in d..(t2n e d), e * zo e d (max v d) ^ 2 := intervalIntegral.integral_nonneg (t2_d n).le fun v _ => mul_nonneg n.e0.le (sq_nonneg _)
  have := mul_pos n.d0 (by nlinarith : 0 < 1 - Si (Kn e d) d ^ 2)
  unfold An al; linarith
lemma An_lt : An e d < t2n e d := by
  have := (al_bd n (t2_d n).le).2; have := mul_pos n.d0 (pow_pos (Si_d n) 2); unfold An; linarith
lemma jn_c : Continuous (jn e d) := by
  have h := prof n
  have cs := h.cs; have cS := h.cS
  have n0 : ∀ v : ℝ, gS e d (max v 0) ≠ 0 := fun v => (h.S0 _ (le_max_right v 0)).ne'
  unfold jn; fun_prop (disch := assumption)
lemma jn_nn (v : ℝ) : 0 ≤ jn e d v := div_nonneg ((prof n).s0 _ (le_max_right v 0)) ((prof n).S0 _ (le_max_right v 0)).le
lemma jn_eq {t : ℝ} (h : 0 < t) : jn e d t * (t * gS e d t) = 1 - gS e d t := by
  have a := (prof n).sS t h.le; have b := ((prof n).S0 t h.le).ne'
  unfold jn; rw [max_eq_left h.le]
  rw [show gs e d t / gS e d t * (t * gS e d t) = t * gs e d t by field_simp]; linarith
section
variable {lam : ℝ} (l0 : 0 < lam)
include l0
omit l0 in
lemma disc : 0 < t2n e d ^ 2 - An e d * t2n e d := by have := mul_pos (t2_0 n) (sub_pos.2 (An_lt n)); linarith [this, sq (t2n e d)]
/-- the edge lies outside the place where Schwarzschild's clock stands still -/
lemma r2_gt : An e d / (2 * lam) / 2 < r2 e d lam := by
  have a := An_lt n; have b := Real.sqrt_pos.2 (disc n)
  unfold r2; rw [div_div, div_lt_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_pos l0 b, mul_pos l0 (sub_pos.2 a)]
lemma mu_pos : 0 < An e d / (2 * lam) := div_pos (An_pos n) (by positivity)
lemma r2_pos : 0 < r2 e d lam := (by have := mu_pos n l0; positivity : 0 < An e d / (2 * lam) / 2).trans (r2_gt n l0)
lemma tS_r2 : tS lam (An e d / (2 * lam)) (r2 e d lam) = t2n e d := by
  have r0 := (r2_pos n l0).ne'; have l := l0.ne'
  have D := Real.sq_sqrt (disc n).le
  have q : 2 * lam * r2 e d lam = t2n e d - An e d / 2 + √(t2n e d ^ 2 - An e d * t2n e d) := by unfold r2; field_simp
  have s : (2 * lam * r2 e d lam - (t2n e d - An e d / 2)) ^ 2 = t2n e d ^ 2 - An e d * t2n e d := by rw [q]; linear_combination D
  unfold tS
  generalize r2 e d lam = r at *
  have g : tS lam (An e d / (2 * lam)) r * (4 * lam * r) = (2 * lam * r + An e d / 2) ^ 2 := by unfold tS; field_simp; ring
  refine mul_right_cancel₀ (mul_ne_zero (mul_ne_zero four_ne_zero l) r0) ?_
  refine g.trans ?_
  linear_combination s
lemma tS_ge {r : ℝ} (h : r2 e d lam ≤ r) : t2n e d ≤ tS lam (An e d / (2 * lam)) r := by
  have a := r2_gt n l0; have m := mu_pos n l0; have p := r2_pos n l0
  rw [← tS_r2 n l0]
  generalize An e d / (2 * lam) = q at *; generalize r2 e d lam = p0 at *
  have r0 := p.trans_le h
  have x : tS lam q r - tS lam q p0 = lam * (r - p0) * (1 - q ^ 2 / (4 * r * p0)) := by unfold tS; field_simp; ring
  have y : q ^ 2 / (4 * r * p0) ≤ 1 := by
    rw [div_le_one (by positivity)]; nlinarith [mul_self_le_mul_self (by positivity : (0 : ℝ) ≤ q / 2) a.le, mul_le_mul_of_nonneg_left h p.le]
  have := mul_nonneg (mul_nonneg l0.le (sub_nonneg.2 h)) (sub_nonneg.2 y); linarith
/-- the slope of the distance there is Schwarzschild's -/
lemma S_far {r : ℝ} (h : r2 e d lam ≤ r) : gS e d (tS lam (An e d / (2 * lam)) r) = (1 - An e d / (2 * lam) / (2 * r)) / (1 + An e d / (2 * lam) / (2 * r)) := by
  have g := tS_ge n l0 h
  have a := r2_gt n l0; have m := mu_pos n l0; have r0 := (r2_pos n l0).trans_le h
  have dt := (t2_d n).trans_le g
  have A0 : An e d = 2 * lam * (An e d / (2 * lam)) := by field_simp
  unfold gS; rw [glue_hi dt]; unfold So; rw [al_far n g]
  nth_rw 1 [A0]
  generalize An e d / (2 * lam) = q at *
  have q1 : q / (2 * r) < 1 := by rw [div_lt_one (by positivity)]; linarith
  have q0 : 0 < q / (2 * r) := by positivity
  have e1 : 1 - 2 * lam * q / tS lam q r = ((1 - q / (2 * r)) / (1 + q / (2 * r))) ^ 2 := by
    unfold tS; have := l0.ne'; field_simp; ring
  rw [e1, Real.sqrt_sq (div_nonneg (by linarith) (by linarith))]
lemma Cn_pos : 0 < Cn e d lam := div_pos (r2_pos n l0) (mul_pos (t2_0 n) (Real.exp_pos _))
omit l0 in
lemma rho_t2 : rho (jn e d) (Cn e d lam) (t2n e d) = r2 e d lam := by
  have a := (t2_0 n).ne'; have b := (Real.exp_pos (Jt (jn e d) (t2n e d))).ne'
  unfold rho Cn; field_simp
omit l0 in
lemma rho_D {t : ℝ} (h : 0 < t) : HasDerivAt (rho (jn e d) (Cn e d lam)) (rho (jn e d) (Cn e d lam) t / (t * gS e d t)) t := by
  have a := ((hasDerivAt_id t).const_mul (Cn e d lam)).fun_mul (Jt_D (jn_c n) h).exp
  refine HasDerivAt.congr_deriv (f := rho (jn e d) (Cn e d lam)) a ?_
  have hS := ((prof n).S0 t h.le).ne'; have t0 := h.ne'; have j := jn_eq n h
  rw [eq_div_iff (by positivity)]
  unfold rho; simp only [id_eq, mul_one]
  linear_combination (Cn e d lam * t * Real.exp (Jt (jn e d) t)) * j
/-- the distance fits -/
lemma rho_tS {r : ℝ} (h : r2 e d lam ≤ r) : rho (jn e d) (Cn e d lam) (tS lam (An e d / (2 * lam)) r) = r := by
  have p := r2_pos n l0
  have D : ∀ x, r2 e d lam ≤ x → HasDerivAt (fun x => rho (jn e d) (Cn e d lam) (tS lam (An e d / (2 * lam)) x) / x) 0 x := fun x hx => by
    have x0 := p.trans_le hx
    have t0 := (t2_0 n).trans_le (tS_ge n l0 hx)
    have m := mu_pos n l0
    have s := S_far n l0 hx
    have hS := ((prof n).S0 _ t0.le)
    have b : HasDerivAt (tS lam (An e d / (2 * lam))) (tS lam (An e d / (2 * lam)) x * gS e d (tS lam (An e d / (2 * lam)) x) / x) x := by
      have := ((hasDerivAt_id x).const_mul lam).fun_mul ((((hasDerivAt_const x (An e d / (2 * lam))).fun_div ((hasDerivAt_id x).const_mul 2) (by simp only [id_eq]; positivity)).const_add 1).fun_pow 2)
      refine HasDerivAt.congr_deriv (f := tS lam (An e d / (2 * lam))) this ?_
      rw [s]; unfold tS; generalize An e d / (2 * lam) = q at *
      simp only [id_eq]; push_cast; field_simp; ring
    have c := (HasDerivAt.comp (h₂ := rho (jn e d) (Cn e d lam)) x (rho_D n t0) b).fun_div (hasDerivAt_id x) x0.ne'
    refine c.congr_deriv ?_
    simp only [Function.comp_apply, id_eq]
    have := hS.ne'; have := t0.ne'
    field_simp; ring
  have k := constant_of_has_deriv_right_zero (a := r2 e d lam) (b := r) (f := fun x => rho (jn e d) (Cn e d lam) (tS lam (An e d / (2 * lam)) x) / x)
    (fun x hx => (D x hx.1).continuousAt.continuousWithinAt) (fun x hx => (D x hx.1).hasDerivWithinAt) r ⟨h, le_refl r⟩
  rw [tS_r2 n l0, rho_t2 n, div_self p.ne', div_eq_one_iff_eq (p.trans_le h).ne'] at k
  exact k
end
end
end LCC22
