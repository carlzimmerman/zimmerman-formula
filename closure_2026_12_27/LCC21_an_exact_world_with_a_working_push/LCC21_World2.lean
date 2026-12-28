import LCC21_World1
/-! THE WORLD, written out: how large its functions are, where they stay above zero, and the rest of their slopes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1
open Real (sin cos exp)
variable (c : Par) {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)

lemma sc (x : ℝ) : |sin x| ≤ 1 ∧ |cos x| ≤ 1 ∧ sin x ^ 2 ≤ 1 ∧ cos x ^ 2 ≤ 1 := ⟨Real.abs_sin_le_one x, Real.abs_cos_le_one x, Real.sin_sq_le_one x, Real.cos_sq_le_one x⟩
lemma qp (x : ℝ) (m : ℕ) : 0 ≤ qq x ^ m ∧ qq x ^ m ≤ 1 := ⟨pow_nonneg (qq_nn x) m, pow_le_one₀ (qq_nn x) (qq_le x)⟩
include h0 in
lemma w0_bd (x : ℝ) : |w0 om x| ≤ om * qq x ^ 4 := by
  unfold w0; rw [abs_mul, abs_mul, abs_of_pos h0, abs_of_nonneg (qp x 4).1]
  have := (sc x).1; have := (qp x 4).1
  calc om * |sin x| * qq x ^ 4 ≤ om * 1 * qq x ^ 4 := by gcongr
    _ = _ := by ring
include h0 in
lemma w1_bd (x : ℝ) : |w1 om x| ≤ 33 * om := by
  obtain ⟨s1, c1, s2, c2⟩ := sc x
  unfold w1; rw [abs_mul, abs_of_pos h0]
  have a : |cos x * qq x ^ 4| ≤ 1 := by rw [abs_mul, abs_of_nonneg (qp x 4).1]; exact mul_le_one₀ c1 (qp x 4).1 (qp x 4).2
  have b : |32 * (cos x * sin x ^ 2) * qq x ^ 3| ≤ 32 := by
    rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg (qp x 3).1, abs_of_nonneg (sq_nonneg (sin x)), abs_of_pos (by norm_num : (0 : ℝ) < 32)]
    have := mul_le_one₀ c1 (sq_nonneg (sin x)) s2
    have := mul_le_one₀ this (qp x 3).1 (qp x 3).2
    nlinarith
  have := (abs_add_le (cos x * qq x ^ 4) (32 * (cos x * sin x ^ 2) * qq x ^ 3)).trans (add_le_add a b)
  nlinarith
include h0 in
lemma w2_bd (x : ℝ) : |w2 om x| ≤ 897 * om * qq x ^ 2 := by
  obtain ⟨s1, c1, s2, c2⟩ := sc x
  have q2 := qp x 2; have q1 := qp x 1
  have e : w2 om x = om * qq x ^ 2 * (-(sin x) * qq x ^ 2 + (96 * cos x ^ 2 * sin x - 32 * sin x ^ 3) * qq x ^ 1 + 768 * (cos x ^ 2 * sin x ^ 3)) := by unfold w2; ring
  have s3 : |sin x ^ 3| ≤ 1 := by rw [abs_pow]; exact pow_le_one₀ (abs_nonneg _) s1
  have cs : |cos x ^ 2 * sin x| ≤ 1 := by rw [abs_mul, abs_of_nonneg (sq_nonneg _)]; exact mul_le_one₀ c2 (abs_nonneg _) s1
  have cs3 : |cos x ^ 2 * sin x ^ 3| ≤ 1 := by rw [abs_mul, abs_of_nonneg (sq_nonneg _)]; exact mul_le_one₀ c2 (abs_nonneg _) s3
  have a : |-(sin x) * qq x ^ 2| ≤ 1 := by rw [abs_mul, abs_neg, abs_of_nonneg q2.1]; exact mul_le_one₀ s1 q2.1 q2.2
  have b : |(96 * cos x ^ 2 * sin x - 32 * sin x ^ 3) * qq x ^ 1| ≤ 128 := by
    have : |96 * cos x ^ 2 * sin x - 32 * sin x ^ 3| ≤ 128 := by rw [abs_le] at cs s3 ⊢; constructor <;> nlinarith [cs.1, cs.2, s3.1, s3.2]
    rw [abs_mul, abs_of_nonneg q1.1]; nlinarith [abs_nonneg (96 * cos x ^ 2 * sin x - 32 * sin x ^ 3), q1.1, q1.2]
  have t : |-(sin x) * qq x ^ 2 + (96 * cos x ^ 2 * sin x - 32 * sin x ^ 3) * qq x ^ 1 + 768 * (cos x ^ 2 * sin x ^ 3)| ≤ 897 := by
    rw [abs_le] at a b cs3 ⊢; constructor <;> linarith [a.1, a.2, b.1, b.2, cs3.1, cs3.2]
  rw [e, abs_mul, abs_mul, abs_of_pos h0, abs_of_nonneg q2.1]
  nlinarith [mul_nonneg h0.le q2.1]
include h0 in
lemma NN_bd (x : ℝ) : 1 ≤ NN om x ∧ NN om x ≤ 1 + 128 / 315 * om := by
  have := HH_bd h0.le x; unfold NN; constructor <;> linarith [this.1, this.2]
include h0 in
lemma NN_pos (x : ℝ) : 0 < NN om x := lt_of_lt_of_le one_pos (NN_bd h0 x).1
include h0 in
lemma ph_bd (x : ℝ) : |ph om x| ≤ om ∧ |ph1 om x| ≤ om := by
  obtain ⟨s1, c1, _, _⟩ := sc x
  unfold ph ph1; rw [abs_neg, abs_mul, abs_mul, abs_of_pos h0]; constructor <;> nlinarith
lemma r0_bd : 0 < r0 c ∧ r0 c < 1 / 4 ∧ 0 < c.eps * r0 c ^ 2 ∧ c.eps * r0 c ^ 2 ≤ 1 / 16 := by
  have e := c.he
  have p : 0 < r0 c := by unfold r0; positivity
  refine ⟨p, ?_, by positivity, ?_⟩
  · unfold r0; exact one_div_lt_one_div_of_lt (by norm_num) (by linarith)
  · unfold r0; rw [div_pow, one_pow, mul_one_div, div_le_div_iff₀ (by positivity) (by norm_num)]; nlinarith [sq_nonneg (c.eps - 4)]
include h0 h1
/-- 1 + 2 w' stays near 1 -/
lemma s1_bd (x : ℝ) : 467 / 500 ≤ 1 + 2 * w1 om x ∧ 1 + 2 * w1 om x ≤ 533 / 500 := by
  have := abs_le.1 (w1_bd h0 x); constructor <;> linarith [this.1, this.2]
lemma NE_bd (x : ℝ) : 23 / 25 ≤ NN om x * EE c om x ∧ NN om x * EE c om x ≤ 1 - c.eps * r0 c ^ 2 * (1 + 2 * w1 om x) ^ 2 ∧ NN om x * EE c om x = 1 - c.eps * r0 c ^ 2 * (1 + 2 * w1 om x) ^ 2 - NN om x ^ 2 * ph om x ^ 2 := by
  obtain ⟨n1, n2⟩ := NN_bd h0 x; obtain ⟨_, _, e0, e1⟩ := r0_bd c; obtain ⟨a, b⟩ := s1_bd h0 h1 x
  have e : NN om x * EE c om x = 1 - c.eps * r0 c ^ 2 * (1 + 2 * w1 om x) ^ 2 - NN om x ^ 2 * ph om x ^ 2 := by unfold EE; field_simp [(NN_pos h0 x).ne']
  have p := (ph_bd h0 x).1
  have p2 : ph om x ^ 2 ≤ om ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) p 2
  have s2 : (1 + 2 * w1 om x) ^ 2 ≤ (533 / 500) ^ 2 := pow_le_pow_left₀ (by linarith) b 2
  have t1 : c.eps * r0 c ^ 2 * (1 + 2 * w1 om x) ^ 2 ≤ 1 / 16 * (533 / 500) ^ 2 := mul_le_mul e1 s2 (sq_nonneg _) (by norm_num)
  have n3 : NN om x ^ 2 ≤ 2 := by nlinarith
  have o2 : om ^ 2 ≤ 1 / 1000000 := by nlinarith
  have t2 : NN om x ^ 2 * ph om x ^ 2 ≤ 2 * (1 / 1000000) := mul_le_mul n3 (p2.trans o2) (sq_nonneg _) (by norm_num)
  have t3 : 0 ≤ NN om x ^ 2 * ph om x ^ 2 := by positivity
  rw [e]; refine ⟨?_, by linarith, rfl⟩; norm_num at t1 t2 ⊢; linarith
lemma EE_bd (x : ℝ) : 9 / 10 ≤ EE c om x ∧ EE c om x ≤ 1 := by
  obtain ⟨n1, n2⟩ := NN_bd h0 x; obtain ⟨a, b, _⟩ := NE_bd c h0 h1 x; obtain ⟨_, _, e0, _⟩ := r0_bd c
  have t : 0 ≤ c.eps * r0 c ^ 2 * (1 + 2 * w1 om x) ^ 2 := by positivity
  have E0 : 0 < EE c om x := by by_contra h; have := mul_nonpos_of_nonneg_of_nonpos (NN_pos h0 x).le (not_lt.1 h); linarith
  constructor <;> nlinarith
lemma EE_pos (x : ℝ) : 0 < EE c om x := lt_of_lt_of_le (by norm_num) (EE_bd c h0 h1 x).1
lemma ll_pos (x : ℝ) : 0 < ll c om x := Real.sqrt_pos.2 (EE_pos c h0 h1 x)
lemma ll_sq (x : ℝ) : ll c om x ^ 2 = EE c om x := Real.sq_sqrt (EE_pos c h0 h1 x).le
lemma ll_bd (x : ℝ) : 9 / 10 ≤ ll c om x ∧ ll c om x ≤ 1 := by
  obtain ⟨a, b⟩ := EE_bd c h0 h1 x; have p := ll_pos c h0 h1 x; have q := ll_sq c h0 h1 x
  constructor <;> nlinarith

/-! ### slopes -/
lemma dqh (x : ℝ) : HasDerivAt (qh om) (qh1 om x) x := by
  have n := (NN_pos h0 x).ne'
  exact (((dw0 om x).fun_mul (dph om x)).fun_sub ((dw0 om x).fun_div (dNN om x) n)).congr_deriv (by unfold qh1; field_simp; ring)
lemma dbb (x : ℝ) : HasDerivAt (bb om) (bb om x * qh om x) x := by
  have n := (NN_pos h0 x).ne'
  exact ((dPh om x).exp.fun_div (dNN om x) n).congr_deriv (by unfold bb qh; field_simp)
lemma dEE (x : ℝ) : HasDerivAt (EE c om) (E1 c om x) x := by
  have n := (NN_pos h0 x).ne'
  have a := ((((((dw1 om x).const_mul 2).const_add 1).fun_pow 2).const_mul (c.eps * r0 c ^ 2)).const_sub 1).fun_sub (((dNN om x).fun_pow 2).fun_mul ((dph om x).fun_pow 2))
  exact (a.fun_div (dNN om x) n).congr_deriv (by unfold E1 EE; push_cast; field_simp; ring)
lemma dll (x : ℝ) : HasDerivAt (ll c om) (E1 c om x / (2 * ll c om x)) x := (dEE c h0 h1 x).sqrt (EE_pos c h0 h1 x).ne'
omit h0 h1 in
lemma dRR (x : ℝ) : HasDerivAt (RR c om) (R1 c om x) x := (((dHH om x).fun_add ((dw0 om x).fun_pow 2)).const_mul (r0 c)).congr_deriv (by unfold R1; push_cast; ring)
omit h0 h1 in
lemma dR1 (x : ℝ) : HasDerivAt (R1 c om) (r0 c * (w1 om x * (1 + 2 * w1 om x) + 2 * w0 om x * w2 om x)) x :=
  (((dw0 om x).const_mul (r0 c)).fun_mul (((dw1 om x).const_mul 2).const_add 1)).congr_deriv (by ring)
lemma djj (x : ℝ) : HasDerivAt (jj c om) (j1 c om x) x := by
  have n := (NN_pos h0 x).ne'; have l := (ll_pos c h0 h1 x).ne'
  refine ((dR1 c x).fun_div ((dll c h0 h1 x).fun_mul (dNN om x)) (mul_ne_zero l n)).congr_deriv ?_
  unfold j1 jj; rw [← ll_sq c h0 h1 x]; field_simp
lemma dkf (x : ℝ) : HasDerivAt (kf c om) (dl c om * T1 x + c.eps * j1 c om x) x := ((dTT x).const_mul (dl c om)).fun_add ((djj c h0 h1 x).const_mul c.eps)
lemma dJJ (x : ℝ) : HasDerivAt (JJ c om) (J1 c om x) x := (((dbb h0 h1 x).fun_pow 2).fun_mul (dkf c h0 h1 x)).congr_deriv (by unfold J1; push_cast; ring)

/-! ### how smooth -/
lemma cN (x : ℝ) : NN om x ≠ 0 := (NN_pos h0 x).ne'
lemma cEE : ContDiff ℝ 2 (EE c om) := by
  have a := cw1 om; have b : ContDiff ℝ 2 (NN om) := (cNN om).of_le (by norm_num)
  have d : ContDiff ℝ 2 (ph om) := by unfold ph; fun_prop
  exact (((contDiff_const.sub (contDiff_const.mul ((contDiff_const.add (contDiff_const.mul a)).pow 2))).sub ((b.pow 2).mul (d.pow 2)))).div b fun x => cN h0 h1 x
lemma cll : ContDiff ℝ 2 (ll c om) := (cEE c h0 h1).sqrt fun x => (EE_pos c h0 h1 x).ne'
lemma cbb : ContDiff ℝ 2 (bb om) := by
  have a : ContDiff ℝ 2 fun x => qq x ^ 5 := (cqq 4).of_le (by norm_cast)
  exact (Real.contDiff_exp.comp (contDiff_const.mul a)).div ((cNN om).of_le (by norm_num)) fun x => cN h0 h1 x
omit h0 h1 in
lemma cRR : ContDiff ℝ 2 (RR c om) := by
  have a : ContDiff ℝ 2 (w0 om) := (cw0 om).of_le (by norm_num)
  have b : ContDiff ℝ 2 (HH om) := by
    have : HH om = fun x => NN om x - 1 := funext fun x => by unfold NN; ring
    rw [this]; exact ((cNN om).of_le (by norm_num)).sub contDiff_const
  exact contDiff_const.mul (b.add (a.pow 2))
lemma cjj : ContDiff ℝ 2 (jj c om) := by
  have a : ContDiff ℝ 2 (w0 om) := (cw0 om).of_le (by norm_num)
  exact ((contDiff_const.mul a).mul (contDiff_const.add (contDiff_const.mul (cw1 om)))).div ((cll c h0 h1).mul ((cNN om).of_le (by norm_num))) fun x => mul_ne_zero (ll_pos c h0 h1 x).ne' (cN h0 h1 x)
lemma ckf : ContDiff ℝ 1 (kf c om) := (contDiff_const.mul cTT).add (contDiff_const.mul ((cjj c h0 h1).of_le (by norm_num)))
end LCC21.World
