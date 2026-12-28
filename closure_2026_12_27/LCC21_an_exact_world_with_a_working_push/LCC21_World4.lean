import LCC21_World3
import LCC21_Alg
/-! THE WORLD, written out: the push it makes, and what the general equations read of it at each height. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC3
open Real (sin cos exp)

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)

lemma TT_le (x : ℝ) : |TT x| ≤ 1 := by
  have s := Real.sqrt_pos.2 (FF_pos x)
  unfold TT; rw [abs_div, abs_of_pos s, div_le_one s, ← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt (by unfold FF; nlinarith [sq_nonneg (BB x)])
include h0 h1
/-- in the layers T is the sign of the push; outside there is none -/
lemma lay (x : ℝ) : (qq x = 0 ∧ jj c om x = 0) ∨ (0 < qq x ∧ TT x ^ 2 = 1 ∧ jj c om x = TT x * |jj c om x|) := by
  rcases (qq_nn x).eq_or_lt with h | h
  · left; refine ⟨h.symm, ?_⟩; unfold jj R1 w0; rw [← h]; simp
  · right
    have B : BB x = 0 := by have := qB x; exact (mul_eq_zero.1 this).resolve_left h.ne'
    have F : FF x = sin x ^ 2 := by unfold FF; rw [B]; ring
    have s2 : 0 < sin x ^ 2 := by rw [← F]; exact FF_pos x
    have T : TT x = sin x / |sin x| := by unfold TT; rw [F, Real.sqrt_sq_eq_abs]
    have a : 0 < |sin x| := abs_pos.2 fun q => by rw [q] at s2; norm_num at s2
    have e : jj c om x = sin x * (r0 c * (om * qq x ^ 4) * (1 + 2 * w1 om x) / (ll c om x * NN om x)) := by unfold jj R1 w0; ring
    have p : 0 ≤ r0 c * (om * qq x ^ 4) * (1 + 2 * w1 om x) / (ll c om x * NN om x) := by
      have := (r0_bd c).1; have := (s1_bd h0 h1 x).1; have := ll_pos c h0 h1 x; have := NN_pos h0 x; have := (qp x 4).1
      exact div_nonneg (mul_nonneg (by positivity) (by linarith)) (by positivity)
    refine ⟨h, ?_, ?_⟩
    · rw [T, div_pow, sq_abs]; exact div_self s2.ne'
    · rw [e, abs_mul, abs_of_nonneg p, T]; field_simp
lemma jj_bd (x : ℝ) : |jj c om x| ≤ 3 / 5 * dl c om := by
  obtain ⟨r1, _, _, _⟩ := r0_bd c; obtain ⟨a, b⟩ := s1_bd h0 h1 x; have l := (ll_bd c h0 h1 x).1; have n := (NN_bd h0 x).1; have w := w0_bd h0 x; have q := qp x 4
  have w' : |w0 om x| ≤ om := w.trans (by nlinarith [q.1, q.2])
  have p : 9 / 10 ≤ ll c om x * NN om x := by nlinarith
  unfold jj R1 dl; rw [abs_div, abs_mul, abs_mul, abs_of_pos r1, abs_of_pos (by linarith : 0 < 1 + 2 * w1 om x), abs_of_pos (by linarith : 0 < ll c om x * NN om x), div_le_iff₀ (by linarith)]
  have : r0 c * |w0 om x| * (1 + 2 * w1 om x) ≤ r0 c * om * (533 / 500) := by gcongr
  have : 3 / 5 * (2 * r0 c * om) * (9 / 10) ≤ 3 / 5 * (2 * r0 c * om) * (ll c om x * NN om x) := by gcongr
  nlinarith [mul_pos r1 h0]
/-- how far the flux is above the threshold -/
lemma kf_max (x : ℝ) : max (|kf c om x| - dl c om) 0 = c.eps * |jj c om x| := by
  have d := dl_pos (c := c) h0; have e := c.he
  rcases lay (c := c) h0 h1 x with ⟨_, h⟩ | ⟨_, T, h⟩
  · unfold kf; rw [h, abs_zero, mul_zero, add_zero, abs_mul, abs_of_pos d]
    exact max_eq_right (by nlinarith [TT_le x])
  · have t : |TT x| = 1 := by rw [← Real.sqrt_sq_eq_abs, T, Real.sqrt_one]
    have k : kf c om x = TT x * (dl c om + c.eps * |jj c om x|) := by unfold kf; nth_rewrite 1 [h]; ring
    have p : 0 ≤ c.eps * |jj c om x| := mul_nonneg e.le (abs_nonneg _)
    rw [k, abs_mul, t, one_mul, abs_of_pos (by linarith), add_sub_cancel_left, max_eq_left p]
/-- the push points as the flux does -/
lemma kf_dir (x : ℝ) : |jj c om x| * (kf c om x / |kf c om x|) = jj c om x ∧ |jj c om x| * |kf c om x| = jj c om x * kf c om x := by
  have d := dl_pos (c := c) h0; have e := c.he
  rcases lay (c := c) h0 h1 x with ⟨_, h⟩ | ⟨_, T, h⟩
  · rw [h]; simp
  · have t : |TT x| = 1 := by rw [← Real.sqrt_sq_eq_abs, T, Real.sqrt_one]
    have k : kf c om x = TT x * (dl c om + c.eps * |jj c om x|) := by unfold kf; nth_rewrite 1 [h]; ring
    have p : 0 < dl c om + c.eps * |jj c om x| := by have := mul_nonneg e.le (abs_nonneg (jj c om x)); linarith
    have ka : |kf c om x| = dl c om + c.eps * |jj c om x| := by rw [k, abs_mul, t, one_mul, abs_of_pos p]
    constructor
    · rw [ka, k, mul_div_assoc, div_self p.ne', mul_one, mul_comm]; exact h.symm
    · have e : jj c om x * kf c om x = TT x * |jj c om x| * (TT x * (dl c om + c.eps * |jj c om x|)) := by rw [← k, ← h]
      rw [ka, e, show TT x * |jj c om x| * (TT x * (dl c om + c.eps * |jj c om x|)) = TT x ^ 2 * (|jj c om x| * (dl c om + c.eps * |jj c om x|)) by ring, T, one_mul]

/-! ### what the equations read -/
lemma thr_m1 : (law c om).thr (m1 c om) = c.D0 := by show c.D0 * exp (tau c om * (m1 c om - m1 c om) / c.D0) = c.D0; simp
lemma v_n (x : ℝ) : HasDerivAt (sheet c om).n (Ln c om * w0 om x) x := (dNN om x).const_mul _
lemma v_X (x : ℝ) : HasDerivAt (sheet c om).X (Ln c om ^ 2 * E1 c om x) x := (dEE c h0 h1 x).const_mul _
lemma v_Z (x : ℝ) : HasDerivAt (sheet c om).Z (Ln c om ^ 2 * (2 * bb om x ^ 2 * qh om x)) x := (((dbb h0 h1 x).fun_pow 2).const_mul _).congr_deriv (by push_cast; ring)
lemma v_y (x : ℝ) : HasDerivAt (sheet c om).y ((-(R1 c om x) * NN om x - (Y0 c om - RR c om x) * w0 om x) / NN om x ^ 2) x := ((dRR c x).const_sub _).fun_div (dNN om x) (NN_pos h0 x).ne'
lemma v_k (x : ℝ) : HasDerivAt (sheet c om).κ ((r0 c + Y0 c om) * w0 om x / NN om x ^ 2) x := ((hasDerivAt_const x _).fun_div (dNN om x) (NN_pos h0 x).ne').congr_deriv (by ring)
lemma r_a (x : ℝ) : (sheet c om).a x = w0 om x / NN om x := by
  unfold Sheet.a; rw [(v_n h0 h1 x).deriv]; show _ / (Ln c om * NN om x) = _; rw [mul_div_mul_left _ _ (Ln_pos h0).ne']
lemma r_p (x : ℝ) : (sheet c om).p x = E1 c om x / (2 * EE c om x) := by
  unfold Sheet.p; rw [(v_X h0 h1 x).deriv]; show _ / (2 * (Ln c om ^ 2 * EE c om x)) = _
  rw [show 2 * (Ln c om ^ 2 * EE c om x) = Ln c om ^ 2 * (2 * EE c om x) by ring, mul_div_mul_left _ _ (pow_pos (Ln_pos h0) 2).ne']
lemma r_q (x : ℝ) : (sheet c om).q x = qh om x := by
  unfold Sheet.q; rw [(v_Z h0 h1 x).deriv]; show _ / (2 * (Ln c om ^ 2 * bb om x ^ 2)) = _
  have := (Ln_pos (c := c) h0).ne'; have := (bb_pos h0 x).ne'; field_simp
lemma r_sX (x : ℝ) : √((sheet c om).X x) = Ln c om * ll c om x := by
  show √(Ln c om ^ 2 * EE c om x) = _
  rw [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (Ln_pos h0).le]; rfl
lemma r_V (x : ℝ) : (sheet c om).V x = Ln c om ^ 4 * (NN om x * ll c om x * bb om x ^ 2) := by
  unfold Sheet.V; rw [r_sX h0 h1]; show Ln c om * NN om x * (Ln c om * ll c om x) * (Ln c om ^ 2 * bb om x ^ 2) = _; ring
lemma r_pp (x : ℝ) : (sheet c om).pp x = |kf c om x| / (4 * Real.pi * c.G * Ln c om) := by
  have L := Ln_pos (c := c) h0; have l := ll_pos c h0 h1 x; have G := c.hG; have p := Real.pi_pos
  unfold Sheet.pp; rw [r_sX h0 h1]; show Ln c om * ll c om x * |-(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x))| = _
  rw [abs_neg, abs_div, abs_of_pos (by positivity : 0 < 4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)]; field_simp
lemma r_kpp (x : ℝ) : kk c * (sheet c om).pp x = |kf c om x| / (c.a0 * Ln c om) := by
  have L := Ln_pos (c := c) h0; have G := c.hG; have p := Real.pi_pos; have a := c.ha
  rw [r_pp h0 h1]; unfold kk; field_simp
lemma D0_eq : c.D0 = dl c om / (c.a0 * Ln c om) := by
  have := (Ln_pos (c := c) h0).ne'; have := c.ha.ne'; rw [← Ln_eq h0]; field_simp
lemma r_max (x : ℝ) : max (kk c * (sheet c om).pp x - c.D0) 0 = c.eps * |jj c om x| / (c.a0 * Ln c om) := by
  have L : 0 < c.a0 * Ln c om := mul_pos c.ha (Ln_pos h0)
  rw [r_kpp h0 h1, D0_eq (c := c) h0 h1, ← sub_div, ← kf_max h0 h1, ← zero_div (c.a0 * Ln c om), max_div_div_right L.le, zero_div]
lemma r_u (x : ℝ) : (sheet c om).u (law c om) x = |jj c om x| / Ln c om := by
  have e : (sheet c om).u (law c om) x = c.a0 * max (kk c * (sheet c om).pp x - (law c om).thr (m1 c om)) 0 / c.eps := rfl
  have := (Ln_pos (c := c) h0).ne'; have := c.ha.ne'; have := c.he.ne'
  rw [e, thr_m1 h0 h1, r_max h0 h1]; field_simp
lemma r_first (x : ℝ) : kk (law c om).c * (sheet c om).pp x < (law c om).thr (sheet c om).μ + (law c om).c.eps * (law c om).thr (sheet c om).μ := by
  show kk c * (sheet c om).pp x < (law c om).thr (m1 c om) + c.eps * (law c om).thr (m1 c om)
  rw [thr_m1 h0 h1]
  have a := le_max_left (kk c * (sheet c om).pp x - c.D0) 0
  rw [r_max h0 h1] at a
  have L : 0 < c.a0 * Ln c om := mul_pos c.ha (Ln_pos h0)
  have b := jj_bd (c := c) h0 h1 x; have d := dl_pos (c := c) h0; have e := c.he
  have : c.eps * |jj c om x| / (c.a0 * Ln c om) < c.eps * c.D0 := by
    rw [D0_eq (c := c) h0 h1, ← mul_div_assoc]; exact div_lt_div_of_pos_right (mul_lt_mul_of_pos_left (by linarith) e) L
  linarith
lemma r_W (x : ℝ) : LCC13.Wr (law c om).c ((law c om).thr (sheet c om).μ) ((sheet c om).pp x) = c.eps * jj c om x ^ 2 / (8 * Real.pi * c.G * Ln c om ^ 2) := by
  have W := Wr_first (law c om).c (d := (law c om).thr (sheet c om).μ) (p := (sheet c om).pp x) ((law c om).pos _) (mul_nonneg (Real.sqrt_nonneg _) (abs_nonneg _)) (r_first h0 h1 x).le
  rw [W]
  show c.a0 / (2 * kk c * c.eps) * max (kk c * (sheet c om).pp x - (law c om).thr (m1 c om)) 0 ^ 2 = _
  have := (Ln_pos (c := c) h0).ne'; have := c.ha.ne'; have := c.he.ne'; have := c.hG.ne'; have := Real.pi_ne_zero
  rw [thr_m1 h0 h1, r_max h0 h1, div_pow, mul_pow, sq_abs]; unfold kk; field_simp; ring
/-- the push -/
lemma r_push (x : ℝ) : (sheet c om).u (law c om) x * ((sheet c om).X x * (sheet c om).P x / (sheet c om).pp x) = -(jj c om x * ll c om x) := by
  have L := Ln_pos (c := c) h0; have l := ll_pos c h0 h1 x; have G := c.hG; have p := Real.pi_pos
  rw [r_u h0 h1, r_pp h0 h1]
  show |jj c om x| / Ln c om * (Ln c om ^ 2 * EE c om x * -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)) / (|kf c om x| / (4 * Real.pi * c.G * Ln c om))) = _
  have d := (kf_dir (c := c) h0 h1 x).1
  nth_rewrite 2 [← d]
  rw [← ll_sq c h0 h1 x]
  by_cases k : |kf c om x| = 0
  · rw [k]; simp
  · field_simp
lemma r_push2 (x : ℝ) : (sheet c om).u (law c om) x * ((sheet c om).P x ^ 2 / 2 / (sheet c om).pp x) = jj c om x * kf c om x / (8 * Real.pi * c.G * Ln c om ^ 4 * ll c om x ^ 2) := by
  have L := Ln_pos (c := c) h0; have l := ll_pos c h0 h1 x; have G := c.hG; have p := Real.pi_pos
  rw [r_u h0 h1, r_pp h0 h1]
  show |jj c om x| / Ln c om * ((-(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x))) ^ 2 / 2 / (|kf c om x| / (4 * Real.pi * c.G * Ln c om))) = _
  rw [← (kf_dir (c := c) h0 h1 x).2, neg_sq, div_pow, ← sq_abs (kf c om x)]
  by_cases k : |kf c om x| = 0
  · rw [k]; simp
  · field_simp; ring
lemma r_yk (x : ℝ) : (sheet c om).y x + (sheet c om).κ x = -(r0 c * (NN om x + w0 om x ^ 2)) / NN om x := by
  show (Y0 c om - RR c om x) / NN om x + -(r0 c + Y0 c om) / NN om x = _
  rw [← add_div]; congr 1; unfold RR NN; ring
lemma r_dy (x : ℝ) : deriv (sheet c om).y x + (sheet c om).y x * (sheet c om).a x = -(R1 c om x) / NN om x := by
  have n := (NN_pos h0 x).ne'
  rw [(v_y h0 h1 x).deriv, r_a h0 h1]; show _ + (Y0 c om - RR c om x) / NN om x * _ = _; field_simp; ring
lemma r_dk (x : ℝ) : deriv (sheet c om).κ x + (sheet c om).κ x * (sheet c om).a x = 0 := by
  have n := (NN_pos h0 x).ne'
  rw [(v_k h0 h1 x).deriv, r_a h0 h1]; show _ + -(r0 c + Y0 c om) / NN om x * _ = _; field_simp; ring
lemma jl (x : ℝ) : jj c om x * ll c om x = R1 c om x / NN om x := by have := (ll_pos c h0 h1 x).ne'; have := (NN_pos h0 x).ne'; unfold jj; field_simp
lemma r_L0 (x : ℝ) : (sheet c om).L0 (law c om) x = (2 * (jj c om x * kf c om x) - c.eps * jj c om x ^ 2 - 1 - w0 om x ^ 2 / NN om x) / (8 * Real.pi * c.G * Ln c om ^ 2) := by
  have L := (Ln_pos (c := c) h0).ne'; have l := (ll_pos c h0 h1 x).ne'; have G := c.hG.ne'; have p := Real.pi_ne_zero; have n := (NN_pos h0 x).ne'; have r := (r0_bd c).1.ne'
  have e : (sheet c om).L0 (law c om) x = (sheet c om).P x * (deriv (sheet c om).y x + (sheet c om).y x * (sheet c om).a x) + (sheet c om).Q x * (deriv (sheet c om).κ x + (sheet c om).κ x * (sheet c om).a x)
      - LCC13.Wr (law c om).c ((law c om).thr (sheet c om).μ) ((sheet c om).pp x) + m1 c om * ((sheet c om).y x + (sheet c om).κ x) := by unfold Sheet.L0; show _ + _ * m1 c om + _ * m1 c om + _ + _ = _; ring
  rw [e, r_dy h0 h1, r_dk h0 h1, r_W h0 h1, r_yk h0 h1, neg_div, ← jl h0 h1]
  show -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)) * _ + _ - _ + _ = _
  unfold m1; field_simp; ring
lemma r_sq (x : ℝ) : (sheet c om).sq (1 / 2) x = Ln c om * √(NN om x ^ 2 - bb om x ^ 2 / 4) := by
  unfold Sheet.sq; show √((Ln c om * NN om x) ^ 2 - Ln c om ^ 2 * bb om x ^ 2 * (1 / 2) ^ 2) = _
  rw [show (Ln c om * NN om x) ^ 2 - Ln c om ^ 2 * bb om x ^ 2 * (1 / 2) ^ 2 = Ln c om ^ 2 * (NN om x ^ 2 - bb om x ^ 2 / 4) by ring, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (Ln_pos h0).le]
lemma r_yP (x : ℝ) : (sheet c om).y x * (sheet c om).P x + (sheet c om).κ x * (sheet c om).Q x = r0 c * (NN om x + w0 om x ^ 2) * kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x * NN om x) := by
  have L := (Ln_pos (c := c) h0).ne'; have l := (ll_pos c h0 h1 x).ne'; have G := c.hG.ne'; have p := Real.pi_ne_zero; have n := (NN_pos h0 x).ne'
  have e : (sheet c om).y x * (sheet c om).P x + (sheet c om).κ x * (sheet c om).Q x = ((sheet c om).y x + (sheet c om).κ x) * -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)) := by
    show _ * -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)) + _ * -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)) = _; ring
  rw [e, r_yk h0 h1]; field_simp
end
end LCC21.World
