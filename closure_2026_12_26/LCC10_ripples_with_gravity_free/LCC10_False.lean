import LCC10_S6
/-! The altered statements F1 to F5 are false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine pars carry_pos nb stiff_pos ratio inner_b dir_norm dir_self dir_smul big big_pos cw sw cw_t cw_x sw_t sw_x cw_lap cw_lap3 find sumsq tone tone_cd tone_d tone_dd tone_le ex bx qx bx0 bx_norm bx_dir qx_k qx_norm qx_side ex_edge ex_D0 off)

/-- gravity's answer counts -/
theorem f1 : ¬ F1 := fun h => by
  have hs : 0 < side bx qx := by rw [qx_side]; norm_num
  have o0 := om_pos (c := ex) (lam := 1) one_pos bx0 hs
  have w1 : √(om ex 1 bx qx) ≠ 0 := (Real.sqrt_pos.2 o0).ne'
  have w2 : √(om ex 1 bx qx) ^ 2 = om ex 1 bx qx := Real.sq_sqrt o0.le
  have H : ∀ t, deriv (deriv (tone (√(om ex 1 bx qx)) 1 0)) t = -(om ex 1 bx qx * tone (√(om ex 1 bx qx)) 1 0 t) := fun t => by rw [tone_dd w1, w2]
  have k := h ex 1 bx qx 0 _ _ _ ex_D0 one_pos bx0 hs (go_smooth (k := 0) (c := ex) (lam := 1) (b := bx) (q := qx) (d := 0) (tone_cd (√(om ex 1 bx qx)) 1 0)) (wv_wave _) (go_obeys (by norm_num) bx0 hs o0.ne' (tone_cd _ _ _) H) 0
  have t0 : tone (√(om ex 1 bx qx)) 1 0 0 = 1 := by simp [tone]
  rw [H, t0, om] at k
  have p := carry_pos ex (nb bx0); have s := stiff_pos ex ‖bx‖; have n := nb bx0; have g := ex.hG; have pi := Real.pi_pos
  have q0 : 0 < ‖qx‖ ^ 4 := by rw [show 4 = 2 * 2 from rfl, pow_mul, qx_norm]; norm_num
  have a1 : 0 < ⟪qx, dir bx⟫ ^ 2 + carry ex ‖bx‖ * stiff ex ‖bx‖ / ‖bx‖ * side bx qx := by positivity
  have a2 : 0 < ‖qx‖ ^ 4 / (8 * Real.pi * ex.G * carry ex ‖bx‖ * ‖bx‖ * side bx qx) := by positivity
  have a3 := mul_pos a1 a2
  have w : weak 1 = 2 / 5 := by unfold weak; norm_num
  rw [w] at k
  have e1 : ∀ x : ℝ, x * ‖qx‖ ^ 4 / (8 * Real.pi * ex.G * carry ex ‖bx‖ * ‖bx‖ * side bx qx) = x * (‖qx‖ ^ 4 / (8 * Real.pi * ex.G * carry ex ‖bx‖ * ‖bx‖ * side bx qx)) := fun x => by ring
  rw [e1, e1] at k
  generalize ⟪qx, dir bx⟫ ^ 2 + carry ex ‖bx‖ * stiff ex ‖bx‖ / ‖bx‖ * side bx qx = X at *
  generalize ‖qx‖ ^ 4 / (8 * Real.pi * ex.G * carry ex ‖bx‖ * ‖bx‖ * side bx qx) = Y at *
  nlinarith

/-! ### waves that grow -/
/-- a height that grows as e^(w t) -/
noncomputable def up' (w t : ℝ) : ℝ := Real.exp (w * t)
lemma up_cd (w : ℝ) : ContDiff ℝ ∞ (up' w) := by unfold up'; fun_prop
lemma up_d (w : ℝ) : deriv (up' w) = fun t => w * up' w t := by
  funext t; unfold up'
  have : HasDerivAt (fun t => Real.exp (w * t)) (Real.exp (w * t) * (w * 1)) t := ((hasDerivAt_id t).const_mul w).exp
  rw [this.deriv]; ring
lemma up_dd (w t : ℝ) : deriv (deriv (up' w)) t = w ^ 2 * up' w t := by
  rw [up_d]; have := ((up_cd w).differentiable (by simp) t).hasDerivAt.const_mul w
  rw [this.deriv, up_d]; ring
lemma up_big {w : ℝ} (hw : 0 < w) (B : ℝ) : ¬ ∀ t : ℝ, |up' w t| ≤ B := fun h => LCC9.exp_big B fun t => by have := h (t / w); unfold up' at this; rwa [mul_div_cancel₀ _ hw.ne'] at this

/-- a negative lam makes this wave grow -/
theorem f2 : ¬ F2 := fun h => by
  have hs : 0 < side bx qx := by rw [qx_side]; norm_num
  have B := big_pos (c := ex) bx0 hs; have n := nb bx0; have g := ex.hG; have pi := Real.pi_pos
  have q0 : 0 < ‖qx‖ ^ 4 := by rw [show 4 = 2 * 2 from rfl, pow_mul, qx_norm]; norm_num
  have wk : weak (-1 / 3) = -(2 / 3) := by unfold weak; norm_num
  have o0 : om ex (-1 / 3) bx qx < 0 := by
    rw [om_eq bx0 hs, wk]
    have : big ex bx qx * (-(2 / 3) * ‖qx‖ ^ 4) / (8 * Real.pi * ex.G * ‖bx‖ ^ 2 * side bx qx) = -(big ex bx qx * (2 / 3 * ‖qx‖ ^ 4) / (8 * Real.pi * ex.G * ‖bx‖ ^ 2 * side bx qx)) := by ring
    rw [this]; exact neg_lt_zero.2 (by positivity)
  set w := √(-om ex (-1 / 3) bx qx) with hw
  have w0 : 0 < w := Real.sqrt_pos.2 (by linarith)
  have w2 : w ^ 2 = -om ex (-1 / 3) bx qx := Real.sq_sqrt (by linarith)
  have H : ∀ t, deriv (deriv (up' w)) t = -(om ex (-1 / 3) bx qx * up' w t) := fun t => by rw [up_dd, w2]; ring
  obtain ⟨M, hM⟩ := h ex (-1 / 3) bx qx 0 _ _ _ ex_D0 (by show 1 + 3 * (-1 / 3 : ℝ) / 2 ≠ 0; norm_num) bx0 off hs (by rw [qx_k]; norm_num)
    (go_smooth (k := 0) (c := ex) (lam := -1 / 3) (b := bx) (q := qx) (d := 0) (up_cd w)) (wv_wave _) (go_obeys (by norm_num) bx0 hs o0.ne (up_cd w) H)
  exact up_big w0 M hM

/-- a wave of RFM3's action that grows, gravity free -/
theorem f3 : ¬ F3 := fun h => by
  have hs : 0 < side bx qx := by rw [qx_side]; norm_num
  have p0 := carry_pos ex (nb bx0); have s0 := nb bx0; have K0 := stiff_pos ex ‖bx‖; have g := ex.hG; have pi := Real.pi_pos
  set P := carry ex ‖bx‖ with hP
  set K := stiff ex ‖bx‖ with hK
  let mm : ℝ := 1 / K + P / ‖bx‖
  have m0 : 0 < mm := by positivity
  let v : Space := (1 / K) • dir bx + (P / ‖bx‖) • (qx - dir bx)
  have vn : ⟪v, dir bx⟫ = 1 / K := by simp only [v, real_inner_smul_left, inner_add_left, inner_sub_left, dir_self bx0, qx_k]; ring
  have vq : ⟪qx, v⟫ = mm := by simp only [v, real_inner_smul_right, inner_add_right, inner_sub_right, real_inner_self_eq_norm_sq, qx_k, qx_norm, mm]; ring
  let cc : ℝ := half 1
  have c0 : 0 < cc := by simp only [cc, half]; norm_num
  have q4 : ‖qx‖ ^ 4 = 4 := by rw [show 4 = 2 * 2 from rfl, pow_mul, qx_norm]; norm_num
  -- X = - x A, growing at the rate w with w^2 = 1/x
  let x : ℝ := 16 * Real.pi * ex.G * P ^ 2 / (16 * cc * mm)
  have x0 : 0 < x := by positivity
  let w : ℝ := √(1 / x)
  have w0 : 0 < w := Real.sqrt_pos.2 (by positivity)
  have w2 : w ^ 2 = 1 / x := Real.sq_sqrt (by positivity)
  let A := up' w
  have cA : ContDiff ℝ ∞ A := up_cd w
  have cX : ContDiff ℝ ∞ fun t => -x * A t := contDiff_const.mul cA
  have cg : ContDiff ℝ ∞ fun t => -(P / mm) * A t := contDiff_const.mul cA
  have ch : ContDiff ℝ ∞ fun t => (-(P / mm) * A t) • v := cg.smul contDiff_const
  have H : ∀ t, deriv (deriv fun t => -x * A t) t = -A t := fun t => by
    have d1 : deriv (fun t => -x * A t) = fun t => -x * deriv A t := funext fun t => ((sm_d cA t).const_mul _).deriv
    rw [d1, ((sm_d (sm' cA) t).const_mul _).deriv]
    show -x * deriv (deriv (up' w)) t = -up' w t
    rw [up_dd, w2]; field_simp
  let G : Rip 0 := wv 0 cc qx 0 A (fun t => -x * A t) (fun t => -(P / mm) * A t) fun t => (-(P / mm) * A t) • v
  have hc : cc * (2 + 3 * 1) = 1 := div_mul_cancel₀ _ (by norm_num)
  have gu : ∀ e, grad G.u e = (-(P / mm) * A (e 0) * Real.cos (phase qx e + 0)) • qx := fun e => LCC9.mk_Y (q := qx) (d := 0) (u := A) (h := fun _ => 0) cg e
  have ga : ∀ e, ⟪grad G.a e, dir bx⟫ = -sw qx 0 A e := fun e => by
    have : grad G.a e = (-sw qx 0 A e) • qx := by
      ext i; simp only [LCC9.grad, PiLp.smul_apply, smul_eq_mul]
      show D i.succ (cw qx 0 A) e = _
      rw [(cw_x (cA.differentiable (by simp) _) i).v]; ring
    rw [this, real_inner_smul_left, qx_k, mul_one]
  have O : Old ex 1 bx (fun _ : Fin 0 => (0 : ℝ)) univ G := {
    clock := fun e _ => by
      rw [gu, real_inner_smul_left, qx_k, mul_one, ← hP]
      show bent (wv 0 cc qx 0 A (fun t => -x * A t) (fun t => -(P / mm) * A t) fun t => (-(P / mm) * A t) • v) e = _
      rw [wv_bent cX, q4]; unfold LCC9.cw
      have : x * (16 * cc * mm) = 16 * Real.pi * ex.G * P ^ 2 := div_mul_cancel₀ _ (by positivity)
      field_simp; linear_combination (exp := 1) (A (e 0) * Real.cos (phase qx e + 0)) * this
    drift := fun e _ j => wv_drift hc cX e j
    shape := fun e _ i j => wv_shape hc cA cX H e i j
    charge := fun e _ => by
      have k := LCC9.mk_spread (q := qx) (d := 0) (u := A) (v := A) ch e
      have k' : spread G.p e = _ := k
      rw [k', ga, real_inner_smul_right, vq, ← hP]; unfold LCC9.sw; field_simp; ring
    push := fun e _ => by
      rw [gu, ← hP, ← hK]
      have : G.p e = (Real.cos (phase qx e + 0) * (-(P / mm) * A (e 0))) • v := by show Real.cos (phase qx e + 0) • ((-(P / mm) * A (e 0)) • v) = _; rw [smul_smul]
      rw [this, real_inner_smul_left, vn]
      have e1 : ∀ y : ℝ, K * (y * (1 / K)) = y := fun y => by field_simp
      have e2 : ∀ y : ℝ, (‖bx‖ / P) • (y • v - (y * (1 / K)) • dir bx) = y • (qx - dir bx) := fun y => by
        have : y • v - (y * (1 / K)) • dir bx = (y * (P / ‖bx‖)) • (qx - dir bx) := by simp only [v]; module
        rw [this, smul_smul]; congr 1; field_simp
      rw [e1, e2]; module
    matter := fun e _ j => j.elim0 }
  obtain ⟨M, hM⟩ := h ex 1 bx qx 0 A _ G ex_D0 (show (0 : ℝ) < 1 from one_pos) bx0 off hs (by rw [qx_k]; norm_num) (wv_smooth cA cX cg ch) (wv_wave _) O
  exact up_big w0 M hM

/-- without lam the clock can be bent along the push at no cost -/
theorem f4 : ¬ F4 := fun h => by
  have s0 : side bx (dir bx) = 0 := by unfold LCC9.side; rw [dir_self bx0, dir_norm bx0]; norm_num
  have q0 : dir bx ≠ 0 := norm_pos_iff.1 (by rw [dir_norm bx0]; norm_num)
  have cX : ContDiff ℝ ∞ fun t : ℝ => -(t ^ 2) / 2 := by fun_prop
  have H : ∀ t : ℝ, deriv (deriv fun t : ℝ => -(t ^ 2) / 2) t = -(fun _ => 1 : ℝ → ℝ) t := fun t => by
    have d1 : deriv (fun t : ℝ => -(t ^ 2) / 2) = fun t => -t := funext fun t => by
      have := ((hasDerivAt_pow 2 t).fun_neg).div_const 2
      rw [this.deriv]; ring
    rw [d1]; exact (hasDerivAt_neg t).deriv
  have O : Obeys ex 0 bx (fun _ : Fin 0 => (0 : ℝ)) univ (wv 0 0 (dir bx) 0 (fun _ => 1) (fun t => -(t ^ 2) / 2) (fun _ => ‖bx‖) fun _ => 0) :=
    wv_obeys (by norm_num) contDiff_const cX contDiff_const contDiff_const H (fun t => by simp) (fun t => by rw [dir_smul bx0]; simp) fun t => by simp
  have := h ex bx (dir bx) 0 (fun _ => 1) (fun _ => 0) _ ex_D0 bx0 q0 s0 (wv_smooth contDiff_const cX contDiff_const contDiff_const) (wv_wave _) O 0
  norm_num at this

/-- the shape itself can go on changing at an even pace -/
theorem f5 : ¬ F5 := fun h => by
  let U : Shape := fun i j => if i = 0 ∧ j = 0 then 1 else if i = 1 ∧ j = 1 then -1 else 0
  let G : Rip 0 := ⟨fun _ => 0, fun _ => 0, fun e => e 0 • U, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
  have z : ∀ (c : Fin 4) (e : Event) (a : ℝ), D c (fun _ : Event => a) e = 0 := fun c e a => (HasD.const a).v
  have zf : ∀ (c : Fin 4) (a : ℝ), D c (fun _ : Event => a) = fun _ => 0 := fun c a => funext fun e => z c e a
  have s0 : ∀ e i j, D 0 (fun z => G.s z i j) e = U i j := fun e i j => by
    have := LCC3.timeD (φ := fun t => t * U i j) (e := e) ((hasDerivAt_id (e 0)).mul_const (U i j)); rw [one_mul] at this; exact this
  have sx : ∀ (i j a : Fin 3), D a.succ (fun z => G.s z i j) = fun _ => 0 := fun i j a => funext fun e => by
    have k := HasD.tm (c := a.succ) (φ := fun t => t) (hasDerivAt_id (e 0)) (HasD.const (c := a.succ) (e := e) (U i j))
    have := k.v; simp only [Fin.succ_ne_zero, ite_false, zero_mul, mul_zero, add_zero] at this; exact this
  have rt : ∀ e i j, rate G e i j = U i j / 2 := fun e i j => by
    have b0 : ∀ (a i : Fin 3), D a.succ (fun z => G.b z i) e = 0 := fun a i => z _ e 0
    unfold rate; rw [s0, b0, b0]; ring
  have sw0 : ∀ e, swell G e = 0 := fun e => by unfold swell; simp only [rt]; simp [Fin.sum_univ_three, U]; norm_num
  have O : Obeys ex 1 bx (fun _ : Fin 0 => (0 : ℝ)) univ G := {
    clock := fun e _ => by
      show bent G e = 16 * Real.pi * ex.G * ⟪(0 : Space), bx⟫
      unfold bent; simp only [sx, z]; simp
    drift := fun e _ j => by simp only [rt, sw0, z]; simp
    shape := fun e _ i j => by
      simp only [rt, sw0, z]
      have a : ∀ i j : Fin 3, D i.succ (D j.succ G.a) e = 0 := fun i j => by rw [show D j.succ G.a = fun _ => 0 from zf _ 0]; exact z _ e 0
      have l : lap G.a e = 0 := Finset.sum_eq_zero fun i _ => a i i
      rw [a, l]; simp [one]
    charge := fun e _ => Finset.sum_eq_zero fun i _ => z _ e 0
    push := fun e _ => by
      have : grad G.u e = 0 := by ext i; exact z _ e 0
      rw [this]; simp [G]
    matter := fun e _ j => j.elim0 }
  have S : Smooth univ G := {
    a := fun _ _ => contDiffAt_const
    b := fun _ _ => contDiffAt_const
    s := fun e _ => ContDiffAt.fun_smul (f := fun e : Event => e 0) (g := fun _ => U) (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt contDiffAt_const
    u := fun _ _ => contDiffAt_const
    p := fun _ _ => contDiffAt_const
    x := fun _ _ _ => contDiffAt_const
    sym := fun e i j => by fin_cases i <;> fin_cases j <;> simp [G, U]
    near := fun j => j.elim0 }
  have F : Fits 1 G := ⟨fun _ _ => rfl, fun _ _ => rfl, Glued.time fun t => t • U, fun _ _ => rfl, fun _ _ => rfl⟩
  obtain ⟨B, hB⟩ := h ex 1 1 bx G ex_D0 one_pos one_pos bx0 S F (fun _ => rfl) O
  have k := hB (Fin.cons (|B| + 1) 0)
  have k2 : ‖G.s (Fin.cons (|B| + 1) 0) 0 0‖ ≤ ‖G.s (Fin.cons (|B| + 1) 0)‖ := (norm_le_pi_norm (G.s (Fin.cons (|B| + 1) 0) 0) 0).trans (norm_le_pi_norm (G.s (Fin.cons (|B| + 1) 0)) 0)
  have k3 : G.s (Fin.cons (|B| + 1) 0) 0 0 = |B| + 1 := by simp [G, U]
  rw [k3, Real.norm_eq_abs, abs_of_pos (by positivity)] at k2
  linarith [le_abs_self B]
end LCC10
