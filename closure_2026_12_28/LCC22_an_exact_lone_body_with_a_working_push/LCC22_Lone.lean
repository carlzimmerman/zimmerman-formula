import LCC22_Fit
/-! THE BALL MEETS EVERY LINE OF `Lone`. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3 LCC13 LCC21
open LCC19 (Acts)
lemma len_round (n X : ℝ) (P : Space) : len (sg n X X) P = √(X * (P 0 ^ 2 + P 1 ^ 2 + P 2 ^ 2)) := by
  unfold len; congr 1
  simp only [Fin.sum_univ_three, sg_apply, Fin.succ_inj]
  simp
  ring
section
variable {w : Law} {mu0 d : ℝ} (n : Num w.c.eps d) {τ : ℝ → ℝ} (H : Fit w mu0 (1 / sk w.c.eps d) (kn w.c.eps d) (daten w mu0 d τ) (dS w.c.eps d) (dX w.c.eps d) (dO w.c.eps d))
/-- the size over the unit of size is the area radius -/
lemma area {c k : ℝ} {a : Dat} {dS dX dO : ℝ → ℝ} (H : Fit w mu0 c k a dS dX dO) (r : ℝ) : r * a.B r = a.τ r / a.lam := by
  have := tB H r; have l := H.l0.ne'; rw [eq_div_iff l]; linear_combination this
lemma R_pos {c k : ℝ} {a : Dat} {dS dX dO : ℝ → ℝ} (H : Fit w mu0 c k a dS dX dO) : 0 < a.R := by
  have e : a.τ a.R = a.t1 := H.forth _
  exact (H.pos _).1 (by rw [e]; exact H.prof.num.2.2.1)
lemma pull_push {c k : ℝ} {a : Dat} {dS dX dO : ℝ → ℝ} (H : Fit w mu0 c k a dS dX dO) {r : ℝ} (hr : 0 < r) : (a.ball w mu0).pull r = a.x r / a.B r ∧ (a.ball w mu0).push r = a.z r / a.B r := by
  have N0 := (N_pos H r).ne'; have B0 := (B_pos H r).ne'
  have e : (fun s => a.N s * a.y s) = fun s => a.Y (a.τ s) := funext fun s => by have := (N_pos H s).ne'; unfold Dat.y; field_simp
  constructor
  · show deriv a.N r / (a.N r * a.B r) = _
    rw [(N_D H hr).deriv]; field_simp
  · show -deriv (fun s => a.N s * a.y s) r / (a.N r * a.B r) = _
    rw [e, (NY_D H hr).deriv]; field_simp
include n H
theorem lone (hd : 0 < d) : Lone w mu0 d ((daten w mu0 d τ).ball w mu0) (daten w mu0 d τ).R (daten w mu0 d τ).R2 (An w.c.eps d / (2 * lamn w mu0 d)) := by
  have T0 := w.pos mu0
  have E := eqs H T0
  have l0 := lamn_pos (mu0 := mu0) n
  have hK := Kn_ok n; have k0 := sk_pos n; have s2 := sk_sq n; have kk1 := kn_eq n
  set a := daten w mu0 d τ with ha
  have al : a.lam = lamn w mu0 d := rfl
  have tR : a.τ a.R = d := H.forth _
  have tR2 : a.τ a.R2 = t2n w.c.eps d := H.forth _
  have R0 := R_pos H
  have R12 : a.R < a.R2 := (lt_R2 H _).2 (by rw [tR]; exact t2_d n)
  have e2 : a.R2 = r2 w.c.eps d (lamn w mu0 d) := rho_t2 (lam := lamn w mu0 d) n
  have ein : ∀ r, 0 < r → r ≤ a.R → 0 < a.τ r ∧ a.τ r ≤ d ∧ a.X (a.τ r) = xx (Kn w.c.eps d) (a.τ r) ∧ a.Z (a.τ r) = sk w.c.eps d * ff (Kn w.c.eps d) (a.τ r) := fun r hr h => by
    have t1 : a.τ r ≤ d := (le_R H r).1 h
    exact ⟨(H.pos r).2 hr, t1, glue_lo t1, by show glue d (fun t => sk w.c.eps d * ff (Kn w.c.eps d) t) (Zo w.c.eps d) (a.τ r) = _; rw [glue_lo t1]⟩
  have pp : ∀ r, 0 < r → (a.ball w mu0).pull r = a.lam * a.X (a.τ r) ∧ (a.ball w mu0).push r = a.lam * a.Z (a.τ r) := fun r hr => by
    obtain ⟨p1, p2⟩ := pull_push H hr
    have B0 := (B_pos H r).ne'
    rw [p1, p2]; unfold Dat.x Dat.z; constructor <;> field_simp
  refine ⟨ball_steady H T0 univ, rfl, ⟨N_c H, B_c H, y_c H, fun r => ⟨N_pos H r, B_pos H r⟩⟩, ⟨fun r h => ⟨N_cd E h, B_cd E h, y_cd E h⟩, fun A => ?_⟩, ⟨fun r _ => ⟨?_, E.cQ.continuousAt, E.cZ.continuousAt, E.cX.continuousAt⟩, fun A => ?_⟩, ⟨R0, R12, ?_⟩, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · have cN := N_c H; have cB := B_c H; have cy := y_c H; have cx := x_c H; have cu := u_c H; have cz := z_c H
    obtain ⟨C1, C10, h1⟩ := flat (f := fun r => a.N r * a.x r) (by fun_prop) A
    obtain ⟨C2, C20, h2⟩ := flat (f := fun r => -(a.B r * a.u r)) (by fun_prop) A
    obtain ⟨C3, C30, h3⟩ := flat (f := fun r => -(a.z r) - a.y r * a.x r) (by fun_prop) A
    refine ⟨C1 + C2 + C3, fun r h hr => ⟨?_, ?_, ?_⟩⟩
    · show |deriv a.N r| ≤ _; rw [(N_D H h).deriv]; linarith [h1 r h hr]
    · show |deriv a.B r| ≤ _; rw [(B_D H h).deriv]; linarith [h2 r h hr]
    · show |deriv a.y r| ≤ _; rw [(y_D H h).deriv]; linarith [h3 r h hr]
  · exact ((F_c H).div ((B_c H).pow 3) (B3 H)).neg.continuousAt
  · obtain ⟨C1, C10, h1⟩ := flat (f := (a.ball w mu0).P) ((F_c H).div ((B_c H).pow 3) (B3 H)).neg A
    obtain ⟨C2, C20, h2⟩ := flat E.cQ A
    obtain ⟨C3, C30, h3⟩ := flat E.cZ A
    obtain ⟨C4, C40, h4⟩ := flat E.cX A
    exact ⟨C1 + C2 + C3 + C4, fun r h hr => ⟨by linarith [h1 r h hr], by linarith [h2 r h hr], by linarith [h3 r h hr], by linarith [h4 r h hr]⟩⟩
  · show (a.R2 * a.B a.R2) ^ 2 ≤ _ * (a.R * a.B a.R) ^ 2
    rw [area H, area H, tR, tR2, div_pow, div_pow, t2_sq n, ← mul_div_assoc, div_le_div_iff_of_pos_right (pow_pos H.l0 2)]
    have f1 := ff_one hK n.d0.le
    have K1 : w.c.eps / ((1 - w.c.eps) * (1 - d) ^ 2) = Kn w.c.eps d := by unfold Kn kn; rw [mul_one_div]
    rw [K1]; unfold Qn
    nlinarith [mul_le_mul_of_nonneg_left f1 hK.1.le, pow_pos n.d0 2]
  · show a.R * a.B a.R = _
    rw [area H, tR, al]
    have d1 : 0 < 1 - d := by linarith [n.d1]
    have e1 : 0 < 1 - w.c.eps := by linarith [n.e1]
    have q : sk w.c.eps d * ((1 - d) * √(1 - w.c.eps)) = 1 := by
      have x := Real.sqrt_nonneg (1 - w.c.eps); have y := Real.sq_sqrt e1.le
      have z : (sk w.c.eps d * ((1 - d) * √(1 - w.c.eps))) ^ 2 = 1 := by rw [mul_pow, mul_pow, s2, y]; linear_combination kk1
      have nn : 0 ≤ sk w.c.eps d * ((1 - d) * √(1 - w.c.eps)) := by positivity
      nlinarith
    have a0 := w.c.ha
    unfold lamn; rw [div_eq_div_iff (by positivity) (by positivity)]; linear_combination (-(d * (w.c.a0 * w.thr mu0))) * q
  · intro r hr h
    obtain ⟨t0, t1, -, -⟩ := ein r hr h
    have q0 := qm_pos n t0.le t1; have b := pq n (a.τ r) t0.le; have x0 := xx_pos hK (a.τ r)
    obtain ⟨u1, u2⟩ := X_le n t0.le t1
    have L : 0 < (a.lam * a.B r) ^ 3 * a.S (a.τ r) / (a.lam * gg w * a.τ r) := by
      have := B_pos H r; have := H.l0; have := gg_pos w; have := H.prof.S0 _ t0.le; positivity
    have eM : (a.ball w mu0).M r = (a.lam * a.B r) ^ 3 * a.S (a.τ r) / (a.lam * gg w * a.τ r) * pm w.c.eps d (a.τ r) := by
      show (if r ≤ a.R then _ else 0) = _; rw [ite_eq_left h]; show _ * (_ * pm w.c.eps d (a.τ r)) / _ = _; ring
    have em : (a.ball w mu0).m r = (a.lam * a.B r) ^ 3 * a.S (a.τ r) / (a.lam * gg w * a.τ r) * qm w.c.eps d (a.τ r) := by
      show (if r ≤ a.R then _ else 0) = _; rw [ite_eq_left h]; show _ * (_ * qm w.c.eps d (a.τ r)) / _ = _; ring
    have o1 : qm w.c.eps d (a.τ r) ≤ pm w.c.eps d (a.τ r) := by
      refine le_of_mul_le_mul_right ?_ x0; rw [b]; exact mul_le_mul_of_nonneg_left u1 q0.le
    have o2 : (1 - d) * pm w.c.eps d (a.τ r) ≤ qm w.c.eps d (a.τ r) := by
      refine le_of_mul_le_mul_right ?_ x0
      rw [mul_assoc, b]
      calc (1 - d) * (qm w.c.eps d (a.τ r) * (sk w.c.eps d * ff (Kn w.c.eps d) (a.τ r))) = qm w.c.eps d (a.τ r) * ((1 - d) * (sk w.c.eps d * ff (Kn w.c.eps d) (a.τ r))) := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_left u2 q0.le
    rw [eM, em]
    exact ⟨mul_pos L q0, mul_le_mul_of_nonneg_left o1 L.le, by rw [mul_left_comm]; exact mul_le_mul_of_nonneg_left o2 L.le⟩
  · intro r h
    exact ⟨ite_eq_right (not_le.2 h), ite_eq_right (not_le.2 h)⟩
  · have co : ∀ {q : ℝ → ℝ}, Continuous q → ContinuousOn (fun r => if r ≤ a.R then (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) / (a.lam * gg w * a.τ r) else 0) (Ioc 0 a.R) := fun {q} cq => by
      have c1 : Continuous fun r => (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) := ((continuous_const.mul (B_c H)).pow 3).mul ((H.prof.cS.comp H.cτ).mul (cq.comp H.cτ))
      refine ContinuousOn.congr (f := fun r => (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) / (a.lam * gg w * a.τ r)) (c1.continuousOn.div (continuous_const.mul H.cτ).continuousOn fun r hr => ?_) fun r hr => ite_eq_left hr.2
      exact mul_ne_zero (mul_ne_zero H.l0.ne' (gg_pos w).ne') ((H.pos r).2 hr.1).ne'
    obtain ⟨C, hC⟩ := E.tame a.R
    exact ⟨co H.prof.cp, co H.prof.cq, C, fun r hr h => (mul_le_mul_of_nonneg_left (le_abs_self _) hr.le).trans (hC r hr h).1⟩
  · intro e
    have g0 := gg_pos w; have a0 := w.c.ha
    have dr : LCC9.door (w.par mu0) = w.c.a0 * w.thr mu0 / gg w := rfl
    show LCC9.door (w.par mu0) < len ((a.ball w mu0).story.F.g e) ((a.ball w mu0).P (far e) • out e) ↔ _
    rw [dr, story_g, len_round]
    rcases (far_nn e).eq_or_lt with h | h
    · have o : out e = 0 := by unfold out; rw [← h, inv_zero, zero_smul]
      rw [o, smul_zero]; simp only [PiLp.zero_apply]
      have p0 : 0 < w.c.a0 * w.thr mu0 / gg w := by positivity
      constructor
      · intro q; simp at q; exact absurd q (not_lt.2 p0.le)
      · intro q; exact absurd q.1 (by rw [← h]; exact lt_irrefl _)
    · have v : √((a.ball w mu0).B (far e) ^ 2 * (((a.ball w mu0).P (far e) • out e) 0 ^ 2 + ((a.ball w mu0).P (far e) • out e) 1 ^ 2 + ((a.ball w mu0).P (far e) • out e) 2 ^ 2)) = a.F w (far e) / a.B (far e) ^ 2 := by
        have := pz_val (o := out e) (E.pos (far e)).2 (E.F0 _ h) (out_sq h); rw [← E.P] at this; exact this
      have t0 := (H.pos (far e)).2 h
      have q : a.F w (far e) / a.B (far e) ^ 2 = a.lam * a.O (a.τ (far e)) / gg w := by have := (B_pos H (far e)).ne'; unfold Dat.F; field_simp
      rw [v, q, div_lt_div_iff_of_pos_right g0, ← H.lc, mul_lt_mul_iff_right₀ H.l0]
      rw [show (1 / sk w.c.eps d < a.O (a.τ (far e)) ↔ _) from acts_t n t0]
      exact ⟨fun q => ⟨h, (lt_R2 H _).2 q⟩, fun q => (lt_R2 H _).1 q.2⟩
  · intro r hr h
    obtain ⟨t0, t1, x1, z1⟩ := ein r hr h
    obtain ⟨u1, u2⟩ := X_le n t0.le t1
    obtain ⟨p1, p2⟩ := pp r hr
    have e1 : 0 < 1 - w.c.eps := by linarith [n.e1]
    have d1 : 0 < 1 - d := by linarith [n.d1]
    have D0 : 0 < w.c.a0 * w.thr mu0 := mul_pos w.c.ha T0
    have f1 := ff_one hK t0.le; have f0 := ff_pos hK (a.τ r); have f2 := ff_ge hK t0.le
    rw [p1, p2, x1, z1, al]; unfold lamn
    refine ⟨?_, mul_le_mul_of_nonneg_left u1 (mul_pos D0 k0).le, ?_⟩
    · rw [div_eq_mul_inv, mul_assoc (w.c.a0 * w.thr mu0)]
      refine mul_le_mul_of_nonneg_left ?_ D0.le
      have x0 := xx_pos hK (a.τ r)
      refine (sq_le_sq₀ (inv_pos.2 e1).le (by positivity)).1 ?_
      rw [mul_pow, s2, xx_sq hK, inv_pow, inv_le_iff_one_le_mul₀ (by positivity)]
      have g1 : (1 - d) ^ 2 ≤ ff (Kn w.c.eps d) (a.τ r) ^ 2 := pow_le_pow_left₀ d1.le (by linarith) 2
      have g2 : 1 ≤ kn w.c.eps d * (1 - w.c.eps) := by
        have : (1 - d) ^ 2 ≤ 1 := by nlinarith [n.d0]
        have := mul_le_mul_of_nonneg_left this (mul_pos (kn_pos n) e1).le
        nlinarith
      have g3 : w.c.eps ≤ Kn w.c.eps d * ff (Kn w.c.eps d) (a.τ r) ^ 2 * (1 - w.c.eps) := by
        have : w.c.eps = w.c.eps * (kn w.c.eps d * (1 - w.c.eps)) * (1 - d) ^ 2 := by linear_combination (-w.c.eps) * kk1
        calc w.c.eps = w.c.eps * (kn w.c.eps d * (1 - w.c.eps)) * (1 - d) ^ 2 := this
          _ ≤ w.c.eps * (kn w.c.eps d * (1 - w.c.eps)) * ff (Kn w.c.eps d) (a.τ r) ^ 2 := mul_le_mul_of_nonneg_left g1 (mul_pos n.e0 (mul_pos (kn_pos n) e1)).le
          _ = _ := by unfold Kn; ring
      nlinarith
    · rw [le_div_iff₀ e1]
      have : (1 - d) ^ 2 * (w.c.a0 * w.thr mu0 * sk w.c.eps d * (sk w.c.eps d * ff (Kn w.c.eps d) (a.τ r))) * (1 - w.c.eps) = w.c.a0 * w.thr mu0 * ff (Kn w.c.eps d) (a.τ r) := by
        linear_combination (w.c.a0 * w.thr mu0 * ff (Kn w.c.eps d) (a.τ r)) * kk1 + ((1 - d) ^ 2 * (w.c.a0 * w.thr mu0) * ff (Kn w.c.eps d) (a.τ r) * (1 - w.c.eps)) * s2
      rw [this]; exact mul_le_of_le_one_right D0.le f1
  · intro r hr
    obtain ⟨p1, p2⟩ := pull_push H hr
    rw [p1, p2, ← mul_div_assoc, ← mul_div_assoc, e_rest H hr]
  · refine ⟨mu_pos n l0, fun r h => ?_⟩
    rw [e2] at h
    have r0 := (r2_pos n l0).trans_le h
    have tt : a.τ r = tS (lamn w mu0 d) (An w.c.eps d / (2 * lamn w mu0 d)) r := by
      have := H.forth (tS (lamn w mu0 d) (An w.c.eps d / (2 * lamn w mu0 d)) r)
      rw [show rho a.j a.C (tS (lamn w mu0 d) (An w.c.eps d / (2 * lamn w mu0 d)) r) = r from rho_tS n l0 h] at this; exact this
    have g : t2n w.c.eps d ≤ a.τ r := by rw [tt]; exact tS_ge n l0 h
    have g0 := (t2_0 n).trans_le g
    have nS : a.n (a.τ r) = a.S (a.τ r) := by
      have D : ∀ x, t2n w.c.eps d ≤ x → HasDerivAt (fun x => a.n x / a.S x) 0 x := fun x hx => by
        have x0 := (t2_0 n).trans_le hx
        have S0 := (H.prof.S0 x x0.le).ne'
        have b : HasDerivAt a.S (a.X x) x := by
          have q := (t2_d n).trans_le hx
          have := glue_Dhi (i := Si (Kn w.c.eps d)) q (So_D n q)
          rw [show a.X x = Xo w.c.eps d x from glue_hi q]; exact this
        refine ((n_D H x0).fun_div b S0).congr_deriv ?_
        field_simp; ring
      have k := constant_of_has_deriv_right_zero (a := t2n w.c.eps d) (b := a.τ r) (f := fun x => a.n x / a.S x) (fun x hx => (D x hx.1).continuousAt.continuousWithinAt) (fun x hx => (D x hx.1).hasDerivWithinAt) _ ⟨g, le_refl _⟩
      have S2 := (H.prof.S0 _ (t2_0 n).le).ne'
      have z : a.n (t2n w.c.eps d) = a.S (t2n w.c.eps d) := by
        show a.S (t2n w.c.eps d) * Real.exp (∫ v in (t2n w.c.eps d)..(max (t2n w.c.eps d) 0), _) = _
        rw [max_eq_left (t2_0 n).le, intervalIntegral.integral_same, Real.exp_zero, mul_one]
      rw [z, div_self S2, div_eq_one_iff_eq (H.prof.S0 _ g0.le).ne'] at k; exact k
    refine ⟨?_, ?_, ?_⟩
    · show a.n (a.τ r) = _; rw [nS, tt]; exact S_far n l0 h
    · show a.B r = _
      have q := area H r
      rw [tt, al] at q
      have := l0.ne'; have := r0.ne'
      refine mul_left_cancel₀ r0.ne' (q.trans ?_); unfold tS; field_simp
    · show a.Y (a.τ r) / a.N r = 0
      have : a.Y (a.τ r) = 0 := by
        show ∫ v in (max (a.τ r) 0)..(t2n w.c.eps d), a.n v * a.Z (max v 0) / a.S (max v 0) = 0
        rw [max_eq_left g0.le, intervalIntegral.integral_symm, neg_eq_zero]
        refine (intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) fun v hv => ?_).trans intervalIntegral.integral_zero
        rw [uIcc_of_le g] at hv
        have v0 := (t2_0 n).trans_le hv.1
        show a.n v * a.Z (max v 0) / a.S (max v 0) = 0
        have zz : a.Z v = Zo w.c.eps d v := by show glue d (fun t => sk w.c.eps d * ff (Kn w.c.eps d) t) (Zo w.c.eps d) v = _; rw [glue_hi ((t2_d n).trans_le hv.1)]
        rw [max_eq_left v0.le, zz, (zo_far n hv.1).2]; ring
      rw [this, zero_div]
end
end LCC22
