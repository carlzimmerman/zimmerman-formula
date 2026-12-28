import LCC22_Eqs
import LCC23_Prof
/-! The world made of a profile obeys every relation in `Eqs`, so the action allows it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC3 LCC21 LCC22
open LCC2 hiding far
open LCC13 hiding far
section
variable {w : Law} {mu0 : ℝ} {a : Dat} {K : Set ℝ} {dS dX dO : ℝ → ℝ} (H : Fit w mu0 a K dS dX dO)
/-- the slopes of the slopes -/
noncomputable def Dat.dx (a : Dat) (dX : ℝ → ℝ) (r : ℝ) : ℝ := a.lam * a.B r * (-(a.u r) * a.X (a.τ r) + a.lam * a.B r * a.S (a.τ r) * dX (a.τ r))
noncomputable def Dat.du (a : Dat) (dS : ℝ → ℝ) (r : ℝ) : ℝ := a.lam * a.B r * (-(a.u r) * a.s (a.τ r) + a.lam * a.B r * a.S (a.τ r) * ((-(dS (a.τ r)) - a.s (a.τ r)) / a.τ r))
noncomputable def Dat.dF (a : Dat) (w : Law) (dO : ℝ → ℝ) (r : ℝ) : ℝ := a.lam * a.B r ^ 2 * (-2 * a.u r * a.O (a.τ r) + a.lam * a.B r * a.S (a.τ r) * dO (a.τ r)) / gg w
include H
section
variable {r : ℝ} (hr : 0 < r)
include hr
lemma s_D (hT : r ∉ a.τ ⁻¹' K) : HasDerivAt a.s ((-(dS (a.τ r)) - a.s (a.τ r)) / a.τ r) (a.τ r) := by
  have t0 := t_pos H hr
  have d := ((H.prof.kink _ t0 hT).1.const_sub 1).fun_div (hasDerivAt_id (a.τ r)) t0.ne'
  refine (d.congr_of_eventuallyEq ?_).congr_deriv ?_
  · filter_upwards [Ioi_mem_nhds t0] with v hv
    have hv : 0 < v := hv
    have := H.prof.sS v hv.le
    simp only [id_eq]; rw [this]; have := hv.ne'; field_simp; ring
  · have := H.prof.sS _ t0.le
    simp only [id_eq]; have h0 := t0.ne'; field_simp; rw [this]; ring
lemma kinks (hT : r ∉ a.τ ⁻¹' K) : HasDerivAt a.x (a.dx dX r) r ∧ HasDerivAt a.u (a.du dS r) r ∧ HasDerivAt (a.F w) (a.dF w dO r) r := by
  have t0 := t_pos H hr
  obtain ⟨-, kX, kO⟩ := H.prof.kink _ t0 hT
  have D := H.D r hr; rw [step H hr] at D
  have dB := (B_D H hr).const_mul a.lam
  have g0 := (gg_pos w).ne'
  refine ⟨?_, ?_, ?_⟩
  · refine HasDerivAt.congr_deriv (f := a.x) (dB.fun_mul (HasDerivAt.comp (h₂ := a.X) r kX D)) ?_
    unfold Dat.dx; ring
  · refine HasDerivAt.congr_deriv (f := a.u) (dB.fun_mul (HasDerivAt.comp (h₂ := a.s) r (s_D H hr hT) D)) ?_
    unfold Dat.du; ring
  · refine HasDerivAt.congr_deriv (f := a.F w) (((((B_D H hr).fun_pow 2).const_mul a.lam).fun_mul (HasDerivAt.comp (h₂ := a.O) r kO D)).div_const (gg w)) ?_
    unfold Dat.dF; simp only [Function.comp_apply]; push_cast; ring
omit hr in
lemma kF : kk w.c * (a.F w r / a.B r ^ 2) = a.O (a.τ r) := by
  have g0 := (gg_pos w).ne'; have B0 := (B_pos H r).ne'; have a0 := w.c.ha.ne'
  rw [kk_gg]; unfold Dat.F; rw [H.la]; field_simp
omit hr in
lemma e_W : 2 * gg w * r * (a.ball w mu0).B r ^ 2 * Wf w (a.ball w mu0) (a.F w) r = 2 * r * (a.lam * a.B r) ^ 2 * st (w.thr mu0) w.c.eps (a.O (a.τ r)) := by
  have k0 := (kk_pos w.c).ne'
  have a0 := w.c.ha.ne'
  have e : gg w = kk w.c * w.c.a0 := by rw [kk_gg]; field_simp
  show 2 * gg w * r * a.B r ^ 2 * Wr w.c (w.thr mu0) (a.F w r / a.B r ^ 2) = _
  rw [Wr_st, kF H, H.la, e]; field_simp
omit hr in
lemma e_ZF : 2 * gg w * r * (a.z r * a.F w r / (a.ball w mu0).B r) = 2 * r * (a.lam * a.B r) ^ 2 * (a.Z (a.τ r) * a.O (a.τ r)) := by
  have g0 := (gg_pos w).ne'; have B0 := (B_pos H r).ne'
  show 2 * gg w * r * (a.z r * a.F w r / a.B r) = _
  unfold Dat.F Dat.z; field_simp
lemma e_one : -2 * a.u r + r * a.u r ^ 2 + 2 * a.x r - 2 * r * a.u r * a.x r + 2 * gg w * r * (a.ball w mu0).B r ^ 2 * Wf w (a.ball w mu0) (a.F w) r = 0 := by
  have t0 := t_pos H hr
  have h1 := H.prof.one _ t0; have hS := H.prof.sS _ t0.le; have b := tB H r
  rw [hS] at h1
  rw [e_W H]
  refine (mul_eq_zero.1 ?_).resolve_left t0.ne'
  unfold Dat.u Dat.x
  linear_combination (a.τ r * (a.lam * a.B r) * (a.s (a.τ r) ^ 2 - 2 * a.s (a.τ r) * a.X (a.τ r) + 2 * st (w.thr mu0) w.c.eps (a.O (a.τ r)))) * b + (a.lam * a.B r) * h1
lemma e_two (hT : r ∉ a.τ ⁻¹' K) : a.x r - a.u r + r * (a.dx dX r - a.du dS r) + r * a.x r ^ 2 - 2 * gg w * r * (a.z r * a.F w r / (a.ball w mu0).B r) + 2 * gg w * r * (a.ball w mu0).B r ^ 2 * Wf w (a.ball w mu0) (a.F w) r = 0 := by
  have t0 := t_pos H hr
  have h2 := H.prof.two _ t0 hT; have hS := H.prof.sS _ t0.le; have b := tB H r
  rw [e_W H, e_ZF H]
  generalize st (w.thr mu0) w.c.eps (a.O (a.τ r)) = W1 at *
  set β := a.lam * a.B r with hβ
  set t := a.τ r with ht
  have e1 : r * a.dx dX r = t * β * (a.S t * dX t - a.s t * a.X t) := by
    unfold Dat.dx Dat.u; rw [← hβ, ← ht]; linear_combination (β * (a.S t * dX t - a.s t * a.X t)) * b
  have e2 : r * a.du dS r = β * (a.S t * (-(dS t) - a.s t) - t * a.s t ^ 2) := by
    unfold Dat.du Dat.u; rw [← hβ, ← ht]
    have h0 := t0.ne'
    field_simp
    linear_combination (β * (a.S t * (-(dS t) - a.s t) - t * a.s t ^ 2)) * b
  rw [mul_sub, e1, e2]
  unfold Dat.x Dat.u; rw [← hβ, ← ht]
  linear_combination (β * (a.X t ^ 2 - 2 * a.Z t * a.O t + 2 * W1)) * b + β * h2 - (β * (a.X t - a.s t)) * hS
lemma e_push : pg w.c (w.thr mu0) (a.F w r / a.B r ^ 2) = a.z r / a.B r := by
  have h := H.prof.go _ (t_pos H hr); have B0 := (B_pos H r).ne'
  unfold pg; rw [kF H, ← h]; unfold Dat.z; rw [H.la]; field_simp
lemma e_M (hT : r ∉ a.τ ⁻¹' K) : (a.ball w mu0).M r = a.B r * ((1 - r * a.u r) * a.x r + a.u r + r * a.du dS r) / (gg w * r) := by
  have t0 := t_pos H hr
  have hS := H.prof.sS _ t0.le; have b := tB H r
  have g0 := (gg_pos w).ne'; have r0 := hr.ne'; have h0 := t0.ne'; have l := H.l0.ne'
  have key : a.B r * ((1 - r * a.u r) * a.x r + a.u r + r * a.du dS r) / (gg w * r) = (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * (a.X (a.τ r) - dS (a.τ r))) / (a.lam * gg w * a.τ r) := by
    unfold Dat.du Dat.u Dat.x
    rw [div_eq_div_iff (by positivity) (by positivity)]
    generalize a.S (a.τ r) = S0 at *; generalize a.X (a.τ r) = X0 at *; generalize a.s (a.τ r) = s0 at *; generalize dS (a.τ r) = q0 at *
    generalize a.τ r = t at *
    subst b; subst hS
    have B0 := (B_pos H r).ne'
    field_simp
    ring
  rw [key]
  rw [(H.prof.mat _ t0 hT).1]; rfl
lemma e_m (hT : r ∉ a.τ ⁻¹' K) : (a.ball w mu0).m r = (2 * a.F w r + r * a.dF w dO r) / r := by
  have t0 := t_pos H hr
  have hS := H.prof.sS _ t0.le; have b := tB H r
  have g0 := (gg_pos w).ne'; have r0 := hr.ne'; have h0 := t0.ne'; have l := H.l0.ne'
  have key : (2 * a.F w r + r * a.dF w dO r) / r = (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * (2 * a.O (a.τ r) + a.τ r * dO (a.τ r))) / (a.lam * gg w * a.τ r) := by
    unfold Dat.dF Dat.F Dat.u
    rw [div_eq_div_iff (by positivity) (by positivity)]
    generalize a.S (a.τ r) = S0 at *; generalize a.O (a.τ r) = X0 at *; generalize a.s (a.τ r) = s0 at *; generalize dO (a.τ r) = q0 at *
    generalize a.τ r = t at *
    subst b; subst hS
    have B0 := (B_pos H r).ne'
    field_simp
    ring
  rw [key]
  rw [(H.prof.mat _ t0 hT).2]; rfl
lemma e_rest : (a.ball w mu0).M r * a.x r = (a.ball w mu0).m r * a.z r := by
  have t0 := t_pos H hr
  show (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * a.p (a.τ r)) / (a.lam * gg w * a.τ r) * _ = (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * a.q (a.τ r)) / (a.lam * gg w * a.τ r) * _
  have h := H.prof.rest _ t0
  unfold Dat.x Dat.z
  linear_combination ((a.lam * a.B r) ^ 3 * a.S (a.τ r) / (a.lam * gg w * a.τ r) * (a.lam * a.B r)) * h
end
lemma x_c : Continuous a.x := (continuous_const.mul (B_c H)).mul (H.prof.cX.comp H.cτ)
lemma u_c : Continuous a.u := (continuous_const.mul (B_c H)).mul (H.prof.cs.comp H.cτ)
lemma z_c : Continuous a.z := (continuous_const.mul (B_c H)).mul (H.prof.cZ.comp H.cτ)
lemma F_c : Continuous (a.F w) := ((continuous_const.mul ((B_c H).pow 2)).mul (H.prof.cO.comp H.cτ)).div_const _
lemma B3 (r : ℝ) : a.B r ^ 3 ≠ 0 := pow_ne_zero 3 (B_pos H r).ne'
lemma NB3 (r : ℝ) : a.N r * a.B r ^ 3 ≠ 0 := mul_ne_zero (N_pos H r).ne' (B3 H r)
lemma mass_c {q : ℝ → ℝ} (mq : Measurable q) (bq : ∀ A : ℝ, ∃ C : ℝ, ∀ t, 0 < t → t ≤ A → |q t| ≤ C) : Measurable (fun r => (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) / (a.lam * gg w * a.τ r)) ∧
    ∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r * |(a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) / (a.lam * gg w * a.τ r)| ≤ C := by
  have n1 : Continuous fun r => (a.lam * a.B r) ^ 3 := (continuous_const.mul (B_c H)).pow 3
  refine ⟨(n1.measurable.mul ((H.prof.cS.comp H.cτ).measurable.mul (mq.comp H.cτ.measurable))).div (continuous_const.mul H.cτ).measurable, fun A => ?_⟩
  have n2 : Continuous fun r => (a.lam * a.B r) ^ 2 * a.S (a.τ r) / (a.lam * gg w) := (((continuous_const.mul (B_c H)).pow 2).mul (H.prof.cS.comp H.cτ)).div_const _
  obtain ⟨C, C0, hC⟩ := flat n2 A
  obtain ⟨D, hD⟩ := bq (a.τ A)
  refine ⟨C * |D|, fun r hr hA => ?_⟩
  have b := tB H r; have t0 := t_pos H hr; have g0 := (gg_pos w).ne'; have l := H.l0.ne'; have r0 := hr.ne'; have B0 := (B_pos H r).ne'
  have e : r * |(a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) / (a.lam * gg w * a.τ r)| = |(a.lam * a.B r) ^ 2 * a.S (a.τ r) / (a.lam * gg w)| * |q (a.τ r)| := by
    rw [← abs_mul]
    nth_rewrite 1 [← abs_of_pos hr]
    rw [← abs_mul]
    congr 1
    generalize a.S (a.τ r) = m0; generalize q (a.τ r) = m1
    rw [← b]; field_simp
  rw [e]
  exact mul_le_mul (hC r hr hA) ((hD _ t0 (H.mono.monotone hA)).trans (le_abs_self D)) (abs_nonneg _) C0
/-- THE WORLD MADE OF A PROFILE OBEYS EVERY RELATION -/
theorem eqs : Eqs w (a.ball w mu0) (deriv w.thr mu0) (a.τ ⁻¹' K) a.x a.u a.z (a.F w) (a.dx dX) (a.du dS) (a.dF w dO) where
  lam0 := H.lam0
  thr := (H.thr.differentiableAt (by simp)).hasDerivAt
  thr1 := H.thr
  T0 := H.prof.K0.preimage H.mono.injective
  cN := N_c H
  cB := B_c H
  cy := y_c H
  cx := x_c H
  cu := u_c H
  cz := z_c H
  cF := F_c H
  cQ := ((continuous_const.mul (swell_c ((B_c H).pow 3))).sub (F_c H)).div ((B_c H).pow 3) (B3 H)
  cZ := (swell_c (((N_c H).mul ((B_c H).pow 3)).mul (y_c H))).div ((N_c H).mul ((B_c H).pow 3)) (NB3 H)
  cX := (swell_c (((N_c H).mul ((B_c H).pow 3)).mul ((((wd_cont w.c (w.pos mu0)).comp ((F_c H).div ((B_c H).pow 2) fun r => pow_ne_zero 2 (B_pos H r).ne')).neg).mul continuous_const))).div ((N_c H).mul ((B_c H).pow 3)) (NB3 H)
  pos r := ⟨N_pos H r, B_pos H r⟩
  F0 r hr := div_pos (mul_pos (mul_pos H.l0 (pow_pos (B_pos H r) 2)) (H.prof.O0 _ (t_pos H hr))) (gg_pos w)
  P _ := rfl
  dN r hr := N_D H hr
  dB r hr := B_D H hr
  dy r hr := y_D H hr
  kink r hr hT := kinks H hr hT
  one r hr := e_one H hr
  two r hr hT := e_two H hr hT
  push r hr := e_push H hr
  mM r hr hT := ⟨e_M H hr hT, e_m H hr hT⟩
  rest r hr := e_rest H hr
  meas := ⟨(mass_c H H.prof.mp.1 fun A => (H.prof.bp A).imp fun C h t h1 h2 => (h t h1 h2).1).1, (mass_c H H.prof.mp.2 fun A => (H.prof.bp A).imp fun C h t h1 h2 => (h t h1 h2).2).1⟩
  tame A := by
    obtain ⟨C1, h1⟩ := (mass_c (w := w) H H.prof.mp.1 fun A => (H.prof.bp A).imp fun C h t h1 h2 => (h t h1 h2).1).2 A
    obtain ⟨C2, h2⟩ := (mass_c (w := w) H H.prof.mp.2 fun A => (H.prof.bp A).imp fun C h t h1 h2 => (h t h1 h2).2).2 A
    exact ⟨max C1 C2, fun r hr hA => ⟨(h1 r hr hA).trans (le_max_left _ _), (h2 r hr hA).trans (le_max_right _ _)⟩⟩
  dQ r hr hT := by
    have e : (fun r => (a.ball w mu0).N r * (a.ball w mu0).B r ^ 3 * (a.ball w mu0).Q r) = fun r => a.N r * (mu0 * swell (fun r => a.B r ^ 3) r - a.F w r) := funext fun r => by
      show a.N r * a.B r ^ 3 * ((mu0 * swell (fun r => a.B r ^ 3) r - a.F w r) / a.B r ^ 3) = _
      have := (B_pos H r).ne'; field_simp
    have e1 := congrFun e r
    rw [e1, e]
    refine ((N_D H hr).fun_mul (((swell_D (h := fun r => a.B r ^ 3) ((B_c H).pow 3) hr).const_mul mu0).fun_sub (kinks H hr hT).2.2)).congr_deriv ?_
    rw [e_m H hr hT]
    show _ = a.N r * a.B r ^ 3 * mu0 + _ * a.x r - _ * a.N r - _
    have := hr.ne'
    field_simp; ring
  dZ r hr hT := by
    have e : (fun r => (a.ball w mu0).N r * (a.ball w mu0).B r ^ 3 * (a.ball w mu0).Z r) = swell (fun r => a.N r * a.B r ^ 3 * a.y r) := funext fun r => by
      show a.N r * a.B r ^ 3 * (swell (fun r => a.N r * a.B r ^ 3 * a.y r) r / (a.N r * a.B r ^ 3)) = _
      exact mul_div_cancel₀ _ (NB3 H r)
    have e1 := congrFun e r
    rw [e1, e]; exact swell_D (((N_c H).mul ((B_c H).pow 3)).mul (y_c H)) hr
  dXi r hr hT := by
    have e : (fun r => (a.ball w mu0).N r * (a.ball w mu0).B r ^ 3 * (a.ball w mu0).Xi r) = swell (fun r => a.N r * a.B r ^ 3 * (-(wd w.c (w.thr mu0) (a.F w r / a.B r ^ 2)) * deriv w.thr mu0)) := funext fun r => by
      show a.N r * a.B r ^ 3 * (swell (fun r => a.N r * a.B r ^ 3 * (-(wd w.c (w.thr mu0) (a.F w r / a.B r ^ 2)) * deriv w.thr mu0)) r / (a.N r * a.B r ^ 3)) = _
      exact mul_div_cancel₀ _ (NB3 H r)
    have e1 := congrFun e r
    rw [e1, e]; exact swell_D (((N_c H).mul ((B_c H).pow 3)).mul ((((wd_cont w.c (w.pos mu0)).comp ((F_c H).div ((B_c H).pow 2) fun r => pow_ne_zero 2 (B_pos H r).ne')).neg).mul continuous_const)) hr
theorem ball_steady (J : Set ℝ) : LCC12.Steady w (a.ball w mu0).stuff J (a.ball w mu0).story.F (a.ball w mu0).story.l := round_steady (eqs H) J
end
end LCC23
