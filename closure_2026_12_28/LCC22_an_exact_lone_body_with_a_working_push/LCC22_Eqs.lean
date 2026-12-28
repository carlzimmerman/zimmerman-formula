import LCC22_Prof
/-! The world made of a profile obeys every relation in `Eqs`, so the action allows it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3 LCC13 LCC21
section
variable {w : Law} {mu0 c k : ℝ} {a : Dat} {dS dX dO : ℝ → ℝ} (H : Fit w mu0 c k a dS dX dO)
/-- the slopes of the slopes -/
noncomputable def Dat.dx (a : Dat) (dX : ℝ → ℝ) (r : ℝ) : ℝ := a.lam * a.B r * (-(a.u r) * a.X (a.τ r) + a.lam * a.B r * a.S (a.τ r) * dX (a.τ r))
noncomputable def Dat.du (a : Dat) (dS : ℝ → ℝ) (r : ℝ) : ℝ := a.lam * a.B r * (-(a.u r) * a.s (a.τ r) + a.lam * a.B r * a.S (a.τ r) * ((-(dS (a.τ r)) - a.s (a.τ r)) / a.τ r))
noncomputable def Dat.dF (a : Dat) (w : Law) (dO : ℝ → ℝ) (r : ℝ) : ℝ := a.lam * a.B r ^ 2 * (-2 * a.u r * a.O (a.τ r) + a.lam * a.B r * a.S (a.τ r) * dO (a.τ r)) / gg w
include H
lemma off {r : ℝ} (hT : r ∉ ({a.R, a.R2} : Set ℝ)) : a.τ r ≠ a.t1 ∧ a.τ r ≠ a.t2 := by
  simp only [mem_insert_iff, mem_singleton_iff, not_or] at hT
  exact ⟨fun q => hT.1 (by rw [← H.back r, q]; rfl), fun q => hT.2 (by rw [← H.back r, q]; rfl)⟩
lemma le_R (r : ℝ) : r ≤ a.R ↔ a.τ r ≤ a.t1 := by
  have : a.τ a.R = a.t1 := H.forth _
  rw [← this]; exact H.mono.le_iff_le.symm
lemma lt_R2 (r : ℝ) : r < a.R2 ↔ a.τ r < a.t2 := by
  have : a.τ a.R2 = a.t2 := H.forth _
  rw [← this]; exact H.mono.lt_iff_lt.symm
section
variable {r : ℝ} (hr : 0 < r)
include hr
lemma s_D (hT : r ∉ ({a.R, a.R2} : Set ℝ)) : HasDerivAt a.s ((-(dS (a.τ r)) - a.s (a.τ r)) / a.τ r) (a.τ r) := by
  have t0 := t_pos H hr
  obtain ⟨n1, n2⟩ := off H hT
  have d := ((H.prof.kink _ t0 n1 n2).1.const_sub 1).fun_div (hasDerivAt_id (a.τ r)) t0.ne'
  refine (d.congr_of_eventuallyEq ?_).congr_deriv ?_
  · filter_upwards [Ioi_mem_nhds t0] with v hv
    have hv : 0 < v := hv
    have := H.prof.sS v hv.le
    simp only [id_eq]; rw [this]; have := hv.ne'; field_simp; ring
  · have := H.prof.sS _ t0.le
    simp only [id_eq]; have h0 := t0.ne'; field_simp; rw [this]; ring
lemma kinks (hT : r ∉ ({a.R, a.R2} : Set ℝ)) : HasDerivAt a.x (a.dx dX r) r ∧ HasDerivAt a.u (a.du dS r) r ∧ HasDerivAt (a.F w) (a.dF w dO r) r := by
  have t0 := t_pos H hr
  obtain ⟨n1, n2⟩ := off H hT
  obtain ⟨-, kX, kO⟩ := H.prof.kink _ t0 n1 n2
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
lemma e_one : -2 * a.u r + r * a.u r ^ 2 + 2 * a.x r - 2 * r * a.u r * a.x r + w.c.eps * r * a.z r ^ 2 = 0 := by
  have t0 := t_pos H hr
  have h1 := H.prof.one _ t0; have hS := H.prof.sS _ t0.le; have b := tB H r
  rw [hS] at h1
  refine (mul_eq_zero.1 ?_).resolve_left t0.ne'
  unfold Dat.u Dat.x Dat.z
  linear_combination (a.τ r * (a.lam * a.B r) * (a.s (a.τ r) ^ 2 - 2 * a.s (a.τ r) * a.X (a.τ r) + w.c.eps * a.Z (a.τ r) ^ 2)) * b + (a.lam * a.B r) * h1
lemma e_two (hT : r ∉ ({a.R, a.R2} : Set ℝ)) : a.x r - a.u r + r * (a.dx dX r - a.du dS r) + r * a.x r ^ 2 - 2 * (w.c.a0 * w.thr mu0) * r * a.B r * a.z r - w.c.eps * r * a.z r ^ 2 = 0 := by
  have t0 := t_pos H hr
  obtain ⟨n1, n2⟩ := off H hT
  have h2 := H.prof.two _ t0 n1 n2; have hS := H.prof.sS _ t0.le; have b := tB H r
  rw [← H.lc]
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
  unfold Dat.x Dat.u Dat.z; rw [← hβ, ← ht]
  linear_combination (β * (a.X t ^ 2 - w.c.eps * a.Z t ^ 2 - 2 * c * a.Z t)) * b + β * h2 - (β * (a.X t - a.s t)) * hS
lemma go0 : a.Z (a.τ r) * (a.O (a.τ r) - c - w.c.eps * a.Z (a.τ r)) = 0 := by
  have h := H.prof.go _ (t_pos H hr)
  rcases le_total (a.O (a.τ r) - c) 0 with q | q
  · rw [max_eq_right q] at h
    rw [(mul_eq_zero.1 h).resolve_left w.c.he.ne', zero_mul]
  · rw [max_eq_left q] at h; rw [h]; ring
lemma e_flux : a.z r * (gg w * a.F w r - a.B r * (w.c.a0 * w.thr mu0 * a.B r + w.c.eps * a.z r)) = 0 := by
  have h := go0 H hr; have g0 := (gg_pos w).ne'
  rw [← H.lc]; unfold Dat.F Dat.z
  rw [show gg w * (a.lam * a.B r ^ 2 * a.O (a.τ r) / gg w) = a.lam * a.B r ^ 2 * a.O (a.τ r) by field_simp]
  linear_combination (a.lam ^ 2 * a.B r ^ 3) * h
omit hr in
lemma kF : kk w.c * (a.F w r / a.B r ^ 2) = a.lam * a.O (a.τ r) / w.c.a0 := by
  have g0 := (gg_pos w).ne'; have B0 := (B_pos H r).ne'; have a0 := w.c.ha.ne'
  rw [kk_gg]; unfold Dat.F; field_simp
omit hr in
lemma d0 : w.thr mu0 = a.lam * c / w.c.a0 := by rw [H.lc]; have a0 := w.c.ha.ne'; field_simp
lemma e_push : pu w.c (w.thr mu0) (a.F w r / a.B r ^ 2) = a.z r / a.B r := by
  have h := H.prof.go _ (t_pos H hr); have a0 := w.c.ha; have l := H.l0; have e0 := w.c.he.ne'; have B0 := (B_pos H r).ne'
  unfold pu; rw [kF H, d0 H]
  rw [show a.lam * a.O (a.τ r) / w.c.a0 - a.lam * c / w.c.a0 = a.lam / w.c.a0 * (a.O (a.τ r) - c) by ring]
  have m : max (a.lam / w.c.a0 * (a.O (a.τ r) - c)) 0 = a.lam / w.c.a0 * max (a.O (a.τ r) - c) 0 := by
    rw [mul_max_of_nonneg _ _ (div_pos l a0).le, mul_zero]
  rw [m, ← h]; unfold Dat.z; have := a0.ne'; field_simp
lemma e_low : kk w.c * (a.F w r / a.B r ^ 2) < w.thr mu0 + w.c.eps * (k * w.thr mu0) := by
  have h := H.prof.low _ (t_pos H hr); have a0 := w.c.ha; have l := H.l0
  rw [kF H, d0 H]
  have := mul_lt_mul_of_pos_left h (div_pos l a0)
  calc a.lam * a.O (a.τ r) / w.c.a0 = a.lam / w.c.a0 * a.O (a.τ r) := by ring
    _ < _ := this
    _ = _ := by ring
lemma e_M (hT : r ∉ ({a.R, a.R2} : Set ℝ)) : (a.ball w mu0).M r = a.B r * ((1 - r * a.u r) * a.x r + a.u r + r * a.du dS r) / (gg w * r) := by
  have t0 := t_pos H hr
  obtain ⟨n1, n2⟩ := off H hT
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
  show (if r ≤ a.R then _ else 0) = _
  by_cases q : r ≤ a.R
  · rw [ite_eq_left q]
    rw [(H.prof.inn _ t0 (lt_of_le_of_ne ((le_R H r).1 q) n1)).1]
  · rw [ite_eq_right q]
    rw [(H.prof.vac _ (not_le.1 fun q' => q ((le_R H r).2 q')) n2).1]; ring
lemma e_m (hT : r ∉ ({a.R, a.R2} : Set ℝ)) : (a.ball w mu0).m r = (2 * a.F w r + r * a.dF w dO r) / r := by
  have t0 := t_pos H hr
  obtain ⟨n1, n2⟩ := off H hT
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
  show (if r ≤ a.R then _ else 0) = _
  by_cases q : r ≤ a.R
  · rw [ite_eq_left q]
    rw [(H.prof.inn _ t0 (lt_of_le_of_ne ((le_R H r).1 q) n1)).2]
  · rw [ite_eq_right q]
    rw [(H.prof.vac _ (not_le.1 fun q' => q ((le_R H r).2 q')) n2).2]; ring
lemma e_rest : (a.ball w mu0).M r * a.x r = (a.ball w mu0).m r * a.z r := by
  have t0 := t_pos H hr
  show (if r ≤ a.R then _ else 0) * _ = (if r ≤ a.R then _ else 0) * _
  by_cases q : r ≤ a.R
  · rw [ite_eq_left q, ite_eq_left q]
    have h := H.prof.rest _ t0 ((le_R H r).1 q)
    unfold Dat.x Dat.z
    linear_combination ((a.lam * a.B r) ^ 3 * a.S (a.τ r) / (a.lam * gg w * a.τ r) * (a.lam * a.B r)) * h
  · rw [ite_eq_right q, ite_eq_right q]; ring
end
lemma x_c : Continuous a.x := (continuous_const.mul (B_c H)).mul (H.prof.cX.comp H.cτ)
lemma u_c : Continuous a.u := (continuous_const.mul (B_c H)).mul (H.prof.cs.comp H.cτ)
lemma z_c : Continuous a.z := (continuous_const.mul (B_c H)).mul (H.prof.cZ.comp H.cτ)
lemma F_c : Continuous (a.F w) := ((continuous_const.mul ((B_c H).pow 2)).mul (H.prof.cO.comp H.cτ)).div_const _
lemma B3 (r : ℝ) : a.B r ^ 3 ≠ 0 := pow_ne_zero 3 (B_pos H r).ne'
lemma NB3 (r : ℝ) : a.N r * a.B r ^ 3 ≠ 0 := mul_ne_zero (N_pos H r).ne' (B3 H r)
lemma mass_c {q : ℝ → ℝ} (cq : Continuous q) : Measurable (fun r => if r ≤ a.R then (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) / (a.lam * gg w * a.τ r) else 0) ∧
    ∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r * |if r ≤ a.R then (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) / (a.lam * gg w * a.τ r) else 0| ≤ C := by
  have n1 : Continuous fun r => (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * q (a.τ r)) := ((continuous_const.mul (B_c H)).pow 3).mul ((H.prof.cS.comp H.cτ).mul (cq.comp H.cτ))
  refine ⟨Measurable.ite measurableSet_Iic (n1.measurable.div (continuous_const.mul H.cτ).measurable) measurable_const, fun A => ?_⟩
  have n2 : Continuous fun r => (a.lam * a.B r) ^ 2 * (a.S (a.τ r) * q (a.τ r)) / (a.lam * gg w) := (((continuous_const.mul (B_c H)).pow 2).mul ((H.prof.cS.comp H.cτ).mul (cq.comp H.cτ))).div_const _
  obtain ⟨C, C0, hC⟩ := flat n2 A
  refine ⟨C, fun r hr hA => ?_⟩
  by_cases h : r ≤ a.R
  · rw [ite_eq_left h]
    have b := tB H r; have t0 := t_pos H hr; have g0 := (gg_pos w).ne'; have l := H.l0.ne'; have r0 := hr.ne'; have B0 := (B_pos H r).ne'
    have := hC r hr hA
    refine le_trans (le_of_eq ?_) this
    rw [← abs_of_pos hr, ← abs_mul, abs_of_pos hr]
    congr 1
    generalize a.S (a.τ r) * q (a.τ r) = m0
    rw [← b]; field_simp
  · rw [ite_eq_right h, abs_zero, mul_zero]; exact C0
/-- THE WORLD MADE OF A PROFILE OBEYS EVERY RELATION -/
theorem eqs (hD : 0 < w.thr mu0) : Eqs w (a.ball w mu0) (deriv w.thr mu0) {a.R, a.R2} a.x a.u a.z (a.F w) (a.dx dX) (a.du dS) (a.dF w dO) where
  lam0 := H.lam0
  thr := (H.thr.differentiableAt (by simp)).hasDerivAt
  thr1 := H.thr
  T0 := Set.to_countable _
  cN := N_c H
  cB := B_c H
  cy := y_c H
  cx := x_c H
  cu := u_c H
  cz := z_c H
  cF := F_c H
  cQ := ((continuous_const.mul (swell_c ((B_c H).pow 3))).sub (F_c H)).div ((B_c H).pow 3) (B3 H)
  cZ := (swell_c (((N_c H).mul ((B_c H).pow 3)).mul (y_c H))).div ((N_c H).mul ((B_c H).pow 3)) (NB3 H)
  cX := (swell_c (((N_c H).mul ((B_c H).pow 3)).mul ((((z_c H).div (B_c H) fun r => (B_pos H r).ne').mul continuous_const).div_const _))).div ((N_c H).mul ((B_c H).pow 3)) (NB3 H)
  pos r := ⟨N_pos H r, B_pos H r⟩
  F0 r hr := div_pos (mul_pos (mul_pos H.l0 (pow_pos (B_pos H r) 2)) (H.prof.O0 _ (t_pos H hr))) (gg_pos w)
  P _ := rfl
  dN r hr := N_D H hr
  dB r hr := B_D H hr
  dy r hr := y_D H hr
  kink r hr hT := kinks H hr hT
  one r hr := e_one H hr
  two r hr hT := e_two H hr hT
  flux r hr := e_flux H hr
  push r hr := e_push H hr
  low := ⟨k * w.thr mu0, ⟨mul_pos H.prof.num.2.1 hD, H.kd⟩, fun r hr => e_low H hr⟩
  mM r hr hT := ⟨e_M H hr hT, e_m H hr hT⟩
  rest r hr := e_rest H hr
  meas := ⟨(mass_c H H.prof.cp).1, (mass_c H H.prof.cq).1⟩
  tame A := by
    obtain ⟨C1, h1⟩ := (mass_c (w := w) H H.prof.cp).2 A
    obtain ⟨C2, h2⟩ := (mass_c (w := w) H H.prof.cq).2 A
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
    have e : (fun r => (a.ball w mu0).N r * (a.ball w mu0).B r ^ 3 * (a.ball w mu0).Xi r) = swell (fun r => a.N r * a.B r ^ 3 * (a.z r / a.B r * deriv w.thr mu0 / kk w.c)) := funext fun r => by
      show a.N r * a.B r ^ 3 * (swell (fun r => a.N r * a.B r ^ 3 * (a.z r / a.B r * deriv w.thr mu0 / kk w.c)) r / (a.N r * a.B r ^ 3)) = _
      exact mul_div_cancel₀ _ (NB3 H r)
    have e1 := congrFun e r
    rw [e1, e]; exact swell_D (((N_c H).mul ((B_c H).pow 3)).mul ((((z_c H).div (B_c H) fun r => (B_pos H r).ne').mul continuous_const).div_const _)) hr
theorem ball_steady (hD : 0 < w.thr mu0) (J : Set ℝ) : LCC12.Steady w (a.ball w mu0).stuff J (a.ball w mu0).story.F (a.ball w mu0).story.l := round_steady (eqs H hD) J
end
end LCC22
