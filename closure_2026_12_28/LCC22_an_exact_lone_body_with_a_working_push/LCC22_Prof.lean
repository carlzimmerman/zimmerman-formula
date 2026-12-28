import LCC22_Round
import LCC22_Inv
/-! A ROUND WORLD FROM ITS PROFILE. The profile is written by the size t = lam r B(r): S = dr/dt written without units, X, Z, O for pull, push and flux. If the profile obeys the relations in `Prof`, the world made of it obeys `Eqs`. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3 LCC13 LCC21

/-- WHAT IS ASKED OF A PROFILE. e = eps, c, k: numbers; t1: the size of the matter's edge; t2: of the push's edge -/
structure Prof (e c k t1 t2 : ℝ) (S X s Z O dS dX dO p q : ℝ → ℝ) : Prop where
  num : 0 < c ∧ 0 < k ∧ 0 < t1 ∧ t1 < t2
  cS : Continuous S
  cX : Continuous X
  cs : Continuous s
  cZ : Continuous Z
  cO : Continuous O
  cp : Continuous p
  cq : Continuous q
  S0 : ∀ t, 0 ≤ t → 0 < S t
  sS : ∀ t, 0 ≤ t → S t = 1 - t * s t
  s0 : ∀ t, 0 ≤ t → 0 ≤ s t
  O0 : ∀ t, 0 < t → 0 < O t
  kink : ∀ t, 0 < t → t ≠ t1 → t ≠ t2 → HasDerivAt S (dS t) t ∧ HasDerivAt X (dX t) t ∧ HasDerivAt O (dO t) t
  one : ∀ t, 0 < t → S t ^ 2 + 2 * S t * t * X t + e * t ^ 2 * Z t ^ 2 = 1
  two : ∀ t, 0 < t → t ≠ t1 → t ≠ t2 → S t * (X t + dS t + t * dX t) + t * X t ^ 2 - 2 * c * t * Z t - e * t * Z t ^ 2 = 0
  go : ∀ t, 0 < t → e * Z t = max (O t - c) 0
  low : ∀ t, 0 < t → O t < c * (1 + e * k)
  inn : ∀ t, 0 < t → t < t1 → X t - dS t = p t ∧ 2 * O t + t * dO t = q t
  vac : ∀ t, t1 < t → t ≠ t2 → X t - dS t = 0 ∧ 2 * O t + t * dO t = 0
  rest : ∀ t, 0 < t → t ≤ t1 → p t * X t = q t * Z t

/-- a profile with its size-to-distance function -/
structure Dat where
  (S X s Z O p q τ : ℝ → ℝ)
  (t1 t2 lam C : ℝ)
namespace Dat
variable (a : Dat)
noncomputable def j (v : ℝ) : ℝ := a.s (max v 0) / a.S (max v 0)
noncomputable def n (t : ℝ) : ℝ := a.S a.t2 * Real.exp (∫ v in a.t2..(max t 0), a.X (max v 0) / a.S (max v 0))
noncomputable def Y (t : ℝ) : ℝ := ∫ v in (max t 0)..a.t2, a.n v * a.Z (max v 0) / a.S (max v 0)
/-- the edge of the matter, the edge of the push -/
noncomputable def R : ℝ := rho a.j a.C a.t1
noncomputable def R2 : ℝ := rho a.j a.C a.t2
noncomputable def N (r : ℝ) : ℝ := a.n (a.τ r)
noncomputable def B (r : ℝ) : ℝ := Real.exp (-(Jt a.j (a.τ r))) / (a.lam * a.C)
noncomputable def y (r : ℝ) : ℝ := a.Y (a.τ r) / a.N r
noncomputable def x (r : ℝ) : ℝ := a.lam * a.B r * a.X (a.τ r)
noncomputable def u (r : ℝ) : ℝ := a.lam * a.B r * a.s (a.τ r)
noncomputable def z (r : ℝ) : ℝ := a.lam * a.B r * a.Z (a.τ r)
noncomputable def F (w : Law) (r : ℝ) : ℝ := a.lam * a.B r ^ 2 * a.O (a.τ r) / gg w
/-- THE BALL and the world around it -/
noncomputable def ball (w : Law) (mu0 : ℝ) : Body where
  N := a.N
  B := a.B
  y := a.y
  P r := -(a.F w r / a.B r ^ 3)
  Q r := (mu0 * swell (fun r => a.B r ^ 3) r - a.F w r) / a.B r ^ 3
  Z r := swell (fun r => a.N r * a.B r ^ 3 * a.y r) r / (a.N r * a.B r ^ 3)
  Xi r := swell (fun r => a.N r * a.B r ^ 3 * (a.z r / a.B r * deriv w.thr mu0 / kk w.c)) r / (a.N r * a.B r ^ 3)
  M r := if r ≤ a.R then (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * a.p (a.τ r)) / (a.lam * gg w * a.τ r) else 0
  m r := if r ≤ a.R then (a.lam * a.B r) ^ 3 * (a.S (a.τ r) * a.q (a.τ r)) / (a.lam * gg w * a.τ r) else 0
  mu := mu0
end Dat
/-- the profile, its numbers and its size-to-distance function belong together -/
structure Fit (w : Law) (mu0 c k : ℝ) (a : Dat) (dS dX dO : ℝ → ℝ) : Prop where
  prof : Prof w.c.eps c k a.t1 a.t2 a.S a.X a.s a.Z a.O dS dX dO a.p a.q
  lam0 : w.Lam = 0
  thr : ContDiffAt ℝ 1 w.thr mu0
  l0 : 0 < a.lam
  C0 : 0 < a.C
  lc : a.lam * c = w.c.a0 * w.thr mu0
  kd : k * w.thr mu0 < w.thr mu0 * (1 + k * w.thr mu0)
  cτ : Continuous a.τ
  mono : StrictMono a.τ
  back : ∀ r, rho a.j a.C (a.τ r) = r
  forth : ∀ t, a.τ (rho a.j a.C t) = t
  pos : ∀ r, 0 < a.τ r ↔ 0 < r
  D : ∀ r, 0 < r → HasDerivAt a.τ (a.τ r * a.S (a.τ r) / r) r

section
variable {w : Law} {mu0 c k : ℝ} {a : Dat} {dS dX dO : ℝ → ℝ} (H : Fit w mu0 c k a dS dX dO)
include H
lemma j_c : Continuous a.j := by
  have h := H.prof
  have cs := h.cs; have cS := h.cS
  have n0 : ∀ v : ℝ, a.S (max v 0) ≠ 0 := fun v => (h.S0 _ (le_max_right v 0)).ne'
  unfold Dat.j; fun_prop (disch := assumption)
lemma j_nn (v : ℝ) : 0 ≤ a.j v := div_nonneg (H.prof.s0 _ (le_max_right v 0)) (H.prof.S0 _ (le_max_right v 0)).le
lemma h_c : Continuous fun v => a.X (max v 0) / a.S (max v 0) := by
  have h := H.prof
  have cX := h.cX; have cS := h.cS
  have n0 : ∀ v : ℝ, a.S (max v 0) ≠ 0 := fun v => (h.S0 _ (le_max_right v 0)).ne'
  fun_prop (disch := assumption)
lemma n_pos (t : ℝ) : 0 < a.n t := mul_pos (H.prof.S0 _ (H.prof.num.2.2.1.trans H.prof.num.2.2.2).le) (Real.exp_pos _)
lemma n_c : Continuous a.n := by
  have p : Continuous fun u : ℝ => ∫ v in a.t2..u, a.X (max v 0) / a.S (max v 0) := intervalIntegral.continuous_primitive (fun _ _ => (h_c H).intervalIntegrable _ _) _
  exact continuous_const.mul (Real.continuous_exp.comp (p.comp (continuous_id.max continuous_const)))
lemma n_D {t : ℝ} (ht : 0 < t) : HasDerivAt a.n (a.n t * (a.X t / a.S t)) t := by
  have d : HasDerivAt (fun u => ∫ v in a.t2..(max u 0), a.X (max v 0) / a.S (max v 0)) (a.X t / a.S t) t := by
    have := ((h_c H).integral_hasStrictDerivAt a.t2 t).hasDerivAt
    rw [max_eq_left ht.le] at this
    refine this.congr_of_eventuallyEq ?_
    filter_upwards [Ioi_mem_nhds ht] with v hv; rw [max_eq_left (le_of_lt hv)]
  exact (d.exp.const_mul (a.S a.t2)).congr_deriv (by unfold Dat.n; ring)
lemma q_c : Continuous fun v => a.n v * a.Z (max v 0) / a.S (max v 0) := by
  have h := H.prof
  have cn := n_c H; have cZ := h.cZ; have cS := h.cS
  have n0 : ∀ v : ℝ, a.S (max v 0) ≠ 0 := fun v => (h.S0 _ (le_max_right v 0)).ne'
  fun_prop (disch := assumption)
lemma Y_c : Continuous a.Y := by
  have p : Continuous fun u : ℝ => ∫ v in a.t2..u, a.n v * a.Z (max v 0) / a.S (max v 0) := intervalIntegral.continuous_primitive (fun _ _ => (q_c H).intervalIntegrable _ _) _
  have e : a.Y = fun t => -∫ v in a.t2..(max t 0), a.n v * a.Z (max v 0) / a.S (max v 0) := funext fun t => intervalIntegral.integral_symm _ _
  rw [e]; exact (p.comp (continuous_id.max continuous_const)).neg
lemma Y_D {t : ℝ} (ht : 0 < t) : HasDerivAt a.Y (-(a.n t * a.Z t / a.S t)) t := by
  have e : a.Y = fun t => -∫ v in a.t2..(max t 0), a.n v * a.Z (max v 0) / a.S (max v 0) := funext fun t => intervalIntegral.integral_symm _ _
  have d : HasDerivAt (fun u => ∫ v in a.t2..(max u 0), a.n v * a.Z (max v 0) / a.S (max v 0)) (a.n t * a.Z t / a.S t) t := by
    have := ((q_c H).integral_hasStrictDerivAt a.t2 t).hasDerivAt
    rw [max_eq_left ht.le] at this
    refine this.congr_of_eventuallyEq ?_
    filter_upwards [Ioi_mem_nhds ht] with v hv; rw [max_eq_left (le_of_lt hv)]
  rw [e]; exact d.fun_neg
lemma lC : 0 < a.lam * a.C := mul_pos H.l0 H.C0
lemma B_pos (r : ℝ) : 0 < a.B r := div_pos (Real.exp_pos _) (lC H)
lemma N_pos (r : ℝ) : 0 < a.N r := n_pos H _
/-- the size at distance r is lam r B(r) -/
lemma tB (r : ℝ) : r * (a.lam * a.B r) = a.τ r := by
  have e := H.back r
  have l := H.l0.ne'; have C := H.C0.ne'
  unfold rho at e
  unfold Dat.B
  rw [Real.exp_neg]
  have x0 := (Real.exp_pos (Jt a.j (a.τ r))).ne'
  field_simp
  linear_combination -e
lemma B_c : Continuous a.B := ((Real.continuous_exp.comp ((Jt_c (j_c H)).comp H.cτ).neg).div_const _)
lemma N_c : Continuous a.N := (n_c H).comp H.cτ
lemma y_c : Continuous a.y := ((Y_c H).comp H.cτ).div (N_c H) fun r => (N_pos H r).ne'
section
variable {r : ℝ} (hr : 0 < r)
include hr
lemma t_pos : 0 < a.τ r := (H.pos r).2 hr
lemma step : a.τ r * a.S (a.τ r) / r = a.lam * a.B r * a.S (a.τ r) := by rw [← tB H r]; have := hr.ne'; field_simp
lemma N_D : HasDerivAt a.N (a.N r * a.x r) r := by
  have t0 := t_pos H hr
  have a1 := HasDerivAt.comp (h₂ := a.n) r (n_D H t0) (H.D r hr)
  refine HasDerivAt.congr_deriv (f := a.N) a1 ?_
  have S0 := (H.prof.S0 _ t0.le).ne'
  rw [step H hr]; unfold Dat.N Dat.x; field_simp
lemma B_D : HasDerivAt a.B (-(a.B r * a.u r)) r := by
  have t0 := t_pos H hr
  have a1 := (HasDerivAt.comp (h₂ := Jt a.j) r (Jt_D (j_c H) t0) (H.D r hr)).fun_neg.exp.div_const (a.lam * a.C)
  refine HasDerivAt.congr_deriv (f := a.B) a1 ?_
  have S0 := (H.prof.S0 _ t0.le).ne'
  have l := H.l0.ne'; have C := H.C0.ne'
  have j1 : a.j (a.τ r) = a.s (a.τ r) / a.S (a.τ r) := by unfold Dat.j; rw [max_eq_left t0.le]
  rw [step H hr, j1]
  show Real.exp (-(Jt a.j (a.τ r))) * _ / _ = _
  rw [show Real.exp (-(Jt a.j (a.τ r))) = a.B r * (a.lam * a.C) by unfold Dat.B; field_simp]
  unfold Dat.u; field_simp
lemma NY_D : HasDerivAt (fun r => a.Y (a.τ r)) (-(a.N r * a.z r)) r := by
  have t0 := t_pos H hr
  have a1 := HasDerivAt.comp (h₂ := a.Y) r (Y_D H t0) (H.D r hr)
  refine HasDerivAt.congr_deriv (f := fun r => a.Y (a.τ r)) a1 ?_
  have S0 := (H.prof.S0 _ t0.le).ne'
  rw [step H hr]; unfold Dat.N Dat.z; field_simp
lemma y_D : HasDerivAt a.y (-(a.z r) - a.y r * a.x r) r := by
  have N0 := (N_pos H r).ne'
  refine HasDerivAt.congr_deriv (f := a.y) ((NY_D H hr).fun_div (N_D H hr) N0) ?_
  unfold Dat.y; field_simp
end
end
end LCC22
