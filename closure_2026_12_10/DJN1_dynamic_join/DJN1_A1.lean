import DJN1
import Mathlib.Analysis.Calculus.Deriv.Inv

/-!
# DJN1 addendum A1 — the join's equation of motion, energy law, supply bound and a clock-time stiffness

Lane DJN1, criteria `FROZEN_CRITERIA_A1.md` (committed alone by the lead). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled.
The cold component is cold dark energy.

Object: the record's 1+1 weak-field Lagrangian (JSS1 MEMBERS.md line 27; its reduction from the covariant action is
CITED, not proved) with the stiffness written as a function of the clock's phase and the criteria's convention
K = 4 pi G folded into one symbol:
  L = -rho S - K rho^2 / (2 m(theta)) + P d_x S - W(P) - Phi_x^2 / (2 K) - rho_b Phi,  S = theta_t + theta_x^2/2 + Phi.
DJN1's jets, fields and Euler-Lagrange expressions (`DJN1.ELrho`, `ELP`, `ELPhi`, `ELth`; the theta expression
includes the slot derivative in theta itself) are reused unchanged; only the Lagrangian is new. `Lm_const_eq` shows
that at m = mu^2 constant and K = 4 pi G it IS DJN1's `Lrec`, so the addendum extends DJN1.

Standing hypotheses where the Lagrangian is differentiated: `hm : ∀ r, m r ≠ 0` (the stiffness nowhere zero),
`hm1 : ∀ r, HasDerivAt m (m1 r) r`, `hW : ∀ p, HasDerivAt W (W1 p) p`; fields `DJN1.SmF f` (rho, P, Phi, theta
smooth); rho_b smooth (`Sm f.rhob`) only in T3.
-/

open Filter Topology Set
open scoped ContDiff

namespace DJN1A1

open DJN1
open FPC1A6 (dt dx Sm hT hX Sm_dt Sm_dx mixed_symm)

noncomputable section

/-! ## 0. The Lagrangian with a clock-time stiffness m(theta) -/

/-- the record's Lagrangian with K rho^2/(2 m(theta)) and Phi_x^2/(2K) -/
def Lm (K : ℝ) (m W : ℝ → ℝ) (Q : Pt) : ℝ :=
  -(Q .rho) * (Q .tht + Q .thx ^ 2 / 2 + Q .Phi) - K * Q .rho ^ 2 / (2 * m (Q .th))
    + Q .P * (Q .thxt + Q .thx * Q .thxx + Q .Phix) - W (Q .P) - Q .Phix ^ 2 / (2 * K) - Q .rhob * Q .Phi

/-- **Bridge**: at constant m = mu^2 and K = 4 pi G the Lagrangian is DJN1's `Lrec` -/
theorem Lm_const_eq (K mu G : ℝ) (W : ℝ → ℝ) (hK : K = 4 * Real.pi * G) :
    Lm K (fun _ => mu ^ 2) W = Lrec K mu G W := by
  funext Q; simp only [Lm, Lrec, hK]; ring

/-- **Bridge**: hence the four EL expressions coincide with DJN1's (whose forms are `DJN1.EL_rho` etc.) -/
theorem bridge_EL (K mu G : ℝ) (W : ℝ → ℝ) (hK : K = 4 * Real.pi * G) (f : Fld) (t x : ℝ) :
    ELrho (Lm K (fun _ => mu ^ 2) W) f t x = ELrho (Lrec K mu G W) f t x ∧
    ELP (Lm K (fun _ => mu ^ 2) W) f t x = ELP (Lrec K mu G W) f t x ∧
    ELPhi (Lm K (fun _ => mu ^ 2) W) f t x = ELPhi (Lrec K mu G W) f t x ∧
    ELth (Lm K (fun _ => mu ^ 2) W) f t x = ELth (Lrec K mu G W) f t x := by
  rw [Lm_const_eq K mu G W hK]; exact ⟨rfl, rfl, rfl, rfl⟩

/-- its differential at Q in direction v -/
def dLm (K : ℝ) (m m1 W1 : ℝ → ℝ) (Q v : Pt) : ℝ :=
  (-(v .rho) * Sj Q + -(Q .rho) * (v .tht + Q .thx * v .thx + v .Phi))
    - (K * Q .rho * v .rho / m (Q .th) - K * Q .rho ^ 2 * m1 (Q .th) * v .th / (2 * m (Q .th) ^ 2))
    + (v .P * Sxj Q + Q .P * (v .thxt + (v .thx * Q .thxx + Q .thx * v .thxx) + v .Phix))
    - W1 (Q .P) * v .P - Q .Phix * v .Phix / K - (v .rhob * Q .Phi + Q .rhob * v .Phi)

/-- the cold term's derivative along a curve (quotient rule) -/
theorem cold_hasDerivAt {m m1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r) (K : ℝ)
    {r th : ℝ → ℝ} {r' th' s0 : ℝ} (hr : HasDerivAt r r' s0) (hth : HasDerivAt th th' s0) :
    HasDerivAt (fun s => K * r s ^ 2 / (2 * m (th s)))
      (K * r s0 * r' / m (th s0) - K * r s0 ^ 2 * m1 (th s0) * th' / (2 * m (th s0) ^ 2)) s0 := by
  have hmd : HasDerivAt (fun s => 2 * m (th s)) (2 * (m1 (th s0) * th')) s0 :=
    ((hm1 (th s0)).comp s0 hth).const_mul 2
  have hc : HasDerivAt (fun s => K * r s ^ 2) (K * (2 * r s0 * r')) s0 := by
    have := (hr.pow 2).const_mul K
    exact this.congr_deriv (by push_cast; ring)
  have h := HasDerivAt.div hc hmd (mul_ne_zero two_ne_zero (hm (th s0)))
  refine h.congr_deriv ?_
  have := hm (th s0)
  field_simp

section partials

variable {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p)
include hm hm1 hW

theorem hasDerivAt_Lm (K : ℝ) (γ : ℝ → Pt) (v : Pt) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => Lm K m W (γ s)) (dLm K m m1 W1 (γ s0) v) s0 := by
  have h1 := (hγ .rho).neg.mul (((hγ .tht).add (((hγ .thx).pow 2).div_const 2)).add (hγ .Phi))
  have h2 := cold_hasDerivAt hm hm1 K (hγ .rho) (hγ .th)
  have h3 := (hγ .P).mul (((hγ .thxt).add ((hγ .thx).mul (hγ .thxx))).add (hγ .Phix))
  have h4 := (hW (γ s0 .P)).comp s0 (hγ .P)
  have h5 := ((hγ .Phix).pow 2).div_const (2 * K)
  have h6 := (hγ .rhob).mul (hγ .Phi)
  have hL := ((((h1.sub h2).add h3).sub h4).sub h5).sub h6
  refine hL.congr_deriv ?_
  simp only [dLm, Sj, Sxj, Pi.add_apply, Pi.mul_apply, Pi.neg_apply, Pi.pow_apply]; push_cast; ring

theorem pdm_eq (K : ℝ) (k : Slot) (Q : Pt) : pd (Lm K m W) k Q = dLm K m m1 W1 Q (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_Lm hm hm1 hW K (fun s => Function.update Q k s) (Pi.single k (1 : ℝ)) (Q k)
    (hasDerivAt_update Q k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

theorem pdm_rho (K : ℝ) (Q : Pt) : pd (Lm K m W) .rho Q = -Sj Q - K * Q .rho / m (Q .th) := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_P (K : ℝ) (Q : Pt) : pd (Lm K m W) .P Q = Sxj Q - W1 (Q .P) := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_Px (K : ℝ) (Q : Pt) : pd (Lm K m W) .Px Q = 0 := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_Phi (K : ℝ) (Q : Pt) : pd (Lm K m W) .Phi Q = -(Q .rho) - Q .rhob := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_Phix (K : ℝ) (Q : Pt) : pd (Lm K m W) .Phix Q = Q .P - Q .Phix / K := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_th (K : ℝ) (Q : Pt) :
    pd (Lm K m W) .th Q = K * Q .rho ^ 2 * m1 (Q .th) / (2 * m (Q .th) ^ 2) := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_tht (K : ℝ) (Q : Pt) : pd (Lm K m W) .tht Q = -(Q .rho) := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_thx (K : ℝ) (Q : Pt) : pd (Lm K m W) .thx Q = -(Q .rho) * Q .thx + Q .P * Q .thxx := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_thxt (K : ℝ) (Q : Pt) : pd (Lm K m W) .thxt Q = Q .P := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]
theorem pdm_thxx (K : ℝ) (Q : Pt) : pd (Lm K m W) .thxx Q = Q .P * Q .thx := by
  rw [pdm_eq hm hm1 hW]; simp [dLm]

/-! ## 1. The four Euler-Lagrange expressions -/

/-- EL_rho = -S - K rho / m(theta) -/
theorem EL_rho_m (K : ℝ) (f : Fld) (t x : ℝ) :
    ELrho (Lm K m W) f t x = -S f t x - K * f.rho t x / m (f.theta t x) :=
  pdm_rho hm hm1 hW K _

/-- EL_P = S_x - W'(P) -/
theorem EL_P_m (K : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELP (Lm K m W) f t x = dx (S f) t x - W1 (f.P t x) := by
  have e0 : Pf (Lm K m W) .Px f = fun _ _ => 0 := by funext t x; exact pdm_Px hm hm1 hW K _
  have e1' : Pf (Lm K m W) .P f t x = Sxj (jet f t x) - W1 (f.P t x) := pdm_P hm hm1 hW K _
  simp only [ELP, e0, e1', dx_const0, dx_S h]
  simp only [Sxj, jet]; ring

/-- EL_Phi = Phi_xx / K - (rho_b + N) -/
theorem EL_Phi_m (K : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELPhi (Lm K m W) f t x = dx (dx f.Phi) t x / K - (f.rhob t x + N f t x) := by
  have e0 : Pf (Lm K m W) .Phix f = fun t x => f.P t x - dx f.Phi t x / K := by
    funext t x; exact pdm_Phix hm hm1 hW K _
  have e1' : Pf (Lm K m W) .Phi f t x = -(f.rho t x) - f.rhob t x := pdm_Phi hm hm1 hW K _
  have d : dx (fun t x => f.P t x - dx f.Phi t x / K) t x = dx f.P t x - dx (dx f.Phi) t x / K :=
    ((hX h.P t x).sub ((hX (Sm_dx h.Phi) t x).div_const K)).deriv
  simp only [ELPhi, e0, e1', d, N]; ring

/-- **T1 (source)**: EL_theta = N_t + (N v)_x + K rho^2 m'(theta) / (2 m(theta)^2) -/
theorem EL_theta_m (K : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELth (Lm K m W) f t x = dt (N f) t x + dx (Jf f) t x
      + K * f.rho t x ^ 2 * m1 (f.theta t x) / (2 * m (f.theta t x) ^ 2) := by
  have sx := Sm_dx h.theta
  have sxx := Sm_dx sx
  have sPx := Sm_dx h.P
  have e1' : Pf (Lm K m W) .th f t x = K * f.rho t x ^ 2 * m1 (f.theta t x) / (2 * m (f.theta t x) ^ 2) :=
    pdm_th hm hm1 hW K _
  have e2 : Pf (Lm K m W) .tht f = fun t x => -(f.rho t x) := by funext t x; exact pdm_tht hm hm1 hW K _
  have e3 : Pf (Lm K m W) .thx f = fun t x => -(f.rho t x) * dx f.theta t x + f.P t x * dx (dx f.theta) t x := by
    funext t x; exact pdm_thx hm hm1 hW K _
  have e4 : Pf (Lm K m W) .thxt f = fun t x => f.P t x := by funext t x; exact pdm_thxt hm hm1 hW K _
  have e5 : Pf (Lm K m W) .thxx f = fun t x => f.P t x * dx f.theta t x := by
    funext t x; exact pdm_thxx hm hm1 hW K _
  have d2 : dt (fun t x => -(f.rho t x)) t x = -dt f.rho t x := (hT h.rho t x).neg.deriv
  have d3 : dx (fun t x => -(f.rho t x) * dx f.theta t x + f.P t x * dx (dx f.theta) t x) t x
      = (-(dx f.rho t x) * dx f.theta t x + -(f.rho t x) * dx (dx f.theta) t x)
        + (dx f.P t x * dx (dx f.theta) t x + f.P t x * dx (dx (dx f.theta)) t x) :=
    ((((hX h.rho t x).neg).mul (hX sx t x)).add ((hX h.P t x).mul (hX sxx t x))).deriv
  have d4 : dx (fun t x => f.P t x) = dx f.P := rfl
  have d5a : dx (fun t x => f.P t x * dx f.theta t x)
      = fun t x => dx f.P t x * dx f.theta t x + f.P t x * dx (dx f.theta) t x := by
    funext t x; exact ((hX h.P t x).mul (hX sx t x)).deriv
  have d5b : dx (fun t x => dx f.P t x * dx f.theta t x + f.P t x * dx (dx f.theta) t x) t x
      = (dx (dx f.P) t x * dx f.theta t x + dx f.P t x * dx (dx f.theta) t x)
        + (dx f.P t x * dx (dx f.theta) t x + f.P t x * dx (dx (dx f.theta)) t x) :=
    (((hX sPx t x).mul (hX sx t x)).add ((hX h.P t x).mul (hX sxx t x))).deriv
  have r1 : dt (N f) t x = dt f.rho t x + dt (dx f.P) t x :=
    ((hT h.rho t x).add (hT sPx t x)).deriv
  have r2 : dx (Jf f) t x
      = dx (dx f.theta) t x * (f.rho t x + dx f.P t x) + dx f.theta t x * (dx f.rho t x + dx (dx f.P) t x) :=
    ((hX sx t x).mul ((hX h.rho t x).add (hX sPx t x))).deriv
  simp only [ELth, e2, e3, e4, e5, d5a, d4]
  rw [e1', d2, d3, d5b, r1, r2]
  ring

end partials

section T12

variable {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p)
include hm hm1 hW

/-! ## 2. T1: the clock-time stiffness, lock and source -/

/-- **T1 (lock)**: on shell of EL_rho at an event, rho = -(m(theta)/K) S -/
theorem lock_m (K : ℝ) (hK : K ≠ 0) (f : Fld) (t x : ℝ) (hsh : ELrho (Lm K m W) f t x = 0) :
    f.rho t x = -(m (f.theta t x) / K) * S f t x := by
  rw [EL_rho_m hm hm1 hW] at hsh
  have := hm (f.theta t x)
  field_simp at hsh ⊢
  linarith

/-- **T1 (source)**: on shell of EL_rho and EL_theta at an event, N_t + (N v)_x = -m'(theta) S^2 / (2K) -/
theorem charge_source (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hr : ELrho (Lm K m W) f t x = 0) (hth : ELth (Lm K m W) f t x = 0) :
    dt (N f) t x + dx (Jf f) t x = -(m1 (f.theta t x) * S f t x ^ 2 / (2 * K)) := by
  rw [EL_theta_m hm hm1 hW K h] at hth
  have hl := lock_m hm hm1 hW K hK f t x hr
  have hS : dt (N f) t x + dx (Jf f) t x
      = -(K * f.rho t x ^ 2 * m1 (f.theta t x) / (2 * m (f.theta t x) ^ 2)) := by linarith
  rw [hS, hl]
  have := hm (f.theta t x)
  field_simp

/-- **T1 (conservation)**: the clock charge is conserved at the event iff m'(theta) = 0 or S = 0 there -/
theorem charge_conserved_iff (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hr : ELrho (Lm K m W) f t x = 0) (hth : ELth (Lm K m W) f t x = 0) :
    dt (N f) t x + dx (Jf f) t x = 0 ↔ m1 (f.theta t x) = 0 ∨ S f t x = 0 := by
  rw [charge_source hm hm1 hW K hK h t x hr hth]
  constructor
  · intro h0
    have h1 : m1 (f.theta t x) * S f t x ^ 2 = 0 := by
      have h2 : m1 (f.theta t x) * S f t x ^ 2 / (2 * K) = 0 := by linarith
      rcases div_eq_zero_iff.1 h2 with h3 | h3
      · exact h3
      · exact absurd h3 (mul_ne_zero two_ne_zero hK)
    rcases mul_eq_zero.1 h1 with h3 | h3
    · exact Or.inl h3
    · exact Or.inr (pow_eq_zero_iff two_ne_zero |>.1 h3)
  · rintro (h0 | h0) <;> simp [h0]

/-! ## 3. T2: a clock-time stiffness is a time-only switch on a held zone -/

/-- **T2 (general gradient)**: where EL_rho holds near the event along x,
    rho_x = -(m(theta)/K) S_x - (m'(theta) v / K) S -/
theorem lock_grad_m (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hsh : ∀ᶠ y in 𝓝 x, ELrho (Lm K m W) f t y = 0) :
    dx f.rho t x = -(m (f.theta t x) / K) * dx (S f) t x - (m1 (f.theta t x) * vel f t x / K) * S f t x := by
  have hev : (fun y => f.rho t y) =ᶠ[𝓝 x] (fun y => -(m (f.theta t y) / K) * S f t y) :=
    hsh.mono fun y hy => lock_m hm hm1 hW K hK f t y hy
  have d : HasDerivAt (fun y => -(m (f.theta t y) / K) * S f t y)
      (-(m1 (f.theta t x) * dx f.theta t x / K) * S f t x + -(m (f.theta t x) / K) * dx (S f) t x) x :=
    ((((hm1 (f.theta t x)).comp x (hX h.theta t x)).div_const K).neg.mul (hX (Sm_S h) t x))
  show deriv (fun y => f.rho t y) x = _
  rw [hev.deriv_eq, d.deriv]
  simp only [vel]; ring

omit hm hm1 hW in
/-- **T2 (held box: theta has no x-dependence)**: v = 0 on an open box gives theta(s, y1) = theta(s, y2) across it,
    so m(theta) takes one value across the box at each time -/
theorem held_theta_const {f : Fld} (h : SmF f) (t1 t2 x1 x2 : ℝ)
    (hv : ∀ p ∈ Ioo t1 t2 ×ˢ Ioo x1 x2, vel f p.1 p.2 = 0) :
    ∀ s ∈ Ioo t1 t2, ∀ y1 ∈ Ioo x1 x2, ∀ y2 ∈ Ioo x1 x2,
      f.theta s y1 = f.theta s y2 ∧ m (f.theta s y1) = m (f.theta s y2) := by
  intro s hs y1 hy1 y2 hy2
  have e : f.theta s y1 = f.theta s y2 :=
    isOpen_Ioo.is_const_of_deriv_eq_zero (f := fun y => f.theta s y) isPreconnected_Ioo
      (fun y _ => (hX h.theta s y).differentiableAt.differentiableWithinAt)
      (fun y hy => by show dx f.theta s y = 0; exact hv (s, y) ⟨hs, hy⟩) hy1 hy2
  exact ⟨e, by rw [e]⟩

/-- **T2 (held box lock)**: on a held open box with EL_rho on shell, rho_x = -(m(theta)/K) Phi_x -/
theorem held_lock_m (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (hv : ∀ p ∈ U, vel f p.1 p.2 = 0) (hr : ∀ p ∈ U, ELrho (Lm K m W) f p.1 p.2 = 0) :
    ∀ p ∈ U, dx f.rho p.1 p.2 = -(m (f.theta p.1 p.2) / K) * dx f.Phi p.1 p.2 := by
  intro p hpU
  rw [lock_grad_m hm hm1 hW K hK h p.1 p.2 ((ev_slice_x hU hpU).mono fun y hy => hr (p.1, y) hy)]
  have hv0 : vel f p.1 p.2 = 0 := hv p hpU
  have hvt : dt (vel f) p.1 p.2 = 0 := dt_zero_on hU hv hpU
  have hmix : dx (dt f.theta) p.1 p.2 = 0 := by
    rw [← mixed_symm h.theta p.1 p.2]; exact hvt
  have hSx : dx (S f) p.1 p.2 = dx f.Phi p.1 p.2 := by
    rw [dx_S h, hmix]; simp only [vel] at hv0; rw [hv0]; ring
  rw [hSx, hv0]; ring

end T12

/-! ## 4. T3: the energy law (no outlet) -/

/-- H = N v^2/2 + N Phi + K rho^2/(2 m(theta)) + W(P) + Phi_x^2/(2K) + rho_b Phi -/
def Hd (K : ℝ) (m W : ℝ → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  N f t x * vel f t x ^ 2 / 2 + N f t x * f.Phi t x + K * f.rho t x ^ 2 / (2 * m (f.theta t x))
    + W (f.P t x) + dx f.Phi t x ^ 2 / (2 * K) + f.rhob t x * f.Phi t x

/-- F = -N v theta_t - S P_t - Phi_x Phi_t / K -/
def Fd (K : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  -(N f t x * vel f t x * dt f.theta t x) - S f t x * dt f.P t x - dx f.Phi t x * dt f.Phi t x / K

section T3

variable {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p)
include hm hm1 hW

/-- **T3 (identity)**: for all smooth fields (rho_b smooth too),
    H_t + F_x = Phi d_t rho_b - (EL_theta theta_t + EL_rho rho_t + EL_P P_t + EL_Phi Phi_t) -/
theorem energy_identity (K : ℝ) {f : Fld} (h : SmF f) (hb : Sm f.rhob) (t x : ℝ) :
    dt (Hd K m W f) t x + dx (Fd K f) t x
      = f.Phi t x * dt f.rhob t x
        - (ELth (Lm K m W) f t x * dt f.theta t x + ELrho (Lm K m W) f t x * dt f.rho t x
          + ELP (Lm K m W) f t x * dt f.P t x + ELPhi (Lm K m W) f t x * dt f.Phi t x) := by
  rw [EL_theta_m hm hm1 hW K h, EL_rho_m hm hm1 hW, EL_P_m hm hm1 hW K h, EL_Phi_m hm hm1 hW K h]
  have sPx := Sm_dx h.P
  -- d_t H
  have hN := hT (Sm_N h) t x
  have hv := hT (Sm_dx h.theta) t x
  have hPhi := hT h.Phi t x
  have hc := cold_hasDerivAt hm hm1 K (hT h.rho t x) (hT h.theta t x)
  have hWt := (hW (f.P t x)).comp t (hT h.P t x)
  have hPx := hT (Sm_dx h.Phi) t x
  have hrb := hT hb t x
  have hH := ((((((hN.mul (hv.pow 2)).div_const 2).add (hN.mul hPhi)).add hc).add hWt).add
    ((hPx.pow 2).div_const (2 * K))).add (hrb.mul hPhi)
  have eH : dt (Hd K m W f) t x = _ := hH.deriv
  -- d_x F
  have gN := hX (Sm_N h) t x
  have gv := hX (Sm_dx h.theta) t x
  have gth := hX (Sm_dt h.theta) t x
  have gS := hX (Sm_S h) t x
  have gPt := hX (Sm_dt h.P) t x
  have gPx := hX (Sm_dx h.Phi) t x
  have gPht := hX (Sm_dt h.Phi) t x
  have hF := (((gN.mul gv).mul gth).neg.sub (gS.mul gPt)).sub ((gPx.mul gPht).div_const K)
  have eF : dx (Fd K f) t x = _ := hF.deriv
  have r1 : dt (N f) t x = dt f.rho t x + dt (dx f.P) t x := ((hT h.rho t x).add (hT sPx t x)).deriv
  have r1x : dx (N f) t x = dx f.rho t x + dx (dx f.P) t x := ((hX h.rho t x).add (hX sPx t x)).deriv
  have r2 : dx (Jf f) t x
      = dx (dx f.theta) t x * (f.rho t x + dx f.P t x) + dx f.theta t x * (dx f.rho t x + dx (dx f.P) t x) :=
    ((hX (Sm_dx h.theta) t x).mul ((hX h.rho t x).add (hX sPx t x))).deriv
  have m1' := mixed_symm h.theta t x
  have m2' := mixed_symm h.P t x
  have m3' := mixed_symm h.Phi t x
  rw [eH, eF, r1, r1x, r2, dx_S h, m1', m2', m3']
  simp only [N, S, Pi.mul_apply, Pi.pow_apply]
  push_cast
  ring

/-- **T3 (on shell)**: H_t + F_x = Phi d_t rho_b; the only source of energy is the baryons' changing density, for
    constant and for clock-time stiffness alike -/
theorem energy_on_shell (K : ℝ) {f : Fld} (h : SmF f) (hb : Sm f.rhob) (t x : ℝ)
    (e1 : ELth (Lm K m W) f t x = 0) (e2 : ELrho (Lm K m W) f t x = 0) (e3 : ELP (Lm K m W) f t x = 0)
    (e4 : ELPhi (Lm K m W) f t x = 0) :
    dt (Hd K m W f) t x + dx (Fd K f) t x = f.Phi t x * dt f.rhob t x := by
  rw [energy_identity hm hm1 hW K h hb t x, e1, e2, e3, e4]; ring

end T3

/-! ## 5. T4: the join's equation of motion -/

section T4

variable {m m1 W W1 W2 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p) (hW1 : ∀ p, HasDerivAt W1 (W2 p) p)
include hm hm1 hW hW1

/-- **T4**: on shell of EL_P near the event along x and EL_Phi at the event (K != 0), for any motion,
    d_x(v_t + v v_x) = -K (rho_b + rho) + (W''(P) - K) P_x -/
theorem eom (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) (hPhi : ELPhi (Lm K m W) f t x = 0) :
    dx (fun t x => dt (vel f) t x + vel f t x * dx (vel f) t x) t x
      = -K * (f.rhob t x + f.rho t x) + (W2 (f.P t x) - K) * dx f.P t x := by
  have hfun : (fun t x => dt (vel f) t x + vel f t x * dx (vel f) t x)
      = fun t x => dx (S f) t x - dx f.Phi t x := by
    funext t x; have := kin h t x; linarith
  rw [hfun]
  have d := ((hX (Sm_dx (Sm_S h)) t x).sub (hX (Sm_dx h.Phi) t x)).deriv
  rw [show dx (fun t x => dx (S f) t x - dx f.Phi t x) t x = _ from d]
  have hev : (fun y => dx (S f) t y) =ᶠ[𝓝 x] (fun y => W1 (f.P t y)) :=
    hP.mono fun y hy => by rw [EL_P_m hm hm1 hW K h] at hy; linarith
  have hSxx : dx (dx (S f)) t x = W2 (f.P t x) * dx f.P t x := by
    show deriv (fun y => dx (S f) t y) x = _
    rw [hev.deriv_eq]; exact ((hW1 (f.P t x)).comp x (hX h.P t x)).deriv
  rw [EL_Phi_m hm hm1 hW K h] at hPhi
  have hPhi' : dx (dx f.Phi) t x = K * (f.rhob t x + N f t x) := by
    field_simp at hPhi; linarith
  rw [hSxx, hPhi']; simp only [N]; ring

/-- **T4 (a)**: with the linear response W'(P) = K P the phantom part exerts no force on the clock:
    d_x(v_t + v v_x) = -K (rho_b + rho) -/
theorem eom_linear (K : ℝ) (hK : K ≠ 0) (hlin : ∀ p, W1 p = K * p) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) (hPhi : ELPhi (Lm K m W) f t x = 0) :
    dx (fun t x => dt (vel f) t x + vel f t x * dx (vel f) t x) t x = -K * (f.rhob t x + f.rho t x) := by
  have hW2 : W2 (f.P t x) = K := by
    have e : W1 = fun p => K * p := funext hlin
    have h2 : HasDerivAt W1 K (f.P t x) := by
      rw [e]; simpa using (hasDerivAt_id (f.P t x)).const_mul K
    exact (hW1 (f.P t x)).unique h2
  rw [eom hm hm1 hW hW1 K hK h t x hP hPhi, hW2]; ring

/-- **T4 (b)**: on a held open set (v = 0) with EL_P and EL_Phi on shell, the law in differential form:
    K (rho_b + rho) = (W''(P) - K) P_x -/
theorem eom_held (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (hv : ∀ p ∈ U, vel f p.1 p.2 = 0) (hP : ∀ p ∈ U, ELP (Lm K m W) f p.1 p.2 = 0)
    (hPhi : ∀ p ∈ U, ELPhi (Lm K m W) f p.1 p.2 = 0) :
    ∀ p ∈ U, K * (f.rhob p.1 p.2 + f.rho p.1 p.2) = (W2 (f.P p.1 p.2) - K) * dx f.P p.1 p.2 := by
  intro p hpU
  have h0 : ∀ q ∈ U, (fun t x => dt (vel f) t x + vel f t x * dx (vel f) t x) q.1 q.2 = 0 := by
    intro q hq
    simp only [dt_zero_on hU hv hq, hv q hq, zero_mul, add_zero]
  have e := eom hm hm1 hW hW1 K hK h p.1 p.2 ((ev_slice_x hU hpU).mono fun y hy => hP (p.1, y) hy) (hPhi p hpU)
  rw [dx_zero_on hU h0 hpU] at e
  linarith

end T4

/-- **T4 (a), Helmholtz form**: constant stiffness m = mu^2 (mu != 0), linear response W'(P) = K P; with EL_P near the
    event along x and EL_rho at the event: S_xx - mu^2 S = K N -/
theorem helmholtz {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p) (K mu : ℝ) (hmu : mu ≠ 0)
    (hlin : ∀ p, W1 p = K * p) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K (fun _ => mu ^ 2) W) f t y = 0)
    (hr : ELrho (Lm K (fun _ => mu ^ 2) W) f t x = 0) :
    dx (dx (S f)) t x - mu ^ 2 * S f t x = K * N f t x := by
  have hm : ∀ r : ℝ, (fun _ => mu ^ 2) r ≠ 0 := fun _ => pow_ne_zero 2 hmu
  have hm1 : ∀ r : ℝ, HasDerivAt (fun _ : ℝ => mu ^ 2) ((fun _ => (0 : ℝ)) r) r := fun r => hasDerivAt_const r _
  have hev : (fun y => dx (S f) t y) =ᶠ[𝓝 x] (fun y => K * f.P t y) :=
    hP.mono fun y hy => by rw [EL_P_m hm hm1 hW K h, hlin] at hy; linarith
  have hSxx : dx (dx (S f)) t x = K * dx f.P t x := by
    show deriv (fun y => dx (S f) t y) x = _
    rw [hev.deriv_eq]; exact ((hX h.P t x).const_mul K).deriv
  rw [EL_rho_m hm hm1 hW] at hr
  have h2 : K * f.rho t x = -(mu ^ 2 * S f t x) := by
    have := pow_ne_zero 2 hmu
    field_simp at hr; linarith
  rw [hSxx]; simp only [N]; linarith

/-! ## 6. T5: the supply bound -/

/-- **T5 (calculus lemma)**: g continuous, F differentiable with continuous derivative F' on [a, b], g + F' >= 0
    there: the integral of g over [a, b] is at least F(a) - F(b) -/
theorem supply_lemma (a b : ℝ) (hab : a ≤ b) (g F F' : ℝ → ℝ) (hg : ContinuousOn g (Icc a b))
    (hF : ∀ y ∈ Icc a b, HasDerivAt F (F' y) y) (hF' : ContinuousOn F' (Icc a b))
    (hpos : ∀ y ∈ Icc a b, 0 ≤ g y + F' y) :
    F a - F b ≤ ∫ y in a..b, g y := by
  have ig : IntervalIntegrable g MeasureTheory.volume a b := by
    apply ContinuousOn.intervalIntegrable; rwa [uIcc_of_le hab]
  have iF : IntervalIntegrable F' MeasureTheory.volume a b := by
    apply ContinuousOn.intervalIntegrable; rwa [uIcc_of_le hab]
  have hFT : ∫ y in a..b, F' y = F b - F a :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun y hy => hF y (by rwa [uIcc_of_le hab] at hy)) iF
  have hnn : 0 ≤ ∫ y in a..b, (g y + F' y) := intervalIntegral.integral_nonneg hab hpos
  rw [intervalIntegral.integral_add ig iF, hFT] at hnn
  linarith

/-- **T5 (reading)**: at a time t, with N = rho + P_x >= 0 on [x_m, x_e] (a hypothesis), the clock in free fall at
    x_e (S_x = 0), EL_P at x_e and W' vanishing only at 0: P(x_e) = 0 and the cold charge between x_m and x_e is at
    least P(x_m) -/
theorem supply_reading {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (hW0 : ∀ q, W1 q = 0 → q = 0) (K : ℝ) {f : Fld} (h : SmF f)
    (t xm xe : ℝ) (hle : xm ≤ xe) (hN : ∀ y ∈ Icc xm xe, 0 ≤ N f t y)
    (hff : dx (S f) t xe = 0) (hP : ELP (Lm K m W) f t xe = 0) :
    f.P t xe = 0 ∧ f.P t xm ≤ ∫ y in xm..xe, f.rho t y := by
  have hPe : f.P t xe = 0 := by
    rw [EL_P_m hm hm1 hW K h, hff] at hP; exact hW0 _ (by linarith)
  refine ⟨hPe, ?_⟩
  have := supply_lemma xm xe hle (fun y => f.rho t y) (fun y => f.P t y) (fun y => dx f.P t y)
    (cont_x h.rho t).continuousOn (fun y _ => hX h.P t y) (cont_x (Sm_dx h.P) t).continuousOn hN
  simp only [hPe, sub_zero] at this
  exact this

/-- **T5 (weighted form, the same lemma)**: g = r^2 rho, F = r^2 P on [a, b]:
    r^2 rho + (r^2 P)' >= 0 gives the integral of r^2 rho >= a^2 P(a) - b^2 P(b) -/
theorem supply_weighted (a b : ℝ) (hab : a ≤ b) (rh Pr P1 : ℝ → ℝ) (hrh : ContinuousOn rh (Icc a b))
    (hP : ∀ r ∈ Icc a b, HasDerivAt Pr (P1 r) r) (hP1 : ContinuousOn P1 (Icc a b))
    (hN : ∀ r ∈ Icc a b, 0 ≤ r ^ 2 * rh r + (2 * r * Pr r + r ^ 2 * P1 r)) :
    a ^ 2 * Pr a - b ^ 2 * Pr b ≤ ∫ r in a..b, r ^ 2 * rh r := by
  have hPc : ContinuousOn Pr (Icc a b) := fun r hr => (hP r hr).continuousAt.continuousWithinAt
  refine supply_lemma a b hab (fun r => r ^ 2 * rh r) (fun r => r ^ 2 * Pr r)
    (fun r => 2 * r * Pr r + r ^ 2 * P1 r) ((continuousOn_id.pow 2).mul hrh) (fun r hr => ?_)
    ((((continuousOn_const.mul continuousOn_id).mul hPc)).add ((continuousOn_id.pow 2).mul hP1)) hN
  have := (hasDerivAt_pow 2 r).mul (hP r hr)
  exact this.congr_deriv (by push_cast; ring)

end

end DJN1A1

/-! ## Axioms of every declaration -/

#print axioms DJN1A1.Lm
#print axioms DJN1A1.Lm_const_eq
#print axioms DJN1A1.bridge_EL
#print axioms DJN1A1.dLm
#print axioms DJN1A1.cold_hasDerivAt
#print axioms DJN1A1.hasDerivAt_Lm
#print axioms DJN1A1.pdm_eq
#print axioms DJN1A1.pdm_rho
#print axioms DJN1A1.pdm_P
#print axioms DJN1A1.pdm_Px
#print axioms DJN1A1.pdm_Phi
#print axioms DJN1A1.pdm_Phix
#print axioms DJN1A1.pdm_th
#print axioms DJN1A1.pdm_tht
#print axioms DJN1A1.pdm_thx
#print axioms DJN1A1.pdm_thxt
#print axioms DJN1A1.pdm_thxx
#print axioms DJN1A1.EL_rho_m
#print axioms DJN1A1.EL_P_m
#print axioms DJN1A1.EL_Phi_m
#print axioms DJN1A1.EL_theta_m
#print axioms DJN1A1.lock_m
#print axioms DJN1A1.charge_source
#print axioms DJN1A1.charge_conserved_iff
#print axioms DJN1A1.lock_grad_m
#print axioms DJN1A1.held_theta_const
#print axioms DJN1A1.held_lock_m
#print axioms DJN1A1.Hd
#print axioms DJN1A1.Fd
#print axioms DJN1A1.energy_identity
#print axioms DJN1A1.energy_on_shell
#print axioms DJN1A1.eom
#print axioms DJN1A1.eom_linear
#print axioms DJN1A1.eom_held
#print axioms DJN1A1.helmholtz
#print axioms DJN1A1.supply_lemma
#print axioms DJN1A1.supply_reading
#print axioms DJN1A1.supply_weighted
