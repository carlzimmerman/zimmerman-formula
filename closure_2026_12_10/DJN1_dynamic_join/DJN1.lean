import FPC1_A6
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Analysis.Calculus.MeanValue

/-!
# DJN1 — the dynamic join: time-dependent Euler-Lagrange statements of the record's 1+1 Lagrangian of action (A)

Lane DJN1 (closure_2026_12_10/DJN1_dynamic_join/FROZEN_CRITERIA.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.
The cold component is cold dark energy.

Object: JSS1 MEMBERS.md line 27 (the reduction of the covariant action to it is CITED, not proved here):
  L = -rho S - K rho^2/(2 mu^2) + P d_x S - W(P) - Phi_x^2/(8 pi G) - rho_b Phi,  S = theta_t + theta_x^2/2 + Phi.
Fields theta, rho, P, Phi of (t, x), smooth (`FPC1A6.Sm`), rho_b arbitrary; W any function with derivative W1
everywhere. Nothing is assumed stationary. Euler-Lagrange expressions are built from jet-slot partials (a `deriv` along
one slot, as in `FPC1_CLOSED.lean` M5); the theta expression is the standard second-order one. The cold term is
written generally as -e(rho) (e' = e1); the record's quadratic is `eq2` and `Lrec_eq` shows the literal record
Lagrangian is the instance.

Conventions: v := theta_x (the clock's velocity), N := rho + P_x (the total clock charge, sign +1 read off EL_Phi),
flux Jf := v N, h := K rho / mu^2.
-/

open Filter Topology Set
open scoped ContDiff

namespace DJN1

open FPC1A6

noncomputable section

/-! ## 0. Jets and the two Lagrangians -/

/-- jet slots -/
inductive Slot
  | rho | P | Px | Phi | Phix | th | tht | thx | thxt | thxx | rhob
  deriving DecidableEq

abbrev Pt := Slot → ℝ

/-- S at a jet point -/
def Sj (Q : Pt) : ℝ := Q .tht + Q .thx ^ 2 / 2 + Q .Phi

/-- d_x S at a jet point (chain rule written on the jet: theta_xt + theta_x theta_xx + Phi_x) -/
def Sxj (Q : Pt) : ℝ := Q .thxt + Q .thx * Q .thxx + Q .Phix

/-- **The record's Lagrangian, literally** (JSS1 MEMBERS.md line 27), second-order form (P d_x S). -/
def Lrec (K mu G : ℝ) (W : ℝ → ℝ) (Q : Pt) : ℝ :=
  -(Q .rho) * (Q .tht + Q .thx ^ 2 / 2 + Q .Phi) - K * Q .rho ^ 2 / (2 * mu ^ 2)
    + Q .P * (Q .thxt + Q .thx * Q .thxx + Q .Phix) - W (Q .P) - Q .Phix ^ 2 / (8 * Real.pi * G)
    - Q .rhob * Q .Phi

/-- the same with a general cold function e (second-order form) -/
def LA (e W : ℝ → ℝ) (G : ℝ) (Q : Pt) : ℝ :=
  -(Q .rho) * Sj Q - e (Q .rho) + Q .P * Sxj Q - W (Q .P) - Q .Phix ^ 2 / (8 * Real.pi * G) - Q .rhob * Q .Phi

/-- first-order form: d_x moved from S onto P (P d_x S -> -P_x S) -/
def LB (e W : ℝ → ℝ) (G : ℝ) (Q : Pt) : ℝ :=
  -(Q .rho + Q .Px) * Sj Q - e (Q .rho) - W (Q .P) - Q .Phix ^ 2 / (8 * Real.pi * G) - Q .rhob * Q .Phi

/-- the record's cold function K rho^2/(2 mu^2) and its derivative -/
def eq2 (K mu : ℝ) (r : ℝ) : ℝ := K * r ^ 2 / (2 * mu ^ 2)
def eq2' (K mu : ℝ) (r : ℝ) : ℝ := K * r / mu ^ 2

theorem eq2_hasDerivAt (K mu r : ℝ) : HasDerivAt (eq2 K mu) (eq2' K mu r) r := by
  have h := ((hasDerivAt_pow 2 r).const_mul K).div_const (2 * mu ^ 2)
  unfold eq2 eq2'
  refine h.congr_deriv ?_
  by_cases hm : mu = 0
  · simp [hm]
  · field_simp
    ring

/-- the literal record Lagrangian is `LA` at the quadratic cold function -/
theorem Lrec_eq (K mu G : ℝ) (W : ℝ → ℝ) : Lrec K mu G W = LA (eq2 K mu) W G := by
  funext Q; simp only [Lrec, LA, Sj, Sxj, eq2]

/-! ## 1. Jet partials -/

def dLA (e1 W1 : ℝ → ℝ) (G : ℝ) (Q v : Pt) : ℝ :=
  (-(v .rho) * Sj Q + -(Q .rho) * (v .tht + Q .thx * v .thx + v .Phi)) - e1 (Q .rho) * v .rho
    + (v .P * Sxj Q + Q .P * (v .thxt + (v .thx * Q .thxx + Q .thx * v .thxx) + v .Phix))
    - W1 (Q .P) * v .P - 2 * Q .Phix * v .Phix / (8 * Real.pi * G) - (v .rhob * Q .Phi + Q .rhob * v .Phi)

def dLB (e1 W1 : ℝ → ℝ) (G : ℝ) (Q v : Pt) : ℝ :=
  (-(v .rho + v .Px) * Sj Q + -(Q .rho + Q .Px) * (v .tht + Q .thx * v .thx + v .Phi)) - e1 (Q .rho) * v .rho
    - W1 (Q .P) * v .P - 2 * Q .Phix * v .Phix / (8 * Real.pi * G) - (v .rhob * Q .Phi + Q .rhob * v .Phi)

section partials

variable {e e1 W W1 : ℝ → ℝ} (he : ∀ r, HasDerivAt e (e1 r) r) (hW : ∀ p, HasDerivAt W (W1 p) p)
include he hW

theorem hasDerivAt_LA (G : ℝ) (γ : ℝ → Pt) (v : Pt) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => LA e W G (γ s)) (dLA e1 W1 G (γ s0) v) s0 := by
  have h1 := (hγ .rho).neg.mul (((hγ .tht).add (((hγ .thx).pow 2).div_const 2)).add (hγ .Phi))
  have h2 := (he (γ s0 .rho)).comp s0 (hγ .rho)
  have h3 := (hγ .P).mul (((hγ .thxt).add ((hγ .thx).mul (hγ .thxx))).add (hγ .Phix))
  have h4 := (hW (γ s0 .P)).comp s0 (hγ .P)
  have h5 := ((hγ .Phix).pow 2).div_const (8 * Real.pi * G)
  have h6 := (hγ .rhob).mul (hγ .Phi)
  have hL := ((((h1.sub h2).add h3).sub h4).sub h5).sub h6
  refine hL.congr_deriv ?_
  simp only [dLA, Sj, Sxj, Pi.add_apply, Pi.mul_apply, Pi.neg_apply, Pi.pow_apply]; push_cast; ring

theorem hasDerivAt_LB (G : ℝ) (γ : ℝ → Pt) (v : Pt) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => LB e W G (γ s)) (dLB e1 W1 G (γ s0) v) s0 := by
  have h1 := ((hγ .rho).add (hγ .Px)).neg.mul (((hγ .tht).add (((hγ .thx).pow 2).div_const 2)).add (hγ .Phi))
  have h2 := (he (γ s0 .rho)).comp s0 (hγ .rho)
  have h4 := (hW (γ s0 .P)).comp s0 (hγ .P)
  have h5 := ((hγ .Phix).pow 2).div_const (8 * Real.pi * G)
  have h6 := (hγ .rhob).mul (hγ .Phi)
  have hL := (((h1.sub h2).sub h4).sub h5).sub h6
  refine hL.congr_deriv ?_
  simp only [dLB, Sj, Pi.add_apply, Pi.neg_apply, Pi.pow_apply]; push_cast; ring

end partials

/-- the jet partial in slot k: a `deriv` along that slot alone -/
def pd (L : Pt → ℝ) (k : Slot) (Q : Pt) : ℝ := deriv (fun s => L (Function.update Q k s)) (Q k)

theorem hasDerivAt_update (Q : Pt) (k : Slot) :
    ∀ j, HasDerivAt (fun s => Function.update Q k s j) ((Pi.single k (1 : ℝ) : Pt) j) (Q k) := by
  intro j
  by_cases hj : j = k
  · subst hj
    simp only [Function.update_self, Pi.single_eq_same]
    exact hasDerivAt_id' (Q j)
  · simpa [Function.update_of_ne hj, Pi.single_apply, hj] using hasDerivAt_const (Q k) (Q j)

section slots

variable {e e1 W W1 : ℝ → ℝ} (he : ∀ r, HasDerivAt e (e1 r) r) (hW : ∀ p, HasDerivAt W (W1 p) p)
include he hW

theorem pdA_eq (G : ℝ) (k : Slot) (Q : Pt) : pd (LA e W G) k Q = dLA e1 W1 G Q (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_LA he hW G (fun s => Function.update Q k s) (Pi.single k (1 : ℝ)) (Q k)
    (hasDerivAt_update Q k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

theorem pdB_eq (G : ℝ) (k : Slot) (Q : Pt) : pd (LB e W G) k Q = dLB e1 W1 G Q (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_LB he hW G (fun s => Function.update Q k s) (Pi.single k (1 : ℝ)) (Q k)
    (hasDerivAt_update Q k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

theorem pdA_rho (G : ℝ) (Q : Pt) : pd (LA e W G) .rho Q = -Sj Q - e1 (Q .rho) := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_P (G : ℝ) (Q : Pt) : pd (LA e W G) .P Q = Sxj Q - W1 (Q .P) := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_Px (G : ℝ) (Q : Pt) : pd (LA e W G) .Px Q = 0 := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_Phi (G : ℝ) (Q : Pt) : pd (LA e W G) .Phi Q = -(Q .rho) - Q .rhob := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_Phix (G : ℝ) (Q : Pt) : pd (LA e W G) .Phix Q = Q .P - 2 * Q .Phix / (8 * Real.pi * G) := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_th (G : ℝ) (Q : Pt) : pd (LA e W G) .th Q = 0 := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_tht (G : ℝ) (Q : Pt) : pd (LA e W G) .tht Q = -(Q .rho) := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_thx (G : ℝ) (Q : Pt) : pd (LA e W G) .thx Q = -(Q .rho) * Q .thx + Q .P * Q .thxx := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_thxt (G : ℝ) (Q : Pt) : pd (LA e W G) .thxt Q = Q .P := by
  rw [pdA_eq he hW]; simp [dLA]
theorem pdA_thxx (G : ℝ) (Q : Pt) : pd (LA e W G) .thxx Q = Q .P * Q .thx := by
  rw [pdA_eq he hW]; simp [dLA]

theorem pdB_rho (G : ℝ) (Q : Pt) : pd (LB e W G) .rho Q = -Sj Q - e1 (Q .rho) := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_P (G : ℝ) (Q : Pt) : pd (LB e W G) .P Q = -W1 (Q .P) := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_Px (G : ℝ) (Q : Pt) : pd (LB e W G) .Px Q = -Sj Q := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_Phi (G : ℝ) (Q : Pt) : pd (LB e W G) .Phi Q = -(Q .rho + Q .Px) - Q .rhob := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_Phix (G : ℝ) (Q : Pt) : pd (LB e W G) .Phix Q = -(2 * Q .Phix / (8 * Real.pi * G)) := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_th (G : ℝ) (Q : Pt) : pd (LB e W G) .th Q = 0 := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_tht (G : ℝ) (Q : Pt) : pd (LB e W G) .tht Q = -(Q .rho + Q .Px) := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_thx (G : ℝ) (Q : Pt) : pd (LB e W G) .thx Q = -(Q .rho + Q .Px) * Q .thx := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_thxt (G : ℝ) (Q : Pt) : pd (LB e W G) .thxt Q = 0 := by
  rw [pdB_eq he hW]; simp [dLB]
theorem pdB_thxx (G : ℝ) (Q : Pt) : pd (LB e W G) .thxx Q = 0 := by
  rw [pdB_eq he hW]; simp [dLB]

end slots

/-! ## 2. Fields and the four Euler-Lagrange expressions (generic in the Lagrangian) -/

/-- the fields of the reduced form, all functions of (t, x) -/
structure Fld where
  rho : ℝ → ℝ → ℝ
  P : ℝ → ℝ → ℝ
  Phi : ℝ → ℝ → ℝ
  theta : ℝ → ℝ → ℝ
  rhob : ℝ → ℝ → ℝ

/-- the jet of a field configuration at (t, x) -/
def jet (f : Fld) (t x : ℝ) : Pt
  | .rho => f.rho t x
  | .P => f.P t x
  | .Px => dx f.P t x
  | .Phi => f.Phi t x
  | .Phix => dx f.Phi t x
  | .th => f.theta t x
  | .tht => dt f.theta t x
  | .thx => dx f.theta t x
  | .thxt => dx (dt f.theta) t x
  | .thxx => dx (dx f.theta) t x
  | .rhob => f.rhob t x

/-- a jet partial evaluated along the configuration -/
def Pf (L : Pt → ℝ) (k : Slot) (f : Fld) : ℝ → ℝ → ℝ := fun t x => pd L k (jet f t x)

/-- EL in rho (no derivative slot) -/
def ELrho (L : Pt → ℝ) (f : Fld) : ℝ → ℝ → ℝ := Pf L .rho f
/-- EL in P (first-order in P) -/
def ELP (L : Pt → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x => Pf L .P f t x - dx (Pf L .Px f) t x
/-- EL in Phi (first-order in Phi) -/
def ELPhi (L : Pt → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x => Pf L .Phi f t x - dx (Pf L .Phix f) t x
/-- the standard second-order Euler-Lagrange expression in theta -/
def ELth (L : Pt → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  Pf L .th f t x - dt (Pf L .tht f) t x - dx (Pf L .thx f) t x
    + dt (dx (Pf L .thxt f)) t x + dx (dx (Pf L .thxx f)) t x

/-- smoothness of the dynamical fields (rho_b is never differentiated) -/
structure SmF (f : Fld) : Prop where
  rho : Sm f.rho
  P : Sm f.P
  Phi : Sm f.Phi
  theta : Sm f.theta

/-- S = theta_t + theta_x^2/2 + Phi, as a field -/
def S (f : Fld) : ℝ → ℝ → ℝ := fun t x => dt f.theta t x + dx f.theta t x ^ 2 / 2 + f.Phi t x
/-- the clock's velocity v = theta_x -/
def vel (f : Fld) : ℝ → ℝ → ℝ := dx f.theta
/-- the total clock charge N = rho + P_x (the source added to rho_b in EL_Phi) -/
def N (f : Fld) : ℝ → ℝ → ℝ := fun t x => f.rho t x + dx f.P t x
/-- the charge flux v N -/
def Jf (f : Fld) : ℝ → ℝ → ℝ := fun t x => vel f t x * N f t x

theorem Sm_S {f : Fld} (h : SmF f) : Sm (S f) :=
  ((Sm_dt h.theta).add (((Sm_dx h.theta).pow 2).div_const 2)).add h.Phi
theorem Sm_N {f : Fld} (h : SmF f) : Sm (N f) := h.rho.add (Sm_dx h.P)
theorem Sm_Jf {f : Fld} (h : SmF f) : Sm (Jf f) := (Sm_dx h.theta).mul (Sm_N h)

theorem dx_S {f : Fld} (h : SmF f) (t x : ℝ) :
    dx (S f) t x = dx (dt f.theta) t x + dx f.theta t x * dx (dx f.theta) t x + dx f.Phi t x := by
  have h1 := ((hX (Sm_dt h.theta) t x).add (((hX (Sm_dx h.theta) t x).pow 2).div_const 2)).add (hX h.Phi t x)
  refine h1.deriv.trans ?_
  push_cast; ring

theorem dx_const0 (t x : ℝ) : dx (fun _ _ => (0 : ℝ)) t x = 0 := by simp [dx]
theorem dt_const0 (t x : ℝ) : dt (fun _ _ => (0 : ℝ)) t x = 0 := by simp [dt]

/-! ## 3. D1: the equations, derived (general cold function e, then the record) -/

section D1gen

variable {e e1 W W1 : ℝ → ℝ} (he : ∀ r, HasDerivAt e (e1 r) r) (hW : ∀ p, HasDerivAt W (W1 p) p)
include he hW

theorem EL_rho_gen (G : ℝ) (f : Fld) (t x : ℝ) : ELrho (LA e W G) f t x = -S f t x - e1 (f.rho t x) :=
  pdA_rho he hW G _

theorem EL_P_gen (G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELP (LA e W G) f t x = dx (S f) t x - W1 (f.P t x) := by
  have e0 : Pf (LA e W G) .Px f = fun _ _ => 0 := by funext t x; exact pdA_Px he hW G _
  have e1' : Pf (LA e W G) .P f t x = Sxj (jet f t x) - W1 (f.P t x) := pdA_P he hW G _
  simp only [ELP, e0, e1', dx_const0, dx_S h]
  simp only [Sxj, jet]; ring

theorem EL_Phi_gen (G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELPhi (LA e W G) f t x = dx (dx f.Phi) t x / (4 * Real.pi * G) - (f.rhob t x + N f t x) := by
  have e0 : Pf (LA e W G) .Phix f = fun t x => f.P t x - 2 * dx f.Phi t x / (8 * Real.pi * G) := by
    funext t x; exact pdA_Phix he hW G _
  have e1' : Pf (LA e W G) .Phi f t x = -(f.rho t x) - f.rhob t x := pdA_Phi he hW G _
  have d : dx (fun t x => f.P t x - 2 * dx f.Phi t x / (8 * Real.pi * G)) t x
      = dx f.P t x - 2 * dx (dx f.Phi) t x / (8 * Real.pi * G) :=
    ((hX h.P t x).sub (((hX (Sm_dx h.Phi) t x).const_mul 2).div_const (8 * Real.pi * G))).deriv
  simp only [ELPhi, e0, e1', d, N]; ring

/-- **EL_theta is the continuity equation** d_t N + d_x(v N) = 0, N = rho + P_x, v = theta_x (any smooth clock). -/
theorem EL_theta_gen (G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELth (LA e W G) f t x = dt (N f) t x + dx (Jf f) t x := by
  have sx := Sm_dx h.theta
  have sxx := Sm_dx sx
  have sPx := Sm_dx h.P
  have e1' : Pf (LA e W G) .th f = fun _ _ => 0 := by funext t x; exact pdA_th he hW G _
  have e2 : Pf (LA e W G) .tht f = fun t x => -(f.rho t x) := by funext t x; exact pdA_tht he hW G _
  have e3 : Pf (LA e W G) .thx f = fun t x => -(f.rho t x) * dx f.theta t x + f.P t x * dx (dx f.theta) t x := by
    funext t x; exact pdA_thx he hW G _
  have e4 : Pf (LA e W G) .thxt f = fun t x => f.P t x := by funext t x; exact pdA_thxt he hW G _
  have e5 : Pf (LA e W G) .thxx f = fun t x => f.P t x * dx f.theta t x := by funext t x; exact pdA_thxx he hW G _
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
  simp only [ELth, e1', e2, e3, e4, e5, d5a, d4]
  rw [d2, d3, d5b, r1, r2]
  ring

/-- first-order form, EL_rho -/
theorem EL_rho_B (G : ℝ) (f : Fld) (t x : ℝ) : ELrho (LB e W G) f t x = -S f t x - e1 (f.rho t x) :=
  pdB_rho he hW G _

theorem EL_P_B (G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELP (LB e W G) f t x = dx (S f) t x - W1 (f.P t x) := by
  have e0 : Pf (LB e W G) .Px f = fun t x => -S f t x := by funext t x; exact pdB_Px he hW G _
  have e1' : Pf (LB e W G) .P f t x = -W1 (f.P t x) := pdB_P he hW G _
  have d : dx (fun t x => -S f t x) t x = -dx (S f) t x := (hX (Sm_S h) t x).neg.deriv
  simp only [ELP, e0, e1', d]; ring

theorem EL_Phi_B (G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELPhi (LB e W G) f t x = dx (dx f.Phi) t x / (4 * Real.pi * G) - (f.rhob t x + N f t x) := by
  have e0 : Pf (LB e W G) .Phix f = fun t x => -(2 * dx f.Phi t x / (8 * Real.pi * G)) := by
    funext t x; exact pdB_Phix he hW G _
  have e1' : Pf (LB e W G) .Phi f t x = -(f.rho t x + dx f.P t x) - f.rhob t x := pdB_Phi he hW G _
  have d : dx (fun t x => -(2 * dx f.Phi t x / (8 * Real.pi * G))) t x
      = -(2 * dx (dx f.Phi) t x / (8 * Real.pi * G)) :=
    (((hX (Sm_dx h.Phi) t x).const_mul 2).div_const (8 * Real.pi * G)).neg.deriv
  simp only [ELPhi, e0, e1', d, N]; ring

theorem EL_theta_B (G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELth (LB e W G) f t x = dt (N f) t x + dx (Jf f) t x := by
  have e1' : Pf (LB e W G) .th f = fun _ _ => 0 := by funext t x; exact pdB_th he hW G _
  have e2 : Pf (LB e W G) .tht f = fun t x => -(N f t x) := by funext t x; exact pdB_tht he hW G _
  have e3 : Pf (LB e W G) .thx f = fun t x => -(N f t x) * dx f.theta t x := by
    funext t x; exact pdB_thx he hW G _
  have e4 : Pf (LB e W G) .thxt f = fun _ _ => 0 := by funext t x; exact pdB_thxt he hW G _
  have e5 : Pf (LB e W G) .thxx f = fun _ _ => 0 := by funext t x; exact pdB_thxx he hW G _
  have z1 : dx (fun _ _ => (0 : ℝ)) = fun _ _ => (0 : ℝ) := by funext t x; exact dx_const0 t x
  have d2 : dt (fun t x => -(N f t x)) t x = -dt (N f) t x := (hT (Sm_N h) t x).neg.deriv
  have d3 : dx (fun t x => -(N f t x) * dx f.theta t x) t x = -dx (Jf f) t x := by
    have a := ((hX (Sm_N h) t x).neg.mul (hX (Sm_dx h.theta) t x)).deriv
    have b := ((hX (Sm_dx h.theta) t x).mul (hX (Sm_N h) t x)).deriv
    refine a.trans ?_
    rw [show dx (Jf f) t x = _ from b]; simp only [Pi.neg_apply]; ring
  simp only [ELth, e1', e2, e3, e4, e5, z1, d2, d3, dt_const0, dx_const0]; ring

omit he hW in
/-- the two forms differ by a total x-derivative: L_A - L_B = d_x(P S) along any smooth configuration -/
theorem LA_sub_LB (G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    LA e W G (jet f t x) - LB e W G (jet f t x) = dx (fun t x => f.P t x * S f t x) t x := by
  have d := ((hX h.P t x).mul (hX (Sm_S h) t x)).deriv
  rw [show dx (fun t x => f.P t x * S f t x) t x = _ from d, dx_S h]
  simp only [LA, LB, Sj, Sxj, jet, S]; ring

end D1gen

section D1rec

variable {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p)
include hW

/-- **D1, EL_rho** of the record's Lagrangian: -S - K rho/mu^2 -/
theorem EL_rho (K mu G : ℝ) (f : Fld) (t x : ℝ) :
    ELrho (Lrec K mu G W) f t x = -S f t x - K * f.rho t x / mu ^ 2 := by
  rw [Lrec_eq]; exact EL_rho_gen (eq2_hasDerivAt K mu) hW G f t x

/-- **D1, EL_P**: S_x - W'(P) -/
theorem EL_P (K mu G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELP (Lrec K mu G W) f t x = dx (S f) t x - W1 (f.P t x) := by
  rw [Lrec_eq]; exact EL_P_gen (eq2_hasDerivAt K mu) hW G h t x

/-- **D1, EL_Phi**: Phi_xx/(4 pi G) - (rho_b + N), N = rho + P_x -/
theorem EL_Phi (K mu G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELPhi (Lrec K mu G W) f t x = dx (dx f.Phi) t x / (4 * Real.pi * G) - (f.rhob t x + N f t x) := by
  rw [Lrec_eq]; exact EL_Phi_gen (eq2_hasDerivAt K mu) hW G h t x

/-- **D1, EL_theta = continuity**: d_t N + d_x(N v) -/
theorem EL_theta (K mu G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELth (Lrec K mu G W) f t x = dt (N f) t x + dx (Jf f) t x := by
  rw [Lrec_eq]; exact EL_theta_gen (eq2_hasDerivAt K mu) hW G h t x

/-- **D1, Poisson** on shell of EL_Phi (G != 0): Phi_xx = 4 pi G (rho_b + N) -/
theorem poisson (K mu G : ℝ) (hG : G ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hsh : ELPhi (Lrec K mu G W) f t x = 0) :
    dx (dx f.Phi) t x = 4 * Real.pi * G * (f.rhob t x + N f t x) := by
  rw [EL_Phi hW K mu G h] at hsh
  have hpi : (4 * Real.pi * G) ≠ 0 := by positivity
  field_simp at hsh
  linarith

/-- **D1, the first-order form gives the same four EL expressions** as the record's second-order form -/
theorem first_order_same (K mu G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELrho (LB (eq2 K mu) W G) f t x = ELrho (Lrec K mu G W) f t x ∧
    ELP (LB (eq2 K mu) W G) f t x = ELP (Lrec K mu G W) f t x ∧
    ELPhi (LB (eq2 K mu) W G) f t x = ELPhi (Lrec K mu G W) f t x ∧
    ELth (LB (eq2 K mu) W G) f t x = ELth (Lrec K mu G W) f t x := by
  have he := eq2_hasDerivAt K mu
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [EL_rho_B he hW, EL_rho hW, eq2']
  · rw [EL_P_B he hW G h, EL_P hW K mu G h]
  · rw [EL_Phi_B he hW G h, EL_Phi hW K mu G h]
  · rw [EL_theta_B he hW G h, EL_theta hW K mu G h]

end D1rec

/-! ## 4. D2: kinematics (an identity, no field equation used) -/

/-- **D2**: v_t + v v_x + Phi_x = S_x for every smooth theta, Phi: the clock's acceleration relative to free fall is S_x -/
theorem kin {f : Fld} (h : SmF f) (t x : ℝ) :
    dt (vel f) t x + vel f t x * dx (vel f) t x + dx f.Phi t x = dx (S f) t x := by
  rw [dx_S h]
  simp only [vel]
  rw [mixed_symm h.theta t x]

/-- **D2**: free fall on a set iff S_x = 0 there -/
theorem freefall_iff {f : Fld} (h : SmF f) (U : Set (ℝ × ℝ)) :
    (∀ p ∈ U, dt (vel f) p.1 p.2 + vel f p.1 p.2 * dx (vel f) p.1 p.2 + dx f.Phi p.1 p.2 = 0) ↔
      (∀ p ∈ U, dx (S f) p.1 p.2 = 0) := by
  simp only [kin h]

/-! ## 5. Local helpers: open sets and slices -/

theorem ev_slice_x {U : Set (ℝ × ℝ)} (hU : IsOpen U) {t x : ℝ} (hp : (t, x) ∈ U) :
    ∀ᶠ y in 𝓝 x, (t, y) ∈ U :=
  ((continuous_const.prodMk continuous_id).continuousAt (x := x)).preimage_mem_nhds (hU.mem_nhds hp)

theorem ev_slice_t {U : Set (ℝ × ℝ)} (hU : IsOpen U) {t x : ℝ} (hp : (t, x) ∈ U) :
    ∀ᶠ s in 𝓝 t, (s, x) ∈ U :=
  ((continuous_id.prodMk continuous_const).continuousAt (x := t)).preimage_mem_nhds (hU.mem_nhds hp)

theorem dx_zero_of_ev {F : ℝ → ℝ → ℝ} {t x : ℝ} (h : ∀ᶠ y in 𝓝 x, F t y = 0) : dx F t x = 0 := by
  have h' : (fun y => F t y) =ᶠ[𝓝 x] (fun _ => (0 : ℝ)) := h
  simp only [dx]; rw [h'.deriv_eq]; simp

theorem dt_zero_of_ev {F : ℝ → ℝ → ℝ} {t x : ℝ} (h : ∀ᶠ s in 𝓝 t, F s x = 0) : dt F t x = 0 := by
  have h' : (fun s => F s x) =ᶠ[𝓝 t] (fun _ => (0 : ℝ)) := h
  simp only [dt]; rw [h'.deriv_eq]; simp

/-- a field vanishing on an open set has vanishing x-derivative there -/
theorem dx_zero_on {F : ℝ → ℝ → ℝ} {U : Set (ℝ × ℝ)} (hU : IsOpen U) (h0 : ∀ p ∈ U, F p.1 p.2 = 0)
    {t x : ℝ} (hp : (t, x) ∈ U) : dx F t x = 0 :=
  dx_zero_of_ev ((ev_slice_x hU hp).mono fun y hy => h0 (t, y) hy)

theorem dt_zero_on {F : ℝ → ℝ → ℝ} {U : Set (ℝ × ℝ)} (hU : IsOpen U) (h0 : ∀ p ∈ U, F p.1 p.2 = 0)
    {t x : ℝ} (hp : (t, x) ∈ U) : dt F t x = 0 :=
  dt_zero_of_ev ((ev_slice_t hU hp).mono fun s hs => h0 (s, x) hs)

section D3on

variable {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p)
include hW

/-! ## 6. D3: the dynamic lock -/

/-- **D3 (pointwise)**: on shell of EL_rho at an event, rho = -(mu^2/K) S -/
theorem lock (K mu G : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (f : Fld) (t x : ℝ)
    (hsh : ELrho (Lrec K mu G W) f t x = 0) : f.rho t x = -(mu ^ 2 / K) * S f t x := by
  rw [EL_rho hW] at hsh
  field_simp at hsh ⊢
  linarith

/-- **D3 (gradient)**: on shell of EL_rho near the event, rho_x = -(mu^2/K) S_x -/
theorem lock_grad (K mu G : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hsh : ∀ᶠ y in 𝓝 x, ELrho (Lrec K mu G W) f t y = 0) :
    dx f.rho t x = -(mu ^ 2 / K) * dx (S f) t x := by
  have hev : (fun y => f.rho t y) =ᶠ[𝓝 x] (fun y => -(mu ^ 2 / K) * S f t y) :=
    hsh.mono fun y hy => lock hW K mu G hmu hK f t y hy
  have d := ((hX (Sm_S h) t x).const_mul (-(mu ^ 2 / K))).deriv
  simp only [dx] at d ⊢
  rw [hev.deriv_eq, d]

/-- **D3 (kinematic form)**: rho_x = -(mu^2/K)(v_t + v v_x + Phi_x) at every event where EL_rho holds nearby -/
theorem lock_kin (K mu G : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hsh : ∀ᶠ y in 𝓝 x, ELrho (Lrec K mu G W) f t y = 0) :
    dx f.rho t x = -(mu ^ 2 / K) * (dt (vel f) t x + vel f t x * dx (vel f) t x + dx f.Phi t x) := by
  rw [lock_grad hW K mu G hmu hK h t x hsh, kin h]

/-- **D3 (law form)**: with EL_P at the event, rho_x = -(mu^2/K) W'(P) -/
theorem lock_law (K mu G : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hsh : ∀ᶠ y in 𝓝 x, ELrho (Lrec K mu G W) f t y = 0) (hP : ELP (Lrec K mu G W) f t x = 0) :
    dx f.rho t x = -(mu ^ 2 / K) * W1 (f.P t x) := by
  rw [EL_P hW K mu G h] at hP
  rw [lock_grad hW K mu G hmu hK h t x hsh]
  congr 1; linarith

end D3on

section D3gen

variable {e e1 e2 W W1 : ℝ → ℝ} (he : ∀ r, HasDerivAt e (e1 r) r) (he2 : ∀ r, HasDerivAt e1 (e2 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p)

include he hW in
/-- **D3 (general cold term -e(rho))**: on shell of EL_rho, S = -e'(rho) -/
theorem lock_general_pt (G : ℝ) (f : Fld) (t x : ℝ) (hsh : ELrho (LA e W G) f t x = 0) :
    S f t x = -e1 (f.rho t x) := by
  rw [EL_rho_gen he hW] at hsh; linarith

include he he2 hW in
/-- **D3 (general cold term)**: rho_x e''(rho) = -(v_t + v v_x + Phi_x) where EL_rho holds near the event -/
theorem lock_general (G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ)
    (hsh : ∀ᶠ y in 𝓝 x, ELrho (LA e W G) f t y = 0) :
    dx f.rho t x * e2 (f.rho t x) = -(dt (vel f) t x + vel f t x * dx (vel f) t x + dx f.Phi t x) := by
  have hev : (fun y => S f t y) =ᶠ[𝓝 x] (fun y => -e1 (f.rho t y)) :=
    hsh.mono fun y hy => lock_general_pt he hW G f t y hy
  have d := ((he2 (f.rho t x)).comp x (hX h.rho t x)).neg.deriv
  have hS : dx (S f) t x = -(e2 (f.rho t x) * dx f.rho t x) := by
    simp only [dx] at d ⊢
    rw [hev.deriv_eq]; exact d
  rw [kin h, hS]; ring

end D3gen

section D4

variable {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p)
include hW

/-! ## 7. D4: no third option, any motion -/

/-- **D4**: on an open set where rho = 0 and EL_rho, EL_P hold: S = 0, S_x = 0, the clock falls freely and W'(P) = 0.
    No stationarity, no falling-or-held assumption. -/
theorem no_third_option (K mu G : ℝ) {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (hρ : ∀ p ∈ U, f.rho p.1 p.2 = 0) (hr : ∀ p ∈ U, ELrho (Lrec K mu G W) f p.1 p.2 = 0)
    (hp : ∀ p ∈ U, ELP (Lrec K mu G W) f p.1 p.2 = 0) :
    ∀ p ∈ U, S f p.1 p.2 = 0 ∧ dx (S f) p.1 p.2 = 0 ∧
      dt (vel f) p.1 p.2 + vel f p.1 p.2 * dx (vel f) p.1 p.2 + dx f.Phi p.1 p.2 = 0 ∧ W1 (f.P p.1 p.2) = 0 := by
  have hS0 : ∀ p ∈ U, S f p.1 p.2 = 0 := by
    intro p hpU
    have a := hr p hpU
    rw [EL_rho hW, hρ p hpU] at a
    simp at a; linarith
  intro p hpU
  have hSx : dx (S f) p.1 p.2 = 0 := dx_zero_on hU hS0 hpU
  refine ⟨hS0 p hpU, hSx, by rw [kin h]; exact hSx, ?_⟩
  have a := hp p hpU
  rw [EL_P hW K mu G h, hSx] at a; linarith

/-- **D4 (P and N)**: if moreover W' vanishes only at 0, then P = 0 and N = 0 on U -/
theorem no_third_option_PN (K mu G : ℝ) (hW0 : ∀ q, W1 q = 0 → q = 0) {f : Fld} (h : SmF f)
    {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (hρ : ∀ p ∈ U, f.rho p.1 p.2 = 0) (hr : ∀ p ∈ U, ELrho (Lrec K mu G W) f p.1 p.2 = 0)
    (hp : ∀ p ∈ U, ELP (Lrec K mu G W) f p.1 p.2 = 0) :
    ∀ p ∈ U, f.P p.1 p.2 = 0 ∧ N f p.1 p.2 = 0 := by
  have hP0 : ∀ p ∈ U, f.P p.1 p.2 = 0 := fun p hpU =>
    hW0 _ (no_third_option hW K mu G h hU hρ hr hp p hpU).2.2.2
  intro p hpU
  refine ⟨hP0 p hpU, ?_⟩
  simp only [N, hρ p hpU, dx_zero_on hU hP0 hpU]; ring

/-- **D4 converse**: the law on at an event (W'(P) != 0) forces a cold-density gradient there (mu, K != 0) -/
theorem law_on_forces_gradient (K mu G : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hsh : ∀ᶠ y in 𝓝 x, ELrho (Lrec K mu G W) f t y = 0) (hP : ELP (Lrec K mu G W) f t x = 0)
    (hlaw : W1 (f.P t x) ≠ 0) : dx f.rho t x ≠ 0 := by
  rw [lock_law hW K mu G hmu hK h t x hsh hP]
  exact mul_ne_zero (neg_ne_zero.2 (div_ne_zero (pow_ne_zero 2 hmu) hK)) hlaw

/-- **D4 corollary (A8's static disjunction not needed)**: for ANY smooth clock (no stationarity, no
    falling-or-held hypothesis), on an open set where EL_rho and EL_P hold, the cold term cannot be absent while the
    law is on somewhere in the set. -/
theorem no_third_option_any_motion (K mu G : ℝ) {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (hr : ∀ p ∈ U, ELrho (Lrec K mu G W) f p.1 p.2 = 0) (hp : ∀ p ∈ U, ELP (Lrec K mu G W) f p.1 p.2 = 0) :
    ¬ ((∀ p ∈ U, f.rho p.1 p.2 = 0) ∧ ∃ p ∈ U, W1 (f.P p.1 p.2) ≠ 0) := by
  rintro ⟨hρ, p, hpU, hlaw⟩
  exact hlaw (no_third_option hW K mu G h hU hρ hr hp p hpU).2.2.2

end D4

/-! ## 8. Continuity of slices -/

theorem cont_x {F : ℝ → ℝ → ℝ} (hF : Sm F) (t : ℝ) : Continuous (fun y => F t y) :=
  hF.continuous.comp (continuous_const.prodMk continuous_id)

theorem cont_t {F : ℝ → ℝ → ℝ} (hF : Sm F) (x : ℝ) : Continuous (fun s => F s x) :=
  hF.continuous.comp (continuous_id.prodMk continuous_const)

section D5

variable {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p)
include hW

/-! ## 9. D5: quantitative, any motion -/

theorem S_abs_le (K mu G eps : ℝ) (hmu : mu ≠ 0) (f : Fld) (t x : ℝ)
    (hsh : ELrho (Lrec K mu G W) f t x = 0) (hb : |f.rho t x| ≤ eps) : |S f t x| ≤ |K| * eps / mu ^ 2 := by
  rw [EL_rho hW] at hsh
  have hS : S f t x = -(K * f.rho t x / mu ^ 2) := by linarith
  have hm : 0 < mu ^ 2 := by positivity
  rw [hS, abs_neg, abs_div, abs_mul, abs_of_pos hm]
  exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hb (abs_nonneg K)) hm.le

/-- **D5 (one time)**: |rho| <= eps at x1, x2 on shell => |S(t,x2) - S(t,x1)| <= 2 |K| eps / mu^2 -/
theorem S_diff_bound (K mu G eps : ℝ) (hmu : mu ≠ 0) (f : Fld) (t x1 x2 : ℝ)
    (h1 : ELrho (Lrec K mu G W) f t x1 = 0) (h2 : ELrho (Lrec K mu G W) f t x2 = 0)
    (hb1 : |f.rho t x1| ≤ eps) (hb2 : |f.rho t x2| ≤ eps) :
    |S f t x2 - S f t x1| ≤ 2 * |K| * eps / mu ^ 2 := by
  have a1 := S_abs_le hW K mu G eps hmu f t x1 h1 hb1
  have a2 := S_abs_le hW K mu G eps hmu f t x2 h2 hb2
  calc |S f t x2 - S f t x1| ≤ |S f t x2| + |S f t x1| := abs_sub _ _
    _ ≤ |K| * eps / mu ^ 2 + |K| * eps / mu ^ 2 := add_le_add a2 a1
    _ = 2 * |K| * eps / mu ^ 2 := by ring

/-- **D5 (the law's argument integrated)**: with EL_P on [x1, x2] at time t, the x-integral of W'(P) is
    S(t,x2) - S(t,x1) (fundamental theorem of calculus for S_x) -/
theorem law_integral (K mu G : ℝ) {f : Fld} (h : SmF f) (t x1 x2 : ℝ)
    (hp : ∀ y ∈ uIcc x1 x2, ELP (Lrec K mu G W) f t y = 0) :
    ∫ y in x1..x2, W1 (f.P t y) = S f t x2 - S f t x1 := by
  have hc : ∀ y ∈ uIcc x1 x2, W1 (f.P t y) = dx (S f) t y := by
    intro y hy; have a := hp y hy; rw [EL_P hW K mu G h] at a; linarith
  rw [intervalIntegral.integral_congr hc]
  exact intervalIntegral.integral_eq_sub_of_hasDerivAt (fun y _ => hX (Sm_S h) t y)
    ((cont_x (Sm_dx (Sm_S h)) t).intervalIntegrable _ _)

/-- **D5 (bound on the integrated law)**: |rho| <= eps on [x1, x2] at time t, on shell =>
    |integral of W'(P) over [x1, x2]| <= 2 |K| eps / mu^2 -/
theorem law_integral_bound (K mu G eps : ℝ) (hmu : mu ≠ 0) {f : Fld} (h : SmF f) (t x1 x2 : ℝ)
    (hr : ∀ y ∈ uIcc x1 x2, ELrho (Lrec K mu G W) f t y = 0)
    (hp : ∀ y ∈ uIcc x1 x2, ELP (Lrec K mu G W) f t y = 0)
    (hb : ∀ y ∈ uIcc x1 x2, |f.rho t y| ≤ eps) :
    |∫ y in x1..x2, W1 (f.P t y)| ≤ 2 * |K| * eps / mu ^ 2 := by
  rw [law_integral hW K mu G h t x1 x2 hp]
  exact S_diff_bound hW K mu G eps hmu f t x1 x2 (hr _ left_mem_uIcc) (hr _ right_mem_uIcc)
    (hb _ left_mem_uIcc) (hb _ right_mem_uIcc)

/-- **D5 (time-integrated)**: the integral over [t1, t2] of |S(t,x2) - S(t,x1)| is at most (t2 - t1) 2 |K| eps/mu^2;
    no differentiation under an integral -/
theorem S_diff_time_bound (K mu G eps : ℝ) (hmu : mu ≠ 0) {f : Fld} (h : SmF f) (t1 t2 x1 x2 : ℝ)
    (ht : t1 ≤ t2)
    (h1 : ∀ s ∈ Icc t1 t2, ELrho (Lrec K mu G W) f s x1 = 0) (h2 : ∀ s ∈ Icc t1 t2, ELrho (Lrec K mu G W) f s x2 = 0)
    (hb1 : ∀ s ∈ Icc t1 t2, |f.rho s x1| ≤ eps) (hb2 : ∀ s ∈ Icc t1 t2, |f.rho s x2| ≤ eps) :
    ∫ s in t1..t2, |S f s x2 - S f s x1| ≤ (t2 - t1) * (2 * |K| * eps / mu ^ 2) := by
  have hc : Continuous (fun s => |S f s x2 - S f s x1|) :=
    ((cont_t (Sm_S h) x2).sub (cont_t (Sm_S h) x1)).abs
  have := intervalIntegral.integral_mono_on ht (hc.intervalIntegrable _ _)
    (continuous_const.intervalIntegrable t1 t2 :
      IntervalIntegrable (fun _ : ℝ => 2 * |K| * eps / mu ^ 2) MeasureTheory.volume t1 t2)
    (fun s hs => S_diff_bound hW K mu G eps hmu f s x1 x2 (h1 s hs) (h2 s hs) (hb1 s hs) (hb2 s hs))
  rw [intervalIntegral.integral_const, smul_eq_mul] at this
  exact this

/-- **D5 (time-integrated law)**: |integral over t of the x-integral of W'(P)| <= (t2 - t1) 2 |K| eps / mu^2 -/
theorem law_time_bound (K mu G eps : ℝ) (hmu : mu ≠ 0) {f : Fld} (h : SmF f) (t1 t2 x1 x2 : ℝ)
    (ht : t1 ≤ t2)
    (h1 : ∀ s ∈ Icc t1 t2, ELrho (Lrec K mu G W) f s x1 = 0) (h2 : ∀ s ∈ Icc t1 t2, ELrho (Lrec K mu G W) f s x2 = 0)
    (hb1 : ∀ s ∈ Icc t1 t2, |f.rho s x1| ≤ eps) (hb2 : ∀ s ∈ Icc t1 t2, |f.rho s x2| ≤ eps)
    (hp : ∀ s ∈ Icc t1 t2, ∀ y ∈ uIcc x1 x2, ELP (Lrec K mu G W) f s y = 0) :
    |∫ s in t1..t2, ∫ y in x1..x2, W1 (f.P s y)| ≤ (t2 - t1) * (2 * |K| * eps / mu ^ 2) := by
  have hc : ∀ s ∈ uIcc t1 t2, (∫ y in x1..x2, W1 (f.P s y)) = S f s x2 - S f s x1 := by
    intro s hs; rw [uIcc_of_le ht] at hs; exact law_integral hW K mu G h s x1 x2 (hp s hs)
  rw [intervalIntegral.integral_congr hc]
  exact (intervalIntegral.abs_integral_le_integral_abs ht).trans
    (S_diff_time_bound hW K mu G eps hmu h t1 t2 x1 x2 ht h1 h2 hb1 hb2)

end D5

section D6

variable {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p)
include hW

/-! ## 10. D6: charge and the join -/

/-- **D6 (i)**: where the clock is at rest on an open set (v = 0) and EL_theta holds, d_t N = 0 -/
theorem held_charge_frozen (K mu G : ℝ) {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    (hv : ∀ p ∈ U, vel f p.1 p.2 = 0) (hth : ∀ p ∈ U, ELth (Lrec K mu G W) f p.1 p.2 = 0) :
    ∀ p ∈ U, dt (N f) p.1 p.2 = 0 := by
  intro p hpU
  have a := hth p hpU
  rw [EL_theta hW K mu G h] at a
  have hJ0 : ∀ q ∈ U, Jf f q.1 q.2 = 0 := fun q hq => by simp only [Jf, hv q hq, zero_mul]
  rw [dx_zero_on hU hJ0 hpU] at a
  linarith

/-- **D6 (i), box form**: on a held open box the charge at each point is constant in time across the box -/
theorem held_box_charge_const (K mu G : ℝ) {f : Fld} (h : SmF f) (t1 t2 x1 x2 : ℝ)
    (hv : ∀ p ∈ Ioo t1 t2 ×ˢ Ioo x1 x2, vel f p.1 p.2 = 0)
    (hth : ∀ p ∈ Ioo t1 t2 ×ˢ Ioo x1 x2, ELth (Lrec K mu G W) f p.1 p.2 = 0) :
    ∀ x ∈ Ioo x1 x2, ∀ s1 ∈ Ioo t1 t2, ∀ s2 ∈ Ioo t1 t2, N f s1 x = N f s2 x := by
  intro x hx s1 hs1 s2 hs2
  have hU : IsOpen (Ioo t1 t2 ×ˢ Ioo x1 x2) := isOpen_Ioo.prod isOpen_Ioo
  have hfr := held_charge_frozen hW K mu G h hU hv hth
  refine isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo
    (fun s _ => (hT (Sm_N h) s x).differentiableAt.differentiableWithinAt) ?_ hs1 hs2
  intro s hs
  exact hfr (s, x) ⟨hs, hx⟩

/-- **D6 (ii)**: a falling zone (S = 0 on an open set) is empty of clock charge: P = 0, rho = 0, N = 0 there -/
theorem falling_zone_empty (K mu G : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hW0 : ∀ q, W1 q = 0 → q = 0)
    {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U) (hS : ∀ p ∈ U, S f p.1 p.2 = 0)
    (hr : ∀ p ∈ U, ELrho (Lrec K mu G W) f p.1 p.2 = 0) (hp : ∀ p ∈ U, ELP (Lrec K mu G W) f p.1 p.2 = 0) :
    ∀ p ∈ U, f.P p.1 p.2 = 0 ∧ f.rho p.1 p.2 = 0 ∧ N f p.1 p.2 = 0 := by
  have hP0 : ∀ p ∈ U, f.P p.1 p.2 = 0 := by
    intro p hpU
    have a := hp p hpU
    rw [EL_P hW K mu G h, dx_zero_on hU hS hpU] at a
    exact hW0 _ (by linarith)
  have hρ0 : ∀ p ∈ U, f.rho p.1 p.2 = 0 := by
    intro p hpU
    have a := hr p hpU
    rw [EL_rho hW, hS p hpU] at a
    have : K * f.rho p.1 p.2 / mu ^ 2 = 0 := by linarith
    rcases div_eq_zero_iff.1 this with h1 | h1
    · exact (mul_eq_zero.1 h1).resolve_left hK
    · exact absurd h1 (pow_ne_zero 2 hmu)
  intro p hpU
  refine ⟨hP0 p hpU, hρ0 p hpU, ?_⟩
  simp only [N, hρ0 p hpU, dx_zero_on hU hP0 hpU]; ring

/-- **D6 (ii'), free fall only (S_x = 0 on an open set)**: P = 0, N = rho and N_x = 0 there: a freely falling zone can
    carry only a spatially uniform charge (S = c(t) is allowed; S = 0 is the falling zone of (ii)) -/
theorem freefall_zone_uniform (K mu G : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hW0 : ∀ q, W1 q = 0 → q = 0)
    {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U) (hSx : ∀ p ∈ U, dx (S f) p.1 p.2 = 0)
    (hr : ∀ p ∈ U, ELrho (Lrec K mu G W) f p.1 p.2 = 0) (hp : ∀ p ∈ U, ELP (Lrec K mu G W) f p.1 p.2 = 0) :
    ∀ p ∈ U, f.P p.1 p.2 = 0 ∧ N f p.1 p.2 = f.rho p.1 p.2 ∧ dx (N f) p.1 p.2 = 0 := by
  have hP0 : ∀ p ∈ U, f.P p.1 p.2 = 0 := by
    intro p hpU
    have a := hp p hpU
    rw [EL_P hW K mu G h, hSx p hpU] at a
    exact hW0 _ (by linarith)
  have hPx0 : ∀ p ∈ U, dx f.P p.1 p.2 = 0 := fun p hpU => dx_zero_on hU hP0 hpU
  intro p hpU
  refine ⟨hP0 p hpU, by simp only [N, hPx0 p hpU, add_zero], ?_⟩
  have hρx : dx f.rho p.1 p.2 = 0 := by
    rw [lock_grad hW K mu G hmu hK h p.1 p.2 ((ev_slice_x hU hpU).mono fun y hy => hr (p.1, y) hy),
      hSx p hpU, mul_zero]
  have d := ((hX h.rho p.1 p.2).add (hX (Sm_dx h.P) p.1 p.2)).deriv
  have : dx (N f) p.1 p.2 = dx f.rho p.1 p.2 + dx (dx f.P) p.1 p.2 := d
  rw [this, hρx, dx_zero_on hU hPx0 hpU, add_zero]

/-- **D6 (iii), charge balance on a rectangle** (Fubini for continuous integrands):
    integral over x of N at t2 minus at t1 = -(integral over t of the flux N v at x2 minus at x1) -/
theorem charge_balance (K mu G : ℝ) {f : Fld} (h : SmF f) (t1 t2 x1 x2 : ℝ)
    (hth : ∀ t ∈ uIcc t1 t2, ∀ x ∈ uIcc x1 x2, ELth (Lrec K mu G W) f t x = 0) :
    (∫ x in x1..x2, N f t2 x) - (∫ x in x1..x2, N f t1 x)
      = -∫ t in t1..t2, (Jf f t x2 - Jf f t x1) := by
  have A : ∀ x, ∫ t in t1..t2, dt (N f) t x = N f t2 x - N f t1 x := fun x =>
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hT (Sm_N h) t x)
      ((cont_t (Sm_dt (Sm_N h)) x).intervalIntegrable _ _)
  have B : ∀ t, ∫ x in x1..x2, -(dx (Jf f) t x) = -(Jf f t x2 - Jf f t x1) := fun t => by
    rw [intervalIntegral.integral_neg]
    congr 1
    exact intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hX (Sm_Jf h) t x)
      ((cont_x (Sm_dx (Sm_Jf h)) t).intervalIntegrable _ _)
  have C : ∀ x ∈ uIcc x1 x2, (∫ t in t1..t2, dt (N f) t x) = ∫ t in t1..t2, -(dx (Jf f) t x) := by
    intro x hx
    refine intervalIntegral.integral_congr (fun t ht => ?_)
    have a := hth t ht x hx
    rw [EL_theta hW K mu G h] at a
    linarith
  have hint : MeasureTheory.IntegrableOn (Function.uncurry fun x t => -(dx (Jf f) t x))
      (uIoc x1 x2 ×ˢ uIoc t1 t2) := by
    have hc : Continuous (Function.uncurry fun x t => -(dx (Jf f) t x)) :=
      ((Sm_dx (Sm_Jf h)).continuous.comp continuous_swap).neg
    exact (hc.continuousOn.integrableOn_compact (isCompact_uIcc.prod isCompact_uIcc)).mono_set
      (prod_mono uIoc_subset_uIcc uIoc_subset_uIcc)
  rw [← intervalIntegral.integral_sub ((cont_x (Sm_N h) t2).intervalIntegrable _ _)
    ((cont_x (Sm_N h) t1).intervalIntegrable _ _)]
  simp_rw [← A]
  rw [intervalIntegral.integral_congr C, MeasureTheory.intervalIntegral_intervalIntegral_swap hint]
  simp_rw [B]
  rw [intervalIntegral.integral_neg]

/-- **D6 (iv), switch-on**: if the charge of [x1, x2] is 0 at t1 and non-zero at t2, the flux N v is non-zero at a
    boundary point at some time in [t1, t2] -/
theorem switch_on (K mu G : ℝ) {f : Fld} (h : SmF f) (t1 t2 x1 x2 : ℝ)
    (hth : ∀ t ∈ uIcc t1 t2, ∀ x ∈ uIcc x1 x2, ELth (Lrec K mu G W) f t x = 0)
    (h0 : ∫ x in x1..x2, N f t1 x = 0) (h1 : ∫ x in x1..x2, N f t2 x ≠ 0) :
    ∃ t ∈ uIcc t1 t2, Jf f t x1 ≠ 0 ∨ Jf f t x2 ≠ 0 := by
  by_contra hc
  push Not at hc
  have hz : ∫ t in t1..t2, (Jf f t x2 - Jf f t x1) = 0 := by
    rw [intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) (fun t ht => by
      simp only [(hc t ht).1, (hc t ht).2, sub_zero])]
    simp
  have hb := charge_balance hW K mu G h t1 t2 x1 x2 hth
  rw [hz, h0] at hb
  exact h1 (by linarith)

/-- **D6 (iv), the carrier**: at that boundary event the clock moves (v != 0), carries charge (N != 0), and the event
    lies in no open falling zone (S = 0 on an open set containing it), given EL_rho and EL_P everywhere -/
theorem switch_on_carrier (K mu G : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hW0 : ∀ q, W1 q = 0 → q = 0)
    {f : Fld} (h : SmF f) (t1 t2 x1 x2 : ℝ)
    (hth : ∀ t ∈ uIcc t1 t2, ∀ x ∈ uIcc x1 x2, ELth (Lrec K mu G W) f t x = 0)
    (hr : ∀ t x, ELrho (Lrec K mu G W) f t x = 0) (hp : ∀ t x, ELP (Lrec K mu G W) f t x = 0)
    (h0 : ∫ x in x1..x2, N f t1 x = 0) (h1 : ∫ x in x1..x2, N f t2 x ≠ 0) :
    ∃ t ∈ uIcc t1 t2, ∃ b, (b = x1 ∨ b = x2) ∧ vel f t b ≠ 0 ∧ N f t b ≠ 0 ∧
      ∀ U : Set (ℝ × ℝ), IsOpen U → (t, b) ∈ U → ¬ (∀ p ∈ U, S f p.1 p.2 = 0) := by
  obtain ⟨t, ht, hJ⟩ := switch_on hW K mu G h t1 t2 x1 x2 hth h0 h1
  have key : ∀ b, Jf f t b ≠ 0 → vel f t b ≠ 0 ∧ N f t b ≠ 0 ∧
      ∀ U : Set (ℝ × ℝ), IsOpen U → (t, b) ∈ U → ¬ (∀ p ∈ U, S f p.1 p.2 = 0) := by
    intro b hb
    have hm := mul_ne_zero_iff.1 hb
    refine ⟨hm.1, hm.2, fun U hU hmem hS => hm.2 ?_⟩
    exact (falling_zone_empty hW K mu G hmu hK hW0 h hU hS (fun p _ => hr p.1 p.2)
      (fun p _ => hp p.1 p.2) (t, b) hmem).2.2
  rcases hJ with hJ | hJ
  · exact ⟨t, ht, x1, Or.inl rfl, key x1 hJ⟩
  · exact ⟨t, ht, x2, Or.inr rfl, key x2 hJ⟩

end D6

/-! ## 11. D7: the stiffness sector is shallow water -/

/-- h := K rho / mu^2 (the "depth") -/
def hd (K mu : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x => K * f.rho t x / mu ^ 2

theorem Sm_hd (K mu : ℝ) {f : Fld} (h : SmF f) : Sm (hd K mu f) :=
  ((contDiff_const (c := K)).mul h.rho).div_const _

section D7

variable {W W1 : ℝ → ℝ} (hW : ∀ p, HasDerivAt W (W1 p) p)
include hW

/-- **D7 (continuity)**: with P = 0, EL_theta is rho_t + (rho v)_x = 0 -/
theorem sw_continuity (K mu G : ℝ) {f : Fld} (h : SmF f) (hP0 : ∀ t x, f.P t x = 0) (t x : ℝ)
    (hth : ELth (Lrec K mu G W) f t x = 0) :
    dt f.rho t x + dx (fun t x => f.rho t x * vel f t x) t x = 0 := by
  have hNP : N f = f.rho := by
    funext t x
    have : f.P = fun _ _ => 0 := by funext t x; exact hP0 t x
    simp only [N, this, dx_const0, add_zero]
  have hJ : Jf f = fun t x => f.rho t x * vel f t x := by
    funext t x; simp only [Jf, hNP]; ring
  rw [EL_theta hW K mu G h, hNP, hJ] at hth
  exact hth

/-- **D7 (momentum)**: where EL_rho holds near the event, v_t + v v_x = -(h + Phi)_x (no condition on P) -/
theorem sw_momentum (K mu G : ℝ) {f : Fld} (h : SmF f) (t x : ℝ)
    (hsh : ∀ᶠ y in 𝓝 x, ELrho (Lrec K mu G W) f t y = 0) :
    dt (vel f) t x + vel f t x * dx (vel f) t x = -dx (fun t x => hd K mu f t x + f.Phi t x) t x := by
  have hev : (fun y => S f t y) =ᶠ[𝓝 x] (fun y => -hd K mu f t y) :=
    hsh.mono fun y hy => by
      have a := hy; rw [EL_rho hW] at a; simp only [hd]; linarith
  have hS : dx (S f) t x = -dx (hd K mu f) t x := by
    have d := (hX (Sm_hd K mu h) t x).neg.deriv
    simp only [dx] at d ⊢
    rw [hev.deriv_eq]; exact d
  have dsum : dx (fun t x => hd K mu f t x + f.Phi t x) t x = dx (hd K mu f) t x + dx f.Phi t x :=
    ((hX (Sm_hd K mu h) t x).add (hX h.Phi t x)).deriv
  have k := kin h t x
  rw [hS] at k
  rw [dsum]; linarith

/-- **D7 (lake at rest)**: a held open box (v = 0) with EL_rho on it has h + Phi constant in x on every time slice -/
theorem lake_at_rest (K mu G : ℝ) {f : Fld} (h : SmF f) (t1 t2 x1 x2 : ℝ)
    (hv : ∀ p ∈ Ioo t1 t2 ×ˢ Ioo x1 x2, vel f p.1 p.2 = 0)
    (hr : ∀ p ∈ Ioo t1 t2 ×ˢ Ioo x1 x2, ELrho (Lrec K mu G W) f p.1 p.2 = 0) :
    ∀ s ∈ Ioo t1 t2, ∀ y1 ∈ Ioo x1 x2, ∀ y2 ∈ Ioo x1 x2,
      hd K mu f s y1 + f.Phi s y1 = hd K mu f s y2 + f.Phi s y2 := by
  have hU : IsOpen (Ioo t1 t2 ×ˢ Ioo x1 x2) := isOpen_Ioo.prod isOpen_Ioo
  have hsm : Sm (fun t x => hd K mu f t x + f.Phi t x) := (Sm_hd K mu h).add h.Phi
  intro s hs y1 hy1 y2 hy2
  refine isOpen_Ioo.is_const_of_deriv_eq_zero (f := fun y => hd K mu f s y + f.Phi s y) isPreconnected_Ioo
    (fun y _ => (hX hsm s y).differentiableAt.differentiableWithinAt) ?_ hy1 hy2
  intro y hy
  have hmem : (s, y) ∈ Ioo t1 t2 ×ˢ Ioo x1 x2 := ⟨hs, hy⟩
  have m := sw_momentum hW K mu G h s y ((ev_slice_x hU hmem).mono fun z hz => hr (s, z) hz)
  have hvt : dt (vel f) s y = 0 := dt_zero_on hU hv hmem
  have hv0 : vel f s y = 0 := hv (s, y) hmem
  rw [hvt, hv0, zero_mul, add_zero] at m
  show dx (fun t x => hd K mu f t x + f.Phi t x) s y = 0
  linarith

/-- **D7 remark**: if P = 0 and EL_P also holds with W'(0) = 0, then S_x = 0 and h_x = 0: varying P inside the P = 0
    sector leaves only the uniform depth (the shallow-water sector is the law-free reading of EL_rho, EL_theta) -/
theorem sw_with_EL_P (K mu G : ℝ) {f : Fld} (h : SmF f) (hP0 : ∀ t x, f.P t x = 0) (hW00 : W1 0 = 0) (t x : ℝ)
    (hsh : ∀ᶠ y in 𝓝 x, ELrho (Lrec K mu G W) f t y = 0) (hp : ELP (Lrec K mu G W) f t x = 0) :
    dx (S f) t x = 0 ∧ dx (hd K mu f) t x = 0 := by
  rw [EL_P hW K mu G h, hP0, hW00, sub_zero] at hp
  refine ⟨hp, ?_⟩
  have hev : (fun y => S f t y) =ᶠ[𝓝 x] (fun y => -hd K mu f t y) :=
    hsh.mono fun y hy => by
      have a := hy; rw [EL_rho hW] at a; simp only [hd]; linarith
  have d := (hX (Sm_hd K mu h) t x).neg.deriv
  have hS : dx (S f) t x = -dx (hd K mu f) t x := by
    simp only [dx] at d ⊢
    rw [hev.deriv_eq]; exact d
  linarith

end D7

/-- **D7 (energy, pointwise)**: h >= 0, hs = max(B - Phi, 0) => (h - hs)^2/2 + (h - hs)(hs + Phi - B) >= 0 -/
theorem energy_pt (h Phi B : ℝ) (hh : 0 ≤ h) :
    0 ≤ (h - max (B - Phi) 0) ^ 2 / 2 + (h - max (B - Phi) 0) * (max (B - Phi) 0 + Phi - B) := by
  rcases le_total 0 (B - Phi) with hc | hc
  · rw [max_eq_left hc]
    have : B - Phi + Phi - B = 0 := by ring
    rw [this, mul_zero, add_zero]; positivity
  · rw [max_eq_right hc]
    have h2 : 0 ≤ (h - 0) * (0 + Phi - B) := mul_nonneg (by linarith) (by linarith)
    have h3 : 0 ≤ (h - 0) ^ 2 / 2 := by positivity
    linarith

/-- **D7 (energy, integrated)**: for continuous h >= 0 on [x1, x2] with the same integral as hs = max(B - Phi, 0), the
    integral of h^2/2 + h Phi is at least its value at hs (the lake at rest minimises the energy at fixed charge) -/
theorem energy_min (h Phi : ℝ → ℝ) (B x1 x2 : ℝ) (hx : x1 ≤ x2) (hc : Continuous h) (hPhi : Continuous Phi)
    (hpos : ∀ y ∈ Icc x1 x2, 0 ≤ h y)
    (heq : ∫ y in x1..x2, h y = ∫ y in x1..x2, max (B - Phi y) 0) :
    ∫ y in x1..x2, ((max (B - Phi y) 0) ^ 2 / 2 + max (B - Phi y) 0 * Phi y)
      ≤ ∫ y in x1..x2, (h y ^ 2 / 2 + h y * Phi y) := by
  set g : ℝ → ℝ := fun y => max (B - Phi y) 0 with hgdef
  have hg : Continuous g := (continuous_const.sub hPhi).max continuous_const
  have iE : IntervalIntegrable (fun y => h y ^ 2 / 2 + h y * Phi y) MeasureTheory.volume x1 x2 :=
    (((hc.pow 2).div_const 2).add (hc.mul hPhi)).intervalIntegrable _ _
  have iEg : IntervalIntegrable (fun y => g y ^ 2 / 2 + g y * Phi y) MeasureTheory.volume x1 x2 :=
    (((hg.pow 2).div_const 2).add (hg.mul hPhi)).intervalIntegrable _ _
  have iT : IntervalIntegrable (fun y => (h y - g y) ^ 2 / 2 + (h y - g y) * (g y + Phi y - B))
      MeasureTheory.volume x1 x2 :=
    ((((hc.sub hg).pow 2).div_const 2).add ((hc.sub hg).mul ((hg.add hPhi).sub continuous_const))).intervalIntegrable _ _
  have iH : IntervalIntegrable h MeasureTheory.volume x1 x2 := hc.intervalIntegrable _ _
  have iG : IntervalIntegrable g MeasureTheory.volume x1 x2 := hg.intervalIntegrable _ _
  have key : (∫ y in x1..x2, (h y ^ 2 / 2 + h y * Phi y)) - ∫ y in x1..x2, (g y ^ 2 / 2 + g y * Phi y)
      = (∫ y in x1..x2, ((h y - g y) ^ 2 / 2 + (h y - g y) * (g y + Phi y - B)))
        + B * ((∫ y in x1..x2, h y) - ∫ y in x1..x2, g y) := by
    rw [← intervalIntegral.integral_sub iE iEg, ← intervalIntegral.integral_sub iH iG,
      ← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_add iT ((iH.sub iG).const_mul B)]
    congr 1; funext y; ring
  have hT : 0 ≤ ∫ y in x1..x2, ((h y - g y) ^ 2 / 2 + (h y - g y) * (g y + Phi y - B)) :=
    intervalIntegral.integral_nonneg hx (fun y hy => energy_pt (h y) (Phi y) B (hpos y hy))
  have heq' : (∫ y in x1..x2, h y) = ∫ y in x1..x2, g y := heq
  rw [heq', sub_self, mul_zero, add_zero] at key
  linarith

end

end DJN1

/-! ## Axioms of every declaration -/

#print axioms DJN1.Slot
#print axioms DJN1.Pt
#print axioms DJN1.Sj
#print axioms DJN1.Sxj
#print axioms DJN1.Lrec
#print axioms DJN1.LA
#print axioms DJN1.LB
#print axioms DJN1.eq2
#print axioms DJN1.eq2'
#print axioms DJN1.eq2_hasDerivAt
#print axioms DJN1.Lrec_eq
#print axioms DJN1.dLA
#print axioms DJN1.dLB
#print axioms DJN1.hasDerivAt_LA
#print axioms DJN1.hasDerivAt_LB
#print axioms DJN1.pd
#print axioms DJN1.hasDerivAt_update
#print axioms DJN1.pdA_eq
#print axioms DJN1.pdB_eq
#print axioms DJN1.pdA_rho
#print axioms DJN1.pdA_P
#print axioms DJN1.pdA_Px
#print axioms DJN1.pdA_Phi
#print axioms DJN1.pdA_Phix
#print axioms DJN1.pdA_th
#print axioms DJN1.pdA_tht
#print axioms DJN1.pdA_thx
#print axioms DJN1.pdA_thxt
#print axioms DJN1.pdA_thxx
#print axioms DJN1.pdB_rho
#print axioms DJN1.pdB_P
#print axioms DJN1.pdB_Px
#print axioms DJN1.pdB_Phi
#print axioms DJN1.pdB_Phix
#print axioms DJN1.pdB_th
#print axioms DJN1.pdB_tht
#print axioms DJN1.pdB_thx
#print axioms DJN1.pdB_thxt
#print axioms DJN1.pdB_thxx
#print axioms DJN1.Fld
#print axioms DJN1.jet
#print axioms DJN1.Pf
#print axioms DJN1.ELrho
#print axioms DJN1.ELP
#print axioms DJN1.ELPhi
#print axioms DJN1.ELth
#print axioms DJN1.SmF
#print axioms DJN1.S
#print axioms DJN1.vel
#print axioms DJN1.N
#print axioms DJN1.Jf
#print axioms DJN1.Sm_S
#print axioms DJN1.Sm_N
#print axioms DJN1.Sm_Jf
#print axioms DJN1.dx_S
#print axioms DJN1.dx_const0
#print axioms DJN1.dt_const0
#print axioms DJN1.EL_rho_gen
#print axioms DJN1.EL_P_gen
#print axioms DJN1.EL_Phi_gen
#print axioms DJN1.EL_theta_gen
#print axioms DJN1.EL_rho_B
#print axioms DJN1.EL_P_B
#print axioms DJN1.EL_Phi_B
#print axioms DJN1.EL_theta_B
#print axioms DJN1.LA_sub_LB
#print axioms DJN1.EL_rho
#print axioms DJN1.EL_P
#print axioms DJN1.EL_Phi
#print axioms DJN1.EL_theta
#print axioms DJN1.poisson
#print axioms DJN1.first_order_same
#print axioms DJN1.kin
#print axioms DJN1.freefall_iff
#print axioms DJN1.ev_slice_x
#print axioms DJN1.ev_slice_t
#print axioms DJN1.dx_zero_of_ev
#print axioms DJN1.dt_zero_of_ev
#print axioms DJN1.dx_zero_on
#print axioms DJN1.dt_zero_on
#print axioms DJN1.lock
#print axioms DJN1.lock_grad
#print axioms DJN1.lock_kin
#print axioms DJN1.lock_law
#print axioms DJN1.lock_general_pt
#print axioms DJN1.lock_general
#print axioms DJN1.no_third_option
#print axioms DJN1.no_third_option_PN
#print axioms DJN1.law_on_forces_gradient
#print axioms DJN1.no_third_option_any_motion
#print axioms DJN1.cont_x
#print axioms DJN1.cont_t
#print axioms DJN1.S_abs_le
#print axioms DJN1.S_diff_bound
#print axioms DJN1.law_integral
#print axioms DJN1.law_integral_bound
#print axioms DJN1.S_diff_time_bound
#print axioms DJN1.law_time_bound
#print axioms DJN1.held_charge_frozen
#print axioms DJN1.held_box_charge_const
#print axioms DJN1.falling_zone_empty
#print axioms DJN1.freefall_zone_uniform
#print axioms DJN1.charge_balance
#print axioms DJN1.switch_on
#print axioms DJN1.switch_on_carrier
#print axioms DJN1.hd
#print axioms DJN1.Sm_hd
#print axioms DJN1.sw_continuity
#print axioms DJN1.sw_momentum
#print axioms DJN1.lake_at_rest
#print axioms DJN1.sw_with_EL_P
#print axioms DJN1.energy_pt
#print axioms DJN1.energy_min
