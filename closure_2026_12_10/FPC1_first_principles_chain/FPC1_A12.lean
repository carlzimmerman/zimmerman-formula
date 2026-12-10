import FPC1_A6
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/-!
# FPC1 addendum A12 (JEANS) — the dispersion relation derived from A6's own equations

Lane FPC1 (closure_2026_12_10/FPC1_first_principles_chain/FROZEN_CRITERIA_A12.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

A6 proved the Jeans sign as plane-wave algebra (`FPC1A6.jeans_iff_sq_plus` takes the dispersion relation as a
hypothesis). Here the relation is derived from A6's definitions (`psiF`, `vel`, `Nch`, `UF`) and A6's two residuals:
  continuity  resC = d_t N + d_x(v N)            (= s_t EL_xi, A6 `charge_velocity`),
  Poisson     resP = Phi_xx / K - rho_b - N       (= EL_Phi, A6 `phi_source_general`),
and A6's `dust_euler` (the Euler equation is an identity of the composite, so it holds at every order).

Background (an exact solution of resC = 0 for any constants; of resP = 0 iff rho_b = -N0, the uniform-source
subtraction, an ASSUMPTION): xi0 = c t, Phi0 = P0, chi0 with chi0_xx = 0, uniform charge N0 = -mu^2 (P0 + s_t c)/K,
velocity 0. Perturbation: xi = c t + eps a, Phi = P0 + eps b, chi = chi0 + eps ell p1 with p1 = b + s_t a_t
(ell = 0: chi frozen, A6 Part C (i), the law part kept; ell = 1: chi locked to the linear composite, the law part's
linear term cancels, A6 Part C (ii)). The chi equation is NOT solved: chi's response is the named hypothesis ell.

J1 `J1_continuity`, `J1_poisson`: exact identities resC = eps R1 + eps^2 R2 + eps^3 R3 and
   resP = (-rho_b - N0) + eps R1P + eps^2 R2P with R1 explicit (`L1C`, `L1P`); `L1C_is_deriv`, `L1P_is_deriv`: R1 is
   the eps-derivative at 0 of the residual (so R1 is not a definition of "the linearised equations").
J2 travelling waves cos/sin(k x - w t) (`J2_wave_iff`, `wave_disp`) and growing modes exp(gamma t) cos/sin(k x)
   (`J2_growth_iff`, `growth_disp`): R1 = 0 everywhere iff an explicit 4x4 linear system; a non-trivial solution iff
   W2 M = -(s_q K N0 (M - k^2)), M = (1 - ell) k^2 + mu^2, W2 = w^2 resp. -gamma^2.
J3 `disp_is_A6_hyp`, `jeans_derived`: with ell = 0 the relation is A6's hypothesis with sigma = 1; composed theorem
   from the residuals of the fields, without the dispersion hypothesis.
J4 `rate_half_at_mu` (ell = 0: no sign crossover; the growth rate halves at k = mu for every N0 > 0) and
   `jeans_locked` (ell = 1: growth iff k^2 < mu^2, for every N0 > 0).
-/

open FPC1A6

open scoped ContDiff

namespace FPC1A12

noncomputable section

/-! ## 0. Linear combinations of smooth fields: derivatives -/

theorem dx_lin2 (e0 e1 e2 : ℝ) {F G : ℝ → ℝ → ℝ} (hF : Sm F) (hG : Sm G) :
    dx (fun t x => e0 + e1 * F t x + e2 * G t x) = fun t x => e1 * dx F t x + e2 * dx G t x := by
  funext t x
  exact (((hasDerivAt_const x e0).add ((hX hF t x).const_mul e1)).add ((hX hG t x).const_mul e2)).deriv.trans
    (by ring)

theorem dt_lin2 (e0 e1 e2 : ℝ) {F G : ℝ → ℝ → ℝ} (hF : Sm F) (hG : Sm G) :
    dt (fun t x => e0 + e1 * F t x + e2 * G t x) = fun t x => e1 * dt F t x + e2 * dt G t x := by
  funext t x
  exact (((hasDerivAt_const t e0).add ((hT hF t x).const_mul e1)).add ((hT hG t x).const_mul e2)).deriv.trans
    (by ring)

theorem dx_lin3 (e0 e1 e2 e3 : ℝ) {F G H : ℝ → ℝ → ℝ} (hF : Sm F) (hG : Sm G) (hH : Sm H) :
    dx (fun t x => e0 + e1 * F t x + e2 * G t x + e3 * H t x)
      = fun t x => e1 * dx F t x + e2 * dx G t x + e3 * dx H t x := by
  funext t x
  exact ((((hasDerivAt_const x e0).add ((hX hF t x).const_mul e1)).add ((hX hG t x).const_mul e2)).add
    ((hX hH t x).const_mul e3)).deriv.trans (by ring)

/-! ## 1. Background, perturbation, and the linear operator -/

/-- the linear part of the composite: p1 = b + s_t a_t -/
def p1 (st : ℝ) (a b : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x => b t x + st * dt a t x

/-- the quadratic part of the composite: q2 = s_q a_x^2 / 2 -/
def q2 (sq : ℝ) (a : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x => sq * dx a t x ^ 2 / 2

/-- the background charge of xi0 = c t, Phi0 = P0: N0 = -mu^2 (P0 + s_t c)/K -/
def N0bg (st K mu c P0 : ℝ) : ℝ := -(mu ^ 2 * (P0 + st * c)) / K

/-- the fields at amplitude eps: xi = c t + eps a, Phi = P0 + eps b, chi = chi0 + eps ell p1, rho_b constant.
(S W_Q and the chameleon density do not enter N, EL_xi or EL_Phi; they are set to 0.) -/
def pert (st c P0 rhob ell eps : ℝ) (a b chi0 : ℝ → ℝ → ℝ) : Fld where
  Phi := fun t x => P0 + eps * b t x
  xi := fun t x => c * t + eps * a t x
  chi := fun t x => chi0 t x + (eps * ell) * p1 st a b t x
  rho := fun _ _ => rhob
  sw := fun _ _ => 0
  cham := fun _ _ => 0

/-- first-order charge n1 = ((1 - ell) p1_xx - mu^2 p1)/K -/
def n1 (ell K mu st : ℝ) (a b : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x =>
  ((1 - ell) * dx (dx (p1 st a b)) t x - mu ^ 2 * p1 st a b t x) / K

/-- second-order charge n2 = (q2_xx - mu^2 q2)/K -/
def n2 (K mu sq : ℝ) (a : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x =>
  (dx (dx (q2 sq a)) t x - mu ^ 2 * q2 sq a t x) / K

/-- **the linearised continuity operator** R1 = d_t n1 + s_t s_q N0 a_xx -/
def L1C (ell K mu st sq N0 : ℝ) (a b : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x =>
  dt (n1 ell K mu st a b) t x + st * sq * N0 * dx (dx a) t x

/-- the eps^2 coefficient of the continuity residual -/
def R2C (ell K mu st sq : ℝ) (a b : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x =>
  dt (n2 K mu sq a) t x + st * sq * dx (fun t x => dx a t x * n1 ell K mu st a b t x) t x

/-- the eps^3 coefficient of the continuity residual -/
def R3C (K mu st sq : ℝ) (a : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x =>
  st * sq * dx (fun t x => dx a t x * n2 K mu sq a t x) t x

/-- **the linearised Poisson operator** R1P = b_xx/K - n1 -/
def L1P (ell K mu st : ℝ) (a b : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x =>
  dx (dx b) t x / K - n1 ell K mu st a b t x

/-- A6's continuity residual d_t N + d_x(v N), v = s_t s_q xi_x (A6 `vel`, `Nch`) -/
def resC (st sq K mu : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  dt (Nch st sq K mu f) t x + dx (fun t x => vel st sq f.xi t x * Nch st sq K mu f t x) t x

/-- A6's Poisson residual Phi_xx/K - rho_b - N (the right side of A6 `phi_source_general`) -/
def resP (st sq K mu : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  dx (dx f.Phi) t x / K - f.rho t x - Nch st sq K mu f t x

/-! ## 2. Smoothness -/

theorem Sm_const (c : ℝ) : Sm (fun _ _ => c) := contDiff_const

theorem Sm_p1 {a b : ℝ → ℝ → ℝ} (ha : Sm a) (hb : Sm b) (st : ℝ) : Sm (p1 st a b) :=
  Sm_add hb (Sm_cmul st (Sm_dt ha))

theorem Sm_q2 {a : ℝ → ℝ → ℝ} (ha : Sm a) (sq : ℝ) : Sm (q2 sq a) := by
  have a2 : Sm (fun t x => dx a t x ^ 2) := (Sm_dx ha).pow 2
  exact (Sm_cmul sq a2).div_const 2

theorem Sm_n1 {a b : ℝ → ℝ → ℝ} (ha : Sm a) (hb : Sm b) (ell K mu st : ℝ) : Sm (n1 ell K mu st a b) :=
  ((Sm_cmul (1 - ell) (Sm_dx (Sm_dx (Sm_p1 ha hb st)))).sub (Sm_cmul (mu ^ 2) (Sm_p1 ha hb st))).div_const K

theorem Sm_n2 {a : ℝ → ℝ → ℝ} (ha : Sm a) (K mu sq : ℝ) : Sm (n2 K mu sq a) :=
  ((Sm_dx (Sm_dx (Sm_q2 ha sq))).sub (Sm_cmul (mu ^ 2) (Sm_q2 ha sq))).div_const K

theorem Sm_ct (c : ℝ) : Sm (fun t _ => c * t) := by
  unfold Sm unc; exact contDiff_const.mul contDiff_fst

theorem SmF_pert {a b chi0 : ℝ → ℝ → ℝ} (ha : Sm a) (hb : Sm b) (hc : Sm chi0) (st c P0 rhob ell eps : ℝ) :
    SmF (pert st c P0 rhob ell eps a b chi0) where
  Phi := Sm_add (Sm_const P0) (Sm_cmul eps hb)
  xi := Sm_add (Sm_ct c) (Sm_cmul eps ha)
  chi := Sm_add hc (Sm_cmul (eps * ell) (Sm_p1 ha hb st))

/-! ## 3. The perturbed composite and charge, from the definitions -/

section J1
variable {a b chi0 : ℝ → ℝ → ℝ} (ha : Sm a) (hb : Sm b) (hc : Sm chi0) (st sq K mu c P0 rhob ell eps : ℝ)
include ha

theorem dt_xi_pert (t x : ℝ) : dt (pert st c P0 rhob ell eps a b chi0).xi t x = c + eps * dt a t x :=
  (((hasDerivAt_id' t).const_mul c).add ((hT ha t x).const_mul eps)).deriv.trans (by ring)

theorem dx_xi_pert : dx (pert st c P0 rhob ell eps a b chi0).xi = fun t x => eps * dx a t x := by
  funext t x
  exact ((hasDerivAt_const x (c * t)).add ((hX ha t x).const_mul eps)).deriv.trans (by ring)

omit ha in
include hb in
theorem dx_Phi_pert : dx (pert st c P0 rhob ell eps a b chi0).Phi = fun t x => eps * dx b t x := by
  funext t x
  exact ((hasDerivAt_const x P0).add ((hX hb t x).const_mul eps)).deriv.trans (by ring)

omit ha in
include hb in
theorem dxx_Phi_pert (t x : ℝ) : dx (dx (pert st c P0 rhob ell eps a b chi0).Phi) t x = eps * dx (dx b) t x := by
  rw [dx_Phi_pert hb]
  exact ((hX (Sm_dx hb) t x).const_mul eps).deriv

theorem psi_pert : psiF st sq (pert st c P0 rhob ell eps a b chi0)
    = fun t x => (P0 + st * c) + eps * p1 st a b t x + eps ^ 2 * q2 sq a t x := by
  funext t x
  simp only [psiF, psiG]
  rw [dt_xi_pert ha, dx_xi_pert ha]
  simp only [pert, p1, q2]
  ring

include hb in
theorem dx_psi_pert : dx (psiF st sq (pert st c P0 rhob ell eps a b chi0))
    = fun t x => eps * dx (p1 st a b) t x + eps ^ 2 * dx (q2 sq a) t x := by
  rw [psi_pert ha]
  exact dx_lin2 _ _ _ (Sm_p1 ha hb st) (Sm_q2 ha sq)

include hb hc in
theorem dx_chi_pert (t x : ℝ) :
    dx (pert st c P0 rhob ell eps a b chi0).chi t x = dx chi0 t x + (eps * ell) * dx (p1 st a b) t x :=
  ((hX hc t x).add ((hX (Sm_p1 ha hb st) t x).const_mul (eps * ell))).deriv

include hb hc in
theorem U_pert : UF st sq (pert st c P0 rhob ell eps a b chi0)
    = fun t x => 0 + (eps * (1 - ell)) * dx (p1 st a b) t x + eps ^ 2 * dx (q2 sq a) t x
        + (-1) * dx chi0 t x := by
  funext t x
  simp only [UF, dx_psi_pert ha hb, dx_chi_pert ha hb hc]
  ring

include hb hc in
theorem dxU_pert : dx (UF st sq (pert st c P0 rhob ell eps a b chi0))
    = fun t x => (eps * (1 - ell)) * dx (dx (p1 st a b)) t x + eps ^ 2 * dx (dx (q2 sq a)) t x
        + (-1) * dx (dx chi0) t x := by
  rw [U_pert ha hb hc]
  exact dx_lin3 _ _ _ _ (Sm_dx (Sm_p1 ha hb st)) (Sm_dx (Sm_q2 ha sq)) (Sm_dx hc)

include hb hc in
/-- the charge of the perturbed fields: N = N0 + eps n1 + eps^2 n2 (exact), when chi0_xx = 0 -/
theorem N_pert (hchi : ∀ t x, dx (dx chi0) t x = 0) : Nch st sq K mu (pert st c P0 rhob ell eps a b chi0)
    = fun t x => N0bg st K mu c P0 + eps * n1 ell K mu st a b t x + eps ^ 2 * n2 K mu sq a t x := by
  funext t x
  simp only [Nch, dxU_pert ha hb hc, psi_pert ha, hchi, N0bg, n1, n2]
  ring

/-- **J1, continuity (exact)**: resC = eps R1 + eps^2 R2 + eps^3 R3 with R1 = `L1C` (R0 = 0: the background solves
the continuity equation for every constant c, P0). -/
theorem J1_continuity (hb : Sm b) (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0) (t x : ℝ) :
    resC st sq K mu (pert st c P0 rhob ell eps a b chi0) t x
      = 0 + eps * L1C ell K mu st sq (N0bg st K mu c P0) a b t x + eps ^ 2 * R2C ell K mu st sq a b t x
        + eps ^ 3 * R3C K mu st sq a t x := by
  have hN := N_pert ha hb hc st sq K mu c P0 rhob ell eps hchi
  have hvN : (fun t x => vel st sq (pert st c P0 rhob ell eps a b chi0).xi t x
        * Nch st sq K mu (pert st c P0 rhob ell eps a b chi0) t x)
      = fun t x => 0 + (st * sq * eps * N0bg st K mu c P0) * dx a t x
          + (st * sq * eps ^ 2) * (dx a t x * n1 ell K mu st a b t x)
          + (st * sq * eps ^ 3) * (dx a t x * n2 K mu sq a t x) := by
    funext t x
    simp only [vel, dx_xi_pert ha, hN]
    ring
  have s1 : Sm (fun t x => dx a t x * n1 ell K mu st a b t x) := Sm_mul (Sm_dx ha) (Sm_n1 ha hb ell K mu st)
  have s2 : Sm (fun t x => dx a t x * n2 K mu sq a t x) := Sm_mul (Sm_dx ha) (Sm_n2 ha K mu sq)
  simp only [resC]
  rw [hvN, hN, dt_lin2 _ _ _ (Sm_n1 ha hb ell K mu st) (Sm_n2 ha K mu sq), dx_lin3 _ _ _ _ (Sm_dx ha) s1 s2]
  simp only [L1C, R2C, R3C]
  ring

/-- **J1, Poisson (exact)**: resP = (-rho_b - N0) + eps R1P + eps^2 (-n2), R1P = `L1P`. -/
theorem J1_poisson (hb : Sm b) (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0) (t x : ℝ) :
    resP st sq K mu (pert st c P0 rhob ell eps a b chi0) t x
      = (-rhob - N0bg st K mu c P0) + eps * L1P ell K mu st a b t x + eps ^ 2 * (-(n2 K mu sq a t x)) := by
  simp only [resP, dxx_Phi_pert hb, N_pert ha hb hc st sq K mu c P0 rhob ell eps hchi, L1P]
  simp only [pert]
  ring

/-- the Lagrangian's xi equation is s_t times the continuity residual (A6 `charge_velocity`, s_t^2 = 1) -/
theorem J1_EL_xi (hb : Sm b) (hc : Sm chi0) (hst : st ^ 2 = 1) (t x : ℝ) :
    ELgen1 (LagG st sq K mu) (pert st c P0 rhob ell eps a b chi0) t x
      = st * resC st sq K mu (pert st c P0 rhob ell eps a b chi0) t x := by
  have h := charge_velocity (SmF_pert ha hb hc st c P0 rhob ell eps) st sq K mu hst t x
  simp only [resC]
  rw [h]
  linear_combination (-(ELgen1 (LagG st sq K mu) (pert st c P0 rhob ell eps a b chi0) t x)) * hst

/-- the Lagrangian's Phi equation is the Poisson residual (A6 `phi_source_general`) -/
theorem J1_EL_Phi (hb : Sm b) (hc : Sm chi0) (t x : ℝ) :
    ELPhigen (LagG st sq K mu) (pert st c P0 rhob ell eps a b chi0) t x
      = resP st sq K mu (pert st c P0 rhob ell eps a b chi0) t x :=
  phi_source_general (SmF_pert ha hb hc st c P0 rhob ell eps) st sq K mu t x

/-- the Euler equation holds at every eps (A6 `dust_euler`): its R0, R1, R2 all vanish -/
theorem J1_euler (hb : Sm b) (hst : st ^ 2 = 1) (t x : ℝ) :
    dt (vel st sq (pert st c P0 rhob ell eps a b chi0).xi) t x
      + vel st sq (pert st c P0 rhob ell eps a b chi0).xi t x * dx (vel st sq (pert st c P0 rhob ell eps a b chi0).xi) t x
      - sq * (dx (psiG st sq (pert st c P0 rhob ell eps a b chi0).Phi (pert st c P0 rhob ell eps a b chi0).xi) t x
          - dx (pert st c P0 rhob ell eps a b chi0).Phi t x) = 0 := by
  have hP : Sm (pert st c P0 rhob ell eps a b chi0).Phi := Sm_add (Sm_const P0) (Sm_cmul eps hb)
  have hx : Sm (pert st c P0 rhob ell eps a b chi0).xi := Sm_add (Sm_ct c) (Sm_cmul eps ha)
  have h := dust_euler hP hx st sq hst t x
  linear_combination h

/-- the velocity is first order: v = eps s_t s_q a_x (background at rest) -/
theorem vel_pert (t x : ℝ) : vel st sq (pert st c P0 rhob ell eps a b chi0).xi t x = eps * (st * sq * dx a t x) := by
  simp only [vel, dx_xi_pert ha]; ring

end J1

/-- the background solves Poisson iff rho_b = -N0 (the uniform-source subtraction) -/
theorem background_poisson {chi0 : ℝ → ℝ → ℝ} (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0)
    (st sq K mu c P0 rhob ell t x : ℝ) :
    resP st sq K mu (pert st c P0 rhob ell 0 (fun _ _ => 0) (fun _ _ => 0) chi0) t x = 0
      ↔ rhob = -N0bg st K mu c P0 := by
  rw [J1_poisson (Sm_const 0) st sq K mu c P0 rhob ell 0 (Sm_const 0) hc hchi t x]
  constructor <;> intro h <;> linarith

/-- the background solves continuity (for every constants) -/
theorem background_continuity {chi0 : ℝ → ℝ → ℝ} (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0)
    (st sq K mu c P0 rhob ell t x : ℝ) :
    resC st sq K mu (pert st c P0 rhob ell 0 (fun _ _ => 0) (fun _ _ => 0) chi0) t x = 0 := by
  rw [J1_continuity (Sm_const 0) st sq K mu c P0 rhob ell 0 (Sm_const 0) hc hchi t x]; ring

/-- **R1 is the eps-derivative of the continuity residual at eps = 0** -/
theorem L1C_is_deriv {a b chi0 : ℝ → ℝ → ℝ} (ha : Sm a) (hb : Sm b) (hc : Sm chi0)
    (hchi : ∀ t x, dx (dx chi0) t x = 0) (st sq K mu c P0 rhob ell t x : ℝ) :
    deriv (fun eps => resC st sq K mu (pert st c P0 rhob ell eps a b chi0) t x) 0
      = L1C ell K mu st sq (N0bg st K mu c P0) a b t x := by
  have e : (fun eps => resC st sq K mu (pert st c P0 rhob ell eps a b chi0) t x)
      = fun eps => 0 + eps * L1C ell K mu st sq (N0bg st K mu c P0) a b t x + eps ^ 2 * R2C ell K mu st sq a b t x
          + eps ^ 3 * R3C K mu st sq a t x := by
    funext eps; exact J1_continuity ha st sq K mu c P0 rhob ell eps hb hc hchi t x
  rw [e]
  have h0 := ((((hasDerivAt_const (0 : ℝ) (0 : ℝ)).add ((hasDerivAt_id' (0 : ℝ)).mul_const
    (L1C ell K mu st sq (N0bg st K mu c P0) a b t x))).add
    ((hasDerivAt_pow 2 (0 : ℝ)).mul_const (R2C ell K mu st sq a b t x))).add
    ((hasDerivAt_pow 3 (0 : ℝ)).mul_const (R3C K mu st sq a t x)))
  exact (HasDerivAt.deriv (f := fun eps : ℝ => 0 + eps * L1C ell K mu st sq (N0bg st K mu c P0) a b t x
      + eps ^ 2 * R2C ell K mu st sq a b t x + eps ^ 3 * R3C K mu st sq a t x) h0).trans (by simp)

/-- **R1P is the eps-derivative of the Poisson residual at eps = 0** -/
theorem L1P_is_deriv {a b chi0 : ℝ → ℝ → ℝ} (ha : Sm a) (hb : Sm b) (hc : Sm chi0)
    (hchi : ∀ t x, dx (dx chi0) t x = 0) (st sq K mu c P0 rhob ell t x : ℝ) :
    deriv (fun eps => resP st sq K mu (pert st c P0 rhob ell eps a b chi0) t x) 0
      = L1P ell K mu st a b t x := by
  have e : (fun eps => resP st sq K mu (pert st c P0 rhob ell eps a b chi0) t x)
      = fun eps => (-rhob - N0bg st K mu c P0) + eps * L1P ell K mu st a b t x
          + eps ^ 2 * (-(n2 K mu sq a t x)) := by
    funext eps; exact J1_poisson ha st sq K mu c P0 rhob ell eps hb hc hchi t x
  rw [e]
  have h0 := (((hasDerivAt_const (0 : ℝ) (-rhob - N0bg st K mu c P0)).add ((hasDerivAt_id' (0 : ℝ)).mul_const
    (L1P ell K mu st a b t x))).add ((hasDerivAt_pow 2 (0 : ℝ)).mul_const (-(n2 K mu sq a t x))))
  exact (HasDerivAt.deriv (f := fun eps : ℝ => (-rhob - N0bg st K mu c P0) + eps * L1P ell K mu st a b t x
      + eps ^ 2 * (-(n2 K mu sq a t x))) h0).trans (by simp)

/-! ## 4. J2: travelling waves cos/sin(k x - w t) -/

/-- a real travelling wave C cos(k x - w t) + S sin(k x - w t) -/
def wv (k w C S : ℝ) : ℝ → ℝ → ℝ := fun t x => C * Real.cos (k * x - w * t) + S * Real.sin (k * x - w * t)

theorem dx_wv (k w C S : ℝ) : dx (wv k w C S) = wv k w (k * S) (-(k * C)) := by
  funext t x
  have hin : HasDerivAt (fun y => k * y - w * t) k x := by
    simpa using ((hasDerivAt_id' x).const_mul k).sub_const (w * t)
  have h := ((hin.cos).const_mul C).add ((hin.sin).const_mul S)
  exact h.deriv.trans (by simp only [wv]; ring)

theorem dt_wv (k w C S : ℝ) : dt (wv k w C S) = wv k w (-(w * S)) (w * C) := by
  funext t x
  have hin : HasDerivAt (fun s => k * x - w * s) (-w) t := by
    simpa using ((hasDerivAt_id' t).const_mul w).const_sub (k * x)
  have h := ((hin.cos).const_mul C).add ((hin.sin).const_mul S)
  exact h.deriv.trans (by simp only [wv]; ring)

theorem wv_zero_iff (k w C S : ℝ) (hk : k ≠ 0) : (∀ t x, wv k w C S t x = 0) ↔ C = 0 ∧ S = 0 := by
  constructor
  · intro h
    have h0 := h 0 0
    have e : k * (Real.pi / 2 / k) - w * 0 = Real.pi / 2 := by field_simp; ring
    have h1 : C * Real.cos (Real.pi / 2) + S * Real.sin (Real.pi / 2) = 0 := by
      have := h 0 (Real.pi / 2 / k); simp only [wv] at this; rwa [e] at this
    simp only [wv, mul_zero, sub_zero, Real.cos_zero, Real.sin_zero, mul_one] at h0
    rw [Real.cos_pi_div_two, Real.sin_pi_div_two] at h1
    exact ⟨by linarith, by linarith⟩
  · rintro ⟨rfl, rfl⟩ t x; simp [wv]

theorem Sm_wv (k w C S : ℝ) : Sm (wv k w C S) := by
  unfold Sm unc wv
  have hθ : ContDiff ℝ ∞ (fun p : ℝ × ℝ => k * p.2 - w * p.1) :=
    (contDiff_const.mul contDiff_snd).sub (contDiff_const.mul contDiff_fst)
  exact (contDiff_const.mul (Real.contDiff_cos.comp hθ)).add (contDiff_const.mul (Real.contDiff_sin.comp hθ))

/-- M = (1 - ell) k^2 + mu^2 -/
def Mℓ (ell k mu : ℝ) : ℝ := (1 - ell) * k ^ 2 + mu ^ 2

theorem p1_wv (st k w A1 A2 B1 B2 : ℝ) :
    p1 st (wv k w A1 A2) (wv k w B1 B2) = wv k w (B1 - st * w * A2) (B2 + st * w * A1) := by
  funext t x; simp only [p1, dt_wv]; simp only [wv]; ring

theorem n1_wv (ell K mu st k w A1 A2 B1 B2 : ℝ) :
    n1 ell K mu st (wv k w A1 A2) (wv k w B1 B2)
      = wv k w (-(Mℓ ell k mu * (B1 - st * w * A2)) / K) (-(Mℓ ell k mu * (B2 + st * w * A1)) / K) := by
  unfold n1; rw [p1_wv, dx_wv, dx_wv]
  funext t x; simp only [wv, Mℓ]; ring

/-- the linearised continuity operator on a travelling wave -/
theorem L1C_wv (ell K mu st sq N0 k w A1 A2 B1 B2 : ℝ) (hK : K ≠ 0) :
    L1C ell K mu st sq N0 (wv k w A1 A2) (wv k w B1 B2)
      = wv k w ((w * Mℓ ell k mu * (B2 + st * w * A1) - K * (st * sq * N0 * k ^ 2 * A1)) / K)
          ((-(w * Mℓ ell k mu * (B1 - st * w * A2)) - K * (st * sq * N0 * k ^ 2 * A2)) / K) := by
  unfold L1C; rw [n1_wv, dt_wv, dx_wv, dx_wv]
  funext t x; simp only [wv]
  field_simp; ring

/-- the linearised Poisson operator on a travelling wave -/
theorem L1P_wv (ell K mu st k w A1 A2 B1 B2 : ℝ) :
    L1P ell K mu st (wv k w A1 A2) (wv k w B1 B2)
      = wv k w ((Mℓ ell k mu * (B1 - st * w * A2) - k ^ 2 * B1) / K)
          ((Mℓ ell k mu * (B2 + st * w * A1) - k ^ 2 * B2) / K) := by
  unfold L1P; rw [n1_wv, dx_wv, dx_wv]
  funext t x; simp only [wv]; ring

/-- the explicit linear system of a travelling wave (four real equations in A1, A2, B1, B2) -/
def WaveSys (ell K mu st sq N0 k w A1 A2 B1 B2 : ℝ) : Prop :=
  w * Mℓ ell k mu * (B2 + st * w * A1) - K * (st * sq * N0 * k ^ 2 * A1) = 0 ∧
  -(w * Mℓ ell k mu * (B1 - st * w * A2)) - K * (st * sq * N0 * k ^ 2 * A2) = 0 ∧
  Mℓ ell k mu * (B1 - st * w * A2) - k ^ 2 * B1 = 0 ∧
  Mℓ ell k mu * (B2 + st * w * A1) - k ^ 2 * B2 = 0

/-- **J2 (travelling waves)**: R1 = 0 and R1P = 0 for all (t, x) iff the linear system holds -/
theorem J2_wave_iff (ell K mu st sq N0 k w A1 A2 B1 B2 : ℝ) (hk : k ≠ 0) (hK : K ≠ 0) :
    ((∀ t x, L1C ell K mu st sq N0 (wv k w A1 A2) (wv k w B1 B2) t x = 0) ∧
      (∀ t x, L1P ell K mu st (wv k w A1 A2) (wv k w B1 B2) t x = 0))
      ↔ WaveSys ell K mu st sq N0 k w A1 A2 B1 B2 := by
  rw [L1C_wv (hK := hK), L1P_wv, wv_zero_iff _ _ _ _ hk, wv_zero_iff _ _ _ _ hk]
  simp only [WaveSys, div_eq_zero_iff, hK, or_false]
  tauto

/-- **J2 (travelling waves), elimination**: a non-trivial real solution exists iff
w^2 M = -(s_q K N0 (M - k^2)). -/
theorem wave_disp (ell K mu st sq N0 k w : ℝ) (hk : k ≠ 0) (hst : st ^ 2 = 1) (hMk : Mℓ ell k mu - k ^ 2 ≠ 0) :
    (∃ A1 A2 B1 B2 : ℝ, ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧ WaveSys ell K mu st sq N0 k w A1 A2 B1 B2)
      ↔ w ^ 2 * Mℓ ell k mu = -(sq * K * N0 * (Mℓ ell k mu - k ^ 2)) := by
  set M := Mℓ ell k mu with hM
  have hst0 : st ≠ 0 := by rintro rfl; norm_num at hst
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  constructor
  · rintro ⟨A1, A2, B1, B2, hnt, e1, e2, e3, e4⟩
    rw [← hM] at e1 e2 e3 e4
    by_contra hD
    have hD' : w ^ 2 * M + sq * K * N0 * (M - k ^ 2) ≠ 0 := fun h => hD (by linear_combination h)
    have q1 : st * k ^ 2 * A1 * (w ^ 2 * M + sq * K * N0 * (M - k ^ 2)) = 0 := by
      linear_combination -(M - k ^ 2) * e1 + w * M * e4
    have q2 : st * k ^ 2 * A2 * (w ^ 2 * M + sq * K * N0 * (M - k ^ 2)) = 0 := by
      linear_combination -(M - k ^ 2) * e2 - w * M * e3
    have hA1 : A1 = 0 := by
      rcases mul_eq_zero.1 q1 with h | h
      · rcases mul_eq_zero.1 h with h | h
        · rcases mul_eq_zero.1 h with h | h
          · exact absurd h hst0
          · exact absurd h hk2
        · exact h
      · exact absurd h hD'
    have hA2 : A2 = 0 := by
      rcases mul_eq_zero.1 q2 with h | h
      · rcases mul_eq_zero.1 h with h | h
        · rcases mul_eq_zero.1 h with h | h
          · exact absurd h hst0
          · exact absurd h hk2
        · exact h
      · exact absurd h hD'
    subst hA1; subst hA2
    have hB1 : B1 = 0 := by
      have : (M - k ^ 2) * B1 = 0 := by linear_combination e3
      rcases mul_eq_zero.1 this with h | h
      · exact absurd h hMk
      · exact h
    have hB2 : B2 = 0 := by
      have : (M - k ^ 2) * B2 = 0 := by linear_combination e4
      rcases mul_eq_zero.1 this with h | h
      · exact absurd h hMk
      · exact h
    exact hnt ⟨rfl, rfl, hB1, hB2⟩
  · intro hrel
    have hkM : k ^ 2 - M ≠ 0 := fun h => hMk (by linear_combination -h)
    refine ⟨1, 0, 0, M * st * w / (k ^ 2 - M), fun h => one_ne_zero h.1, ?_⟩
    simp only [WaveSys]; rw [← hM]
    refine ⟨?_, ?_, ?_, ?_⟩
    · have e : M * st * w / (k ^ 2 - M) + st * w * 1 = st * w * k ^ 2 / (k ^ 2 - M) := by
        field_simp; ring
      rw [e]
      field_simp
      linear_combination (st * k ^ 2) * hrel
    · ring
    · ring
    · field_simp; ring

/-! ## 5. J2: growing modes exp(gamma t) cos/sin(k x) (real w gives W2 = w^2 >= 0 only) -/

/-- a real growing (gamma > 0) or decaying mode exp(gamma t) (C cos(k x) + S sin(k x)) -/
def gv (k γ C S : ℝ) : ℝ → ℝ → ℝ := fun t x => Real.exp (γ * t) * (C * Real.cos (k * x) + S * Real.sin (k * x))

theorem dx_gv (k γ C S : ℝ) : dx (gv k γ C S) = gv k γ (k * S) (-(k * C)) := by
  funext t x
  have hin : HasDerivAt (fun y => k * y) k x := by simpa using (hasDerivAt_id' x).const_mul k
  have h := (((hin.cos).const_mul C).add ((hin.sin).const_mul S)).const_mul (Real.exp (γ * t))
  exact h.deriv.trans (by simp only [gv]; ring)

theorem dt_gv (k γ C S : ℝ) : dt (gv k γ C S) = gv k γ (γ * C) (γ * S) := by
  funext t x
  have hin : HasDerivAt (fun s => γ * s) γ t := by simpa using (hasDerivAt_id' t).const_mul γ
  have h := (hin.exp).mul_const (C * Real.cos (k * x) + S * Real.sin (k * x))
  exact h.deriv.trans (by simp only [gv]; ring)

theorem gv_zero_iff (k γ C S : ℝ) (hk : k ≠ 0) : (∀ t x, gv k γ C S t x = 0) ↔ C = 0 ∧ S = 0 := by
  constructor
  · intro h
    have h0 := h 0 0
    have e : k * (Real.pi / 2 / k) = Real.pi / 2 := by field_simp
    have h1 : Real.exp (γ * 0) * (C * Real.cos (Real.pi / 2) + S * Real.sin (Real.pi / 2)) = 0 := by
      have := h 0 (Real.pi / 2 / k); simp only [gv] at this; rwa [e] at this
    simp only [gv, mul_zero, Real.exp_zero, Real.cos_zero, Real.sin_zero, mul_one, add_zero, one_mul] at h0
    rw [Real.cos_pi_div_two, Real.sin_pi_div_two, mul_zero, Real.exp_zero] at h1
    exact ⟨h0, by linarith⟩
  · rintro ⟨rfl, rfl⟩ t x; simp [gv]

theorem Sm_gv (k γ C S : ℝ) : Sm (gv k γ C S) := by
  unfold Sm unc gv
  have hθ : ContDiff ℝ ∞ (fun p : ℝ × ℝ => k * p.2) := contDiff_const.mul contDiff_snd
  exact (Real.contDiff_exp.comp (contDiff_const.mul contDiff_fst)).mul
    ((contDiff_const.mul (Real.contDiff_cos.comp hθ)).add (contDiff_const.mul (Real.contDiff_sin.comp hθ)))

theorem p1_gv (st k γ A1 A2 B1 B2 : ℝ) :
    p1 st (gv k γ A1 A2) (gv k γ B1 B2) = gv k γ (B1 + st * γ * A1) (B2 + st * γ * A2) := by
  funext t x; simp only [p1, dt_gv]; simp only [gv]; ring

theorem n1_gv (ell K mu st k γ A1 A2 B1 B2 : ℝ) :
    n1 ell K mu st (gv k γ A1 A2) (gv k γ B1 B2)
      = gv k γ (-(Mℓ ell k mu * (B1 + st * γ * A1)) / K) (-(Mℓ ell k mu * (B2 + st * γ * A2)) / K) := by
  unfold n1; rw [p1_gv, dx_gv, dx_gv]
  funext t x; simp only [gv, Mℓ]; ring

theorem L1C_gv (ell K mu st sq N0 k γ A1 A2 B1 B2 : ℝ) (hK : K ≠ 0) :
    L1C ell K mu st sq N0 (gv k γ A1 A2) (gv k γ B1 B2)
      = gv k γ ((-(γ * Mℓ ell k mu * (B1 + st * γ * A1)) - K * (st * sq * N0 * k ^ 2 * A1)) / K)
          ((-(γ * Mℓ ell k mu * (B2 + st * γ * A2)) - K * (st * sq * N0 * k ^ 2 * A2)) / K) := by
  unfold L1C; rw [n1_gv, dt_gv, dx_gv, dx_gv]
  funext t x; simp only [gv]
  field_simp; ring

theorem L1P_gv (ell K mu st k γ A1 A2 B1 B2 : ℝ) :
    L1P ell K mu st (gv k γ A1 A2) (gv k γ B1 B2)
      = gv k γ ((Mℓ ell k mu * (B1 + st * γ * A1) - k ^ 2 * B1) / K)
          ((Mℓ ell k mu * (B2 + st * γ * A2) - k ^ 2 * B2) / K) := by
  unfold L1P; rw [n1_gv, dx_gv, dx_gv]
  funext t x; simp only [gv]; ring

/-- the explicit linear system of a growing mode -/
def GrowSys (ell K mu st sq N0 k γ A1 A2 B1 B2 : ℝ) : Prop :=
  -(γ * Mℓ ell k mu * (B1 + st * γ * A1)) - K * (st * sq * N0 * k ^ 2 * A1) = 0 ∧
  -(γ * Mℓ ell k mu * (B2 + st * γ * A2)) - K * (st * sq * N0 * k ^ 2 * A2) = 0 ∧
  Mℓ ell k mu * (B1 + st * γ * A1) - k ^ 2 * B1 = 0 ∧
  Mℓ ell k mu * (B2 + st * γ * A2) - k ^ 2 * B2 = 0

/-- **J2 (growing modes)**: R1 = 0 and R1P = 0 for all (t, x) iff the linear system holds -/
theorem J2_growth_iff (ell K mu st sq N0 k γ A1 A2 B1 B2 : ℝ) (hk : k ≠ 0) (hK : K ≠ 0) :
    ((∀ t x, L1C ell K mu st sq N0 (gv k γ A1 A2) (gv k γ B1 B2) t x = 0) ∧
      (∀ t x, L1P ell K mu st (gv k γ A1 A2) (gv k γ B1 B2) t x = 0))
      ↔ GrowSys ell K mu st sq N0 k γ A1 A2 B1 B2 := by
  rw [L1C_gv (hK := hK), L1P_gv, gv_zero_iff _ _ _ _ hk, gv_zero_iff _ _ _ _ hk]
  simp only [GrowSys, div_eq_zero_iff, hK, or_false]
  tauto

/-- **J2 (growing modes), elimination**: a non-trivial real solution exists iff
(-gamma^2) M = -(s_q K N0 (M - k^2)). -/
theorem growth_disp (ell K mu st sq N0 k γ : ℝ) (hk : k ≠ 0) (hst : st ^ 2 = 1) (hMk : Mℓ ell k mu - k ^ 2 ≠ 0) :
    (∃ A1 A2 B1 B2 : ℝ, ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧ GrowSys ell K mu st sq N0 k γ A1 A2 B1 B2)
      ↔ (-γ ^ 2) * Mℓ ell k mu = -(sq * K * N0 * (Mℓ ell k mu - k ^ 2)) := by
  set M := Mℓ ell k mu with hM
  have hst0 : st ≠ 0 := by rintro rfl; norm_num at hst
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  constructor
  · rintro ⟨A1, A2, B1, B2, hnt, e1, e2, e3, e4⟩
    rw [← hM] at e1 e2 e3 e4
    by_contra hD
    have hD' : (-γ ^ 2) * M + sq * K * N0 * (M - k ^ 2) ≠ 0 := fun h => hD (by linear_combination h)
    have q1 : st * k ^ 2 * A1 * ((-γ ^ 2) * M + sq * K * N0 * (M - k ^ 2)) = 0 := by
      linear_combination -(M - k ^ 2) * e1 - γ * M * e3
    have q2 : st * k ^ 2 * A2 * ((-γ ^ 2) * M + sq * K * N0 * (M - k ^ 2)) = 0 := by
      linear_combination -(M - k ^ 2) * e2 - γ * M * e4
    have hA1 : A1 = 0 := by
      rcases mul_eq_zero.1 q1 with h | h
      · rcases mul_eq_zero.1 h with h | h
        · rcases mul_eq_zero.1 h with h | h
          · exact absurd h hst0
          · exact absurd h hk2
        · exact h
      · exact absurd h hD'
    have hA2 : A2 = 0 := by
      rcases mul_eq_zero.1 q2 with h | h
      · rcases mul_eq_zero.1 h with h | h
        · rcases mul_eq_zero.1 h with h | h
          · exact absurd h hst0
          · exact absurd h hk2
        · exact h
      · exact absurd h hD'
    subst hA1; subst hA2
    have hB1 : B1 = 0 := by
      have : (M - k ^ 2) * B1 = 0 := by linear_combination e3
      rcases mul_eq_zero.1 this with h | h
      · exact absurd h hMk
      · exact h
    have hB2 : B2 = 0 := by
      have : (M - k ^ 2) * B2 = 0 := by linear_combination e4
      rcases mul_eq_zero.1 this with h | h
      · exact absurd h hMk
      · exact h
    exact hnt ⟨rfl, rfl, hB1, hB2⟩
  · intro hrel
    have hkM : k ^ 2 - M ≠ 0 := fun h => hMk (by linear_combination -h)
    refine ⟨1, 0, M * st * γ / (k ^ 2 - M), 0, fun h => one_ne_zero h.1, ?_⟩
    simp only [GrowSys]; rw [← hM]
    refine ⟨?_, ?_, ?_, ?_⟩
    · have e : M * st * γ / (k ^ 2 - M) + st * γ * 1 = st * γ * k ^ 2 / (k ^ 2 - M) := by
        field_simp; ring
      rw [e]
      field_simp
      linear_combination (st * k ^ 2) * hrel
    · ring
    · field_simp; ring
    · ring

/-! ## 6. J3: the join to A6 and the composed theorem -/

/-- with chi frozen (ell = 0), M = k^2 + mu^2 and M - k^2 = mu^2: the derived relation is exactly A6's hypothesis
of `jeans_iff_sq_plus` with sigma = 1 -/
theorem disp_is_A6_hyp (K mu sq N0 k W2 : ℝ) :
    W2 * Mℓ 0 k mu = -(sq * K * N0 * (Mℓ 0 k mu - k ^ 2))
      ↔ W2 * (k ^ 2 + mu ^ 2) = -(sq * 1 * K * N0 * mu ^ 2) := by
  simp only [Mℓ]; constructor <;> intro h <;> linear_combination h

/-- the first-order residuals of A6's equations vanish for the travelling-wave perturbation iff the wave system -/
theorem first_order_wave {chi0 : ℝ → ℝ → ℝ} (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0)
    (st sq K mu c P0 rhob ell k w A1 A2 B1 B2 : ℝ) (hk : k ≠ 0) (hK : K ≠ 0) :
    (∀ t x, deriv (fun eps => resC st sq K mu (pert st c P0 rhob ell eps (wv k w A1 A2) (wv k w B1 B2) chi0) t x) 0 = 0
      ∧ deriv (fun eps => resP st sq K mu (pert st c P0 rhob ell eps (wv k w A1 A2) (wv k w B1 B2) chi0) t x) 0 = 0)
      ↔ WaveSys ell K mu st sq (N0bg st K mu c P0) k w A1 A2 B1 B2 := by
  rw [← J2_wave_iff _ _ _ _ _ _ _ _ _ _ _ _ hk hK]
  simp only [L1C_is_deriv (Sm_wv k w A1 A2) (Sm_wv k w B1 B2) hc hchi,
    L1P_is_deriv (Sm_wv k w A1 A2) (Sm_wv k w B1 B2) hc hchi]
  exact ⟨fun h => ⟨fun t x => (h t x).1, fun t x => (h t x).2⟩, fun h t x => ⟨h.1 t x, h.2 t x⟩⟩

/-- the first-order residuals vanish for the growing-mode perturbation iff the growth system -/
theorem first_order_growth {chi0 : ℝ → ℝ → ℝ} (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0)
    (st sq K mu c P0 rhob ell k γ A1 A2 B1 B2 : ℝ) (hk : k ≠ 0) (hK : K ≠ 0) :
    (∀ t x, deriv (fun eps => resC st sq K mu (pert st c P0 rhob ell eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0
      ∧ deriv (fun eps => resP st sq K mu (pert st c P0 rhob ell eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0)
      ↔ GrowSys ell K mu st sq (N0bg st K mu c P0) k γ A1 A2 B1 B2 := by
  rw [← J2_growth_iff _ _ _ _ _ _ _ _ _ _ _ _ hk hK]
  simp only [L1C_is_deriv (Sm_gv k γ A1 A2) (Sm_gv k γ B1 B2) hc hchi,
    L1P_is_deriv (Sm_gv k γ A1 A2) (Sm_gv k γ B1 B2) hc hchi]
  exact ⟨fun h => ⟨fun t x => (h t x).1, fun t x => (h t x).2⟩, fun h t x => ⟨h.1 t x, h.2 t x⟩⟩

/-- a non-trivial growing mode solving R1 = 0 (law part kept, chi frozen) obeys A6's hypothesis with W2 = -gamma^2,
and then W2 < 0 iff s_q = +1 (A6 `jeans_iff_sq_plus`, sigma = 1) -/
theorem jeans_growth_sign (K mu st sq N0 k γ A1 A2 B1 B2 : ℝ) (hk : k ≠ 0) (hK : 0 < K) (hmu : mu ≠ 0)
    (hN : 0 < N0) (hst : st ^ 2 = 1) (hsq : sq = 1 ∨ sq = -1)
    (hnt : ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0)) (h : GrowSys 0 K mu st sq N0 k γ A1 A2 B1 B2) :
    (-γ ^ 2 < 0 ↔ sq = 1) := by
  have hMk : Mℓ 0 k mu - k ^ 2 ≠ 0 := by simp only [Mℓ]; ring_nf; exact pow_ne_zero 2 hmu
  have hrel := (growth_disp 0 K mu st sq N0 k γ hk hst hMk).1 ⟨A1, A2, B1, B2, hnt, h⟩
  exact jeans_iff_sq_plus (-γ ^ 2) k mu K N0 sq 1 ((disp_is_A6_hyp K mu sq N0 k _).1 hrel) hK hmu
    (by simpa using hN) hsq

/-- **J3, the composed theorem (no dispersion hypothesis)**. A6's system (continuity, Poisson, Euler) about the
uniform background xi0 = c t, Phi0 = P0 with charge N0 = N0bg > 0, rho_b = -N0 (the uniform-source subtraction,
an assumption), chi frozen (ell = 0, chi0_xx = 0), K > 0, mu != 0, s_t^2 = 1, s_q = +-1, k != 0:
(i) the background solves both equations; (ii) a non-trivial growing mode exp(gamma t) (cos, sin)(k x) with
gamma != 0 solves the first-order equations iff s_q = +1 (the covariant composite); (iii) a non-trivial travelling
wave cos/sin(k x - w t) solves them iff s_q = -1 (the slipped composite oscillates). -/
theorem jeans_derived {chi0 : ℝ → ℝ → ℝ} (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0)
    (st sq K mu c P0 rhob k : ℝ) (hst : st ^ 2 = 1) (hsq : sq = 1 ∨ sq = -1) (hK : 0 < K) (hmu : mu ≠ 0)
    (hN : 0 < N0bg st K mu c P0) (hsub : rhob = -N0bg st K mu c P0) (hk : k ≠ 0) :
    (∀ t x, resC st sq K mu (pert st c P0 rhob 0 0 (fun _ _ => 0) (fun _ _ => 0) chi0) t x = 0
        ∧ resP st sq K mu (pert st c P0 rhob 0 0 (fun _ _ => 0) (fun _ _ => 0) chi0) t x = 0) ∧
    ((∃ γ A1 A2 B1 B2 : ℝ, γ ≠ 0 ∧ ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧
        ∀ t x, deriv (fun eps => resC st sq K mu (pert st c P0 rhob 0 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0
          ∧ deriv (fun eps => resP st sq K mu (pert st c P0 rhob 0 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0)
      ↔ sq = 1) ∧
    ((∃ w A1 A2 B1 B2 : ℝ, ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧
        ∀ t x, deriv (fun eps => resC st sq K mu (pert st c P0 rhob 0 eps (wv k w A1 A2) (wv k w B1 B2) chi0) t x) 0 = 0
          ∧ deriv (fun eps => resP st sq K mu (pert st c P0 rhob 0 eps (wv k w A1 A2) (wv k w B1 B2) chi0) t x) 0 = 0)
      ↔ sq = -1) := by
  set N0 := N0bg st K mu c P0 with hN0
  have hK0 : K ≠ 0 := hK.ne'
  have hMk : Mℓ 0 k mu - k ^ 2 ≠ 0 := by simp only [Mℓ]; ring_nf; exact pow_ne_zero 2 hmu
  have hM : Mℓ 0 k mu = k ^ 2 + mu ^ 2 := by simp only [Mℓ]; ring
  have hM0 : 0 < k ^ 2 + mu ^ 2 := by positivity
  have hmu2 : 0 < mu ^ 2 := by positivity
  have hX : 0 < K * N0 * mu ^ 2 / (k ^ 2 + mu ^ 2) := by positivity
  refine ⟨fun t x => ⟨background_continuity hc hchi st sq K mu c P0 rhob 0 t x,
    (background_poisson hc hchi st sq K mu c P0 rhob 0 t x).2 hsub⟩, ?_, ?_⟩
  · constructor
    · rintro ⟨γ, A1, A2, B1, B2, hγ, hnt, h⟩
      have hG := (first_order_growth hc hchi st sq K mu c P0 rhob 0 k γ A1 A2 B1 B2 hk hK0).1 h
      have := jeans_growth_sign K mu st sq N0 k γ A1 A2 B1 B2 hk hK hmu hN hst hsq hnt hG
      exact this.1 (by have : 0 < γ ^ 2 := by positivity
                       linarith)
    · intro h1
      set γ := Real.sqrt (K * N0 * mu ^ 2 / (k ^ 2 + mu ^ 2)) with hγdef
      have hγ2 : γ ^ 2 = K * N0 * mu ^ 2 / (k ^ 2 + mu ^ 2) := Real.sq_sqrt hX.le
      have hγ : γ ≠ 0 := by
        intro h0; rw [h0] at hγ2; linarith
      have hrel : (-γ ^ 2) * Mℓ 0 k mu = -(sq * K * N0 * (Mℓ 0 k mu - k ^ 2)) := by
        rw [hγ2, hM, h1]; field_simp; ring
      obtain ⟨A1, A2, B1, B2, hnt, hs⟩ := (growth_disp 0 K mu st sq N0 k γ hk hst hMk).2 hrel
      exact ⟨γ, A1, A2, B1, B2, hγ, hnt,
        (first_order_growth hc hchi st sq K mu c P0 rhob 0 k γ A1 A2 B1 B2 hk hK0).2 hs⟩
  · constructor
    · rintro ⟨w, A1, A2, B1, B2, hnt, h⟩
      have hW := (first_order_wave hc hchi st sq K mu c P0 rhob 0 k w A1 A2 B1 B2 hk hK0).1 h
      have hrel := (wave_disp 0 K mu st sq N0 k w hk hst hMk).1 ⟨A1, A2, B1, B2, hnt, hW⟩
      have hj := jeans_iff_sq_plus (w ^ 2) k mu K N0 sq 1 ((disp_is_A6_hyp K mu sq N0 k _).1 hrel) hK hmu
        (by simpa using hN) hsq
      rcases hsq with h1 | h1
      · exfalso
        have := hj.2 h1
        nlinarith [sq_nonneg w]
      · exact h1
    · intro h1
      set w := Real.sqrt (K * N0 * mu ^ 2 / (k ^ 2 + mu ^ 2)) with hwdef
      have hw2 : w ^ 2 = K * N0 * mu ^ 2 / (k ^ 2 + mu ^ 2) := Real.sq_sqrt hX.le
      have hrel : w ^ 2 * Mℓ 0 k mu = -(sq * K * N0 * (Mℓ 0 k mu - k ^ 2)) := by
        rw [hw2, hM, h1]; field_simp; ring
      obtain ⟨A1, A2, B1, B2, hnt, hs⟩ := (wave_disp 0 K mu st sq N0 k w hk hst hMk).2 hrel
      exact ⟨w, A1, A2, B1, B2, hnt,
        (first_order_wave hc hchi st sq K mu c P0 rhob 0 k w A1 A2 B1 B2 hk hK0).2 hs⟩

/-! ## 7. J4: the Jeans scale -/

/-- **J4, chi frozen (ell = 0, s_q = +1)**: no sign crossover (W2 < 0 at every k), and the squared growth rate at k
is half its long-wave value exactly at k^2 = mu^2, for every N0 > 0 (the scale is mu, independent of N0). -/
theorem rate_half_at_mu (K mu N0 k W2 W0 : ℝ) (hK : 0 < K) (hmu : mu ≠ 0) (hN : 0 < N0)
    (h : W2 * (k ^ 2 + mu ^ 2) = -(1 * 1 * K * N0 * mu ^ 2)) (h0 : W0 * (0 ^ 2 + mu ^ 2) = -(1 * 1 * K * N0 * mu ^ 2)) :
    W2 < 0 ∧ W0 = -(K * N0) ∧ (W2 = W0 / 2 ↔ k ^ 2 = mu ^ 2) := by
  have hmu2 : 0 < mu ^ 2 := by positivity
  have hM : 0 < k ^ 2 + mu ^ 2 := by positivity
  have hW0 : W0 = -(K * N0) := by
    have : (W0 + K * N0) * mu ^ 2 = 0 := by linear_combination h0
    rcases mul_eq_zero.1 this with h1 | h1
    · linarith
    · exact absurd h1 hmu2.ne'
  refine ⟨(jeans_iff_sq_plus W2 k mu K N0 1 1 h hK hmu (by simpa using hN) (Or.inl rfl)).2 rfl, hW0, ?_⟩
  rw [hW0]
  have hKN : 0 < K * N0 := mul_pos hK hN
  constructor
  · intro hw
    rw [hw] at h
    have : (K * N0) * (k ^ 2 - mu ^ 2) = 0 := by linear_combination (-2) * h
    rcases mul_eq_zero.1 this with h1 | h1
    · exact absurd h1 hKN.ne'
    · linarith
  · intro hk
    rw [hk] at h
    have : (W2 + K * N0 / 2) * (2 * mu ^ 2) = 0 := by linear_combination h
    rcases mul_eq_zero.1 this with h1 | h1
    · linarith
    · linarith

/-- **J4, chi locked (ell = 1, the law part's linear term cancels, s_q = +1)**: for k^2 != mu^2, a non-trivial
growing mode solves the first-order equations of A6's system iff k^2 < mu^2, for every background with N0 > 0: the
Jeans wavenumber is mu, independent of N0. -/
theorem jeans_locked {chi0 : ℝ → ℝ → ℝ} (hc : Sm chi0) (hchi : ∀ t x, dx (dx chi0) t x = 0)
    (st K mu c P0 rhob k : ℝ) (hst : st ^ 2 = 1) (hK : 0 < K) (hmu : mu ≠ 0)
    (hN : 0 < N0bg st K mu c P0) (hk : k ≠ 0) (hkmu : k ^ 2 ≠ mu ^ 2) :
    (∃ γ A1 A2 B1 B2 : ℝ, γ ≠ 0 ∧ ¬(A1 = 0 ∧ A2 = 0 ∧ B1 = 0 ∧ B2 = 0) ∧
        ∀ t x, deriv (fun eps => resC st 1 K mu (pert st c P0 rhob 1 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0
          ∧ deriv (fun eps => resP st 1 K mu (pert st c P0 rhob 1 eps (gv k γ A1 A2) (gv k γ B1 B2) chi0) t x) 0 = 0)
      ↔ k ^ 2 < mu ^ 2 := by
  set N0 := N0bg st K mu c P0 with hN0
  have hK0 : K ≠ 0 := hK.ne'
  have hM : Mℓ 1 k mu = mu ^ 2 := by simp only [Mℓ]; ring
  have hMk : Mℓ 1 k mu - k ^ 2 ≠ 0 := by rw [hM]; exact sub_ne_zero.2 (Ne.symm hkmu)
  have hmu2 : 0 < mu ^ 2 := by positivity
  have hKN : 0 < K * N0 := mul_pos hK hN
  constructor
  · rintro ⟨γ, A1, A2, B1, B2, hγ, hnt, h⟩
    have hG := (first_order_growth hc hchi st 1 K mu c P0 rhob 1 k γ A1 A2 B1 B2 hk hK0).1 h
    have hrel := (growth_disp 1 K mu st 1 N0 k γ hk hst hMk).1 ⟨A1, A2, B1, B2, hnt, hG⟩
    rw [hM] at hrel
    have hγ2 : 0 < γ ^ 2 := by positivity
    by_contra hlt
    have hle : mu ^ 2 ≤ k ^ 2 := not_lt.1 hlt
    nlinarith [mul_nonneg hKN.le (sub_nonneg.2 hle)]
  · intro hlt
    have hX : 0 < K * N0 * (mu ^ 2 - k ^ 2) / mu ^ 2 := by
      have : 0 < mu ^ 2 - k ^ 2 := by linarith
      positivity
    set γ := Real.sqrt (K * N0 * (mu ^ 2 - k ^ 2) / mu ^ 2) with hγdef
    have hγ2 : γ ^ 2 = K * N0 * (mu ^ 2 - k ^ 2) / mu ^ 2 := Real.sq_sqrt hX.le
    have hγ : γ ≠ 0 := by intro h0; rw [h0] at hγ2; linarith
    have hrel : (-γ ^ 2) * Mℓ 1 k mu = -(1 * K * N0 * (Mℓ 1 k mu - k ^ 2)) := by
      rw [hγ2, hM]; field_simp
    obtain ⟨A1, A2, B1, B2, hnt, hs⟩ := (growth_disp 1 K mu st 1 N0 k γ hk hst hMk).2 hrel
    exact ⟨γ, A1, A2, B1, B2, hγ, hnt,
      (first_order_growth hc hchi st 1 K mu c P0 rhob 1 k γ A1 A2 B1 B2 hk hK0).2 hs⟩

end

end FPC1A12

/-! ## axioms -/
#print axioms FPC1A12.dx_lin2
#print axioms FPC1A12.dt_lin2
#print axioms FPC1A12.dx_lin3
#print axioms FPC1A12.p1
#print axioms FPC1A12.q2
#print axioms FPC1A12.N0bg
#print axioms FPC1A12.pert
#print axioms FPC1A12.n1
#print axioms FPC1A12.n2
#print axioms FPC1A12.L1C
#print axioms FPC1A12.R2C
#print axioms FPC1A12.R3C
#print axioms FPC1A12.L1P
#print axioms FPC1A12.resC
#print axioms FPC1A12.resP
#print axioms FPC1A12.Sm_const
#print axioms FPC1A12.Sm_p1
#print axioms FPC1A12.Sm_q2
#print axioms FPC1A12.Sm_n1
#print axioms FPC1A12.Sm_n2
#print axioms FPC1A12.Sm_ct
#print axioms FPC1A12.SmF_pert
#print axioms FPC1A12.dt_xi_pert
#print axioms FPC1A12.dx_xi_pert
#print axioms FPC1A12.dx_Phi_pert
#print axioms FPC1A12.dxx_Phi_pert
#print axioms FPC1A12.psi_pert
#print axioms FPC1A12.dx_psi_pert
#print axioms FPC1A12.dx_chi_pert
#print axioms FPC1A12.U_pert
#print axioms FPC1A12.dxU_pert
#print axioms FPC1A12.N_pert
#print axioms FPC1A12.J1_continuity
#print axioms FPC1A12.J1_poisson
#print axioms FPC1A12.J1_EL_xi
#print axioms FPC1A12.J1_EL_Phi
#print axioms FPC1A12.J1_euler
#print axioms FPC1A12.vel_pert
#print axioms FPC1A12.background_poisson
#print axioms FPC1A12.background_continuity
#print axioms FPC1A12.L1C_is_deriv
#print axioms FPC1A12.L1P_is_deriv
#print axioms FPC1A12.wv
#print axioms FPC1A12.dx_wv
#print axioms FPC1A12.dt_wv
#print axioms FPC1A12.wv_zero_iff
#print axioms FPC1A12.Sm_wv
#print axioms FPC1A12.Mℓ
#print axioms FPC1A12.p1_wv
#print axioms FPC1A12.n1_wv
#print axioms FPC1A12.L1C_wv
#print axioms FPC1A12.L1P_wv
#print axioms FPC1A12.WaveSys
#print axioms FPC1A12.J2_wave_iff
#print axioms FPC1A12.wave_disp
#print axioms FPC1A12.gv
#print axioms FPC1A12.dx_gv
#print axioms FPC1A12.dt_gv
#print axioms FPC1A12.gv_zero_iff
#print axioms FPC1A12.Sm_gv
#print axioms FPC1A12.p1_gv
#print axioms FPC1A12.n1_gv
#print axioms FPC1A12.L1C_gv
#print axioms FPC1A12.L1P_gv
#print axioms FPC1A12.GrowSys
#print axioms FPC1A12.J2_growth_iff
#print axioms FPC1A12.growth_disp
#print axioms FPC1A12.disp_is_A6_hyp
#print axioms FPC1A12.first_order_wave
#print axioms FPC1A12.first_order_growth
#print axioms FPC1A12.jeans_growth_sign
#print axioms FPC1A12.jeans_derived
#print axioms FPC1A12.rate_half_at_mu
#print axioms FPC1A12.jeans_locked
