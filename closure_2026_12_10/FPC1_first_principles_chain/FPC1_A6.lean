import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/-!
# FPC1 addendum A6 — the clock composite's sign: does a positive charge fall into wells?

Lane FPC1 (closure_2026_12_10/FPC1_first_principles_chain/FROZEN_CRITERIA_A6.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

The composite is written with two signs, psi = Phi + s_t xi_t + s_q xi_x^2/2. ZBS2 line 67 / A4 use (s_t, s_q) = (-1, -1);
the weak-field expansion of the covariant clock scalar Q (QX17 section 1, tau = t + xi) gives -ln Q =
Phi - xi_t + xi_x^2/2, i.e. (s_t, s_q) = (-1, +1) (`fpc1_a6_expand.out`, Part A; cited, not formalised here).

Targets.
- G1 `dust_euler`: v := s_t s_q xi_x satisfies v_t + v v_x = s_q (psi_x - Phi_x) pointwise when s_t^2 = 1
  (`dust_euler_record`, `dust_euler_sq_plus`, `dust_euler_theta` corollaries).
- G2 `xi_EL_general`: for A4's Lagrangian with (s_t, s_q) (any reals), with EL_xi derived from jet partials obtained by
  `HasDerivAt` (A4's discipline, copied, not imported), EL_xi = s_t d_t N + s_q d_x(xi_x N), N = A4's charge
  (Lap(psi - chi) - mu_K^2 psi)/K; `phi_source_general`: EL_Phi = Lap Phi/K - rho_b - N for every (s_t, s_q).
  Hence with s_t^2 = 1 and v = s_t s_q xi_x: d_t N + d_x(v N) = s_t EL_xi (`charge_velocity`), and for the covariant
  composite (-1, +1): d_t N + d_x(-xi_x N) + EL_xi = 0 (`xi_conservation_covariant`).
  NOTE: the brief wrote this as d_t(s_t N) + d_x(s_q xi_x N) + EL_xi = 0. With A4's N (the Poisson source, sign +1)
  and A4's EL normalisation, the correct identity has EL_xi on the other side (EL_xi = d_t(s_t N) + d_x(s_q xi_x N));
  the two agree on shell (EL_xi = 0). A4's C1 is the case (-1, -1) of the correct form.
- G3 `disp_iff`: the linearised amplitude equations (plane wave exp i(kx - omega t)),
    omega n = k N0 v,  omega v = -k s_q (psi - Phi),  k^2 Phi = -sigma K n,  M psi = -sigma K n,
  have a non-trivial solution iff omega^2 M = -s_q sigma K N0 (M - k^2). With M = k^2 + mu^2 (law term kept, chi
  frozen): omega^2 (k^2 + mu^2) = -s_q sigma K N0 mu^2 (`disp_law_kept`); with M = mu^2 (law term absent):
  omega^2 mu^2 = s_q sigma K N0 (k^2 - mu^2) (`disp_law_absent`). `jeans_iff_sq_plus`: for sigma N0 > 0, K > 0,
  mu != 0: omega^2 < 0 iff s_q = +1.
-/

open scoped ContDiff


open scoped ContDiff

namespace FPC1A6

noncomputable section

/-! ## 1. Functions of (t, x): partial derivatives and smoothness -/

/-- the uncurried field -/
def unc (F : ℝ → ℝ → ℝ) : ℝ × ℝ → ℝ := fun p => F p.1 p.2

/-- a smooth field of (t, x) -/
def Sm (F : ℝ → ℝ → ℝ) : Prop := ContDiff ℝ ∞ (unc F)

/-- d_t at fixed x -/
noncomputable def dt (F : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x => deriv (fun s => F s x) t

/-- d_x at fixed t -/
noncomputable def dx (F : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x => deriv (fun y => F t y) x

theorem hasDerivAt_t_fderiv {F : ℝ → ℝ → ℝ} (h : Sm F) (t x : ℝ) :
    HasDerivAt (fun s => F s x) (fderiv ℝ (unc F) (t, x) (1, 0)) t := by
  have hd : HasFDerivAt (unc F) (fderiv ℝ (unc F) (t, x)) (t, x) :=
    ((h.differentiable (by simp)) (t, x)).hasFDerivAt
  have hc : HasDerivAt (fun s : ℝ => (s, x)) ((1 : ℝ), (0 : ℝ)) t :=
    (hasDerivAt_id t).prodMk (hasDerivAt_const t x)
  exact hd.comp_hasDerivAt t hc

theorem hasDerivAt_x_fderiv {F : ℝ → ℝ → ℝ} (h : Sm F) (t x : ℝ) :
    HasDerivAt (fun y => F t y) (fderiv ℝ (unc F) (t, x) (0, 1)) x := by
  have hd : HasFDerivAt (unc F) (fderiv ℝ (unc F) (t, x)) (t, x) :=
    ((h.differentiable (by simp)) (t, x)).hasFDerivAt
  have hc : HasDerivAt (fun y : ℝ => (t, y)) ((0 : ℝ), (1 : ℝ)) x :=
    (hasDerivAt_const x t).prodMk (hasDerivAt_id x)
  exact hd.comp_hasDerivAt x hc

theorem dt_fderiv {F : ℝ → ℝ → ℝ} (h : Sm F) (t x : ℝ) : dt F t x = fderiv ℝ (unc F) (t, x) (1, 0) :=
  (hasDerivAt_t_fderiv h t x).deriv

theorem dx_fderiv {F : ℝ → ℝ → ℝ} (h : Sm F) (t x : ℝ) : dx F t x = fderiv ℝ (unc F) (t, x) (0, 1) :=
  (hasDerivAt_x_fderiv h t x).deriv

/-- the t-derivative of a smooth field, as a `HasDerivAt` -/
theorem hT {F : ℝ → ℝ → ℝ} (h : Sm F) (t x : ℝ) : HasDerivAt (fun s => F s x) (dt F t x) t := by
  rw [dt_fderiv h]; exact hasDerivAt_t_fderiv h t x

/-- the x-derivative of a smooth field, as a `HasDerivAt` -/
theorem hX {F : ℝ → ℝ → ℝ} (h : Sm F) (t x : ℝ) : HasDerivAt (fun y => F t y) (dx F t x) x := by
  rw [dx_fderiv h]; exact hasDerivAt_x_fderiv h t x

theorem Sm_dt {F : ℝ → ℝ → ℝ} (h : Sm F) : Sm (dt F) := by
  have e : unc (dt F) = fun p => fderiv ℝ (unc F) p (1, 0) := by
    funext p; exact dt_fderiv h p.1 p.2
  unfold Sm; rw [e]
  exact (contDiff_infty_iff_fderiv.1 h).2.clm_apply contDiff_const

theorem Sm_dx {F : ℝ → ℝ → ℝ} (h : Sm F) : Sm (dx F) := by
  have e : unc (dx F) = fun p => fderiv ℝ (unc F) p (0, 1) := by
    funext p; exact dx_fderiv h p.1 p.2
  unfold Sm; rw [e]
  exact (contDiff_infty_iff_fderiv.1 h).2.clm_apply contDiff_const

theorem Sm_add {F G : ℝ → ℝ → ℝ} (hF : Sm F) (hG : Sm G) : Sm (fun t x => F t x + G t x) := hF.add hG
theorem Sm_sub {F G : ℝ → ℝ → ℝ} (hF : Sm F) (hG : Sm G) : Sm (fun t x => F t x - G t x) := hF.sub hG
theorem Sm_mul {F G : ℝ → ℝ → ℝ} (hF : Sm F) (hG : Sm G) : Sm (fun t x => F t x * G t x) := hF.mul hG
theorem Sm_cmul (c : ℝ) {F : ℝ → ℝ → ℝ} (hF : Sm F) : Sm (fun t x => c * F t x) :=
  contDiff_const.mul hF

/-- **Mixed partials commute** for a smooth field (derived from Mathlib's `ContDiffAt.isSymmSndFDerivAt`). -/
theorem mixed_symm {F : ℝ → ℝ → ℝ} (h : Sm F) (t x : ℝ) : dt (dx F) t x = dx (dt F) t x := by
  have h1 : ContDiff ℝ ∞ (fderiv ℝ (unc F)) := (contDiff_infty_iff_fderiv.1 h).2
  have hD : ∀ p, HasFDerivAt (fderiv ℝ (unc F)) (fderiv ℝ (fderiv ℝ (unc F)) p) p :=
    fun p => ((h1.differentiable (by simp)) p).hasFDerivAt
  have a1 : HasDerivAt (fun s => dx F s x) (fderiv ℝ (fderiv ℝ (unc F)) (t, x) (1, 0) (0, 1)) t := by
    have hc : HasDerivAt (fun s : ℝ => (s, x)) ((1 : ℝ), (0 : ℝ)) t :=
      (hasDerivAt_id t).prodMk (hasDerivAt_const t x)
    have h3 : HasDerivAt (fun s : ℝ => fderiv ℝ (unc F) (s, x))
        (fderiv ℝ (fderiv ℝ (unc F)) (t, x) ((1 : ℝ), (0 : ℝ))) t := (hD (t, x)).comp_hasDerivAt t hc
    have h2 := h3.clm_apply (hasDerivAt_const (x := t) (c := ((0 : ℝ), (1 : ℝ))))
    have e : (fun s => dx F s x) = fun s => (fderiv ℝ (unc F) (s, x)) ((0 : ℝ), (1 : ℝ)) := by
      funext s; exact dx_fderiv h s x
    rw [e]
    rw [map_zero, add_zero] at h2
    exact h2
  have a2 : HasDerivAt (fun y => dt F t y) (fderiv ℝ (fderiv ℝ (unc F)) (t, x) (0, 1) (1, 0)) x := by
    have hc : HasDerivAt (fun y : ℝ => (t, y)) ((0 : ℝ), (1 : ℝ)) x :=
      (hasDerivAt_const x t).prodMk (hasDerivAt_id x)
    have h3 : HasDerivAt (fun y : ℝ => fderiv ℝ (unc F) (t, y))
        (fderiv ℝ (fderiv ℝ (unc F)) (t, x) ((0 : ℝ), (1 : ℝ))) x := (hD (t, x)).comp_hasDerivAt x hc
    have h2 := h3.clm_apply (hasDerivAt_const (x := x) (c := ((1 : ℝ), (0 : ℝ))))
    have e : (fun y => dt F t y) = fun y => (fderiv ℝ (unc F) (t, y)) ((1 : ℝ), (0 : ℝ)) := by
      funext y; exact dt_fderiv h t y
    rw [e]
    rw [map_zero, add_zero] at h2
    exact h2
  have hs : IsSymmSndFDerivAt ℝ (unc F) (t, x) :=
    (h.contDiffAt).isSymmSndFDerivAt (by simp)
  show deriv (fun s => dx F s x) t = deriv (fun y => dt F t y) x
  rw [a1.deriv, a2.deriv, hs.eq]


/-! ## 2. G1: the dust Euler equation is a kinematic identity of the composite -/

/-- the composite psi = Phi + s_t xi_t + s_q xi_x^2/2, as an explicit function of (t, x) -/
def psiG (st sq : ℝ) (Phi xi : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x =>
  Phi t x + st * dt xi t x + sq * dx xi t x ^ 2 / 2

/-- the charge's velocity v = s_t s_q xi_x -/
def vel (st sq : ℝ) (xi : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun t x => st * sq * dx xi t x

theorem dx_psiG {Phi xi : ℝ → ℝ → ℝ} (hP : Sm Phi) (hx : Sm xi) (st sq t x : ℝ) :
    dx (psiG st sq Phi xi) t x = dx Phi t x + st * dx (dt xi) t x + sq * (dx xi t x * dx (dx xi) t x) := by
  have h := ((hX hP t x).add ((hX (Sm_dt hx) t x).const_mul st)).add
    ((((hX (Sm_dx hx) t x).pow 2).const_mul sq).div_const 2)
  exact (h.congr_deriv (by push_cast; ring)).deriv

theorem dt_vel {xi : ℝ → ℝ → ℝ} (hx : Sm xi) (st sq t x : ℝ) :
    dt (vel st sq xi) t x = st * sq * dt (dx xi) t x :=
  ((hT (Sm_dx hx) t x).const_mul (st * sq)).deriv

theorem dx_vel {xi : ℝ → ℝ → ℝ} (hx : Sm xi) (st sq t x : ℝ) :
    dx (vel st sq xi) t x = st * sq * dx (dx xi) t x :=
  ((hX (Sm_dx hx) t x).const_mul (st * sq)).deriv

/-- **G1 (`dust_euler`)**: for smooth Phi, xi and s_t^2 = 1 (any s_q), pointwise
v_t + v v_x = s_q (psi_x - Phi_x), with v = s_t s_q xi_x and psi = Phi + s_t xi_t + s_q xi_x^2/2. -/
theorem dust_euler {Phi xi : ℝ → ℝ → ℝ} (hP : Sm Phi) (hx : Sm xi) (st sq : ℝ) (hst : st ^ 2 = 1) (t x : ℝ) :
    dt (vel st sq xi) t x + vel st sq xi t x * dx (vel st sq xi) t x
      = sq * (dx (psiG st sq Phi xi) t x - dx Phi t x) := by
  rw [dt_vel hx, dx_vel hx, dx_psiG hP hx, mixed_symm hx]
  simp only [vel]
  linear_combination (sq ^ 2 * dx xi t x * dx (dx xi) t x) * hst

/-- G1, the record's composite (s_t, s_q) = (-1, -1) (ZBS2 line 67, A4): v = xi_x and
v_t + v v_x = Phi_x - psi_x. With the Poisson source +N (Phi < 0 in a well of positive N) the charge is pushed up the
potential: out of wells. -/
theorem dust_euler_record {Phi xi : ℝ → ℝ → ℝ} (hP : Sm Phi) (hx : Sm xi) (t x : ℝ) :
    dt (vel (-1) (-1) xi) t x + vel (-1) (-1) xi t x * dx (vel (-1) (-1) xi) t x
      = dx Phi t x - dx (psiG (-1) (-1) Phi xi) t x := by
  rw [dust_euler hP hx (-1) (-1) (by norm_num)]; ring

/-- the record composite's velocity is +xi_x -/
theorem vel_record (xi : ℝ → ℝ → ℝ) (t x : ℝ) : vel (-1) (-1) xi t x = dx xi t x := by
  simp [vel]

/-- G1, the covariant composite (s_t, s_q) = (-1, +1) (-ln Q, tau = t + xi): v = -xi_x (the leaf normal's velocity)
and v_t + v v_x = psi_x - Phi_x: with psi_x = A_x (the clock's acceleration), free fall A = 0 gives
v_t + v v_x = -Phi_x: attractive. -/
theorem dust_euler_sq_plus {Phi xi : ℝ → ℝ → ℝ} (hP : Sm Phi) (hx : Sm xi) (t x : ℝ) :
    dt (vel (-1) 1 xi) t x + vel (-1) 1 xi t x * dx (vel (-1) 1 xi) t x
      = dx (psiG (-1) 1 Phi xi) t x - dx Phi t x := by
  rw [dust_euler hP hx (-1) 1 (by norm_num)]; ring

/-- the covariant composite's velocity is -xi_x -/
theorem vel_covariant (xi : ℝ → ℝ → ℝ) (t x : ℝ) : vel (-1) 1 xi t x = -dx xi t x := by
  simp [vel]

/-- G1, the other s_q = +1 composite (+1, +1) (the v3s record reduction Y = theta_t + theta_x^2/2 + Phi, FLH1):
v = theta_x and v_t + v v_x = psi_x - Phi_x. -/
theorem dust_euler_theta {Phi xi : ℝ → ℝ → ℝ} (hP : Sm Phi) (hx : Sm xi) (t x : ℝ) :
    dt (vel 1 1 xi) t x + vel 1 1 xi t x * dx (vel 1 1 xi) t x
      = dx (psiG 1 1 Phi xi) t x - dx Phi t x := by
  rw [dust_euler hP hx 1 1 (by norm_num)]; ring

/-! ## 3. G2: A4's Lagrangian with (s_t, s_q), as an explicit function of its jet point -/

/-- jet slots (A4's) -/
inductive S1
  | Phi | Phix | chix | rho | sw | cham | xi | xit | xix | xixt | xixx
  deriving DecidableEq

abbrev Pt1 := S1 → ℝ

/-- psi = Phi + s_t xi_t + s_q xi_x^2/2 at a jet point -/
def psiJ (st sq : ℝ) (P : Pt1) : ℝ := P .Phi + st * P .xit + sq * P .xix ^ 2 / 2

/-- psi_x = Phi_x + s_t xi_xt + s_q xi_x xi_xx at a jet point (`dx_psiG` proves it is the x-derivative) -/
def psixJ (st sq : ℝ) (P : Pt1) : ℝ := P .Phix + st * P .xixt + sq * (P .xix * P .xixx)

/-- **A4's Lagrangian with the two signs**:
(1/(2K)) (-Phi_x^2 + (psi_x - chi_x)^2 + S W_Q + mu_K^2 psi^2) - rho_b Phi + chameleon. -/
def LagG (st sq K mu : ℝ) (P : Pt1) : ℝ :=
  1 / (2 * K) * (-(P .Phix) ^ 2 + (psixJ st sq P - P .chix) ^ 2 + P .sw + mu ^ 2 * psiJ st sq P ^ 2)
    - P .rho * P .Phi + P .cham

/-- its differential at `P` in direction `v` -/
def dLagG (st sq K mu : ℝ) (P v : Pt1) : ℝ :=
  1 / (2 * K) * (-(2 * P .Phix * v .Phix)
      + 2 * (psixJ st sq P - P .chix)
          * (v .Phix + st * v .xixt + sq * (v .xix * P .xixx + P .xix * v .xixx) - v .chix)
      + v .sw + mu ^ 2 * (2 * psiJ st sq P * (v .Phi + st * v .xit + sq * (P .xix * v .xix))))
    - (v .rho * P .Phi + P .rho * v .Phi) + v .cham

theorem hasDerivAt_LagG (st sq K mu : ℝ) (γ : ℝ → Pt1) (v : Pt1) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => LagG st sq K mu (γ s)) (dLagG st sq K mu (γ s0) v) s0 := by
  have hpsi : HasDerivAt (fun s => psiJ st sq (γ s)) (v .Phi + st * v .xit + sq * (γ s0 .xix * v .xix)) s0 := by
    have := ((hγ .Phi).add ((hγ .xit).const_mul st)).add ((((hγ .xix).pow 2).const_mul sq).div_const 2)
    refine this.congr_deriv ?_
    push_cast; ring
  have hpsix : HasDerivAt (fun s => psixJ st sq (γ s))
      (v .Phix + st * v .xixt + sq * (v .xix * γ s0 .xixx + γ s0 .xix * v .xixx)) s0 :=
    ((hγ .Phix).add ((hγ .xixt).const_mul st)).add (((hγ .xix).mul (hγ .xixx)).const_mul sq)
  have hU := hpsix.sub (hγ .chix)
  have hA := ((((hγ .Phix).pow 2).neg.add (hU.pow 2)).add (hγ .sw)).add ((hpsi.pow 2).const_mul (mu ^ 2))
  have hL := ((hA.const_mul (1 / (2 * K))).sub ((hγ .rho).mul (hγ .Phi))).add (hγ .cham)
  refine hL.congr_deriv ?_
  simp only [dLagG, Pi.sub_apply]; push_cast; ring

/-- the jet partial in slot `k`: a `deriv` along that slot alone -/
noncomputable def pd1 (L : Pt1 → ℝ) (k : S1) (P : Pt1) : ℝ := deriv (fun s => L (Function.update P k s)) (P k)

theorem hasDerivAt_update (P : Pt1) (k : S1) :
    ∀ j, HasDerivAt (fun s => Function.update P k s j) ((Pi.single k (1 : ℝ) : Pt1) j) (P k) := by
  intro j
  by_cases hj : j = k
  · subst hj
    simp only [Function.update_self, Pi.single_eq_same]
    exact hasDerivAt_id' (P j)
  · simpa [Function.update_of_ne hj, Pi.single_apply, hj] using hasDerivAt_const (P k) (P j)

theorem pd1_eq (st sq K mu : ℝ) (k : S1) (P : Pt1) :
    pd1 (LagG st sq K mu) k P = dLagG st sq K mu P (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_LagG st sq K mu (fun s => Function.update P k s) (Pi.single k (1 : ℝ)) (P k)
    (hasDerivAt_update P k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

theorem pd_xi (st sq K mu : ℝ) (P : Pt1) : pd1 (LagG st sq K mu) .xi P = 0 := by
  rw [pd1_eq]; simp [dLagG]

theorem pd_xit (st sq K mu : ℝ) (P : Pt1) :
    pd1 (LagG st sq K mu) .xit P = st * (mu ^ 2 / K) * psiJ st sq P := by
  rw [pd1_eq]; simp [dLagG]; ring

theorem pd_xix (st sq K mu : ℝ) (P : Pt1) : pd1 (LagG st sq K mu) .xix P =
    sq * ((psixJ st sq P - P .chix) * P .xixx) / K + sq * (mu ^ 2 / K) * (psiJ st sq P * P .xix) := by
  rw [pd1_eq]; simp [dLagG]; ring

theorem pd_xixt (st sq K mu : ℝ) (P : Pt1) :
    pd1 (LagG st sq K mu) .xixt P = st * (psixJ st sq P - P .chix) / K := by
  rw [pd1_eq]; simp [dLagG]; ring

theorem pd_xixx (st sq K mu : ℝ) (P : Pt1) :
    pd1 (LagG st sq K mu) .xixx P = sq * ((psixJ st sq P - P .chix) * P .xix) / K := by
  rw [pd1_eq]; simp [dLagG]; ring

theorem pd_Phi (st sq K mu : ℝ) (P : Pt1) :
    pd1 (LagG st sq K mu) .Phi P = mu ^ 2 / K * psiJ st sq P - P .rho := by
  rw [pd1_eq]; simp [dLagG]; ring

theorem pd_Phix (st sq K mu : ℝ) (P : Pt1) :
    pd1 (LagG st sq K mu) .Phix P = ((psixJ st sq P - P .chix) - P .Phix) / K := by
  rw [pd1_eq]; simp [dLagG]; ring

/-! ## 4. Fields, N, and the derived Euler–Lagrange expressions -/

structure Fld where
  Phi : ℝ → ℝ → ℝ
  xi : ℝ → ℝ → ℝ
  chi : ℝ → ℝ → ℝ
  rho : ℝ → ℝ → ℝ
  sw : ℝ → ℝ → ℝ
  cham : ℝ → ℝ → ℝ

def jet1 (f : Fld) (t x : ℝ) : Pt1
  | .Phi => f.Phi t x
  | .Phix => dx f.Phi t x
  | .chix => dx f.chi t x
  | .rho => f.rho t x
  | .sw => f.sw t x
  | .cham => f.cham t x
  | .xi => f.xi t x
  | .xit => dt f.xi t x
  | .xix => dx f.xi t x
  | .xixt => dx (dt f.xi) t x
  | .xixx => dx (dx f.xi) t x

def Pf (L : Pt1 → ℝ) (k : S1) (f : Fld) : ℝ → ℝ → ℝ := fun t x => pd1 L k (jet1 f t x)

/-- the standard second-order Euler–Lagrange expression in xi (A4's `ELgen1`) -/
def ELgen1 (L : Pt1 → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  Pf L .xi f t x - dt (Pf L .xit f) t x - dx (Pf L .xix f) t x
    + dt (dx (Pf L .xixt f)) t x + dx (dx (Pf L .xixx f)) t x

/-- the Euler–Lagrange expression in Phi -/
def ELPhigen (L : Pt1 → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  Pf L .Phi f t x - dx (Pf L .Phix f) t x

/-- psi along the fields -/
def psiF (st sq : ℝ) (f : Fld) : ℝ → ℝ → ℝ := psiG st sq f.Phi f.xi

/-- U = psi_x - chi_x -/
def UF (st sq : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x => dx (psiF st sq f) t x - dx f.chi t x

/-- **A4's charge** N = (Lap(psi - chi) - mu_K^2 psi)/K: the Poisson source (`phi_source_general`) -/
def Nch (st sq K mu : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  dx (UF st sq f) t x / K - mu ^ 2 * psiF st sq f t x / K

structure SmF (f : Fld) : Prop where
  Phi : Sm f.Phi
  xi : Sm f.xi
  chi : Sm f.chi

theorem Sm_psi {f : Fld} (h : SmF f) (st sq : ℝ) : Sm (psiF st sq f) := by
  have a1 : Sm (fun t x => st * dt f.xi t x) := Sm_cmul st (Sm_dt h.xi)
  have a2 : Sm (fun t x => dx f.xi t x ^ 2) := (Sm_dx h.xi).pow 2
  have a3 : Sm (fun t x => sq * dx f.xi t x ^ 2 / 2) := (Sm_cmul sq a2).div_const 2
  exact Sm_add (Sm_add h.Phi a1) a3

theorem Sm_U {f : Fld} (h : SmF f) (st sq : ℝ) : Sm (UF st sq f) := (Sm_dx (Sm_psi h st sq)).sub (Sm_dx h.chi)

theorem psixJ_jet {f : Fld} (h : SmF f) (st sq t x : ℝ) :
    psixJ st sq (jet1 f t x) = dx (psiF st sq f) t x := by
  simp only [psiF]; rw [dx_psiG h.Phi h.xi]; rfl

theorem psiJ_jet (st sq : ℝ) (f : Fld) (t x : ℝ) : psiJ st sq (jet1 f t x) = psiF st sq f t x := rfl

theorem Pf_xi (st sq K mu : ℝ) (f : Fld) : Pf (LagG st sq K mu) .xi f = fun _ _ => 0 := by
  funext t x; exact pd_xi st sq K mu _

theorem Pf_xit (st sq K mu : ℝ) (f : Fld) :
    Pf (LagG st sq K mu) .xit f = fun t x => st * (mu ^ 2 / K) * psiF st sq f t x := by
  funext t x; exact pd_xit st sq K mu _

theorem Pf_xix {f : Fld} (h : SmF f) (st sq K mu : ℝ) : Pf (LagG st sq K mu) .xix f =
    fun t x => sq * (UF st sq f t x * dx (dx f.xi) t x) / K
      + sq * (mu ^ 2 / K) * (psiF st sq f t x * dx f.xi t x) := by
  funext t x; simp only [Pf, pd_xix, psixJ_jet h, psiJ_jet]; rfl

theorem Pf_xixt {f : Fld} (h : SmF f) (st sq K mu : ℝ) :
    Pf (LagG st sq K mu) .xixt f = fun t x => st * UF st sq f t x / K := by
  funext t x; simp only [Pf, pd_xixt, psixJ_jet h]; rfl

theorem Pf_xixx {f : Fld} (h : SmF f) (st sq K mu : ℝ) :
    Pf (LagG st sq K mu) .xixx f = fun t x => sq * (UF st sq f t x * dx f.xi t x) / K := by
  funext t x; simp only [Pf, pd_xixx, psixJ_jet h]; rfl

theorem Pf_Phi (st sq K mu : ℝ) (f : Fld) :
    Pf (LagG st sq K mu) .Phi f = fun t x => mu ^ 2 / K * psiF st sq f t x - f.rho t x := by
  funext t x; exact pd_Phi st sq K mu _

theorem Pf_Phix {f : Fld} (h : SmF f) (st sq K mu : ℝ) :
    Pf (LagG st sq K mu) .Phix f = fun t x => (UF st sq f t x - dx f.Phi t x) / K := by
  funext t x; simp only [Pf, pd_Phix, psixJ_jet h]; rfl

/-! ## 5. G2: the xi equation for every (s_t, s_q) -/

/-- **G2 (`xi_EL_general`)**: for smooth Phi, xi, chi, any rho_b, S W_Q, chameleon density and any real s_t, s_q,
EL_xi = s_t d_t N + s_q d_x(xi_x N), with EL_xi derived from the jet partials. -/
theorem xi_EL_general {f : Fld} (h : SmF f) (st sq K mu : ℝ) (t x : ℝ) :
    ELgen1 (LagG st sq K mu) f t x
      = st * dt (Nch st sq K mu f) t x + sq * dx (fun t x => dx f.xi t x * Nch st sq K mu f t x) t x := by
  have sxx := Sm_dx h.xi
  have sxxx := Sm_dx sxx
  have sp := Sm_psi h st sq
  have sU := Sm_U h st sq
  have sdU := Sm_dx sU
  have eN : dt (Nch st sq K mu f) t x = dt (dx (UF st sq f)) t x / K - mu ^ 2 * dt (psiF st sq f) t x / K :=
    (((hT sdU t x).div_const K).sub (((hT sp t x).const_mul (mu ^ 2)).div_const K)).deriv
  have eJ : dx (fun t x => dx f.xi t x * Nch st sq K mu f t x) t x
      = dx (dx f.xi) t x * (dx (UF st sq f) t x / K - mu ^ 2 * psiF st sq f t x / K)
        + dx f.xi t x * (dx (dx (UF st sq f)) t x / K - mu ^ 2 * dx (psiF st sq f) t x / K) :=
    ((hX sxx t x).mul (((hX sdU t x).div_const K).sub
      (((hX sp t x).const_mul (mu ^ 2)).div_const K))).deriv
  have ea : dt (fun t x => st * (mu ^ 2 / K) * psiF st sq f t x) t x
      = st * (mu ^ 2 / K) * dt (psiF st sq f) t x :=
    ((hT sp t x).const_mul (st * (mu ^ 2 / K))).deriv
  have eb : dx (fun t x => sq * (UF st sq f t x * dx (dx f.xi) t x) / K
        + sq * (mu ^ 2 / K) * (psiF st sq f t x * dx f.xi t x)) t x
      = sq * (dx (UF st sq f) t x * dx (dx f.xi) t x + UF st sq f t x * dx (dx (dx f.xi)) t x) / K
        + sq * (mu ^ 2 / K) * (dx (psiF st sq f) t x * dx f.xi t x + psiF st sq f t x * dx (dx f.xi) t x) :=
    (((((hX sU t x).mul (hX sxxx t x)).const_mul sq).div_const K).add
      (((hX sp t x).mul (hX sxx t x)).const_mul (sq * (mu ^ 2 / K)))).deriv
  have ec1 : dx (fun t x => st * UF st sq f t x / K) = fun t x => st * dx (UF st sq f) t x / K := by
    funext t x; exact (((hX sU t x).const_mul st).div_const K).deriv
  have ec2 : dt (fun t x => st * dx (UF st sq f) t x / K) t x = st * dt (dx (UF st sq f)) t x / K :=
    (((hT sdU t x).const_mul st).div_const K).deriv
  have ed1 : dx (fun t x => sq * (UF st sq f t x * dx f.xi t x) / K)
      = fun t x => sq * (dx (UF st sq f) t x * dx f.xi t x + UF st sq f t x * dx (dx f.xi) t x) / K := by
    funext t x; exact ((((hX sU t x).mul (hX sxx t x)).const_mul sq).div_const K).deriv
  have ed2 : dx (fun t x => sq * (dx (UF st sq f) t x * dx f.xi t x + UF st sq f t x * dx (dx f.xi) t x) / K) t x
      = sq * ((dx (dx (UF st sq f)) t x * dx f.xi t x + dx (UF st sq f) t x * dx (dx f.xi) t x)
          + (dx (UF st sq f) t x * dx (dx f.xi) t x + UF st sq f t x * dx (dx (dx f.xi)) t x)) / K :=
    (((((hX sdU t x).mul (hX sxx t x)).add ((hX sU t x).mul (hX sxxx t x))).const_mul sq).div_const K).deriv
  simp only [ELgen1, Pf_xi, Pf_xit, Pf_xix h, Pf_xixt h, Pf_xixx h, ec1, ed1]
  rw [eN, eJ, ea, eb, ec2, ed2]
  ring

/-- **Poisson source for every (s_t, s_q)**: EL_Phi = Lap Phi/K - rho_b - N. The source of N is +1 whatever the
signs; the sigma of ZBS2's D1 is the normalisation of the Noether charge (= -s_t N, see `fpc1_a6_expand.out`). -/
theorem phi_source_general {f : Fld} (h : SmF f) (st sq K mu : ℝ) (t x : ℝ) :
    ELPhigen (LagG st sq K mu) f t x = dx (dx f.Phi) t x / K - f.rho t x - Nch st sq K mu f t x := by
  have e : dx (fun t x => (UF st sq f t x - dx f.Phi t x) / K) t x
      = (dx (UF st sq f) t x - dx (dx f.Phi) t x) / K :=
    (((hX (Sm_U h st sq) t x).sub (hX (Sm_dx h.Phi) t x)).div_const K).deriv
  simp only [ELPhigen, Pf_Phi, Pf_Phix h, Nch]
  rw [e]; ring

theorem dx_cmul (c : ℝ) (F : ℝ → ℝ → ℝ) : dx (fun t x => c * F t x) = fun t x => c * dx F t x := by
  funext t x; exact congrFun (deriv_const_mul_field' (𝕜 := ℝ) c (v := fun y => F t y)) x

/-- the charge moves with v = s_t s_q xi_x: d_t N + d_x(v N) = s_t EL_xi when s_t^2 = 1 -/
theorem charge_velocity {f : Fld} (h : SmF f) (st sq K mu : ℝ) (hst : st ^ 2 = 1) (t x : ℝ) :
    dt (Nch st sq K mu f) t x + dx (fun t x => vel st sq f.xi t x * Nch st sq K mu f t x) t x
      = st * ELgen1 (LagG st sq K mu) f t x := by
  have hJ : dx (fun t x => vel st sq f.xi t x * Nch st sq K mu f t x) t x
      = st * sq * dx (fun t x => dx f.xi t x * Nch st sq K mu f t x) t x := by
    have e : (fun t x => vel st sq f.xi t x * Nch st sq K mu f t x)
        = fun t x => (st * sq) * (dx f.xi t x * Nch st sq K mu f t x) := by
      funext t x; simp only [vel]; ring
    rw [e, dx_cmul]
  rw [hJ, xi_EL_general h]
  linear_combination (-(dt (Nch st sq K mu f) t x)) * hst

/-- **G2 for the covariant composite (-1, +1)**: d_t N + d_x(-xi_x N) + EL_xi = 0 (velocity -xi_x). -/
theorem xi_conservation_covariant {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    dt (Nch (-1) 1 K mu f) t x + dx (fun t x => -(dx f.xi t x) * Nch (-1) 1 K mu f t x) t x
      + ELgen1 (LagG (-1) 1 K mu) f t x = 0 := by
  have e : (fun t x => -(dx f.xi t x) * Nch (-1) 1 K mu f t x)
      = fun t x => (-1 : ℝ) * (dx f.xi t x * Nch (-1) 1 K mu f t x) := by
    funext t x; ring
  rw [e, dx_cmul, xi_EL_general h]; ring

/-- **G2 for the record composite (-1, -1)**: A4's C1, d_t N + d_x(xi_x N) + EL_xi = 0, recovered. -/
theorem xi_conservation_record {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    dt (Nch (-1) (-1) K mu f) t x + dx (fun t x => dx f.xi t x * Nch (-1) (-1) K mu f t x) t x
      + ELgen1 (LagG (-1) (-1) K mu) f t x = 0 := by
  rw [xi_EL_general h]; ring

/-! ## 6. G3: the dispersion sign as algebra -/

/-- the linearised amplitude equations (plane wave exp i(kx - omega t); n, v, Phi, psi the amplitudes of the charge,
its velocity, the potential and the composite): continuity, Euler (G1 linearised), Poisson (source sigma N), and the
charge's constitutive relation M psi = -sigma K n (M = k^2 + mu^2 with the law term and chi frozen; M = mu^2 with the
law term absent). -/
def LinSys (om k M K N0 sq σ n v Φ ψ : ℂ) : Prop :=
  om * n = k * N0 * v ∧ om * v = -(k * sq * (ψ - Φ)) ∧ k ^ 2 * Φ = -(σ * K * n) ∧ M * ψ = -(σ * K * n)

/-- **G3 (`disp_iff`)**: a non-trivial plane wave exists iff omega^2 M = -s_q sigma K N0 (M - k^2). -/
theorem disp_iff (om k M K N0 sq σ : ℂ) (hk : k ≠ 0) (hM : M ≠ 0) :
    (∃ n v Φ ψ : ℂ, ¬(n = 0 ∧ v = 0 ∧ Φ = 0 ∧ ψ = 0) ∧ LinSys om k M K N0 sq σ n v Φ ψ)
      ↔ om ^ 2 * M = -(sq * σ * K * N0 * (M - k ^ 2)) := by
  constructor
  · rintro ⟨n, v, Φ, ψ, hnt, h1, h2, h3, h4⟩
    by_cases hn : n = 0
    · subst hn
      have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
      have hΦ : Φ = 0 := by
        have : k ^ 2 * Φ = 0 := by rw [h3]; ring
        rcases mul_eq_zero.1 this with h | h
        · exact absurd h hk2
        · exact h
      have hψ : ψ = 0 := by
        have : M * ψ = 0 := by rw [h4]; ring
        rcases mul_eq_zero.1 this with h | h
        · exact absurd h hM
        · exact h
      subst hΦ; subst hψ
      have hv : v ≠ 0 := fun hv => hnt ⟨rfl, hv, rfl, rfl⟩
      have hom : om = 0 := by
        have : om * v = 0 := by rw [h2]; ring
        rcases mul_eq_zero.1 this with h | h
        · exact h
        · exact absurd h hv
      have hN : N0 = 0 := by
        have : k * N0 * v = 0 := by rw [← h1]; ring
        rcases mul_eq_zero.1 this with h | h
        · rcases mul_eq_zero.1 h with h' | h'
          · exact absurd h' hk
          · exact h'
        · exact absurd h hv
      subst hom; subst hN; ring
    · have key : om ^ 2 * M * n = -(sq * σ * K * N0 * (M - k ^ 2)) * n := by
        linear_combination (om * M) * h1 + (k * N0 * M) * h2 + (N0 * sq * M) * h3 - (k ^ 2 * N0 * sq) * h4
      exact mul_right_cancel₀ hn key
  · intro hc
    have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
    by_cases hom : om = 0
    · subst hom
      by_cases hN : N0 = 0
      · subst hN
        refine ⟨0, 1, 0, 0, fun h => one_ne_zero h.2.1, ?_, ?_, ?_, ?_⟩ <;> ring
      · have hz : sq * σ * K * (M - k ^ 2) = 0 := by
          have : sq * σ * K * (M - k ^ 2) * N0 = 0 := by linear_combination hc
          rcases mul_eq_zero.1 this with h | h
          · exact h
          · exact absurd h hN
        refine ⟨1, 0, -(σ * K) / k ^ 2, -(σ * K) / M, fun h => one_ne_zero h.1, ?_, ?_, ?_, ?_⟩
        · ring
        · have e : k * sq * (-(σ * K) / M - -(σ * K) / k ^ 2) = k * (sq * σ * K * (M - k ^ 2)) / (M * k ^ 2) := by
            field_simp; ring
          rw [e, hz]; ring
        · field_simp
        · field_simp
    · refine ⟨1, -(k * sq * (-(σ * K) / M - -(σ * K) / k ^ 2)) / om, -(σ * K) / k ^ 2, -(σ * K) / M,
        fun h => one_ne_zero h.1, ?_, ?_, ?_, ?_⟩
      · have e : -(σ * K) / M - -(σ * K) / k ^ 2 = σ * K * (M - k ^ 2) / (M * k ^ 2) := by
          field_simp; ring
        rw [e]
        field_simp
        linear_combination hc
      · field_simp
      · field_simp
      · field_simp

/-- G3 with the law term kept (chi frozen; M = k^2 + mu^2): omega^2 (k^2 + mu^2) = -s_q sigma K N0 mu^2 -/
theorem disp_law_kept (om k μ K N0 sq σ : ℂ) (hk : k ≠ 0) (hM : k ^ 2 + μ ^ 2 ≠ 0) :
    (∃ n v Φ ψ : ℂ, ¬(n = 0 ∧ v = 0 ∧ Φ = 0 ∧ ψ = 0) ∧ LinSys om k (k ^ 2 + μ ^ 2) K N0 sq σ n v Φ ψ)
      ↔ om ^ 2 * (k ^ 2 + μ ^ 2) = -(sq * σ * K * N0 * μ ^ 2) := by
  rw [disp_iff om k _ K N0 sq σ hk hM]; ring_nf

/-- G3 with the law term absent (M = mu^2): omega^2 mu^2 = s_q sigma K N0 (k^2 - mu^2) -/
theorem disp_law_absent (om k μ K N0 sq σ : ℂ) (hk : k ≠ 0) (hμ : μ ^ 2 ≠ 0) :
    (∃ n v Φ ψ : ℂ, ¬(n = 0 ∧ v = 0 ∧ Φ = 0 ∧ ψ = 0) ∧ LinSys om k (μ ^ 2) K N0 sq σ n v Φ ψ)
      ↔ om ^ 2 * μ ^ 2 = sq * σ * K * N0 * (k ^ 2 - μ ^ 2) := by
  rw [disp_iff om k _ K N0 sq σ hk hμ]; ring_nf

/-- **G3, the sign**: for sigma N0 > 0, K > 0, mu != 0 and s_q in {1, -1}, a real omega^2 obeying the law-kept
relation is negative (Jeans growth) iff s_q = +1. -/
theorem jeans_iff_sq_plus (W2 k μ K N0 sq σ : ℝ) (h : W2 * (k ^ 2 + μ ^ 2) = -(sq * σ * K * N0 * μ ^ 2))
    (hK : 0 < K) (hμ : μ ≠ 0) (hσN : 0 < σ * N0) (hsq : sq = 1 ∨ sq = -1) : W2 < 0 ↔ sq = 1 := by
  have hμ2 : 0 < μ ^ 2 := by positivity
  have hM : 0 < k ^ 2 + μ ^ 2 := by positivity
  have hP : 0 < K * (σ * N0) * μ ^ 2 := by positivity
  rcases hsq with rfl | rfl
  · simp only [iff_true]
    by_contra hc
    replace hc := not_lt.mp hc
    have : 0 ≤ W2 * (k ^ 2 + μ ^ 2) := mul_nonneg hc hM.le
    nlinarith
  · constructor
    · intro hW
      have : W2 * (k ^ 2 + μ ^ 2) < 0 := mul_neg_of_neg_of_pos hW hM
      nlinarith
    · intro h1; norm_num at h1

/-- the law-absent sign: for sigma N0 > 0, K > 0, mu != 0, omega^2 < 0 at k < mu iff s_q = +1, and at k > mu iff
s_q = -1 (the record composite is unstable at every short wavelength). -/
theorem polytrope_sign (W2 k μ K N0 sq σ : ℝ) (h : W2 * μ ^ 2 = sq * σ * K * N0 * (k ^ 2 - μ ^ 2))
    (hK : 0 < K) (hμ : μ ≠ 0) (hσN : 0 < σ * N0) (hsq : sq = 1 ∨ sq = -1) :
    (k ^ 2 < μ ^ 2 → (W2 < 0 ↔ sq = 1)) ∧ (μ ^ 2 < k ^ 2 → (W2 < 0 ↔ sq = -1)) := by
  have hμ2 : 0 < μ ^ 2 := by positivity
  have hP : 0 < K * (σ * N0) := by positivity
  refine ⟨fun hk => ?_, fun hk => ?_⟩ <;> rcases hsq with rfl | rfl
  · simp only [iff_true]; nlinarith
  · constructor
    · intro hW; nlinarith
    · intro h1; norm_num at h1
  · constructor
    · intro hW; nlinarith
    · intro h1; norm_num at h1
  · simp only [iff_true]; nlinarith

/-! ## 7. Consistency instance: the hypotheses of G1 / G2 are met by fields varying in t and x -/

def f0 : Fld where
  Phi := fun t x => t * x
  xi := fun t x => t ^ 2 * x + t * x ^ 3
  chi := fun t x => x ^ 2 + t
  rho := fun _ x => 1 + x
  sw := fun t x => t * x ^ 2
  cham := fun t _ => t

theorem f0_smooth : SmF f0 where
  Phi := by unfold Sm unc f0; fun_prop
  xi := by unfold Sm unc f0; fun_prop
  chi := by unfold Sm unc f0; fun_prop

theorem f0_covariant (K mu t x : ℝ) :
    dt (Nch (-1) 1 K mu f0) t x + dx (fun t x => -(dx f0.xi t x) * Nch (-1) 1 K mu f0 t x) t x
      + ELgen1 (LagG (-1) 1 K mu) f0 t x = 0 :=
  xi_conservation_covariant f0_smooth K mu t x

end

end FPC1A6

/-! ## axioms -/
#print axioms FPC1A6.hasDerivAt_t_fderiv
#print axioms FPC1A6.hasDerivAt_x_fderiv
#print axioms FPC1A6.dt_fderiv
#print axioms FPC1A6.dx_fderiv
#print axioms FPC1A6.hT
#print axioms FPC1A6.hX
#print axioms FPC1A6.Sm_dt
#print axioms FPC1A6.Sm_dx
#print axioms FPC1A6.Sm_add
#print axioms FPC1A6.Sm_sub
#print axioms FPC1A6.Sm_mul
#print axioms FPC1A6.Sm_cmul
#print axioms FPC1A6.mixed_symm
#print axioms FPC1A6.dx_psiG
#print axioms FPC1A6.dt_vel
#print axioms FPC1A6.dx_vel
#print axioms FPC1A6.dust_euler
#print axioms FPC1A6.dust_euler_record
#print axioms FPC1A6.vel_record
#print axioms FPC1A6.dust_euler_sq_plus
#print axioms FPC1A6.vel_covariant
#print axioms FPC1A6.dust_euler_theta
#print axioms FPC1A6.hasDerivAt_LagG
#print axioms FPC1A6.hasDerivAt_update
#print axioms FPC1A6.pd1_eq
#print axioms FPC1A6.pd_xi
#print axioms FPC1A6.pd_xit
#print axioms FPC1A6.pd_xix
#print axioms FPC1A6.pd_xixt
#print axioms FPC1A6.pd_xixx
#print axioms FPC1A6.pd_Phi
#print axioms FPC1A6.pd_Phix
#print axioms FPC1A6.Sm_psi
#print axioms FPC1A6.Sm_U
#print axioms FPC1A6.psixJ_jet
#print axioms FPC1A6.psiJ_jet
#print axioms FPC1A6.Pf_xi
#print axioms FPC1A6.Pf_xit
#print axioms FPC1A6.Pf_xix
#print axioms FPC1A6.Pf_xixt
#print axioms FPC1A6.Pf_xixx
#print axioms FPC1A6.Pf_Phi
#print axioms FPC1A6.Pf_Phix
#print axioms FPC1A6.xi_EL_general
#print axioms FPC1A6.phi_source_general
#print axioms FPC1A6.dx_cmul
#print axioms FPC1A6.charge_velocity
#print axioms FPC1A6.xi_conservation_covariant
#print axioms FPC1A6.xi_conservation_record
#print axioms FPC1A6.disp_iff
#print axioms FPC1A6.disp_law_kept
#print axioms FPC1A6.disp_law_absent
#print axioms FPC1A6.jeans_iff_sq_plus
#print axioms FPC1A6.polytrope_sign
#print axioms FPC1A6.f0_smooth
#print axioms FPC1A6.f0_covariant
