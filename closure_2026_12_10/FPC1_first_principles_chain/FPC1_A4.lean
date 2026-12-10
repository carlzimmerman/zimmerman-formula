import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.Deriv.Add

/-!
# FPC1 addendum A4 — the khronon charge's conservation, at function level

Lane FPC1 (closure_2026_12_10/FPC1_first_principles_chain/FROZEN_CRITERIA_A4.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

ZBS2's carrier (closure_2026_12_10/ZBS2_phantom_charge_and_dust_profile/zbs2_q1.py, `L5`), 1+1 reduction:

    psi = Phi - xi_t - xi_x^2/2
    L   = (1/(2K)) ( -Phi_x^2 + (psi_x - chi_x)^2 + S W_Q + mu_K^2 psi^2 ) - rho_b Phi + (chameleon)

`S W_Q` (a function of chi_x and position) and the chameleon density (its own field) carry no xi and no Phi jet; each
is one spectator slot of the jet point.

Discipline. The Lagrangian `Lag1` is an explicit function of its jet point (`S1 → ℝ`). Each jet partial `pd1 k P` is
DEFINED as a `deriv` along the slot `k`, and its value is OBTAINED by a `HasDerivAt` proof (`hasDerivAt_Lag1`,
`pd1_eq`). Fields are functions `ℝ → ℝ → ℝ` of (t, x); partial derivatives `dt`, `dx` are `deriv` along a line.
`ELgen1` is the standard second-order Euler–Lagrange formula, with the ordering of the mixed term that integration by
parts produces (slot `xixt` = d_x d_t xi, so its term is d_t d_x); `EL_order_free` shows the other ordering gives
the same expression (Mathlib's symmetry of the second derivative). Hypotheses: the fields Phi, xi, chi are C^∞
(`ContDiff ℝ ∞` of the uncurried map); rho_b, S W_Q and the chameleon density are arbitrary functions; K ≠ 0 where
it is divided by.

Main results: `xi_conservation_1p1` (C1, ZBS2's normalisation), `xi_conservation_1p1_doubled` (C1, SPINE3's 2L),
`xi_conservation_1p1'` (other ordering), `zbs2_flux_eq`, `phi_source_1p1(_doubled)` (C2), `xi_conservation_3p1`,
`xi_conservation_3p1_components`, `phi_source_3p1` (C3), `spine3_residual`, `spine3_not_conservation` (C4),
`f0_*`, `g0_*` (consistency instances), `mixed_symm`.
-/

open scoped ContDiff

namespace FPC1A4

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

/-! ## 2. ZBS2's Lagrangian as an explicit function of its jet point (1+1) -/

/-- The jet slots the Lagrangian depends on. `xixt` = d_x d_t xi, `xixx` = d_x d_x xi; `sw` = S W_Q (screen times
kernel, no xi or Phi jet), `cham` = the chameleon's density (its own field), `rho` = rho_b. -/
inductive S1
  | Phi | Phix | chix | rho | sw | cham | xi | xit | xix | xixt | xixx
  deriving DecidableEq

/-- a jet point -/
abbrev Pt1 := S1 → ℝ

/-- psi = Phi - xi_t - xi_x^2/2 at a jet point -/
def psiJ (P : Pt1) : ℝ := P .Phi - P .xit - P .xix ^ 2 / 2

/-- psi_x = Phi_x - xi_xt - xi_x xi_xx at a jet point (the chain rule of the composite, used as the jet expression
in the Lagrangian; `dx_psi` proves it IS the x-derivative of the composite psi along any smooth field) -/
def psixJ (P : Pt1) : ℝ := P .Phix - P .xixt - P .xix * P .xixx

/-- **ZBS2's Lagrangian** (`zbs2_q1.py`, `L5`):
(1/(2K)) (-Phi_x^2 + (psi_x - chi_x)^2 + S W_Q + mu_K^2 psi^2) - rho_b Phi + chameleon. -/
def Lag1 (K mu : ℝ) (P : Pt1) : ℝ :=
  1 / (2 * K) * (-(P .Phix) ^ 2 + (psixJ P - P .chix) ^ 2 + P .sw + mu ^ 2 * psiJ P ^ 2)
    - P .rho * P .Phi + P .cham

/-- the differential of `Lag1` at `P` in the direction `v` (the formula the `HasDerivAt` proof produces) -/
def dLag1 (K mu : ℝ) (P v : Pt1) : ℝ :=
  1 / (2 * K) * (-(2 * P .Phix * v .Phix)
      + 2 * (psixJ P - P .chix)
          * (v .Phix - v .xixt - (v .xix * P .xixx + P .xix * v .xixx) - v .chix)
      + v .sw + mu ^ 2 * (2 * psiJ P * (v .Phi - v .xit - P .xix * v .xix)))
    - (v .rho * P .Phi + P .rho * v .Phi) + v .cham

/-- **The chain rule for `Lag1` along any differentiable curve of jet points** (combinators of `HasDerivAt`). -/
theorem hasDerivAt_Lag1 (K mu : ℝ) (γ : ℝ → Pt1) (v : Pt1) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => Lag1 K mu (γ s)) (dLag1 K mu (γ s0) v) s0 := by
  have hpsi : HasDerivAt (fun s => psiJ (γ s)) (v .Phi - v .xit - γ s0 .xix * v .xix) s0 := by
    have := ((hγ .Phi).sub (hγ .xit)).sub (((hγ .xix).pow 2).div_const 2)
    refine this.congr_deriv ?_
    push_cast; ring
  have hpsix : HasDerivAt (fun s => psixJ (γ s))
      (v .Phix - v .xixt - (v .xix * γ s0 .xixx + γ s0 .xix * v .xixx)) s0 :=
    ((hγ .Phix).sub (hγ .xixt)).sub ((hγ .xix).mul (hγ .xixx))
  have hU := hpsix.sub (hγ .chix)
  have hA := ((((hγ .Phix).pow 2).neg.add (hU.pow 2)).add (hγ .sw)).add ((hpsi.pow 2).const_mul (mu ^ 2))
  have hL := ((hA.const_mul (1 / (2 * K))).sub ((hγ .rho).mul (hγ .Phi))).add (hγ .cham)
  refine hL.congr_deriv ?_
  simp only [dLag1, Pi.sub_apply]; push_cast; ring

/-- **The jet partial** of `L` in slot `k` at `P`: the derivative along that slot alone. -/
noncomputable def pd1 (L : Pt1 → ℝ) (k : S1) (P : Pt1) : ℝ := deriv (fun s => L (Function.update P k s)) (P k)

/-- moving one slot is a curve of jet points with velocity `Pi.single k 1` -/
theorem hasDerivAt_update (P : Pt1) (k : S1) :
    ∀ j, HasDerivAt (fun s => Function.update P k s j) ((Pi.single k (1 : ℝ) : Pt1) j) (P k) := by
  intro j
  by_cases hj : j = k
  · subst hj
    simp only [Function.update_self, Pi.single_eq_same]
    exact hasDerivAt_id' (P j)
  · simpa [Function.update_of_ne hj, Pi.single_apply, hj] using hasDerivAt_const (P k) (P j)

/-- **Every jet partial of `Lag1` is its differential along the unit slot** (obtained by `HasDerivAt`). -/
theorem pd1_eq (K mu : ℝ) (k : S1) (P : Pt1) : pd1 (Lag1 K mu) k P = dLag1 K mu P (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_Lag1 K mu (fun s => Function.update P k s) (Pi.single k (1 : ℝ)) (P k) (hasDerivAt_update P k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

/-! The seven jet partials the xi and Phi equations use (ZBS2's normalisation; `U = psi_x - chi_x`). -/

theorem pd_xi (K mu : ℝ) (P : Pt1) : pd1 (Lag1 K mu) .xi P = 0 := by
  rw [pd1_eq]; simp [dLag1]

theorem pd_xit (K mu : ℝ) (P : Pt1) : pd1 (Lag1 K mu) .xit P = -(mu ^ 2 / K) * psiJ P := by
  rw [pd1_eq]; simp [dLag1]; ring

theorem pd_xix (K mu : ℝ) (P : Pt1) : pd1 (Lag1 K mu) .xix P =
    -((psixJ P - P .chix) * P .xixx) / K - mu ^ 2 / K * (psiJ P * P .xix) := by
  rw [pd1_eq]; simp [dLag1]; ring

theorem pd_xixt (K mu : ℝ) (P : Pt1) : pd1 (Lag1 K mu) .xixt P = -(psixJ P - P .chix) / K := by
  rw [pd1_eq]; simp [dLag1]; ring

theorem pd_xixx (K mu : ℝ) (P : Pt1) : pd1 (Lag1 K mu) .xixx P = -((psixJ P - P .chix) * P .xix) / K := by
  rw [pd1_eq]; simp [dLag1]; ring

theorem pd_Phi (K mu : ℝ) (P : Pt1) : pd1 (Lag1 K mu) .Phi P = mu ^ 2 / K * psiJ P - P .rho := by
  rw [pd1_eq]; simp [dLag1]; ring

theorem pd_Phix (K mu : ℝ) (P : Pt1) : pd1 (Lag1 K mu) .Phix P = ((psixJ P - P .chix) - P .Phix) / K := by
  rw [pd1_eq]; simp [dLag1]; ring

/-! ## 3. Fields, the composite psi, the charge N, the flux J, and the DERIVED Euler–Lagrange expressions (1+1) -/

/-- the fields of the carrier as functions of (t, x); `sw` (S W_Q), `cham` (chameleon density) are spectators -/
structure Fld where
  Phi : ℝ → ℝ → ℝ
  xi : ℝ → ℝ → ℝ
  chi : ℝ → ℝ → ℝ
  rho : ℝ → ℝ → ℝ
  sw : ℝ → ℝ → ℝ
  cham : ℝ → ℝ → ℝ

/-- the jet point of the fields at (t, x) -/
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

/-- the jet partial of `L` in slot `k`, evaluated along the fields -/
def Pf (L : Pt1 → ℝ) (k : S1) (f : Fld) : ℝ → ℝ → ℝ := fun t x => pd1 L k (jet1 f t x)

/-- **The Euler–Lagrange expression with respect to xi**, by the standard second-order formula
dL/dxi - d_t dL/dxi_t - d_x dL/dxi_x + d_t d_x dL/dxi_xt + d_x d_x dL/dxi_xx
(the slot `xixt` is d_x d_t xi, so integration by parts gives d_t d_x; see `EL_order_free`). -/
def ELgen1 (L : Pt1 → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  Pf L .xi f t x - dt (Pf L .xit f) t x - dx (Pf L .xix f) t x
    + dt (dx (Pf L .xixt f)) t x + dx (dx (Pf L .xixx f)) t x

/-- the same with the mixed term in the other order -/
def ELgen1' (L : Pt1 → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  Pf L .xi f t x - dt (Pf L .xit f) t x - dx (Pf L .xix f) t x
    + dx (dt (Pf L .xixt f)) t x + dx (dx (Pf L .xixx f)) t x

/-- **The Euler–Lagrange expression with respect to Phi**: dL/dPhi - d_x dL/dPhi_x. -/
def ELPhigen (L : Pt1 → ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  Pf L .Phi f t x - dx (Pf L .Phix f) t x

/-- **psi as the explicit composite function** Phi - xi_t - xi_x^2/2 -/
def psiF (f : Fld) : ℝ → ℝ → ℝ := fun t x => f.Phi t x - dt f.xi t x - dx f.xi t x ^ 2 / 2

/-- **The charge** N = Lap(psi - chi)/K - mu_K^2 psi/K (ZBS2's `noether_shift`) -/
def Nch (K mu : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  dx (dx (fun t x => psiF f t x - f.chi t x)) t x / K - mu ^ 2 * psiF f t x / K

/-- **The flux** J = xi_x N -/
def Jfl (K mu : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x => dx f.xi t x * Nch K mu f t x

/-- SPINE3's doubled Lagrangian 2 L -/
def Lag2 (K mu : ℝ) (P : Pt1) : ℝ := 2 * Lag1 K mu P

/-- psi_x - chi_x along the fields -/
def UF (f : Fld) : ℝ → ℝ → ℝ := fun t x => dx (psiF f) t x - dx f.chi t x

/-- smoothness of the three dynamical fields -/
structure SmF (f : Fld) : Prop where
  Phi : Sm f.Phi
  xi : Sm f.xi
  chi : Sm f.chi

theorem Sm_psi {f : Fld} (h : SmF f) : Sm (psiF f) :=
  (h.Phi.sub (Sm_dt h.xi)).sub (((Sm_dx h.xi).pow 2).div_const 2)

theorem Sm_U {f : Fld} (h : SmF f) : Sm (UF f) := (Sm_dx (Sm_psi h)).sub (Sm_dx h.chi)

/-- **The jet chain rule of the composite, proved**: the x-derivative of psi = Phi - xi_t - xi_x^2/2 is
Phi_x - xi_xt - xi_x xi_xx. -/
theorem dx_psi {f : Fld} (h : SmF f) (t x : ℝ) :
    dx (psiF f) t x = dx f.Phi t x - dx (dt f.xi) t x - dx f.xi t x * dx (dx f.xi) t x := by
  have := ((hX h.Phi t x).sub (hX (Sm_dt h.xi) t x)).sub (((hX (Sm_dx h.xi) t x).pow 2).div_const 2)
  exact (this.congr_deriv (by push_cast; ring)).deriv

theorem psixJ_jet {f : Fld} (h : SmF f) (t x : ℝ) : psixJ (jet1 f t x) = dx (psiF f) t x := by
  rw [dx_psi h]; rfl

theorem psiJ_jet (f : Fld) (t x : ℝ) : psiJ (jet1 f t x) = psiF f t x := rfl

theorem dx_psi_chi {f : Fld} (h : SmF f) : dx (fun t x => psiF f t x - f.chi t x) = UF f := by
  funext t x; exact ((hX (Sm_psi h) t x).sub (hX h.chi t x)).deriv

theorem Nch_form {f : Fld} (h : SmF f) (K mu : ℝ) :
    Nch K mu f = fun t x => dx (UF f) t x / K - mu ^ 2 * psiF f t x / K := by
  funext t x; simp only [Nch, dx_psi_chi h]

/-! Closed forms of the partials along the fields (from `pd_*`, i.e. from the `HasDerivAt` proofs). -/

theorem Pf_xi (K mu : ℝ) (f : Fld) : Pf (Lag1 K mu) .xi f = fun _ _ => 0 := by
  funext t x; exact pd_xi K mu _

theorem Pf_xit (K mu : ℝ) (f : Fld) : Pf (Lag1 K mu) .xit f = fun t x => -(mu ^ 2 / K) * psiF f t x := by
  funext t x; exact pd_xit K mu _

theorem Pf_xix {f : Fld} (h : SmF f) (K mu : ℝ) : Pf (Lag1 K mu) .xix f =
    fun t x => -(UF f t x * dx (dx f.xi) t x) / K - mu ^ 2 / K * (psiF f t x * dx f.xi t x) := by
  funext t x; simp only [Pf, pd_xix, psixJ_jet h, psiJ_jet]; rfl

theorem Pf_xixt {f : Fld} (h : SmF f) (K mu : ℝ) : Pf (Lag1 K mu) .xixt f = fun t x => -UF f t x / K := by
  funext t x; simp only [Pf, pd_xixt, psixJ_jet h]; rfl

theorem Pf_xixx {f : Fld} (h : SmF f) (K mu : ℝ) :
    Pf (Lag1 K mu) .xixx f = fun t x => -(UF f t x * dx f.xi t x) / K := by
  funext t x; simp only [Pf, pd_xixx, psixJ_jet h]; rfl

theorem Pf_Phi (K mu : ℝ) (f : Fld) : Pf (Lag1 K mu) .Phi f = fun t x => mu ^ 2 / K * psiF f t x - f.rho t x := by
  funext t x; exact pd_Phi K mu _

theorem Pf_Phix {f : Fld} (h : SmF f) (K mu : ℝ) :
    Pf (Lag1 K mu) .Phix f = fun t x => (UF f t x - dx f.Phi t x) / K := by
  funext t x; simp only [Pf, pd_Phix, psixJ_jet h]; rfl

/-! ## 4. C1: the xi equation is the conservation law (1+1) -/

/-- **C1 (ZBS2's normalisation)**: for smooth Phi, xi, chi and ANY rho_b, S W_Q, chameleon density, at every (t, x),
d_t N + d_x (xi_x N) + EL_xi = 0, with EL_xi derived from ZBS2's Lagrangian. -/
theorem xi_conservation_1p1 {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    dt (Nch K mu f) t x + dx (Jfl K mu f) t x + ELgen1 (Lag1 K mu) f t x = 0 := by
  have sxx := Sm_dx h.xi
  have sxxx := Sm_dx sxx
  have sp := Sm_psi h
  have sU := Sm_U h
  have sdU := Sm_dx sU
  have eN : dt (fun t x => dx (UF f) t x / K - mu ^ 2 * psiF f t x / K) t x
      = dt (dx (UF f)) t x / K - mu ^ 2 * dt (psiF f) t x / K :=
    (((hT sdU t x).div_const K).sub (((hT sp t x).const_mul (mu ^ 2)).div_const K)).deriv
  have eJ : dx (fun t x => dx f.xi t x * (dx (UF f) t x / K - mu ^ 2 * psiF f t x / K)) t x
      = dx (dx f.xi) t x * (dx (UF f) t x / K - mu ^ 2 * psiF f t x / K)
        + dx f.xi t x * (dx (dx (UF f)) t x / K - mu ^ 2 * dx (psiF f) t x / K) :=
    ((hX sxx t x).mul (((hX sdU t x).div_const K).sub
      (((hX sp t x).const_mul (mu ^ 2)).div_const K))).deriv
  have ea : dt (fun t x => -(mu ^ 2 / K) * psiF f t x) t x = -(mu ^ 2 / K) * dt (psiF f) t x :=
    ((hT sp t x).const_mul (-(mu ^ 2 / K))).deriv
  have eb : dx (fun t x => -(UF f t x * dx (dx f.xi) t x) / K - mu ^ 2 / K * (psiF f t x * dx f.xi t x)) t x
      = -(dx (UF f) t x * dx (dx f.xi) t x + UF f t x * dx (dx (dx f.xi)) t x) / K
        - mu ^ 2 / K * (dx (psiF f) t x * dx f.xi t x + psiF f t x * dx (dx f.xi) t x) :=
    ((((hX sU t x).mul (hX sxxx t x)).neg.div_const K).sub
      (((hX sp t x).mul (hX sxx t x)).const_mul (mu ^ 2 / K))).deriv
  have ec1 : dx (fun t x => -UF f t x / K) = fun t x => -dx (UF f) t x / K := by
    funext t x; exact ((hX sU t x).neg.div_const K).deriv
  have ec2 : dt (fun t x => -dx (UF f) t x / K) t x = -dt (dx (UF f)) t x / K :=
    ((hT sdU t x).neg.div_const K).deriv
  have ed1 : dx (fun t x => -(UF f t x * dx f.xi t x) / K)
      = fun t x => -(dx (UF f) t x * dx f.xi t x + UF f t x * dx (dx f.xi) t x) / K := by
    funext t x; exact (((hX sU t x).mul (hX sxx t x)).neg.div_const K).deriv
  have ed2 : dx (fun t x => -(dx (UF f) t x * dx f.xi t x + UF f t x * dx (dx f.xi) t x) / K) t x
      = -((dx (dx (UF f)) t x * dx f.xi t x + dx (UF f) t x * dx (dx f.xi) t x)
          + (dx (UF f) t x * dx (dx f.xi) t x + UF f t x * dx (dx (dx f.xi)) t x)) / K :=
    ((((hX sdU t x).mul (hX sxx t x)).add ((hX sU t x).mul (hX sxxx t x))).neg.div_const K).deriv
  have hJ : Jfl K mu f = fun t x => dx f.xi t x * (dx (UF f) t x / K - mu ^ 2 * psiF f t x / K) := by
    funext t x; simp only [Jfl, Nch_form h]
  simp only [ELgen1, Nch_form h, hJ, Pf_xi, Pf_xit, Pf_xix h, Pf_xixt h, Pf_xixx h, ec1, ed1]
  rw [eN, eJ, ea, eb, ec2, ed2]
  ring

/-- the flux in ZBS2's form, dL/dxi_x - d_x dL/dxi_xx, IS xi_x N (ZBS2 / SPINE3's "identical to xi_x N") -/
theorem zbs2_flux_eq {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    Pf (Lag1 K mu) .xix f t x - dx (Pf (Lag1 K mu) .xixx f) t x = Jfl K mu f t x := by
  have ed1 : dx (fun t x => -(UF f t x * dx f.xi t x) / K) t x
      = -(dx (UF f) t x * dx f.xi t x + UF f t x * dx (dx f.xi) t x) / K :=
    (((hX (Sm_U h) t x).mul (hX (Sm_dx h.xi) t x)).neg.div_const K).deriv
  simp only [Pf_xix h, Pf_xixx h, Jfl, Nch_form h]
  rw [ed1]; ring

/-- the other ordering of the mixed term gives the same Euler–Lagrange expression (mixed partials commute) -/
theorem EL_order_free {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    ELgen1' (Lag1 K mu) f t x = ELgen1 (Lag1 K mu) f t x := by
  have hs : Sm (Pf (Lag1 K mu) .xixt f) := by
    rw [Pf_xixt h]; exact ((Sm_U h).neg).div_const K
  simp only [ELgen1', ELgen1, mixed_symm hs t x]

/-- C1 with the mixed term in the other order -/
theorem xi_conservation_1p1' {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    dt (Nch K mu f) t x + dx (Jfl K mu f) t x + ELgen1' (Lag1 K mu) f t x = 0 := by
  rw [EL_order_free h]; exact xi_conservation_1p1 h K mu t x

/-! Doubling (SPINE3's normalisation). -/

theorem dt_cmul (c : ℝ) (F : ℝ → ℝ → ℝ) : dt (fun t x => c * F t x) = fun t x => c * dt F t x := by
  funext t x; exact congrFun (deriv_const_mul_field' (𝕜 := ℝ) c (v := fun s => F s x)) t

theorem dx_cmul (c : ℝ) (F : ℝ → ℝ → ℝ) : dx (fun t x => c * F t x) = fun t x => c * dx F t x := by
  funext t x; exact congrFun (deriv_const_mul_field' (𝕜 := ℝ) c (v := fun y => F t y)) x

theorem Pf_two (K mu : ℝ) (k : S1) (f : Fld) : Pf (Lag2 K mu) k f = fun t x => 2 * Pf (Lag1 K mu) k f t x := by
  funext t x
  exact congrFun (deriv_const_mul_field' (𝕜 := ℝ) (2 : ℝ)
    (v := fun s => Lag1 K mu (Function.update (jet1 f t x) k s))) _

theorem ELgen1_two (K mu : ℝ) (f : Fld) (t x : ℝ) :
    ELgen1 (Lag2 K mu) f t x = 2 * ELgen1 (Lag1 K mu) f t x := by
  simp only [ELgen1, Pf_two, dt_cmul, dx_cmul]; ring

theorem ELPhigen_two (K mu : ℝ) (f : Fld) (t x : ℝ) :
    ELPhigen (Lag2 K mu) f t x = 2 * ELPhigen (Lag1 K mu) f t x := by
  simp only [ELPhigen, Pf_two, dx_cmul]; ring

/-- **C1 (SPINE3's normalisation, doubled Lagrangian)**: 2 (d_t N + d_x J) + EL_xi[2L] = 0. -/
theorem xi_conservation_1p1_doubled {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    2 * (dt (Nch K mu f) t x + dx (Jfl K mu f) t x) + ELgen1 (Lag2 K mu) f t x = 0 := by
  rw [ELgen1_two]; linear_combination 2 * xi_conservation_1p1 h K mu t x

/-! ## 5. C2: the Phi equation's source (1+1) -/

/-- **C2 (ZBS2's normalisation)**: EL_Phi = Lap Phi / K - rho_b - N. -/
theorem phi_source_1p1 {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    ELPhigen (Lag1 K mu) f t x = dx (dx f.Phi) t x / K - f.rho t x - Nch K mu f t x := by
  have e : dx (fun t x => (UF f t x - dx f.Phi t x) / K) t x = (dx (UF f) t x - dx (dx f.Phi) t x) / K :=
    (((hX (Sm_U h) t x).sub (hX (Sm_dx h.Phi) t x)).div_const K).deriv
  simp only [ELPhigen, Pf_Phi, Pf_Phix h, Nch_form h]
  rw [e]; ring

/-- **C2 (doubled)**: EL_Phi[2L] = 2 (Lap Phi / K - rho_b - N) (SPINE3's F2). -/
theorem phi_source_1p1_doubled {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    ELPhigen (Lag2 K mu) f t x = 2 * (dx (dx f.Phi) t x / K - f.rho t x - Nch K mu f t x) := by
  rw [ELPhigen_two, phi_source_1p1 h]

/-! ## 6. Consistency: the hypotheses are met by fields that vary in t and in x -/

/-- an explicit configuration: Phi = t x, xi = t^2 x + t x^3, chi = x^2 + t, rho_b = 1 + x, S W_Q = t x^2,
chameleon density = t -/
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

/-- the instance is not constant in t nor in x, for any of the three dynamical fields -/
theorem f0_nontrivial :
    f0.xi 0 1 ≠ f0.xi 1 1 ∧ f0.xi 1 0 ≠ f0.xi 1 1 ∧ f0.Phi 0 1 ≠ f0.Phi 1 1 ∧ f0.Phi 1 0 ≠ f0.Phi 1 1 ∧
      f0.chi 0 1 ≠ f0.chi 1 1 ∧ f0.chi 1 0 ≠ f0.chi 1 1 := by
  simp only [f0]; norm_num

/-- C1 holds on the instance (the theorem is not vacuous) -/
theorem f0_conservation (K mu t x : ℝ) :
    dt (Nch K mu f0) t x + dx (Jfl K mu f0) t x + ELgen1 (Lag1 K mu) f0 t x = 0 :=
  xi_conservation_1p1 f0_smooth K mu t x

/-! ## 7. C4: what SPINE3's jet transcription got wrong

SPINE3 (`SPINE3/Carrier.lean`) writes the doubled `dL/dxi_x` as `-(2 kinv (D 1 (D 1 xix)) (psix - D 1 chi))`, i.e. with
the factor xi_xxx, and adds the composite's chain term `- D 1 (dL/dq1 · xi_x)` separately. The derived partial
(`pd_xix`) has the factor xi_xx: d psi_x / d xi_x = -xi_xx. Transcribed to functions (ZBS2's normalisation),
SPINE3's EL is `ELspine3` below; its residual is exactly d_x[(psi_x - chi_x)(xi_xxx - xi_xx)]/K, i.e. SPINE3's §4
residual `kinv · 2 · ∂_x((Phi_x - chi_x)(xi_xxx - xi_xx)) + (xi-only terms)` after doubling, the xi-only terms being
the -xi_xt - xi_x xi_xx part of psi_x. -/

/-- SPINE3's xi-EL, transcribed to functions and halved to ZBS2's normalisation -/
def ELspine3 (K mu : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  Pf (Lag1 K mu) .xi f t x - dt (Pf (Lag1 K mu) .xit f) t x
    - dx (fun t x => -(UF f t x * dx (dx (dx f.xi)) t x) / K) t x
    + dt (dx (Pf (Lag1 K mu) .xixt f)) t x + dx (dx (Pf (Lag1 K mu) .xixx f)) t x
    - dx (fun t x => -(mu ^ 2 / K) * psiF f t x * dx f.xi t x) t x

/-- **C4**: SPINE3's EL misses the conservation law by exactly d_x[(psi_x - chi_x)(xi_xxx - xi_xx)]/K. -/
theorem spine3_residual {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    dt (Nch K mu f) t x + dx (Jfl K mu f) t x + ELspine3 K mu f t x
      = dx (fun t x => UF f t x * (dx (dx (dx f.xi)) t x - dx (dx f.xi) t x) / K) t x := by
  have sxx := Sm_dx h.xi
  have sxxx := Sm_dx sxx
  have s4 := Sm_dx sxxx
  have sp := Sm_psi h
  have sU := Sm_U h
  have base := xi_conservation_1p1 h K mu t x
  have eb : dx (Pf (Lag1 K mu) .xix f) t x
      = -(dx (UF f) t x * dx (dx f.xi) t x + UF f t x * dx (dx (dx f.xi)) t x) / K
        - mu ^ 2 / K * (dx (psiF f) t x * dx f.xi t x + psiF f t x * dx (dx f.xi) t x) := by
    rw [Pf_xix h]
    exact ((((hX sU t x).mul (hX sxxx t x)).neg.div_const K).sub
      (((hX sp t x).mul (hX sxx t x)).const_mul (mu ^ 2 / K))).deriv
  have es : dx (fun t x => -(UF f t x * dx (dx (dx f.xi)) t x) / K) t x
      = -(dx (UF f) t x * dx (dx (dx f.xi)) t x + UF f t x * dx (dx (dx (dx f.xi))) t x) / K :=
    (((hX sU t x).mul (hX s4 t x)).neg.div_const K).deriv
  have eq : dx (fun t x => -(mu ^ 2 / K) * psiF f t x * dx f.xi t x) t x
      = -(mu ^ 2 / K) * (dx (psiF f) t x * dx f.xi t x + psiF f t x * dx (dx f.xi) t x) := by
    have := ((hX sp t x).const_mul (-(mu ^ 2 / K))).mul (hX sxx t x)
    exact (this.congr_deriv (by ring)).deriv
  have er : dx (fun t x => UF f t x * (dx (dx (dx f.xi)) t x - dx (dx f.xi) t x) / K) t x
      = (dx (UF f) t x * (dx (dx (dx f.xi)) t x - dx (dx f.xi) t x)
          + UF f t x * (dx (dx (dx (dx f.xi))) t x - dx (dx (dx f.xi)) t x)) / K :=
    (((hX sU t x).mul ((hX s4 t x).sub (hX sxxx t x))).div_const K).deriv
  simp only [ELgen1] at base
  simp only [ELspine3]
  rw [es, eq, er]
  rw [eb] at base
  linear_combination base

/-- on Phi = x, chi = 0, xi = x^2/2 (any rho_b, spectators) SPINE3's residual is 1/K at every point: not zero -/
def f1 : Fld where
  Phi := fun _ x => x
  xi := fun _ x => x ^ 2 / 2
  chi := fun _ _ => 0
  rho := fun _ _ => 0
  sw := fun _ _ => 0
  cham := fun _ _ => 0

theorem f1_smooth : SmF f1 where
  Phi := by unfold Sm unc f1; fun_prop
  xi := by unfold Sm unc f1; fun_prop
  chi := by unfold Sm unc f1; fun_prop

theorem spine3_residual_f1 (K mu t x : ℝ) :
    dt (Nch K mu f1) t x + dx (Jfl K mu f1) t x + ELspine3 K mu f1 t x = 1 / K := by
  rw [spine3_residual f1_smooth]
  have e1 : dx f1.xi = fun _ x => x := by
    funext t x; exact ((hasDerivAt_pow 2 x).div_const 2 |>.congr_deriv (by push_cast; ring)).deriv
  have e2 : dx (fun _ x : ℝ => x) = fun _ _ => (1 : ℝ) := by
    funext t x; exact (hasDerivAt_id' x).deriv
  have e3 : dx (fun _ _ : ℝ => (1 : ℝ)) = fun _ _ => (0 : ℝ) := by
    funext t x; exact (hasDerivAt_const x (1 : ℝ)).deriv
  have e4 : dt f1.xi = fun _ _ => (0 : ℝ) := by
    funext t x; exact (hasDerivAt_const t (x ^ 2 / 2)).deriv
  have e5 : dx (fun _ _ : ℝ => (0 : ℝ)) = fun _ _ => (0 : ℝ) := by
    funext t x; exact (hasDerivAt_const x (0 : ℝ)).deriv
  have ePsi : psiF f1 = fun _ x => x - x ^ 2 / 2 := by
    funext t x; simp only [psiF, e1, e4]; simp [f1]
  have eU : UF f1 = fun _ x => 1 - x := by
    funext t x
    have : dx (fun _ x : ℝ => x - x ^ 2 / 2) t x = 1 - x :=
      (((hasDerivAt_id' x).sub ((hasDerivAt_pow 2 x).div_const 2)).congr_deriv (by push_cast; ring)).deriv
    simp only [UF, ePsi, this]
    have : f1.chi = fun _ _ => (0 : ℝ) := rfl
    rw [this, e5]; ring
  simp only [eU, e1, e2, e3]
  have : dx (fun _ x : ℝ => (1 - x) * (0 - 1) / K) t x = 1 / K :=
    ((((hasDerivAt_const x (1 : ℝ)).sub (hasDerivAt_id' x)).mul_const (0 - 1 : ℝ)).div_const K
      |>.congr_deriv (by ring)).deriv
  exact this

/-- **C4, non-vacuous**: SPINE3's EL does not give the conservation law (residual 1/K ≠ 0 on `f1`), whereas the
derived EL does (`xi_conservation_1p1`, on the same fields). -/
theorem spine3_not_conservation (K mu t x : ℝ) (hK : K ≠ 0) :
    dt (Nch K mu f1) t x + dx (Jfl K mu f1) t x + ELspine3 K mu f1 t x ≠ 0 ∧
      dt (Nch K mu f1) t x + dx (Jfl K mu f1) t x + ELgen1 (Lag1 K mu) f1 t x = 0 := by
  rw [spine3_residual_f1]
  exact ⟨one_div_ne_zero hK, xi_conservation_1p1 f1_smooth K mu t x⟩

/-! ## 8. C3: the same in 3+1, in components

Space is `Fin 3 → ℝ`; `eI i = Pi.single i 1` is the i-th unit vector; `dI i F t X` is the derivative of F along
X + s eI i at s = 0. Second jets are carried as the ORDERED partials `xi2 i j = d_i d_j xi` (all nine) and
`xit1 i = d_i d_t xi`; integration by parts then gives the terms d_j d_i dL/dxi_ij and d_t d_i dL/dxi_ti. -/

/-- the i-th unit vector of space -/
def eI (i : Fin 3) : Fin 3 → ℝ := Pi.single i 1

/-- the uncurried field -/
def unc3 (F : ℝ → (Fin 3 → ℝ) → ℝ) : ℝ × (Fin 3 → ℝ) → ℝ := fun p => F p.1 p.2

/-- a smooth field of (t, X) -/
def Sm3 (F : ℝ → (Fin 3 → ℝ) → ℝ) : Prop := ContDiff ℝ ∞ (unc3 F)

/-- d_t -/
def dT (F : ℝ → (Fin 3 → ℝ) → ℝ) : ℝ → (Fin 3 → ℝ) → ℝ := fun t X => deriv (fun s => F s X) t

/-- d_i -/
def dI (i : Fin 3) (F : ℝ → (Fin 3 → ℝ) → ℝ) : ℝ → (Fin 3 → ℝ) → ℝ :=
  fun t X => deriv (fun s : ℝ => F t (X + s • eI i)) 0

theorem hasDerivAt_T3_fderiv {F : ℝ → (Fin 3 → ℝ) → ℝ} (h : Sm3 F) (t : ℝ) (X : Fin 3 → ℝ) :
    HasDerivAt (fun s => F s X) (fderiv ℝ (unc3 F) (t, X) (1, 0)) t := by
  have hd : HasFDerivAt (unc3 F) (fderiv ℝ (unc3 F) (t, X)) (t, X) :=
    ((h.differentiable (by simp)) (t, X)).hasFDerivAt
  have hc : HasDerivAt (fun s : ℝ => (s, X)) ((1 : ℝ), (0 : Fin 3 → ℝ)) t :=
    (hasDerivAt_id t).prodMk (hasDerivAt_const t X)
  exact hd.comp_hasDerivAt t hc

theorem hasDerivAt_I3_fderiv {F : ℝ → (Fin 3 → ℝ) → ℝ} (h : Sm3 F) (i : Fin 3) (t : ℝ) (X : Fin 3 → ℝ) :
    HasDerivAt (fun s : ℝ => F t (X + s • eI i)) (fderiv ℝ (unc3 F) (t, X) (0, eI i)) 0 := by
  have hd : HasFDerivAt (unc3 F) (fderiv ℝ (unc3 F) (t, X)) (t, X) :=
    ((h.differentiable (by simp)) (t, X)).hasFDerivAt
  have hc : HasDerivAt (fun s : ℝ => (t, X + s • eI i)) ((0 : ℝ), eI i) 0 := by
    have := (hasDerivAt_const (0 : ℝ) t).prodMk (((hasDerivAt_id' (0 : ℝ)).smul_const (eI i)).const_add X)
    simpa using this
  exact hd.comp_hasDerivAt_of_eq 0 hc (by simp)

theorem dT_fderiv {F : ℝ → (Fin 3 → ℝ) → ℝ} (h : Sm3 F) (t : ℝ) (X : Fin 3 → ℝ) :
    dT F t X = fderiv ℝ (unc3 F) (t, X) (1, 0) := (hasDerivAt_T3_fderiv h t X).deriv

theorem dI_fderiv {F : ℝ → (Fin 3 → ℝ) → ℝ} (h : Sm3 F) (i : Fin 3) (t : ℝ) (X : Fin 3 → ℝ) :
    dI i F t X = fderiv ℝ (unc3 F) (t, X) (0, eI i) := (hasDerivAt_I3_fderiv h i t X).deriv

theorem hT3 {F : ℝ → (Fin 3 → ℝ) → ℝ} (h : Sm3 F) (t : ℝ) (X : Fin 3 → ℝ) :
    HasDerivAt (fun s => F s X) (dT F t X) t := by
  rw [dT_fderiv h]; exact hasDerivAt_T3_fderiv h t X

theorem hI3 {F : ℝ → (Fin 3 → ℝ) → ℝ} (h : Sm3 F) (i : Fin 3) (t : ℝ) (X : Fin 3 → ℝ) :
    HasDerivAt (fun s : ℝ => F t (X + s • eI i)) (dI i F t X) 0 := by
  rw [dI_fderiv h]; exact hasDerivAt_I3_fderiv h i t X

/-- read off d_i from a `HasDerivAt` along the line X + s eI i (the value at s = 0 simplified) -/
theorem dI_of {F : ℝ → (Fin 3 → ℝ) → ℝ} {i : Fin 3} {t : ℝ} {X : Fin 3 → ℝ} {v w : ℝ}
    (h : HasDerivAt (fun s : ℝ => F t (X + s • eI i)) v 0) (hv : v = w) : dI i F t X = w := by
  rw [← hv]; exact h.deriv

theorem Sm3_dT {F : ℝ → (Fin 3 → ℝ) → ℝ} (h : Sm3 F) : Sm3 (dT F) := by
  have e : unc3 (dT F) = fun p => fderiv ℝ (unc3 F) p (1, 0) := by
    funext p; exact dT_fderiv h p.1 p.2
  unfold Sm3; rw [e]
  exact (contDiff_infty_iff_fderiv.1 h).2.clm_apply contDiff_const

theorem Sm3_dI {F : ℝ → (Fin 3 → ℝ) → ℝ} (i : Fin 3) (h : Sm3 F) : Sm3 (dI i F) := by
  have e : unc3 (dI i F) = fun p => fderiv ℝ (unc3 F) p (0, eI i) := by
    funext p; exact dI_fderiv h i p.1 p.2
  unfold Sm3; rw [e]
  exact (contDiff_infty_iff_fderiv.1 h).2.clm_apply contDiff_const

/-- the 3+1 jet slots -/
inductive S3
  | Phi | Phi1 (i : Fin 3) | chi1 (i : Fin 3) | rho | sw | cham
  | xi | xit | xi1 (i : Fin 3) | xit1 (i : Fin 3) | xi2 (i j : Fin 3)
  deriving DecidableEq

abbrev Pt3 := S3 → ℝ

/-- psi = Phi - xi_t - |grad xi|^2/2 -/
def psiJ3 (P : Pt3) : ℝ := P .Phi - P .xit - (∑ j, P (.xi1 j) ^ 2) / 2

/-- psi_i = Phi_i - xi_it - sum_j xi_j xi_ij (jet expression; `dI_psi3` proves it along smooth fields) -/
def psixJ3 (P : Pt3) (i : Fin 3) : ℝ := P (.Phi1 i) - P (.xit1 i) - ∑ j, P (.xi1 j) * P (.xi2 i j)

/-- **ZBS2's Lagrangian in 3+1** (`zbs2_q1.py`, `L3`, plus the chameleon spectator) -/
def Lag3 (K mu : ℝ) (P : Pt3) : ℝ :=
  1 / (2 * K) * (-(∑ i, P (.Phi1 i) ^ 2) + ∑ i, (psixJ3 P i - P (.chi1 i)) ^ 2 + P .sw + mu ^ 2 * psiJ3 P ^ 2)
    - P .rho * P .Phi + P .cham

def dLag3 (K mu : ℝ) (P v : Pt3) : ℝ :=
  1 / (2 * K) * (-(∑ i, 2 * P (.Phi1 i) * v (.Phi1 i))
      + ∑ i, 2 * (psixJ3 P i - P (.chi1 i))
          * (v (.Phi1 i) - v (.xit1 i) - ∑ j, (v (.xi1 j) * P (.xi2 i j) + P (.xi1 j) * v (.xi2 i j))
              - v (.chi1 i))
      + v .sw + mu ^ 2 * (2 * psiJ3 P * (v .Phi - v .xit - ∑ j, P (.xi1 j) * v (.xi1 j))))
    - (v .rho * P .Phi + P .rho * v .Phi) + v .cham

theorem hasDerivAt_Lag3 (K mu : ℝ) (γ : ℝ → Pt3) (v : Pt3) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => Lag3 K mu (γ s)) (dLag3 K mu (γ s0) v) s0 := by
  have hpsi : HasDerivAt (fun s => psiJ3 (γ s))
      (v .Phi - v .xit - ∑ j, γ s0 (.xi1 j) * v (.xi1 j)) s0 := by
    have hs := HasDerivAt.fun_sum (u := Finset.univ) (fun j _ => (hγ (.xi1 j)).pow 2)
    have := ((hγ .Phi).sub (hγ .xit)).sub (hs.div_const 2)
    refine this.congr_deriv ?_
    simp only [Fin.sum_univ_three]; push_cast; ring
  have hpsix : ∀ i, HasDerivAt (fun s => psixJ3 (γ s) i)
      (v (.Phi1 i) - v (.xit1 i) - ∑ j, (v (.xi1 j) * γ s0 (.xi2 i j) + γ s0 (.xi1 j) * v (.xi2 i j))) s0 :=
    fun i => ((hγ (.Phi1 i)).sub (hγ (.xit1 i))).sub
      (HasDerivAt.fun_sum (u := Finset.univ) (fun j _ => (hγ (.xi1 j)).mul (hγ (.xi2 i j))))
  have hP := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ => (hγ (.Phi1 i)).pow 2)
  have hU := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ => ((hpsix i).sub (hγ (.chi1 i))).pow 2)
  have hA := ((hP.neg.add hU).add (hγ .sw)).add ((hpsi.pow 2).const_mul (mu ^ 2))
  have hL := ((hA.const_mul (1 / (2 * K))).sub ((hγ .rho).mul (hγ .Phi))).add (hγ .cham)
  refine hL.congr_deriv ?_
  simp only [dLag3, Fin.sum_univ_three, Pi.sub_apply]; push_cast; ring

noncomputable def pd3 (L : Pt3 → ℝ) (k : S3) (P : Pt3) : ℝ := deriv (fun s => L (Function.update P k s)) (P k)

theorem hasDerivAt_update3 (P : Pt3) (k : S3) :
    ∀ j, HasDerivAt (fun s => Function.update P k s j) ((Pi.single k (1 : ℝ) : Pt3) j) (P k) := by
  intro j
  by_cases hj : j = k
  · subst hj
    simp only [Function.update_self, Pi.single_eq_same]
    exact hasDerivAt_id' (P j)
  · simpa [Function.update_of_ne hj, Pi.single_apply, hj] using hasDerivAt_const (P k) (P j)

theorem pd3_eq (K mu : ℝ) (k : S3) (P : Pt3) : pd3 (Lag3 K mu) k P = dLag3 K mu P (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_Lag3 K mu (fun s => Function.update P k s) (Pi.single k (1 : ℝ)) (P k)
    (hasDerivAt_update3 P k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

theorem pd3_xi (K mu : ℝ) (P : Pt3) : pd3 (Lag3 K mu) .xi P = 0 := by
  rw [pd3_eq]; simp [dLag3]

theorem pd3_xit (K mu : ℝ) (P : Pt3) : pd3 (Lag3 K mu) .xit P = -(mu ^ 2 / K) * psiJ3 P := by
  rw [pd3_eq]; simp [dLag3]; ring

theorem pd3_xi1 (K mu : ℝ) (P : Pt3) (m : Fin 3) : pd3 (Lag3 K mu) (.xi1 m) P =
    -(∑ i, (psixJ3 P i - P (.chi1 i)) * P (.xi2 i m)) / K - mu ^ 2 / K * (psiJ3 P * P (.xi1 m)) := by
  rw [pd3_eq]; fin_cases m <;> simp [dLag3, Pi.single_apply, Fin.sum_univ_three] <;> ring

theorem pd3_xit1 (K mu : ℝ) (P : Pt3) (m : Fin 3) :
    pd3 (Lag3 K mu) (.xit1 m) P = -(psixJ3 P m - P (.chi1 m)) / K := by
  rw [pd3_eq]; fin_cases m <;> simp [dLag3, Pi.single_apply] <;> ring

theorem pd3_xi2 (K mu : ℝ) (P : Pt3) (m n : Fin 3) :
    pd3 (Lag3 K mu) (.xi2 m n) P = -((psixJ3 P m - P (.chi1 m)) * P (.xi1 n)) / K := by
  rw [pd3_eq]; fin_cases m <;> fin_cases n <;> simp [dLag3, Pi.single_apply, Fin.sum_univ_three] <;> ring

theorem pd3_Phi (K mu : ℝ) (P : Pt3) : pd3 (Lag3 K mu) .Phi P = mu ^ 2 / K * psiJ3 P - P .rho := by
  rw [pd3_eq]; simp [dLag3]; ring

theorem pd3_Phi1 (K mu : ℝ) (P : Pt3) (m : Fin 3) :
    pd3 (Lag3 K mu) (.Phi1 m) P = ((psixJ3 P m - P (.chi1 m)) - P (.Phi1 m)) / K := by
  rw [pd3_eq]; fin_cases m <;> simp [dLag3, Pi.single_apply] <;> ring

/-- the 3+1 fields -/
structure Fld3 where
  Phi : ℝ → (Fin 3 → ℝ) → ℝ
  xi : ℝ → (Fin 3 → ℝ) → ℝ
  chi : ℝ → (Fin 3 → ℝ) → ℝ
  rho : ℝ → (Fin 3 → ℝ) → ℝ
  sw : ℝ → (Fin 3 → ℝ) → ℝ
  cham : ℝ → (Fin 3 → ℝ) → ℝ

def jet3 (f : Fld3) (t : ℝ) (X : Fin 3 → ℝ) : Pt3
  | .Phi => f.Phi t X
  | .Phi1 i => dI i f.Phi t X
  | .chi1 i => dI i f.chi t X
  | .rho => f.rho t X
  | .sw => f.sw t X
  | .cham => f.cham t X
  | .xi => f.xi t X
  | .xit => dT f.xi t X
  | .xi1 i => dI i f.xi t X
  | .xit1 i => dI i (dT f.xi) t X
  | .xi2 i j => dI i (dI j f.xi) t X

def Pf3 (L : Pt3 → ℝ) (k : S3) (f : Fld3) : ℝ → (Fin 3 → ℝ) → ℝ := fun t X => pd3 L k (jet3 f t X)

/-- **The xi Euler–Lagrange expression (3+1)**, standard formula over the ordered second jets -/
def EL3 (L : Pt3 → ℝ) (f : Fld3) : ℝ → (Fin 3 → ℝ) → ℝ := fun t X =>
  Pf3 L .xi f t X - dT (Pf3 L .xit f) t X - ∑ i, dI i (Pf3 L (.xi1 i) f) t X
    + ∑ i, dT (dI i (Pf3 L (.xit1 i) f)) t X + ∑ j, ∑ i, dI j (dI i (Pf3 L (.xi2 i j) f)) t X

/-- **The Phi Euler–Lagrange expression (3+1)** -/
def ELPhi3 (L : Pt3 → ℝ) (f : Fld3) : ℝ → (Fin 3 → ℝ) → ℝ := fun t X =>
  Pf3 L .Phi f t X - ∑ i, dI i (Pf3 L (.Phi1 i) f) t X

/-- psi = Phi - xi_t - |grad xi|^2/2, the explicit composite -/
def psiF3 (f : Fld3) : ℝ → (Fin 3 → ℝ) → ℝ := fun t X => f.Phi t X - dT f.xi t X - (∑ j, dI j f.xi t X ^ 2) / 2

/-- **The charge (3+1)**: N = Lap(psi - chi)/K - mu_K^2 psi/K -/
def Nch3 (K mu : ℝ) (f : Fld3) : ℝ → (Fin 3 → ℝ) → ℝ := fun t X =>
  (∑ i, dI i (dI i (fun t X => psiF3 f t X - f.chi t X)) t X) / K - mu ^ 2 * psiF3 f t X / K

/-- **The flux (3+1)**: J_i = xi_i N -/
def Jfl3 (K mu : ℝ) (f : Fld3) (i : Fin 3) : ℝ → (Fin 3 → ℝ) → ℝ := fun t X => dI i f.xi t X * Nch3 K mu f t X

def UF3 (f : Fld3) (i : Fin 3) : ℝ → (Fin 3 → ℝ) → ℝ := fun t X => dI i (psiF3 f) t X - dI i f.chi t X

structure SmF3 (f : Fld3) : Prop where
  Phi : Sm3 f.Phi
  xi : Sm3 f.xi
  chi : Sm3 f.chi

theorem Sm3_psi {f : Fld3} (h : SmF3 f) : Sm3 (psiF3 f) := by
  have hs : ContDiff ℝ ∞ (fun p : ℝ × (Fin 3 → ℝ) => ∑ j ∈ Finset.univ, dI j f.xi p.1 p.2 ^ 2) :=
    ContDiff.sum (f := fun j (p : ℝ × (Fin 3 → ℝ)) => dI j f.xi p.1 p.2 ^ 2) fun j _ => (Sm3_dI j h.xi).pow 2
  exact (h.Phi.sub (Sm3_dT h.xi)).sub (hs.div_const 2)

theorem Sm3_U {f : Fld3} (h : SmF3 f) (i : Fin 3) : Sm3 (UF3 f i) := (Sm3_dI i (Sm3_psi h)).sub (Sm3_dI i h.chi)

/-- the composite's chain rule (3+1), proved -/
theorem dI_psi3 {f : Fld3} (h : SmF3 f) (i : Fin 3) (t : ℝ) (X : Fin 3 → ℝ) :
    dI i (psiF3 f) t X = dI i f.Phi t X - dI i (dT f.xi) t X - ∑ j, dI j f.xi t X * dI i (dI j f.xi) t X := by
  have hs := HasDerivAt.fun_sum (u := Finset.univ) (fun j _ => (hI3 (Sm3_dI j h.xi) i t X).pow 2)
  have := ((hI3 h.Phi i t X).sub (hI3 (Sm3_dT h.xi) i t X)).sub (hs.div_const 2)
  exact (this.congr_deriv (by simp only [Fin.sum_univ_three, zero_smul, add_zero]; push_cast; ring)).deriv

theorem psixJ3_jet {f : Fld3} (h : SmF3 f) (t : ℝ) (X : Fin 3 → ℝ) (i : Fin 3) :
    psixJ3 (jet3 f t X) i = dI i (psiF3 f) t X := by
  rw [dI_psi3 h]; rfl

theorem psiJ3_jet (f : Fld3) (t : ℝ) (X : Fin 3 → ℝ) : psiJ3 (jet3 f t X) = psiF3 f t X := rfl

theorem dI_psi_chi3 {f : Fld3} (h : SmF3 f) (i : Fin 3) :
    dI i (fun t X => psiF3 f t X - f.chi t X) = UF3 f i := by
  funext t X; exact dI_of ((hI3 (Sm3_psi h) i t X).sub (hI3 h.chi i t X)) rfl

theorem Nch3_form {f : Fld3} (h : SmF3 f) (K mu : ℝ) :
    Nch3 K mu f = fun t X => (∑ i, dI i (UF3 f i) t X) / K - mu ^ 2 * psiF3 f t X / K := by
  funext t X; simp only [Nch3, dI_psi_chi3 h]

theorem Pf3_xi (K mu : ℝ) (f : Fld3) : Pf3 (Lag3 K mu) .xi f = fun _ _ => 0 := by
  funext t X; exact pd3_xi K mu _

theorem Pf3_xit (K mu : ℝ) (f : Fld3) : Pf3 (Lag3 K mu) .xit f = fun t X => -(mu ^ 2 / K) * psiF3 f t X := by
  funext t X; exact pd3_xit K mu _

theorem Pf3_xi1 {f : Fld3} (h : SmF3 f) (K mu : ℝ) (m : Fin 3) : Pf3 (Lag3 K mu) (.xi1 m) f =
    fun t X => -(∑ i, UF3 f i t X * dI i (dI m f.xi) t X) / K - mu ^ 2 / K * (psiF3 f t X * dI m f.xi t X) := by
  funext t X; simp only [Pf3, pd3_xi1, psixJ3_jet h, psiJ3_jet]; rfl

theorem Pf3_xit1 {f : Fld3} (h : SmF3 f) (K mu : ℝ) (m : Fin 3) :
    Pf3 (Lag3 K mu) (.xit1 m) f = fun t X => -UF3 f m t X / K := by
  funext t X; simp only [Pf3, pd3_xit1, psixJ3_jet h]; rfl

theorem Pf3_xi2 {f : Fld3} (h : SmF3 f) (K mu : ℝ) (m n : Fin 3) :
    Pf3 (Lag3 K mu) (.xi2 m n) f = fun t X => -(UF3 f m t X * dI n f.xi t X) / K := by
  funext t X; simp only [Pf3, pd3_xi2, psixJ3_jet h]; rfl

theorem Pf3_Phi (K mu : ℝ) (f : Fld3) :
    Pf3 (Lag3 K mu) .Phi f = fun t X => mu ^ 2 / K * psiF3 f t X - f.rho t X := by
  funext t X; exact pd3_Phi K mu _

theorem Pf3_Phi1 {f : Fld3} (h : SmF3 f) (K mu : ℝ) (m : Fin 3) :
    Pf3 (Lag3 K mu) (.Phi1 m) f = fun t X => (UF3 f m t X - dI m f.Phi t X) / K := by
  funext t X; simp only [Pf3, pd3_Phi1, psixJ3_jet h]; rfl

/-- **C3**: in 3+1, for smooth Phi, xi, chi and any rho_b and spectators, at every (t, X),
d_t N + sum_i d_i (xi_i N) + EL_xi = 0, with EL_xi derived from ZBS2's 3+1 Lagrangian. -/
theorem xi_conservation_3p1 {f : Fld3} (h : SmF3 f) (K mu : ℝ) (t : ℝ) (X : Fin 3 → ℝ) :
    dT (Nch3 K mu f) t X + ∑ i, dI i (Jfl3 K mu f i) t X + EL3 (Lag3 K mu) f t X = 0 := by
  have sx : ∀ m, Sm3 (dI m f.xi) := fun m => Sm3_dI m h.xi
  have sxx : ∀ i m, Sm3 (dI i (dI m f.xi)) := fun i m => Sm3_dI i (sx m)
  have sp := Sm3_psi h
  have sU : ∀ i, Sm3 (UF3 f i) := Sm3_U h
  have sdU : ∀ i, Sm3 (dI i (UF3 f i)) := fun i => Sm3_dI i (sU i)
  have eN : dT (fun t X => (∑ i, dI i (UF3 f i) t X) / K - mu ^ 2 * psiF3 f t X / K) t X
      = (∑ i, dT (dI i (UF3 f i)) t X) / K - mu ^ 2 * dT (psiF3 f) t X / K :=
    (((HasDerivAt.fun_sum (u := Finset.univ) fun i _ => hT3 (sdU i) t X).div_const K).sub
      (((hT3 sp t X).const_mul (mu ^ 2)).div_const K)).deriv
  have ea : dT (fun t X => -(mu ^ 2 / K) * psiF3 f t X) t X = -(mu ^ 2 / K) * dT (psiF3 f) t X :=
    ((hT3 sp t X).const_mul (-(mu ^ 2 / K))).deriv
  have eb : ∀ m, dI m (Pf3 (Lag3 K mu) (.xi1 m) f) t X
      = -(∑ i, (dI m (UF3 f i) t X * dI i (dI m f.xi) t X + UF3 f i t X * dI m (dI i (dI m f.xi)) t X)) / K
        - mu ^ 2 / K * (dI m (psiF3 f) t X * dI m f.xi t X + psiF3 f t X * dI m (dI m f.xi) t X) := by
    intro m
    rw [Pf3_xi1 h]
    exact dI_of (((HasDerivAt.fun_sum (u := Finset.univ)
      fun i _ => (hI3 (sU i) m t X).mul (hI3 (sxx i m) m t X)).neg.div_const K).sub
      (((hI3 sp m t X).mul (hI3 (sx m) m t X)).const_mul (mu ^ 2 / K))) (by simp only [zero_smul, add_zero])
  have ec : ∀ i, dT (dI i (Pf3 (Lag3 K mu) (.xit1 i) f)) t X = -dT (dI i (UF3 f i)) t X / K := by
    intro i
    have e1 : dI i (Pf3 (Lag3 K mu) (.xit1 i) f) = fun t X => -dI i (UF3 f i) t X / K := by
      rw [Pf3_xit1 h]; funext t X; exact dI_of ((hI3 (sU i) i t X).neg.div_const K) rfl
    rw [e1]; exact ((hT3 (sdU i) t X).neg.div_const K).deriv
  have ed : ∀ i j, dI j (dI i (Pf3 (Lag3 K mu) (.xi2 i j) f)) t X
      = -((dI j (dI i (UF3 f i)) t X * dI j f.xi t X + dI i (UF3 f i) t X * dI j (dI j f.xi) t X)
          + (dI j (UF3 f i) t X * dI i (dI j f.xi) t X + UF3 f i t X * dI j (dI i (dI j f.xi)) t X)) / K := by
    intro i j
    have e1 : dI i (Pf3 (Lag3 K mu) (.xi2 i j) f)
        = fun t X => -(dI i (UF3 f i) t X * dI j f.xi t X + UF3 f i t X * dI i (dI j f.xi) t X) / K := by
      rw [Pf3_xi2 h]; funext t X; exact dI_of (((hI3 (sU i) i t X).mul (hI3 (sx j) i t X)).neg.div_const K) (by simp only [zero_smul, add_zero])
    rw [e1]
    exact dI_of ((((hI3 (sdU i) j t X).mul (hI3 (sx j) j t X)).add
      ((hI3 (sU i) j t X).mul (hI3 (sxx i j) j t X))).neg.div_const K) (by simp only [zero_smul, add_zero])
  have eJ : ∀ j, dI j (Jfl3 K mu f j) t X
      = dI j (dI j f.xi) t X * ((∑ i, dI i (UF3 f i) t X) / K - mu ^ 2 * psiF3 f t X / K)
        + dI j f.xi t X * ((∑ i, dI j (dI i (UF3 f i)) t X) / K - mu ^ 2 * dI j (psiF3 f) t X / K) := by
    intro j
    have e1 : Jfl3 K mu f j
        = fun t X => dI j f.xi t X * ((∑ i, dI i (UF3 f i) t X) / K - mu ^ 2 * psiF3 f t X / K) := by
      funext t X; simp only [Jfl3, Nch3_form h]
    rw [e1]
    exact dI_of ((hI3 (sx j) j t X).mul (((HasDerivAt.fun_sum (u := Finset.univ)
      fun i _ => hI3 (sdU i) j t X).div_const K).sub (((hI3 sp j t X).const_mul (mu ^ 2)).div_const K))) (by simp only [zero_smul, add_zero])
  simp only [EL3, Nch3_form h, Pf3_xi, Pf3_xit, eb, ec, ed, eJ]
  rw [eN, ea]
  simp only [Fin.sum_univ_three]
  ring

/-- **C3, the divergence written as three partials** -/
theorem xi_conservation_3p1_components {f : Fld3} (h : SmF3 f) (K mu : ℝ) (t : ℝ) (X : Fin 3 → ℝ) :
    dT (Nch3 K mu f) t X + (dI 0 (Jfl3 K mu f 0) t X + dI 1 (Jfl3 K mu f 1) t X + dI 2 (Jfl3 K mu f 2) t X)
      + EL3 (Lag3 K mu) f t X = 0 := by
  have := xi_conservation_3p1 h K mu t X
  simpa [Fin.sum_univ_three] using this

/-- **C2 (3+1)**: EL_Phi = Lap Phi / K - rho_b - N -/
theorem phi_source_3p1 {f : Fld3} (h : SmF3 f) (K mu : ℝ) (t : ℝ) (X : Fin 3 → ℝ) :
    ELPhi3 (Lag3 K mu) f t X = (∑ i, dI i (dI i f.Phi) t X) / K - f.rho t X - Nch3 K mu f t X := by
  have e : ∀ i, dI i (Pf3 (Lag3 K mu) (.Phi1 i) f) t X = (dI i (UF3 f i) t X - dI i (dI i f.Phi) t X) / K := by
    intro i; rw [Pf3_Phi1 h]
    exact dI_of (((hI3 (Sm3_U h i) i t X).sub (hI3 (Sm3_dI i h.Phi) i t X)).div_const K) rfl
  simp only [ELPhi3, Pf3_Phi, e, Nch3_form h]
  simp only [Fin.sum_univ_three]
  ring

/-- a 3+1 configuration varying in t and in every direction: Phi = t X0, xi = t^2 X1 + t X0^3 + X2,
chi = X2^2 + t, rho_b = 1, spectators 0 -/
def g0 : Fld3 where
  Phi := fun t X => t * X 0
  xi := fun t X => t ^ 2 * X 1 + t * X 0 ^ 3 + X 2
  chi := fun t X => X 2 ^ 2 + t
  rho := fun _ _ => 1
  sw := fun _ _ => 0
  cham := fun _ _ => 0

theorem g0_smooth : SmF3 g0 where
  Phi := by unfold Sm3 unc3 g0; fun_prop
  xi := by unfold Sm3 unc3 g0; fun_prop
  chi := by unfold Sm3 unc3 g0; fun_prop

theorem g0_nontrivial :
    g0.xi 0 (fun _ => 1) ≠ g0.xi 1 (fun _ => 1) ∧ g0.xi 1 (fun _ => 0) ≠ g0.xi 1 (fun _ => 1) := by
  simp only [g0]; norm_num

theorem g0_conservation (K mu t : ℝ) (X : Fin 3 → ℝ) :
    dT (Nch3 K mu g0) t X + ∑ i, dI i (Jfl3 K mu g0 i) t X + EL3 (Lag3 K mu) g0 t X = 0 :=
  xi_conservation_3p1 g0_smooth K mu t X

end

end FPC1A4

#print axioms FPC1A4.hasDerivAt_t_fderiv
#print axioms FPC1A4.hasDerivAt_x_fderiv
#print axioms FPC1A4.dt_fderiv
#print axioms FPC1A4.dx_fderiv
#print axioms FPC1A4.hT
#print axioms FPC1A4.hX
#print axioms FPC1A4.Sm_dt
#print axioms FPC1A4.Sm_dx
#print axioms FPC1A4.Sm_add
#print axioms FPC1A4.Sm_sub
#print axioms FPC1A4.Sm_mul
#print axioms FPC1A4.Sm_cmul
#print axioms FPC1A4.mixed_symm
#print axioms FPC1A4.hasDerivAt_Lag1
#print axioms FPC1A4.hasDerivAt_update
#print axioms FPC1A4.pd1_eq
#print axioms FPC1A4.pd_xi
#print axioms FPC1A4.pd_xit
#print axioms FPC1A4.pd_xix
#print axioms FPC1A4.pd_xixt
#print axioms FPC1A4.pd_xixx
#print axioms FPC1A4.pd_Phi
#print axioms FPC1A4.pd_Phix
#print axioms FPC1A4.Sm_psi
#print axioms FPC1A4.Sm_U
#print axioms FPC1A4.dx_psi
#print axioms FPC1A4.psixJ_jet
#print axioms FPC1A4.psiJ_jet
#print axioms FPC1A4.dx_psi_chi
#print axioms FPC1A4.Nch_form
#print axioms FPC1A4.Pf_xi
#print axioms FPC1A4.Pf_xit
#print axioms FPC1A4.Pf_xix
#print axioms FPC1A4.Pf_xixt
#print axioms FPC1A4.Pf_xixx
#print axioms FPC1A4.Pf_Phi
#print axioms FPC1A4.Pf_Phix
#print axioms FPC1A4.xi_conservation_1p1
#print axioms FPC1A4.zbs2_flux_eq
#print axioms FPC1A4.EL_order_free
#print axioms FPC1A4.xi_conservation_1p1'
#print axioms FPC1A4.dt_cmul
#print axioms FPC1A4.dx_cmul
#print axioms FPC1A4.Pf_two
#print axioms FPC1A4.ELgen1_two
#print axioms FPC1A4.ELPhigen_two
#print axioms FPC1A4.xi_conservation_1p1_doubled
#print axioms FPC1A4.phi_source_1p1
#print axioms FPC1A4.phi_source_1p1_doubled
#print axioms FPC1A4.f0_smooth
#print axioms FPC1A4.f0_nontrivial
#print axioms FPC1A4.f0_conservation
#print axioms FPC1A4.spine3_residual
#print axioms FPC1A4.f1_smooth
#print axioms FPC1A4.spine3_residual_f1
#print axioms FPC1A4.spine3_not_conservation
#print axioms FPC1A4.hasDerivAt_T3_fderiv
#print axioms FPC1A4.hasDerivAt_I3_fderiv
#print axioms FPC1A4.dT_fderiv
#print axioms FPC1A4.dI_fderiv
#print axioms FPC1A4.hT3
#print axioms FPC1A4.hI3
#print axioms FPC1A4.dI_of
#print axioms FPC1A4.Sm3_dT
#print axioms FPC1A4.Sm3_dI
#print axioms FPC1A4.hasDerivAt_Lag3
#print axioms FPC1A4.hasDerivAt_update3
#print axioms FPC1A4.pd3_eq
#print axioms FPC1A4.pd3_xi
#print axioms FPC1A4.pd3_xit
#print axioms FPC1A4.pd3_xi1
#print axioms FPC1A4.pd3_xit1
#print axioms FPC1A4.pd3_xi2
#print axioms FPC1A4.pd3_Phi
#print axioms FPC1A4.pd3_Phi1
#print axioms FPC1A4.Sm3_psi
#print axioms FPC1A4.Sm3_U
#print axioms FPC1A4.dI_psi3
#print axioms FPC1A4.psixJ3_jet
#print axioms FPC1A4.psiJ3_jet
#print axioms FPC1A4.dI_psi_chi3
#print axioms FPC1A4.Nch3_form
#print axioms FPC1A4.Pf3_xi
#print axioms FPC1A4.Pf3_xit
#print axioms FPC1A4.Pf3_xi1
#print axioms FPC1A4.Pf3_xit1
#print axioms FPC1A4.Pf3_xi2
#print axioms FPC1A4.Pf3_Phi
#print axioms FPC1A4.Pf3_Phi1
#print axioms FPC1A4.xi_conservation_3p1
#print axioms FPC1A4.xi_conservation_3p1_components
#print axioms FPC1A4.phi_source_3p1
#print axioms FPC1A4.g0_smooth
#print axioms FPC1A4.g0_nontrivial
#print axioms FPC1A4.g0_conservation
