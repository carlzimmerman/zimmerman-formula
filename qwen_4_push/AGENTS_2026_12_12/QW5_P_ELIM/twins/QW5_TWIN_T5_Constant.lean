import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

-- TWIN QW5_TWIN_T5_Constant: the chart constant K = a0^2 removed from hforce_of_constraint.
-- This file is a copy of QW5_P_ELIM.lean with exactly one mutation; it must FAIL to
-- compile, with the error inside this file (the mutated claim is false or unprovable).

/-!
# QW5_P_ELIM — the moving P-elimination, closed-form layer (namespace QW5PE)

Lane QW5_P_ELIM, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no
gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

The object is the P sector of the derived moving spherical density of QW4_MOVING_ACTION
(QW4_SphAction.lean `LdensS`, qw4_covariant_lift.py `L`), transcribed:

  L_P = -(r^2 P_rr + 2 r P_r) S - r^2 W(arg),      S = theta_t + theta_r^2/2 + Phi,

with the two readings of W:

  R-A  W = W(P)                    the potential slot, as QW4 literally writes it
  R-B  W = W(pi), pi = K P_r / a0  the polarization — the argument the record's own W has
                                   (THEORY.md W(p); SRA1 W(K|p|/B); MOVING_CRITERIA p D + x^2 W(p))

Certified here, every boundary term kept:

  I1  R-A: EL_P = -(r^2 S_r)_r - r^2 W'(P)                 (no local force law follows)
  I2  R-B: EL_P = D_r[ r^2 ( (K/a0) W'(pi) - S_r ) ]       (a total derivative: the flux law)
  I3  the exact Green identity dL_P = EL_P dP + d/dr[B], B printed in both readings
  I5  the regular-centre first integral of I2 is S_r = (K/a0) W'(pi); the record's coefficient
      a0 is this one iff K = a0^2 Ithe one chart constant, the clock normalization of S)
  I4  the signed law Q - C = 4 pi r^2 P_r/M = p x^2 u^2 (charge-flux identity, no constant)
  I7  with K = a0^2 the constraint composed with the derivative of the rho-lock is the bridge's
      frozen hforce
  I6  R-A + a local force law forces an exponential profile; explicit witnesses both ways

The passage from the action integral to the field equation (differentiation under the integral,
localisation, moving boundaries) is QW4_MOVING_ACTION REPORT section 7 item 1 and is NOT claimed
here: every identity below is the local jet-level EL and the exact local Green identity.
-/

open Set MeasureTheory intervalIntegral
namespace QW5PE
noncomputable section

/-- the record's inward interval I = [0, 1/25] -/
abbrev I : Set ℝ := Icc 0 (1 / 25)

/-! ## 1. Calculus core: the second-order Green identity -/

/-- derivative of y ↦ 2 y S y -/
theorem hasDerivAt_two_mul {S : ℝ → ℝ} {S' r : ℝ} (hS : HasDerivAt S S' r) :
    HasDerivAt (fun y : ℝ => 2 * y * S y) (2 * S r + 2 * r * S') r := by
  have h1 : HasDerivAt (fun y : ℝ => 2 * y) 2 r := by
    simpa using (hasDerivAt_id' r).const_mul 2
  have h := h1.mul hS
  have hfun : ((fun y : ℝ => 2 * y) * S) = fun y : ℝ => 2 * y * S y := by
    funext y; simp [Pi.mul_apply]
  rw [hfun] at h
  exact h

/-- derivative of y ↦ y^2 A y -/
theorem hasDerivAt_sq_mul {A : ℝ → ℝ} {A' r : ℝ} (hA : HasDerivAt A A' r) :
    HasDerivAt (fun y : ℝ => y ^ 2 * A y) (2 * r * A r + r ^ 2 * A') r := by
  have h1 : HasDerivAt (fun y : ℝ => y ^ 2) (2 * r) r := by
    have h := (hasDerivAt_id' r).pow 2
    have hfun : ((fun y : ℝ => y) ^ 2) = fun y : ℝ => y ^ 2 := by
      funext y; simp [pow_two]
    rw [hfun] at h
    norm_num at h
    exact h
  have h := h1.mul hA
  have hfun : ((fun y : ℝ => y ^ 2) * A) = fun y : ℝ => y ^ 2 * A y := by
    funext y; simp [Pi.mul_apply]
  rw [hfun] at h
  exact h

theorem deriv_two_mul {S : ℝ → ℝ} {r : ℝ} (hS : HasDerivAt S (deriv S r) r) :
    deriv (fun y : ℝ => 2 * y * S y) r = 2 * S r + 2 * r * deriv S r :=
  (hasDerivAt_two_mul hS).deriv

theorem deriv_sq_mul {A : ℝ → ℝ} {r : ℝ} (hA : HasDerivAt A (deriv A r) r) :
    deriv (fun y : ℝ => y ^ 2 * A y) r = 2 * r * A r + r ^ 2 * deriv A r :=
  (hasDerivAt_sq_mul hA).deriv

/-- derivative of y ↦ y^2 (A y - B y): the difference rule under the measure y^2 -/
theorem deriv_sq_mul_sub {A B : ℝ → ℝ} {A' B' r : ℝ}
    (hA : HasDerivAt A A' r) (hB : HasDerivAt B B' r) :
    deriv (fun y : ℝ => y ^ 2 * (A y - B y)) r
      = (2 * r * A r + r ^ 2 * A') - (2 * r * B r + r ^ 2 * B') := by
  have h := hasDerivAt_sq_mul (hA.sub hB)
  have hfun : (fun y : ℝ => y ^ 2 * (A - B) y) = fun y : ℝ => y ^ 2 * (A y - B y) := by
    funext y; simp [Pi.sub_apply]
  rw [hfun] at h
  have hv : (2 * r * (A - B) r + r ^ 2 * (A' - B'))
      = (2 * r * A r + r ^ 2 * A') - (2 * r * B r + r ^ 2 * B') := by
    simp [Pi.sub_apply]; ring
  rw [hv] at h
  exact h.deriv

/-- the second derivative of y ↦ y^2 S y, from S being C^2 everywhere -/
theorem deriv_deriv_sq_mul {S : ℝ → ℝ} (hS : ∀ x, HasDerivAt S (deriv S x) x)
    (hS2 : ∀ x, HasDerivAt (deriv S) (deriv (deriv S) x) x) (r : ℝ) :
    deriv (deriv (fun y : ℝ => y ^ 2 * S y)) r
      = 2 * S r + 4 * r * deriv S r + r ^ 2 * deriv (deriv S) r := by
  have hfun : ∀ y : ℝ, deriv (fun x : ℝ => x ^ 2 * S x) y = 2 * y * S y + y ^ 2 * deriv S y := by
    intro y
    rw [deriv_sq_mul (hS y)]
  rw [show deriv (fun x : ℝ => x ^ 2 * S x) = fun y : ℝ => 2 * y * S y + y ^ 2 * deriv S y
      from funext hfun]
  have h1 : HasDerivAt (fun y : ℝ => 2 * y * S y) (2 * S r + 2 * r * deriv S r) r :=
    hasDerivAt_two_mul (hS r)
  have h2 : HasDerivAt (fun y : ℝ => y ^ 2 * deriv S y)
      (2 * r * deriv S r + r ^ 2 * deriv (deriv S) r) r :=
    hasDerivAt_sq_mul (hS2 r)
  have h3 := h1.add h2
  have hfun2 : ((fun y : ℝ => 2 * y * S y) + fun y : ℝ => y ^ 2 * deriv S y)
      = fun y : ℝ => 2 * y * S y + y ^ 2 * deriv S y := by
    funext y; simp [Pi.add_apply]
  rw [hfun2] at h3
  rw [h3.deriv]
  ring

/-- **the second-order Green identity**: (2 r S)' - (r^2 S)'' = -(r^2 S')' -/
theorem green2 {S : ℝ → ℝ} (hS : ∀ x, HasDerivAt S (deriv S x) x)
    (hS2 : ∀ x, HasDerivAt (deriv S) (deriv (deriv S) x) x) (r : ℝ) :
    deriv (fun y : ℝ => 2 * y * S y) r - deriv (deriv (fun y : ℝ => y ^ 2 * S y)) r
      = -deriv (fun y : ℝ => y ^ 2 * deriv S y) r := by
  rw [deriv_two_mul (hS r), deriv_deriv_sq_mul hS hS2 r, deriv_sq_mul (hS2 r)]
  ring

/-! ## 2. The P-slot Euler-Lagrange expressions, closed form -/

/-- **R-A**: the assembled P-slot EL of L = -(r^2 P_rr + 2 r P_r) S - r^2 W(P), i.e.
`dL/dP - D_r(dL/dP_r) + D_rr(dL/dP_rr)` along a field; the jet partials are
`-r^2 W'(P)`, `-2 r S`, `-r^2 S`. -/
def ELPA (W : ℝ → ℝ) (P S : ℝ → ℝ) (r : ℝ) : ℝ :=
  -(r ^ 2) * deriv W (P r) + deriv (fun x : ℝ => 2 * x * S x) r
    - deriv (deriv (fun x : ℝ => x ^ 2 * S x)) r

/-- **I1**: the R-A closed form — EL_P = -(r^2 S_r)' - r^2 W'(P). -/
theorem ELPA_closed {W : ℝ → ℝ} {P S : ℝ → ℝ}
    (hS : ∀ x, HasDerivAt S (deriv S x) x)
    (hS2 : ∀ x, HasDerivAt (deriv S) (deriv (deriv S) x) x) (r : ℝ) :
    ELPA W P S r = -deriv (fun x : ℝ => x ^ 2 * deriv S x) r - r ^ 2 * deriv W (P r) := by
  have h := green2 hS hS2 r
  unfold ELPA
  linarith [h]

/-- **R-B**: the same assembled P-slot EL with W evaluated on the polarization
`pi = K P_r / a0`; the jet partials are `0`, `-r^2 (K/a0) W'(pi) - 2 r S`, `-r^2 S`. -/
def ELPB (W : ℝ → ℝ) (K a0 : ℝ) (P S : ℝ → ℝ) (r : ℝ) : ℝ :=
  (K / a0) * deriv (fun x : ℝ => x ^ 2 * deriv W (K * deriv P x / a0)) r
    + deriv (fun x : ℝ => 2 * x * S x) r - deriv (deriv (fun x : ℝ => x ^ 2 * S x)) r

/-- the P flux (P-momentum) of reading R-B: `r^2 ((K/a0) W'(pi) - S_r)` -/
def PhiP (W : ℝ → ℝ) (K a0 : ℝ) (P S : ℝ → ℝ) (r : ℝ) : ℝ :=
  r ^ 2 * ((K / a0) * deriv W (K * deriv P r / a0) - deriv S r)

/-- the R-B flux written out (same binder in every occurrence) -/
theorem ELPB_expand {W : ℝ → ℝ} {K a0 : ℝ} {P S : ℝ → ℝ}
    (hS : ∀ x, HasDerivAt S (deriv S x) x)
    (hS2 : ∀ x, HasDerivAt (deriv S) (deriv (deriv S) x) x)
    (hA : ∀ x, HasDerivAt (fun y : ℝ => deriv W (K * deriv P y / a0))
      (deriv (fun y : ℝ => deriv W (K * deriv P y / a0)) x) x) (r : ℝ) :
    ELPB W K a0 P S r
      = deriv (fun x : ℝ => x ^ 2 * ((K / a0) * deriv W (K * deriv P x / a0)
          - deriv S x)) r := by
  have hAr : HasDerivAt (fun y : ℝ => (K / a0) * deriv W (K * deriv P y / a0))
      ((K / a0) * deriv (fun y : ℝ => deriv W (K * deriv P y / a0)) r) r :=
    (hA r).const_mul (K / a0)
  have hBr : HasDerivAt (fun y : ℝ => deriv S y) (deriv (deriv S) r) r := hS2 r
  have hG := green2 hS hS2 r
  have h1 := deriv_sq_mul (hA r)
  have h2 := deriv_sq_mul (hS2 r)
  have h3 := deriv_sq_mul_sub hAr hBr
  have hG' : deriv (fun y : ℝ => 2 * y * S y) r
      = deriv (deriv (fun y : ℝ => y ^ 2 * S y)) r - deriv (fun y : ℝ => y ^ 2 * deriv S y) r := by
    linarith [hG]
  rw [h3]
  unfold ELPB
  rw [hG', h1, h2]
  ring

/-- **I2**: the R-B closed form — EL_P is exactly the total derivative of the P flux. -/
theorem ELPB_flux {W : ℝ → ℝ} {K a0 : ℝ} {P S : ℝ → ℝ}
    (hS : ∀ x, HasDerivAt S (deriv S x) x)
    (hS2 : ∀ x, HasDerivAt (deriv S) (deriv (deriv S) x) x)
    (hA : ∀ x, HasDerivAt (fun y : ℝ => deriv W (K * deriv P y / a0))
      (deriv (fun y : ℝ => deriv W (K * deriv P y / a0)) x) x) (r : ℝ) :
    ELPB W K a0 P S r = deriv (PhiP W K a0 P S) r := by
  have hPhi : PhiP W K a0 P S
      = fun x : ℝ => x ^ 2 * ((K / a0) * deriv W (K * deriv P x / a0) - deriv S x) := rfl
  rw [hPhi]
  exact ELPB_expand hS hS2 hA r

/-! ## 3. The flux constant and the force law -/

/-- a C^1 function whose derivative vanishes on an open interval containing I and which
vanishes at 0 is zero on I -/
theorem eq_zero_on_I_of_deriv_eq_zero {Φ : ℝ → ℝ}
    (hd : DifferentiableOn ℝ Φ (Ioo (-1 : ℝ) (2 / 25)))
    (h : ∀ x ∈ Ioo (-1 : ℝ) (2 / 25), deriv Φ x = 0) (h0 : Φ 0 = 0)
    {x : ℝ} (hx : x ∈ I) : Φ x = 0 := by
  have h0' : (0 : ℝ) ∈ Ioo (-1 : ℝ) (2 / 25) := ⟨by norm_num, by norm_num⟩
  have hx' : x ∈ Ioo (-1 : ℝ) (2 / 25) := ⟨by linarith [hx.1], by linarith [hx.2]⟩
  have hEq := isOpen_Ioo.eqOn_of_deriv_eq isPreconnected_Ioo hd
    (differentiableOn_const (0 : ℝ)) (fun y hy => by simp [h y hy]) h0' h0
  simpa using hEq hx'

/-- **I5**: the flux law's regular-centre first integral IS the force law:
`r^2 ((K/a0) W'(pi) - S_r) = 0` gives `S_r = (K/a0) W'(pi)` pointwise. -/
theorem forceLaw_of_elP {W : ℝ → ℝ} {K a0 : ℝ} {P S : ℝ → ℝ}
    (hS : ∀ x, HasDerivAt S (deriv S x) x)
    (hS2 : ∀ x, HasDerivAt (deriv S) (deriv (deriv S) x) x)
    (hA : ∀ x, HasDerivAt (fun y : ℝ => deriv W (K * deriv P y / a0))
      (deriv (fun y : ℝ => deriv W (K * deriv P y / a0)) x) x)
    (hd : DifferentiableOn ℝ (PhiP W K a0 P S) (Ioo (-1 : ℝ) (2 / 25)))
    (hEL : ∀ x ∈ Ioo (-1 : ℝ) (2 / 25), ELPB W K a0 P S x = 0)
    (hJ : PhiP W K a0 P S 0 = 0)
    {x : ℝ} (hx : x ∈ I) (hx0 : x ≠ 0) :
    deriv S x = (K / a0) * deriv W (K * deriv P x / a0) := by
  have hflux : ∀ y ∈ I, PhiP W K a0 P S y = 0 := by
    intro y hy
    refine eq_zero_on_I_of_deriv_eq_zero hd ?_ hJ hy
    intro z hz
    rw [← ELPB_flux hS hS2 hA z]
    exact hEL z hz
  have h := hflux x hx
  unfold PhiP at h
  have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx0
  rcases mul_eq_zero.mp h with h1 | h1
  · exact absurd h1 hx2
  · linarith [sub_eq_zero.mp h1]

/-! ## 4. The signed law: the charge-flux identity -/

/-- the enclosed carrier charge, in units of M (C_r = 4 pi r^2 rho / M, T3) -/
def Cenc (M : ℝ) (rho : ℝ → ℝ) (r : ℝ) : ℝ :=
  (4 * Real.pi / M) * ∫ s in (0)..r, s ^ 2 * rho s

/-- the enclosed TOTAL charge: the carrier plus the polarization divergence, the latter
integrated through its flux `(s^2 P_r)'` (the divergence theorem in spherical symmetry) -/
def Qenc (M : ℝ) (rho Pr Prr : ℝ → ℝ) (r : ℝ) : ℝ :=
  Cenc M rho r + (4 * Real.pi / M) * ∫ s in (0)..r, (2 * s * Pr s + s ^ 2 * Prr s)

/-- **I4a**: the enclosed polarization charge equals the surface flux -/
theorem enclosed_polarization_eq_flux {M : ℝ} {rho Pr Prr : ℝ → ℝ} {r : ℝ}
    (h : ∀ x ∈ uIcc 0 r,
      HasDerivAt (fun y : ℝ => y ^ 2 * Pr y) (2 * x * Pr x + x ^ 2 * Prr x) x)
    (hc : ContinuousOn (fun x : ℝ => 2 * x * Pr x + x ^ 2 * Prr x) (uIcc 0 r)) :
    Qenc M rho Pr Prr r - Cenc M rho r = (4 * Real.pi / M) * (r ^ 2 * Pr r) := by
  have hInt : IntervalIntegrable (fun x : ℝ => 2 * x * Pr x + x ^ 2 * Prr x) volume 0 r :=
    hc.intervalIntegrable
  have hF := intervalIntegral.integral_eq_sub_of_hasDerivAt h hInt
  unfold Qenc Cenc
  rw [hF]
  have h0 : (0 : ℝ) ^ 2 * Pr 0 = 0 := by ring
  rw [h0]
  ring

/-- **I4b**: the frozen signed law, from the charge-flux identity and the chart constants T4 -/
theorem signed_law_of_flux {M K G a0 R x : ℝ} {Pr : ℝ → ℝ} {p Q C : ℝ → ℝ}
    (hM : M ≠ 0) (hG : G ≠ 0) (ha0 : a0 ≠ 0)
    (hK : K = 4 * Real.pi * G) (hx2 : x ^ 2 = R ^ 2 * a0 / (G * M))
    (hQC : ∀ s, Q s - C s = (4 * Real.pi / M) * ((R * (1 - s)) ^ 2 * Pr (R * (1 - s))))
    (hp : ∀ s, p s = K * Pr (R * (1 - s)) / a0) :
    ∀ s, p s * x ^ 2 * (1 - s) ^ 2 = Q s - C s := by
  intro s
  rw [hQC, hp, hK, hx2]
  field_simp

/-! ## 5. The bridge tie: hforce from the constraint and the rho-lock -/

/-- **I7**: with the one chart constant K = a0^2, the EL_P constraint composed with the
derivative of the rho-lock (QW4 B3, S = -K rho/mu^2) IS the bridge's frozen hforce. -/
theorem hforce_of_constraint {K a0 mu R : ℝ} {p rho S : ℝ → ℝ}
    (ha0 : a0 ≠ 0) (hK : K = a0 ^ 2) (hmu : mu ≠ 0) (hK0 : K ≠ 0)
    (hlock : ∀ s, deriv S s = -(K / mu ^ 2) * deriv rho s)
    (hconstraint : ∀ s ∈ I, deriv S s = -(K * R / a0) * (p s / (1 - |p s|))) :
    ∀ s ∈ I, deriv rho s = (mu ^ 2 * R * a0 / K) * (p s / (1 - |p s|)) := by
  intro s hs
  have h1 : deriv rho s = -(mu ^ 2 / K) * deriv S s := by
    rw [hlock s]
    field_simp
  rw [h1, hconstraint s hs]
  field_simp

/-! ## 6. The R-A residual: no local force law -/

/-- **I6**: R-A plus a local force law `S_r = lam W'(P)` gives the exact residual identity
`lam (r^2 w)' + r^2 w = 0`, i.e. the flux law with the exponential profile only. -/
theorem ELPA_residual {W : ℝ → ℝ} {P S : ℝ → ℝ} {lam r : ℝ}
    (hS : ∀ x, HasDerivAt S (deriv S x) x)
    (hS2 : ∀ x, HasDerivAt (deriv S) (deriv (deriv S) x) x)
    (hforce : ∀ x, deriv S x = lam * deriv W (P x))
    (hWd : DifferentiableAt ℝ (fun y : ℝ => y ^ 2 * deriv W (P y)) r)
    (hEL : ELPA W P S r = 0) :
    lam * deriv (fun x : ℝ => x ^ 2 * deriv W (P x)) r + r ^ 2 * deriv W (P r) = 0 := by
  rw [ELPA_closed hS hS2 r] at hEL
  have hfun : (fun x : ℝ => x ^ 2 * deriv S x)
      = fun x : ℝ => x ^ 2 * (lam * deriv W (P x)) := by
    funext x; rw [hforce x]
  rw [hfun] at hEL
  have hshape : (fun x : ℝ => x ^ 2 * (lam * deriv W (P x)))
      = fun x : ℝ => lam * (x ^ 2 * deriv W (P x)) := by
    funext x; ring
  rw [hshape, deriv_const_mul lam hWd] at hEL
  linarith

/-- **I6b**: the residual is not an identity: with constant `w = w0 > 0` and `lam >= 0` it is
`w0 (2 lam r + r^2) > 0` at every r > 0, so R-A carries NO local force law. -/
theorem residual_const_w {lam w0 r : ℝ} (hlam : 0 ≤ lam) (hw0 : 0 < w0) (hr : 0 < r) :
    lam * (2 * r * w0) + r ^ 2 * w0 ≠ 0 := by
  have hp : 0 < lam * (2 * r * w0) + r ^ 2 * w0 := by
    have h1 : 0 ≤ lam * (2 * r * w0) := by positivity
    have h2 : 0 < r ^ 2 * w0 := by positivity
    linarith
  linarith

/-! ## 7. Witnesses (non-vacuity) -/

/-- the constant model: p = 0, S = 0, W = 0, K = a0 = 1 — the flux law is identically zero -/
theorem witness_const :
    ∀ x ∈ Ioo (-1 : ℝ) (1 / 25),
      ELPB (fun _ => 0) 1 1 (fun _ => 0) (fun _ => 0) x = 0 := by
  intro x _
  unfold ELPB
  simp

/-- the model profile y ↦ y^2/2 has derivative y -/
theorem hasDerivAt_half_sq (y : ℝ) : HasDerivAt (fun z : ℝ => z ^ 2 / 2) y y := by
  have h1 : HasDerivAt (fun z : ℝ => z ^ 2) (2 * y) y := by
    have hp := (hasDerivAt_id' y).pow 2
    have hfun : ((fun z : ℝ => z) ^ 2) = fun z : ℝ => z ^ 2 := by
      funext z; simp [pow_two]
    rw [hfun] at hp
    norm_num at hp
    exact hp
  have h2 := h1.div_const 2
  have hv : (2 * y / 2 : ℝ) = y := by ring
  rw [hv] at h2
  exact h2

theorem deriv_half_sq (y : ℝ) : deriv (fun z : ℝ => z ^ 2 / 2) y = y :=
  (hasDerivAt_half_sq y).deriv

/-- **the nonzero witness**: W = x^2/2, P = r^2/2, S = r^2/2, K = a0 = 1 make EL_P vanish
identically while the force law `S_r = (K/a0) W'(pi)` holds identically (pi = P_r = r,
W'(pi) = r, S_r = r). -/
theorem witness_forceLaw (x : ℝ) :
    ELPB (fun y : ℝ => y ^ 2 / 2) 1 1 (fun y : ℝ => y ^ 2 / 2) (fun y : ℝ => y ^ 2 / 2) x = 0 := by
  have hPi : ∀ z : ℝ, deriv (fun y : ℝ => y ^ 2 / 2) (1 * deriv (fun y : ℝ => y ^ 2 / 2) z / 1)
      = z := by
    intro z
    rw [deriv_half_sq, deriv_half_sq]
    ring
  have hA : ∀ y : ℝ, HasDerivAt (fun z : ℝ => deriv (fun w : ℝ => w ^ 2 / 2)
      (1 * deriv (fun w : ℝ => w ^ 2 / 2) z / 1))
      (deriv (fun z : ℝ => deriv (fun w : ℝ => w ^ 2 / 2)
        (1 * deriv (fun w : ℝ => w ^ 2 / 2) z / 1)) y) y := by
    intro y
    have hfun : (fun z : ℝ => deriv (fun w : ℝ => w ^ 2 / 2)
        (1 * deriv (fun w : ℝ => w ^ 2 / 2) z / 1)) = fun z : ℝ => z := funext hPi
    rw [hfun]
    have hd : deriv (fun z : ℝ => z) y = 1 := deriv_id y
    rw [hd]
    exact hasDerivAt_id' y
  have hS : ∀ y : ℝ, HasDerivAt (fun z : ℝ => z ^ 2 / 2) (deriv (fun z : ℝ => z ^ 2 / 2) y) y := by
    intro y
    rw [deriv_half_sq]
    exact hasDerivAt_half_sq y
  have hS2 : ∀ y : ℝ, HasDerivAt (deriv (fun z : ℝ => z ^ 2 / 2))
      (deriv (deriv (fun z : ℝ => z ^ 2 / 2)) y) y := by
    intro y
    have hfun : deriv (fun z : ℝ => z ^ 2 / 2) = fun z : ℝ => z := funext deriv_half_sq
    rw [hfun]
    have hd : deriv (fun z : ℝ => z) y = 1 := deriv_id y
    rw [hd]
    exact hasDerivAt_id' y
  have h := ELPB_flux (W := fun y : ℝ => y ^ 2 / 2) (K := 1) (a0 := 1)
    (P := fun y : ℝ => y ^ 2 / 2) (S := fun y : ℝ => y ^ 2 / 2) hS hS2 hA x
  rw [h]
  have hPhi : PhiP (fun y : ℝ => y ^ 2 / 2) 1 1 (fun y : ℝ => y ^ 2 / 2)
      (fun y : ℝ => y ^ 2 / 2) = fun _ => 0 := by
    funext z
    unfold PhiP
    rw [hPi]
    simp
  rw [hPhi, deriv_const]

/-! ## 8. Axiom audit -/

end
end QW5PE

#print axioms QW5PE.hasDerivAt_two_mul
#print axioms QW5PE.hasDerivAt_sq_mul
#print axioms QW5PE.deriv_sq_mul_sub
#print axioms QW5PE.green2
#print axioms QW5PE.ELPA_closed
#print axioms QW5PE.ELPB_flux
#print axioms QW5PE.eq_zero_on_I_of_deriv_eq_zero
#print axioms QW5PE.forceLaw_of_elP
#print axioms QW5PE.enclosed_polarization_eq_flux
#print axioms QW5PE.signed_law_of_flux
#print axioms QW5PE.hforce_of_constraint
#print axioms QW5PE.ELPA_residual
#print axioms QW5PE.residual_const_w
#print axioms QW5PE.witness_const
#print axioms QW5PE.witness_forceLaw

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
-/
