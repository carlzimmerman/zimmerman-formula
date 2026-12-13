import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

/-!
# QW4 the moving spherical weak action, slot algebra, and its structural consequences

Lane QW4_MOVING_ACTION (qwen_4_push wave 2026-12-11), Task 1 of
qwen_4_push/instructions_from_astra/01_TASKS.md. Information only; adopts nothing; changes
no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

Object: the weak (Newtonian-order) spherical action with the radial volume factor r^2 kept
everywhere, time dependence and radial P kept, derived in qw4_covariant_lift.py from
DJN1's planar Lagrangian (closure_2026_12_10/DJN1_dynamic_join/DJN1.lean; JSS1
MEMBERS.md:27 literal, its reduction from the covariant action CITED there) and the
covariant pattern SRA1 used statically (its cosmological piece -Lam N B^3 r^2/(2K) enters
here as -Lam r^2 Phi/(2K); SRA1 VERDICT.md: "(A) carries the cosmological-constant source
in the potential's equation"). Architecture mirrors DJN1: jet-slot partials via `deriv`
along one slot (`pdS`), one master chain-rule theorem (`hasDerivAt_LSp`), closed forms per
slot (`pdS_*`). The master carries the physical non-vanishing hypotheses mu != 0, K != 0,
G != 0 (needed only to reconcile division shapes in one normalisation step; at degenerate
values Lean's totalised division makes both sides agree anyway).

Conventions and tracked items (all recorded, none silently dropped):
- The angular reduction is done once (overall 4 pi cancels in EL = 0); the density is per dr.
- The charge coupling is in integrated-by-parts form -(r^2 P_r)_r S; its dropped boundary
  term [(r^2 P_r) S] is recorded explicitly (qw4_covariant_lift.py B1); the centre flux
  constants J (radial equation) and J_g (potential gradient) are RETAINED until regularity
  removes them (center_flux_retention below; B7/B8 of the script).
- Lambda SURVIVES in the Phi slot (poisson_source_raw, lam_term_noncancelable): no
  cancellation is proved here, so this lane bounds the corrected force symbolically instead
  of importing the 99% conclusion (REPORT.md section C; |a_Lam| <= |Lam| R/6 on r <= R at
  a regular centre, from (r^2 Phi_r)_r = 4 pi G r^2 (rho_b + N) + Lam r^2/2 at K = 4 pi G).
- The gamma-suppressed terms -gamma_L F(Pi) (form B, JSS1 MEMBERS.md:14) are OMITTED under
  the P14 postulate gamma = 0; the omission is a named departure, not a proof.
- The homogeneous background rho_b is kept arbitrary; no background cancellation claimed
  (the gauge/expansion discussion is ELV1 territory, cited).
- Omitted relativistic remainders (v^2/c^2, Phi^2/c^2, ...), the stress sector beyond
  W(P), expansion terms and baryon pressure: estimates OPEN (weak order only).
- FIELD-level Euler-Lagrange reduction (slot identities -> equations of smooth fields:
  differentiation under the integral, localisation, moving-boundary Leibniz/FTC machinery)
  is the NAMED OPEN STEP of this lane; every algebraic identity and every derivative fact
  used below is proved here or certified symbolically in qw4_covariant_lift.py. The
  fixed-time h,p slice implication and its composition with Astra63.Unheld.snapshot are
  ASTRA's target (astra_63_push/Moving.lean, MOVING_CRITERIA.md) and are NOT duplicated.
-/

noncomputable section
namespace QW4

variable {W W1 : ℝ → ℝ}

/-! ## 0. Slots and the charge combinations -/

inductive SlotSph
  | th | tht | thr | rho | P | Pr | Prr | Phi | Phir | rhob
  deriving DecidableEq

abbrev PtS := SlotSph → ℝ

/-- S at a jet point: S = theta_t + theta_r^2/2 + Phi (clock + potential). -/
def SjS (Q : PtS) : ℝ := Q .tht + Q .thr ^ 2 / 2 + Q .Phi

/-- The spherical divergence slot combination div P = P_rr + 2 P_r / r; equal to
(r^2 P_r)_r / r^2 for r != 0 (divPS_eq). The 2 P_r / r term is the spherical factor the
mutation control removes. -/
def divPS (r : ℝ) (Q : PtS) : ℝ := Q .Prr + 2 * Q .Pr / r

/-- The total clock charge N = rho + div P (outward physical r). -/
def NS (r : ℝ) (Q : PtS) : ℝ := Q .rho + divPS r Q

theorem divPS_eq (r : ℝ) (hr : r ≠ 0) (Q : PtS) :
    divPS r Q = (r ^ 2 * Q .Prr + 2 * r * Q .Pr) / r ^ 2 := by
  simp only [divPS]; field_simp [hr]

theorem NS_eq (r : ℝ) (hr : r ≠ 0) (Q : PtS) :
    NS r Q = Q .rho + (r ^ 2 * Q .Prr + 2 * r * Q .Pr) / r ^ 2 := by
  simp only [NS, divPS_eq r hr]

private theorem sq_eq_zero_real {r : ℝ} (h : r ^ 2 = 0) : r = 0 := by
  by_contra hne
  have := sq_pos_of_ne_zero hne
  linarith

private theorem neg_sq_ne_zero {r : ℝ} (hr : r ≠ 0) : (-(r ^ 2) : ℝ) ≠ 0 := by
  intro hc
  exact hr (sq_eq_zero_real (by linarith))

private theorem sq_ne_zero_real {r : ℝ} (hr : r ≠ 0) : (r : ℝ) ^ 2 ≠ 0 := by
  intro hc
  exact hr (sq_eq_zero_real hc)

/-! ## 1. The lifted weak-action density and its master derivative -/

/-- The lifted weak action density per dr after the angular reduction. Terms: dust+cold
(-r^2 rho S - K r^2 rho^2/(2 mu^2)); charge coupling in ibp form (-(r^2 P_rr + 2 r P_r) S);
the W sector (-r^2 W(P)); Newtonian gravity (-r^2 Phi_r^2/(8 pi G)); baryons
(-r^2 rho_b Phi); the Lambda piece (-Lam r^2 Phi/(2K)), KEPT (SRA1's static cosmological
pattern, weakly lifted). Gamma terms omitted under P14 (named departure). -/
def LdensS (K mu G Lam : ℝ) (W W1 : ℝ → ℝ) (r : ℝ) (Q : PtS) : ℝ :=
  -r ^ 2 * Q .rho * SjS Q - K * r ^ 2 * Q .rho ^ 2 / (2 * mu ^ 2)
    - (r ^ 2 * Q .Prr + 2 * r * Q .Pr) * SjS Q - r ^ 2 * W (Q .P)
    - r ^ 2 * Q .Phir ^ 2 / (8 * Real.pi * G) - r ^ 2 * Q .rhob * Q .Phi
    - Lam * r ^ 2 * Q .Phi / (2 * K)

/-- The Gâteaux derivative of LdensS at Q in the slot direction v: the single expression
behind every pdS closed form below. (Numerically cross-checked against central differences
of the density in qw4_witness_check.py's companion probe; the +v .Phi term of dS is the
chain-rule contribution of the potential slot.) -/
def dLS (K mu G Lam : ℝ) (W1 : ℝ → ℝ) (r : ℝ) (Q v : PtS) : ℝ :=
  -(r ^ 2) * (v .rho * SjS Q + Q .rho * (v .tht + Q .thr * v .thr + v .Phi))
    - K * r ^ 2 * Q .rho * v .rho / mu ^ 2
    - ((r ^ 2 * v .Prr + 2 * r * v .Pr) * SjS Q
      + (r ^ 2 * Q .Prr + 2 * r * Q .Pr) * (v .tht + Q .thr * v .thr + v .Phi))
    - r ^ 2 * W1 (Q .P) * v .P
    - r ^ 2 * Q .Phir * v .Phir / (4 * Real.pi * G)
    - r ^ 2 * (v .rhob * Q .Phi + Q .rhob * v .Phi)
    - Lam * r ^ 2 * v .Phi / (2 * K)

theorem hasDerivAt_LSp (hW : ∀ p, HasDerivAt W (W1 p) p)
    (K mu G Lam r : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0)
    (γ : ℝ → PtS) (v : PtS) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => LdensS K mu G Lam W W1 r (γ s))
      (dLS K mu G Lam W1 r (γ s0) v) s0 := by
  -- the seven density terms as combinator chains (raw shapes; normalised at the end)
  have sjC := ((hγ .tht).add (((hγ .thr).pow 2).div_const 2)).add (hγ .Phi)
  have h1 := ((hγ .rho).const_mul (-(r ^ 2))).mul sjC
  have h2 := ((hγ .rho).pow 2).const_mul (K * r ^ 2 / (2 * mu ^ 2))
  have h3a := ((hγ .Prr).const_mul (r ^ 2)).add ((hγ .Pr).const_mul (2 * r))
  have h3 := h3a.mul sjC
  have h4 := ((hW (γ s0 .P)).comp s0 (hγ .P)).const_mul (r ^ 2)
  have h5 := ((hγ .Phir).pow 2).const_mul (r ^ 2 / (8 * Real.pi * G))
  have h6 := ((hγ .rhob).mul (hγ .Phi)).const_mul (r ^ 2)
  have h7 := (hγ .Phi).const_mul (Lam * r ^ 2 / (2 * K))
  have hsum := (((((h1.sub h2).sub h3).sub h4).sub h5).sub h6).sub h7
  refine (hsum.congr_deriv ?mv).congr_of_eventuallyEq ?mf
  · simp [dLS, SjS]
    push_cast
    field_simp [hmu, hK, hG, Real.pi_ne_zero]
    ring
  · refine Filter.Eventually.of_forall (fun s => ?_)
    simp [LdensS, SjS]
    ring

/-! ## 2. Slot partials (deriv along one slot, DJN1's `pd` convention) -/

/-- the jet partial in slot k: a `deriv` along that slot alone. -/
def pdS (L : PtS → ℝ) (k : SlotSph) (Q : PtS) : ℝ :=
  deriv (fun s => L (Function.update Q k s)) (Q k)

theorem hasDerivAt_updateS (Q : PtS) (k : SlotSph) :
    ∀ j, HasDerivAt (fun s => Function.update Q k s j)
      ((Pi.single k (1 : ℝ) : PtS) j) (Q k) := by
  intro j
  by_cases hj : j = k
  · have hfuneq : (fun s => Function.update Q k s j) = fun s => s := by
      funext s
      simp [hj]
    have hv : (Pi.single k (1 : ℝ) : PtS) j = (1 : ℝ) := by
      simp [Pi.single_apply, hj]
    rw [hfuneq, hv]
    exact hasDerivAt_id' (Q k)
  · have hfuneq : (fun s => Function.update Q k s j) = fun _ => Q j := by
      funext s
      simp [hj]
    have hv : (Pi.single k (1 : ℝ) : PtS) j = 0 := by
      simp [Pi.single_apply, hj]
    rw [hfuneq, hv]
    exact hasDerivAt_const _ _

theorem pdLS_eq (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {k : SlotSph} {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) k Q
      = dLS K mu G Lam W1 r Q (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_LSp hW K mu G Lam r hmu hK hG
    (fun s => Function.update Q k s) (Pi.single k (1 : ℝ)) (Q k) (hasDerivAt_updateS Q k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

theorem pdS_th (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .th Q = 0 := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_tht (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .tht Q
      = -(r ^ 2 * Q .rho + (r ^ 2 * Q .Prr + 2 * r * Q .Pr)) := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_thr (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .thr Q
      = -(r ^ 2 * Q .rho + (r ^ 2 * Q .Prr + 2 * r * Q .Pr)) * Q .thr := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_rho (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .rho Q
      = -r ^ 2 * (SjS Q + K * Q .rho / mu ^ 2) := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_P (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .P Q = -r ^ 2 * W1 (Q .P) := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_Pr (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .Pr Q = -2 * r * SjS Q := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_Prr (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .Prr Q = -r ^ 2 * SjS Q := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_Phir (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .Phir Q = -r ^ 2 * Q .Phir / (4 * Real.pi * G) := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_Phi (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .Phi Q
      = -(r ^ 2 * Q .rho + (r ^ 2 * Q .Prr + 2 * r * Q .Pr) + r ^ 2 * Q .rhob)
        - Lam * r ^ 2 / (2 * K) := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

theorem pdS_rhob (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .rhob Q = -r ^ 2 * Q .Phi := by
  rw [pdLS_eq hW hmu hK hG]; simp [dLS, SjS] <;> ring

/-! ## 3. Structural consequences (algebraic; field-level EL is the named open step) -/

/-- The charge-sector pair: both clock partials are minus r^2 times the TOTAL CHARGE
(including the 2 P_r / r spherical divergence term), the flux partial being charge times
velocity. This is the source of the continuity equation d_t(r^2 N) + d_r(r^2 N v) = 0 with
the radial volume factor kept (qw4_covariant_lift.py B2). -/
theorem continuity_source_form (hW : ∀ p, HasDerivAt W (W1 p) p)
    (K mu G Lam r : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) (hr : r ≠ 0) (Q : PtS) :
    pdS (LdensS K mu G Lam W W1 r) .tht Q = -(r ^ 2 * NS r Q)
      ∧ pdS (LdensS K mu G Lam W W1 r) .thr Q = -(r ^ 2 * NS r Q) * Q .thr := by
  have hne : r ^ 2 * NS r Q = r ^ 2 * Q .rho + (r ^ 2 * Q .Prr + 2 * r * Q .Pr) := by
    rw [NS_eq r hr]; field_simp [hr] <;> ring
  constructor
  · rw [pdS_tht hW hmu hK hG]; linarith [hne]
  · rw [pdS_thr hW hmu hK hG, hne]

/-- The moving lock: the rho partial vanishes exactly where S = -K rho/mu^2. -/
theorem lock_iff (hW : ∀ p, HasDerivAt W (W1 p) p) (K mu G Lam r : ℝ)
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) (hr : r ≠ 0) (Q : PtS) :
    pdS (LdensS K mu G Lam W W1 r) .rho Q = 0 ↔ SjS Q = -K * Q .rho / mu ^ 2 := by
  rw [pdS_rho hW hmu hK hG]
  constructor
  · intro h
    rcases mul_eq_zero.mp h with hz | hz
    · exact absurd hz (neg_sq_ne_zero hr)
    · rw [eq_neg_of_add_eq_zero_left hz]
      ring
  · intro h; rw [h]; ring

/-- Poisson source form of the Phi partial, raw: the Lambda term SURVIVES. -/
theorem poisson_source_raw (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .Phi Q
      = -(r ^ 2 * (Q .rhob + Q .rho) + (r ^ 2 * Q .Prr + 2 * r * Q .Pr))
        - Lam * r ^ 2 / (2 * K) := by
  rw [pdS_Phi hW hmu hK hG]; ring

/-- Same, in charge form: on shell (with the Phi_r flux derivative, the field-level step
named open) this is (r^2 Phi_r)_r = 4 pi G r^2 (rho_b + N) + Lam r^2/2 at K = 4 pi G: the
cosmological-constant source SRA1 reported, retained here. -/
theorem poisson_source_form (hW : ∀ p, HasDerivAt W (W1 p) p)
    (K mu G Lam r : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) (hr : r ≠ 0) (Q : PtS) :
    pdS (LdensS K mu G Lam W W1 r) .Phi Q
      = -(r ^ 2 * (Q .rhob + NS r Q)) - Lam * r ^ 2 / (2 * K) := by
  rw [poisson_source_raw hW hmu hK hG]
  have hne : r ^ 2 * (Q .rho + Q .rhob) + (r ^ 2 * Q .Prr + 2 * r * Q .Pr)
      = r ^ 2 * (Q .rhob + NS r Q) := by
    rw [NS_eq r hr]; field_simp [hr] <;> ring
  linarith [hne]

/-- Lambda is not cancellable by any jet data: two Lambda values give two different Phi
partials wherever r != 0 and K != 0. No cancellation is proved in this lane, so the 99%
conclusion is NOT imported here; the corrected force is bounded instead (REPORT.md C). -/
theorem lam_term_noncancelable (hW : ∀ p, HasDerivAt W (W1 p) p)
    (K mu G r : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) (hr : r ≠ 0)
    (Lam1 Lam2 : ℝ) (h : Lam1 ≠ Lam2) (Q : PtS) :
    pdS (LdensS K mu G Lam1 W W1 r) .Phi Q
      ≠ pdS (LdensS K mu G Lam2 W W1 r) .Phi Q := by
  intro hcontra
  rw [pdS_Phi hW hmu hK hG, pdS_Phi hW hmu hK hG] at hcontra
  -- the two partials differ only in the Lambda terms; cancel the identical rest
  have hX : Lam1 * r ^ 2 / (2 * K) = Lam2 * r ^ 2 / (2 * K) := by linarith [hcontra]
  have hfac : (Lam1 - Lam2) * (r ^ 2 / (2 * K)) = 0 := by
    have e1 : Lam1 * r ^ 2 / (2 * K) - Lam2 * r ^ 2 / (2 * K)
        = (Lam1 - Lam2) * (r ^ 2 / (2 * K)) := by ring
    rw [← e1]
    linarith [hX]
  have hc : (r ^ 2 / (2 * K) : ℝ) ≠ 0 :=
    div_ne_zero (sq_ne_zero_real hr) (mul_ne_zero (by norm_num) hK)
  rcases mul_eq_zero.mp hfac with hz | hz
  · exact h (eq_of_sub_eq_zero hz)
  · exact absurd hz hc

/-- Centre-flux retention (derivative level): if C is differentiable at r != 0 with
differentiable deriv C there, then r^2 * (C_r/r^2)' = C_rr - 2 C_r/r at r. Integrating the
radial equation C_rr - 2 C_r/r = source therefore gives C_r/r^2 = J + integral(source/r^2):
the centre flux constant J is RETAINED until regularity removes it (never silently dropped;
qw4_covariant_lift.py B7 certifies the same identity symbolically). -/
theorem center_flux_retention {C : ℝ → ℝ} {r : ℝ} (hr : r ≠ 0)
    (h1 : DifferentiableAt ℝ C r) (h2 : DifferentiableAt ℝ (deriv C) r) :
    deriv (fun x => deriv C x / x ^ 2) r * r ^ 2 = deriv (deriv C) r - 2 * deriv C r / r := by
  have hd : DifferentiableAt ℝ (fun x : ℝ => x ^ 2) r := differentiableAt_id.pow 2
  have e2 : deriv (fun x : ℝ => x ^ 2) r = 2 * r := by
    have h := (hasDerivAt_id' r).pow 2
    simpa using h.deriv
  rw [deriv_fun_div (𝕜 := ℝ) (c := deriv C) (d := fun x : ℝ => x ^ 2) (x := r) h2 hd
        (by simpa using sq_ne_zero_real hr), e2]
  field_simp [hr] <;> ring

/-- Moving-surface law, boundary algebra with the inner-flux term EXPLICIT: the assembled
rate (Leibniz boundary term at R plus the FTC difference of the verified antiderivative,
qw4_covariant_lift.py B8b) minus the target law 4 pi R^2 N (Rdot - v)/M equals exactly the
centre term J0 = 4 pi eps^2 (N v)(eps)/M. Leibniz and FTC are the two standard calculus
facts cited; the field-level moving-boundary machinery is the named open step. -/
theorem surface_law_boundary_algebra (M R Rdot nR vR nE vE eps : ℝ) (hM : M ≠ 0) :
    (4 * Real.pi * R ^ 2 * nR / M * Rdot - 4 * Real.pi * R ^ 2 * nR * vR / M
        + 4 * Real.pi * eps ^ 2 * nE * vE / M)
      - 4 * Real.pi * R ^ 2 * nR * (Rdot - vR) / M
      = 4 * Real.pi * eps ^ 2 * nE * vE / M := by
  field_simp [hM]
  ring

/-- Zero centre current (the hypothesis that removes J0) yields the moving-surface law
dQ/dt = 4 pi R^2 N (Rdot - v)/M. -/
theorem surface_law_zero_center_current (M R Rdot nR vR nE vE eps : ℝ) (hM : M ≠ 0)
    (hJ : 4 * Real.pi * eps ^ 2 * nE * vE / M = 0) :
    4 * Real.pi * R ^ 2 * nR / M * Rdot - 4 * Real.pi * R ^ 2 * nR * vR / M
      + 4 * Real.pi * eps ^ 2 * nE * vE / M
      = 4 * Real.pi * R ^ 2 * nR * (Rdot - vR) / M := by
  have := surface_law_boundary_algebra M R Rdot nR vR nE vE eps hM
  linarith

/-! ## 4. Witnesses (non-degeneracy of the class and of the slot partials) -/

private def Qwitness : PtS := fun k => if k = .rho then (1 : ℝ) else 0

private theorem Qwitness_vals :
    Qwitness .th = 0 ∧ Qwitness .tht = 0 ∧ Qwitness .thr = 0 ∧ Qwitness .rho = 1
      ∧ Qwitness .P = 0 ∧ Qwitness .Pr = 0 ∧ Qwitness .Prr = 0 ∧ Qwitness .Phi = 0
      ∧ Qwitness .Phir = 0 ∧ Qwitness .rhob = 0 := by
  simp [Qwitness]

private theorem w0_hasDerivAt : ∀ p, HasDerivAt (fun _ : ℝ => (0 : ℝ)) (0 : ℝ) p :=
  fun _ => hasDerivAt_const _ _

private theorem w0_units : (1 : ℝ) ≠ 0 := by norm_num

/-- The density class is non-degenerate: at K = mu = G = Lam = 1, r = 1, W = W1 = 0 and the
rho-unit jet above, the lifted density equals -1/2, not zero; the zero jet gives 0. -/
theorem density_witness_ne_zero :
    LdensS (1 : ℝ) 1 1 1 (fun _ => 0) (fun _ => 0) (1 : ℝ) Qwitness = -(1 / 2)
      ∧ LdensS (1 : ℝ) 1 1 1 (fun _ => 0) (fun _ => 0) (1 : ℝ) (fun _ => 0) = 0 := by
  constructor
  · simp only [LdensS, Qwitness_vals, SjS]
    norm_num
  · simp [LdensS, SjS]

/-- The lock-slot and charge-slot partials are non-zero somewhere in the class (so the
variation directions tested by the twins are real directions): at the witness above,
pdS .rho = -1 and pdS .tht = -1. -/
theorem slot_partials_witness_ne_zero :
    pdS (LdensS (1 : ℝ) 1 1 1 (fun _ => 0) (fun _ => 0) (1 : ℝ)) .rho Qwitness = -(1 : ℝ)
      ∧ pdS (LdensS (1 : ℝ) 1 1 1 (fun _ => 0) (fun _ => 0) (1 : ℝ)) .tht Qwitness = -(1 : ℝ) := by
  constructor
  · rw [pdS_rho w0_hasDerivAt w0_units w0_units w0_units]
    simp [Qwitness_vals, SjS] <;> try norm_num
  · rw [pdS_tht w0_hasDerivAt w0_units w0_units w0_units]
    simp [Qwitness_vals] <;> try norm_num

end QW4

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
