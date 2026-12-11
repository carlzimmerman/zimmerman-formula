import DJN1_A1
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# TKS1 — a cold stiffness keyed on the clock's own expansion theta_e = theta_xx

Lane TKS1, criteria `FROZEN_CRITERIA.md` section 2 (L1-L5).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
The cold component is cold dark energy.

Object: DJN1 A1's 1+1 weak-field Lagrangian `DJN1A1.Lm` with the stiffness m evaluated at the jet slot `thxx`
(the clock's expansion theta_e = v_x = theta_xx) instead of the slot `th` (the clock's phase):
  Lq = -rho S - K rho^2 / (2 m(theta_xx)) + P S_x - W(P) - Phi_x^2 / (2K) - rho_b Phi,  S = theta_t + theta_x^2/2 + Phi.
DJN1's jets `Pt`, slot partials `pd`, fields `Fld`, smoothness `SmF`, the Euler-Lagrange expressions `ELrho`, `ELP`,
`ELPhi`, `ELth` and DJN1 A1's quotient-rule lemma `cold_hasDerivAt` are reused unchanged.

* L1 `lock_q`: EL_rho = 0 gives rho = -(m(theta_xx)/K) S.
* L2 `EL_theta_q` (unlocked: EL_theta = N_t + (N v)_x + d_x d_x [K rho^2 m'(theta_xx) / (2 m^2)]) and
  `charge_flux_q` (locked: N_t + (N v)_x = -d_x d_x [m'(theta_xx) S^2 / (2K)]).
* L3 `static_needs_flat`: theta_x = 0 near the event, N_t = 0 there: m'(0) (S^2)_xx = 0.
* L4 `EL_P_q`, `EL_Phi_q`, `eom_q`: the clock's equation of motion is unchanged.
* L5 `layout_mode_grows`, `layout_rate_unbounded`, `layout_stable_without_key`, `uniform_mode_bounded`: algebra on
  the given linear mode systems (the systems themselves are not derived here).

Standing hypotheses where differentiated: `hm : ∀ r, m r ≠ 0`, `hm1 : ∀ r, HasDerivAt m (m1 r) r`,
`hW : ∀ p, HasDerivAt W (W1 p) p`; for L2/L3 also `hmc : ContDiff ℝ ∞ m`, `hm1c : ContDiff ℝ ∞ m1` (the flux is
differentiated twice in x).
-/

open Filter Topology Set
open scoped ContDiff

namespace TKS1

open DJN1 DJN1A1
open FPC1A6 (dt dx Sm hT hX Sm_dt Sm_dx mixed_symm unc)

noncomputable section

/-! ## 0. The Lagrangian with the stiffness keyed on theta_xx -/

/-- the record's Lagrangian with K rho^2/(2 m(theta_xx)) -/
def Lq (K : ℝ) (m W : ℝ → ℝ) (Q : Pt) : ℝ :=
  -(Q .rho) * (Q .tht + Q .thx ^ 2 / 2 + Q .Phi) - K * Q .rho ^ 2 / (2 * m (Q .thxx))
    + Q .P * (Q .thxt + Q .thx * Q .thxx + Q .Phix) - W (Q .P) - Q .Phix ^ 2 / (2 * K) - Q .rhob * Q .Phi

/-- **Bridge**: at a constant stiffness the slot does not matter: Lq = DJN1 A1's Lm -/
theorem Lq_const_eq (K c : ℝ) (W : ℝ → ℝ) : Lq K (fun _ => c) W = Lm K (fun _ => c) W := by
  funext Q; simp only [Lq, Lm]

/-- its differential at Q in direction v -/
def dLq (K : ℝ) (m m1 W1 : ℝ → ℝ) (Q v : Pt) : ℝ :=
  (-(v .rho) * Sj Q + -(Q .rho) * (v .tht + Q .thx * v .thx + v .Phi))
    - (K * Q .rho * v .rho / m (Q .thxx) - K * Q .rho ^ 2 * m1 (Q .thxx) * v .thxx / (2 * m (Q .thxx) ^ 2))
    + (v .P * Sxj Q + Q .P * (v .thxt + (v .thx * Q .thxx + Q .thx * v .thxx) + v .Phix))
    - W1 (Q .P) * v .P - Q .Phix * v .Phix / K - (v .rhob * Q .Phi + Q .rhob * v .Phi)

section partials

variable {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p)
include hm hm1 hW

theorem hasDerivAt_Lq (K : ℝ) (γ : ℝ → Pt) (v : Pt) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => Lq K m W (γ s)) (dLq K m m1 W1 (γ s0) v) s0 := by
  have h1 := (hγ .rho).neg.mul (((hγ .tht).add (((hγ .thx).pow 2).div_const 2)).add (hγ .Phi))
  have h2 := cold_hasDerivAt hm hm1 K (hγ .rho) (hγ .thxx)
  have h3 := (hγ .P).mul (((hγ .thxt).add ((hγ .thx).mul (hγ .thxx))).add (hγ .Phix))
  have h4 := (hW (γ s0 .P)).comp s0 (hγ .P)
  have h5 := ((hγ .Phix).pow 2).div_const (2 * K)
  have h6 := (hγ .rhob).mul (hγ .Phi)
  have hL := ((((h1.sub h2).add h3).sub h4).sub h5).sub h6
  refine hL.congr_deriv ?_
  simp only [dLq, Sj, Sxj, Pi.add_apply, Pi.mul_apply, Pi.neg_apply, Pi.pow_apply]; push_cast; ring

theorem pdq_eq (K : ℝ) (k : Slot) (Q : Pt) : pd (Lq K m W) k Q = dLq K m m1 W1 Q (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_Lq hm hm1 hW K (fun s => Function.update Q k s) (Pi.single k (1 : ℝ)) (Q k)
    (hasDerivAt_update Q k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

theorem pdq_rho (K : ℝ) (Q : Pt) : pd (Lq K m W) .rho Q = -Sj Q - K * Q .rho / m (Q .thxx) := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
theorem pdq_P (K : ℝ) (Q : Pt) : pd (Lq K m W) .P Q = Sxj Q - W1 (Q .P) := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
theorem pdq_Px (K : ℝ) (Q : Pt) : pd (Lq K m W) .Px Q = 0 := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
theorem pdq_Phi (K : ℝ) (Q : Pt) : pd (Lq K m W) .Phi Q = -(Q .rho) - Q .rhob := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
theorem pdq_Phix (K : ℝ) (Q : Pt) : pd (Lq K m W) .Phix Q = Q .P - Q .Phix / K := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
/-- the phase slot no longer carries the cold term -/
theorem pdq_th (K : ℝ) (Q : Pt) : pd (Lq K m W) .th Q = 0 := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
theorem pdq_tht (K : ℝ) (Q : Pt) : pd (Lq K m W) .tht Q = -(Q .rho) := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
theorem pdq_thx (K : ℝ) (Q : Pt) : pd (Lq K m W) .thx Q = -(Q .rho) * Q .thx + Q .P * Q .thxx := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
theorem pdq_thxt (K : ℝ) (Q : Pt) : pd (Lq K m W) .thxt Q = Q .P := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]
/-- the expansion slot gains K rho^2 m'(theta_xx) / (2 m^2) -/
theorem pdq_thxx (K : ℝ) (Q : Pt) :
    pd (Lq K m W) .thxx Q = Q .P * Q .thx + K * Q .rho ^ 2 * m1 (Q .thxx) / (2 * m (Q .thxx) ^ 2) := by
  rw [pdq_eq hm hm1 hW]; simp [dLq]; ring

/-! ## 1. The Euler-Lagrange expressions in rho, P, Phi -/

/-- EL_rho = -S - K rho / m(theta_xx) -/
theorem EL_rho_q (K : ℝ) (f : Fld) (t x : ℝ) :
    ELrho (Lq K m W) f t x = -S f t x - K * f.rho t x / m (dx (dx f.theta) t x) :=
  pdq_rho hm hm1 hW K _

/-- EL_P = S_x - W'(P) (unchanged) -/
theorem EL_P_q (K : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELP (Lq K m W) f t x = dx (S f) t x - W1 (f.P t x) := by
  have e0 : Pf (Lq K m W) .Px f = fun _ _ => 0 := by funext t x; exact pdq_Px hm hm1 hW K _
  have e1' : Pf (Lq K m W) .P f t x = Sxj (jet f t x) - W1 (f.P t x) := pdq_P hm hm1 hW K _
  simp only [ELP, e0, e1', dx_const0, dx_S h]
  simp only [Sxj, jet]; ring

/-- EL_Phi = Phi_xx / K - (rho_b + N) (unchanged) -/
theorem EL_Phi_q (K : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELPhi (Lq K m W) f t x = dx (dx f.Phi) t x / K - (f.rhob t x + N f t x) := by
  have e0 : Pf (Lq K m W) .Phix f = fun t x => f.P t x - dx f.Phi t x / K := by
    funext t x; exact pdq_Phix hm hm1 hW K _
  have e1' : Pf (Lq K m W) .Phi f t x = -(f.rho t x) - f.rhob t x := pdq_Phi hm hm1 hW K _
  have d : dx (fun t x => f.P t x - dx f.Phi t x / K) t x = dx f.P t x - dx (dx f.Phi) t x / K :=
    ((hX h.P t x).sub ((hX (Sm_dx h.Phi) t x).div_const K)).deriv
  simp only [ELPhi, e0, e1', d, N]; ring

/-- **L1 (lock)**: on shell of EL_rho at an event, rho = -(m(theta_xx)/K) S -/
theorem lock_q (K : ℝ) (hK : K ≠ 0) (f : Fld) (t x : ℝ) (hsh : ELrho (Lq K m W) f t x = 0) :
    f.rho t x = -(m (dx (dx f.theta) t x) / K) * S f t x := by
  rw [EL_rho_q hm hm1 hW] at hsh
  have := hm (dx (dx f.theta) t x)
  field_simp at hsh ⊢
  linarith

end partials

/-! ## 2. L2: the charge law gains a flux -/

section L2

variable {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p) (hmc : ContDiff ℝ ∞ m) (hm1c : ContDiff ℝ ∞ m1)
include hm hm1 hW hmc hm1c

omit hm1 hW in
/-- the unlocked flux K rho^2 m'(theta_xx) / (2 m(theta_xx)^2) is a smooth field -/
theorem Sm_flux_u (K : ℝ) {f : Fld} (h : SmF f) :
    Sm (fun t x => K * f.rho t x ^ 2 * m1 (dx (dx f.theta) t x) / (2 * m (dx (dx f.theta) t x) ^ 2)) := by
  have hxx : Sm (dx (dx f.theta)) := Sm_dx (Sm_dx h.theta)
  have hr : Sm f.rho := h.rho
  unfold Sm at hxx hr ⊢
  exact ((contDiff_const.mul (hr.pow 2)).mul (hm1c.comp hxx)).div
    (contDiff_const.mul ((hmc.comp hxx).pow 2))
    (fun p => mul_ne_zero two_ne_zero (pow_ne_zero 2 (hm _)))

/-- **L2 (unlocked)**: EL_theta = N_t + (N v)_x + d_x d_x [K rho^2 m'(theta_xx) / (2 m(theta_xx)^2)] -/
theorem EL_theta_q (K : ℝ) {f : Fld} (h : SmF f) (t x : ℝ) :
    ELth (Lq K m W) f t x = dt (N f) t x + dx (Jf f) t x
      + dx (dx (fun t x => K * f.rho t x ^ 2 * m1 (dx (dx f.theta) t x) / (2 * m (dx (dx f.theta) t x) ^ 2))) t x := by
  set Z : ℝ → ℝ → ℝ :=
    fun t x => K * f.rho t x ^ 2 * m1 (dx (dx f.theta) t x) / (2 * m (dx (dx f.theta) t x) ^ 2) with hZdef
  have hZ : Sm Z := Sm_flux_u hm hmc hm1c K h
  have sx := Sm_dx h.theta
  have sxx := Sm_dx sx
  have sPx := Sm_dx h.P
  have e1 : Pf (Lq K m W) .th f t x = 0 := pdq_th hm hm1 hW K _
  have e2 : Pf (Lq K m W) .tht f = fun t x => -(f.rho t x) := by funext t x; exact pdq_tht hm hm1 hW K _
  have e3 : Pf (Lq K m W) .thx f = fun t x => -(f.rho t x) * dx f.theta t x + f.P t x * dx (dx f.theta) t x := by
    funext t x; exact pdq_thx hm hm1 hW K _
  have e4 : Pf (Lq K m W) .thxt f = fun t x => f.P t x := by funext t x; exact pdq_thxt hm hm1 hW K _
  have e5 : Pf (Lq K m W) .thxx f = fun t x => f.P t x * dx f.theta t x + Z t x := by
    funext t x; exact pdq_thxx hm hm1 hW K _
  have d2 : dt (fun t x => -(f.rho t x)) t x = -dt f.rho t x := (hT h.rho t x).neg.deriv
  have d3 : dx (fun t x => -(f.rho t x) * dx f.theta t x + f.P t x * dx (dx f.theta) t x) t x
      = (-(dx f.rho t x) * dx f.theta t x + -(f.rho t x) * dx (dx f.theta) t x)
        + (dx f.P t x * dx (dx f.theta) t x + f.P t x * dx (dx (dx f.theta)) t x) :=
    ((((hX h.rho t x).neg).mul (hX sx t x)).add ((hX h.P t x).mul (hX sxx t x))).deriv
  have d4 : dx (fun t x => f.P t x) = dx f.P := rfl
  have d5a : dx (fun t x => f.P t x * dx f.theta t x + Z t x)
      = fun t x => (dx f.P t x * dx f.theta t x + f.P t x * dx (dx f.theta) t x) + dx Z t x := by
    funext t x; exact (((hX h.P t x).mul (hX sx t x)).add (hX hZ t x)).deriv
  have d5b : dx (fun t x => (dx f.P t x * dx f.theta t x + f.P t x * dx (dx f.theta) t x) + dx Z t x) t x
      = (dx (dx f.P) t x * dx f.theta t x + dx f.P t x * dx (dx f.theta) t x)
        + (dx f.P t x * dx (dx f.theta) t x + f.P t x * dx (dx (dx f.theta)) t x) + dx (dx Z) t x :=
    ((((hX sPx t x).mul (hX sx t x)).add ((hX h.P t x).mul (hX sxx t x))).add (hX (Sm_dx hZ) t x)).deriv
  have r1 : dt (N f) t x = dt f.rho t x + dt (dx f.P) t x :=
    ((hT h.rho t x).add (hT sPx t x)).deriv
  have r2 : dx (Jf f) t x
      = dx (dx f.theta) t x * (f.rho t x + dx f.P t x) + dx f.theta t x * (dx f.rho t x + dx (dx f.P) t x) :=
    ((hX sx t x).mul ((hX h.rho t x).add (hX sPx t x))).deriv
  simp only [ELth, e2, e3, e4, e5, d5a, d4]
  rw [e1, d2, d3, d5b, r1, r2]
  ring

/-- **L2 (charge flux)**: with EL_rho on shell near the event along x and EL_theta at the event (K != 0),
    N_t + (N v)_x = -d_x d_x [m'(theta_xx) S^2 / (2K)] -/
theorem charge_flux_q (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hr : ∀ᶠ y in 𝓝 x, ELrho (Lq K m W) f t y = 0) (hth : ELth (Lq K m W) f t x = 0) :
    dt (N f) t x + dx (Jf f) t x
      = -(dx (dx (fun t x => m1 (dx (dx f.theta) t x) * S f t x ^ 2 / (2 * K))) t x) := by
  rw [EL_theta_q hm hm1 hW hmc hm1c K h] at hth
  have hev : (fun y => K * f.rho t y ^ 2 * m1 (dx (dx f.theta) t y) / (2 * m (dx (dx f.theta) t y) ^ 2))
      =ᶠ[𝓝 x] (fun y => m1 (dx (dx f.theta) t y) * S f t y ^ 2 / (2 * K)) := by
    refine hr.mono fun y hy => ?_
    have hl := lock_q hm hm1 hW K hK f t y hy
    simp only
    rw [hl]
    have := hm (dx (dx f.theta) t y)
    field_simp
  have hdd : dx (dx (fun t x => K * f.rho t x ^ 2 * m1 (dx (dx f.theta) t x) / (2 * m (dx (dx f.theta) t x) ^ 2))) t x
      = dx (dx (fun t x => m1 (dx (dx f.theta) t x) * S f t x ^ 2 / (2 * K))) t x := by
    show deriv (deriv (fun y => K * f.rho t y ^ 2 * m1 (dx (dx f.theta) t y) / (2 * m (dx (dx f.theta) t y) ^ 2))) x
      = deriv (deriv (fun y => m1 (dx (dx f.theta) t y) * S f t y ^ 2 / (2 * K))) x
    exact hev.deriv.deriv_eq
  rw [hdd] at hth
  linarith

/-! ## 3. L3: a static held zone needs a flat key -/

/-- **L3**: on an open set U around the event with theta_x = 0 (so v = 0 and theta_xx = 0 there) and EL_rho on
    shell on U, N_t = 0 and EL_theta at the event: m'(0) (S^2)_xx = 0 -/
theorem static_needs_flat (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) {U : Set (ℝ × ℝ)} (hU : IsOpen U)
    {t x : ℝ} (hp : (t, x) ∈ U) (hv : ∀ q ∈ U, dx f.theta q.1 q.2 = 0)
    (hr : ∀ q ∈ U, ELrho (Lq K m W) f q.1 q.2 = 0) (hNt : dt (N f) t x = 0)
    (hth : ELth (Lq K m W) f t x = 0) :
    m1 0 * dx (dx (fun t x => S f t x ^ 2)) t x = 0 := by
  have hc := charge_flux_q hm hm1 hW hmc hm1c K hK h t x
    ((ev_slice_x hU hp).mono fun y hy => hr (t, y) hy) hth
  have hJ : dx (Jf f) t x = 0 := by
    refine dx_zero_on hU (fun q hq => ?_) hp
    simp only [Jf, vel]; rw [hv q hq]; ring
  have hxx0 : ∀ q ∈ U, dx (dx f.theta) q.1 q.2 = 0 := fun q hq => dx_zero_on hU hv hq
  have hev : (fun y => m1 (dx (dx f.theta) t y) * S f t y ^ 2 / (2 * K))
      =ᶠ[𝓝 x] (fun y => (m1 0 / (2 * K)) * S f t y ^ 2) := by
    refine (ev_slice_x hU hp).mono fun y hy => ?_
    simp only
    rw [hxx0 (t, y) hy]; ring
  have hdd : dx (dx (fun t x => m1 (dx (dx f.theta) t x) * S f t x ^ 2 / (2 * K))) t x
      = (m1 0 / (2 * K)) * dx (dx (fun t x => S f t x ^ 2)) t x := by
    show deriv (deriv (fun y => m1 (dx (dx f.theta) t y) * S f t y ^ 2 / (2 * K))) x = _
    rw [hev.deriv.deriv_eq]
    rw [deriv_const_mul_field' (m1 0 / (2 * K)) (v := fun y => S f t y ^ 2)]
    rw [deriv_const_mul_field (m1 0 / (2 * K)) (v := deriv (fun y => S f t y ^ 2))]
    rfl
  rw [hNt, hJ, hdd] at hc
  have h2 : (m1 0 / (2 * K)) * dx (dx (fun t x => S f t x ^ 2)) t x = 0 := by linarith
  have hK2 : (2 * K) ≠ 0 := mul_ne_zero two_ne_zero hK
  rw [div_mul_eq_mul_div, div_eq_zero_iff] at h2
  rcases h2 with h2 | h2
  · exact h2
  · exact absurd h2 hK2

end L2

/-! ## 4. L4: the clock's equation of motion is unchanged -/

section L4

variable {m m1 W W1 W2 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p) (hW1 : ∀ p, HasDerivAt W1 (W2 p) p)
include hm hm1 hW hW1

/-- **L4**: on shell of EL_P near the event along x and EL_Phi at the event (K != 0), for any motion,
    d_x(v_t + v v_x) = -K (rho_b + rho) + (W''(P) - K) P_x, for the theta_xx-keyed Lagrangian -/
theorem eom_q (K : ℝ) (hK : K ≠ 0) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lq K m W) f t y = 0) (hPhi : ELPhi (Lq K m W) f t x = 0) :
    dx (fun t x => dt (vel f) t x + vel f t x * dx (vel f) t x) t x
      = -K * (f.rhob t x + f.rho t x) + (W2 (f.P t x) - K) * dx f.P t x := by
  have hfun : (fun t x => dt (vel f) t x + vel f t x * dx (vel f) t x)
      = fun t x => dx (S f) t x - dx f.Phi t x := by
    funext t x; have := kin h t x; linarith
  rw [hfun]
  have d := ((hX (Sm_dx (Sm_S h)) t x).sub (hX (Sm_dx h.Phi) t x)).deriv
  rw [show dx (fun t x => dx (S f) t x - dx f.Phi t x) t x = _ from d]
  have hev : (fun y => dx (S f) t y) =ᶠ[𝓝 x] (fun y => W1 (f.P t y)) :=
    hP.mono fun y hy => by rw [EL_P_q hm hm1 hW K h] at hy; linarith
  have hSxx : dx (dx (S f)) t x = W2 (f.P t x) * dx f.P t x := by
    show deriv (fun y => dx (S f) t y) x = _
    rw [hev.deriv_eq]; exact ((hW1 (f.P t x)).comp x (hX h.P t x)).deriv
  rw [EL_Phi_q hm hm1 hW K h] at hPhi
  have hPhi' : dx (dx f.Phi) t x = K * (f.rhob t x + N f t x) := by
    field_simp at hPhi; linarith
  rw [hSxx, hPhi']; simp only [N]; ring

end L4

/-! ## 5. L5: mode algebra on the given linear systems -/

/-- **L5 (a)**: above k* (k^2 > Nb/l2) the layout mode grows: th = e^{g t}, n = (g/D) e^{g t} with
    g = sqrt(D (l2 k^2 - Nb)) > 0 solve th' = D n, n' = -(Nb - l2 k^2) th -/
theorem layout_mode_grows (D Nb l2 k : ℝ) (hD : 0 < D) (_hNb : 0 < Nb) (hl : 0 < l2) (hk : Nb / l2 < k ^ 2) :
    let g := Real.sqrt (D * (l2 * k ^ 2 - Nb))
    0 < g ∧ ∀ t : ℝ,
      HasDerivAt (fun s => Real.exp (g * s)) (D * ((g / D) * Real.exp (g * t))) t ∧
      HasDerivAt (fun s => (g / D) * Real.exp (g * s)) (-(Nb - l2 * k ^ 2) * Real.exp (g * t)) t := by
  intro g
  have hpos : 0 < l2 * k ^ 2 - Nb := by
    have := (div_lt_iff₀ hl).1 hk; linarith
  have hprod : 0 < D * (l2 * k ^ 2 - Nb) := mul_pos hD hpos
  have hg : 0 < g := Real.sqrt_pos.2 hprod
  have hg2 : g ^ 2 = D * (l2 * k ^ 2 - Nb) := Real.sq_sqrt hprod.le
  refine ⟨hg, fun t => ⟨?_, ?_⟩⟩
  · have := ((hasDerivAt_id' t).const_mul g).exp
    refine this.congr_deriv ?_
    field_simp
  · have := (((hasDerivAt_id' t).const_mul g).exp).const_mul (g / D)
    refine this.congr_deriv ?_
    have hD0 : D ≠ 0 := hD.ne'
    rw [show g / D * (Real.exp (g * t) * (g * 1)) = g ^ 2 / D * Real.exp (g * t) by ring, hg2]
    field_simp; ring

/-- **L5 (b)**: the growth rate is unbounded in k: for every M some k has sqrt(D (l2 k^2 - Nb)) > M -/
theorem layout_rate_unbounded (D Nb l2 : ℝ) (hD : 0 < D) (_hNb : 0 < Nb) (hl : 0 < l2) (M : ℝ) :
    ∃ k : ℝ, M < Real.sqrt (D * (l2 * k ^ 2 - Nb)) := by
  set A : ℝ := (M ^ 2 / D + Nb) / l2 + 1 with hA
  have hA0 : 0 ≤ A := by
    have : 0 ≤ (M ^ 2 / D + Nb) / l2 := div_nonneg (by positivity) hl.le
    linarith
  refine ⟨Real.sqrt A, ?_⟩
  rw [Real.sq_sqrt hA0]
  have e : D * (l2 * A - Nb) = M ^ 2 + D * l2 := by
    rw [hA]; field_simp; ring
  rw [e]
  calc M ≤ |M| := le_abs_self M
    _ = Real.sqrt (M ^ 2) := (Real.sqrt_sq_eq_abs M).symm
    _ < Real.sqrt (M ^ 2 + D * l2) :=
        Real.sqrt_lt_sqrt (sq_nonneg M) (by nlinarith [mul_pos hD hl])

/-- **L5 (c)**: with no key (l2 = 0) the layout mode is bounded: th = cos(w t), n = -(w/D) sin(w t),
    w = sqrt(D Nb), solve th' = D n, n' = -(Nb - l2 k^2) th -/
theorem layout_stable_without_key (D Nb l2 k : ℝ) (hD : 0 < D) (hNb : 0 < Nb) (hl : l2 = 0) (t : ℝ) :
    let w := Real.sqrt (D * Nb)
    HasDerivAt (fun s => Real.cos (w * s)) (D * (-(w / D) * Real.sin (w * t))) t ∧
    HasDerivAt (fun s => -(w / D) * Real.sin (w * s)) (-(Nb - l2 * k ^ 2) * Real.cos (w * t)) t := by
  intro w
  have hw2 : w ^ 2 = D * Nb := Real.sq_sqrt (mul_pos hD hNb).le
  have hD0 : D ≠ 0 := hD.ne'
  refine ⟨?_, ?_⟩
  · have := ((hasDerivAt_id' t).const_mul w).cos
    refine this.congr_deriv ?_
    field_simp
  · have := (((hasDerivAt_id' t).const_mul w).sin).const_mul (-(w / D))
    refine this.congr_deriv ?_
    rw [hl, show -(w / D) * (Real.cos (w * t) * (w * 1)) = -(w ^ 2 / D) * Real.cos (w * t) by ring, hw2]
    field_simp; ring

/-- **L5 (d)**: on a uniform background above k* the mode oscillates: c = m0/(k^2+m0),
    w = sqrt(K c (l2 k^2 - Nb)); th = cos(w t), n = (w/(K c)) sin(w t) solve th' = -K c n, n' = -(Nb - l2 k^2) th -/
theorem uniform_mode_bounded (K m0 Nb l2 k : ℝ) (hK : 0 < K) (hm0 : 0 < m0) (_hNb : 0 < Nb) (hl : 0 < l2)
    (hk : Nb / l2 < k ^ 2) (t : ℝ) :
    let c := m0 / (k ^ 2 + m0)
    let w := Real.sqrt (K * c * (l2 * k ^ 2 - Nb))
    HasDerivAt (fun s => Real.cos (w * s)) (-K * c * ((w / (K * c)) * Real.sin (w * t))) t ∧
    HasDerivAt (fun s => (w / (K * c)) * Real.sin (w * s)) (-(Nb - l2 * k ^ 2) * Real.cos (w * t)) t := by
  intro c w
  have hc : 0 < c := div_pos hm0 (by positivity)
  have hpos : 0 < l2 * k ^ 2 - Nb := by
    have := (div_lt_iff₀ hl).1 hk; linarith
  have hw2 : w ^ 2 = K * c * (l2 * k ^ 2 - Nb) := Real.sq_sqrt (mul_pos (mul_pos hK hc) hpos).le
  have hKc : K * c ≠ 0 := (mul_pos hK hc).ne'
  refine ⟨?_, ?_⟩
  · have := ((hasDerivAt_id' t).const_mul w).cos
    refine this.congr_deriv ?_
    field_simp
  · have := (((hasDerivAt_id' t).const_mul w).sin).const_mul (w / (K * c))
    refine this.congr_deriv ?_
    rw [show w / (K * c) * (Real.cos (w * t) * (w * 1)) = w ^ 2 / (K * c) * Real.cos (w * t) by ring, hw2]
    field_simp; ring

end

end TKS1

/-! ## Axioms of every declaration -/

#print axioms TKS1.Lq
#print axioms TKS1.Lq_const_eq
#print axioms TKS1.dLq
#print axioms TKS1.hasDerivAt_Lq
#print axioms TKS1.pdq_eq
#print axioms TKS1.pdq_rho
#print axioms TKS1.pdq_P
#print axioms TKS1.pdq_Px
#print axioms TKS1.pdq_Phi
#print axioms TKS1.pdq_Phix
#print axioms TKS1.pdq_th
#print axioms TKS1.pdq_tht
#print axioms TKS1.pdq_thx
#print axioms TKS1.pdq_thxt
#print axioms TKS1.pdq_thxx
#print axioms TKS1.EL_rho_q
#print axioms TKS1.EL_P_q
#print axioms TKS1.EL_Phi_q
#print axioms TKS1.lock_q
#print axioms TKS1.Sm_flux_u
#print axioms TKS1.EL_theta_q
#print axioms TKS1.charge_flux_q
#print axioms TKS1.static_needs_flat
#print axioms TKS1.eom_q
#print axioms TKS1.layout_mode_grows
#print axioms TKS1.layout_rate_unbounded
#print axioms TKS1.layout_stable_without_key
#print axioms TKS1.uniform_mode_bounded
