import FPC1_CLOSED
import BHS1.Stealth
import BHS1.Horizons
import BHS1.FarZone
import BHR1

/-!
# FPC1 addendum A8 ("BH") — the black-hole sector added to the closed chain

Lane FPC1 (criteria `FROZEN_CRITERIA_BH.md`). Carl's decision (2026-12-10). Information only; adopts nothing; changes
no gate word. kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled (one footing per instance). The cold
component is cold dark energy.

* B1 `BHPremises P`: the hole's premises, typed in `CLOSED_CHAIN.md` (addendum A8). The reduced field equations of
  action (A) on the falling clock are BHS1's sympy result (`bhs1_derive.py`); they enter as the CITED STEP structure
  `StealthEqs` (field `fe`), with their content written out. The Schwarzschild-de Sitter form is then DERIVED here
  from that content and the hole's mass (`sds_of_fe`).
* B2 `closed_chain_bh P B : (closed_chain's conclusion) ∧ BHHolds P B`.
* B3 section `Branches`: the clock's falling and held branches in the weak field, from A6's definitions.
* B4 `bh_consistent`: one joint witness of `ClosedPremises` and `BHPremises` on each footing.
* Imported unedited (compiled into a scratch directory): BHS1 (`BHS1.Stealth`, `BHS1.Horizons`, `BHS1.FarZone`) and
  BHR1 (`BHR1.lean`).
-/

open Filter Topology Real Set

namespace FPC1BH

open DRV1 FPC1 FPC1A5 FPC1Closed

/-! ## B3: the clock's two branches in the weak field (A6's covariant composite (s_t, s_q) = (-1, +1)) -/

section Branches

open FPC1A6

/-- the stiffness (mu_K) part of A6's charge N for the covariant composite: -mu_K^2 psi / K -/
noncomputable def stiffN (K μ : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x => -(μ ^ 2 * psiF (-1) 1 f t x / K)

/-- the gradient (law) part of A6's charge: d_x(psi_x - chi_x) / K -/
noncomputable def lawN (K : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x => dx (UF (-1) 1 f) t x / K

/-- A6's charge splits into its gradient part and its stiffness part -/
theorem Nch_split (K μ : ℝ) (f : Fld) (t x : ℝ) :
    Nch (-1) 1 K μ f t x = lawN K f t x + stiffN K μ f t x := by
  simp only [Nch, lawN, stiffN]; ring

/-- the FALLING clock: the covariant composite psi = Phi - xi_t + xi_x^2/2 vanishes identically -/
def Falling (f : Fld) : Prop := ∀ t x, psiF (-1) 1 f t x = 0

/-- the HELD clock: xi_x = 0 and xi_t = -C -/
def Held (f : Fld) (C : ℝ) : Prop := (∀ t x, dx f.xi t x = 0) ∧ ∀ t x, dt f.xi t x = -C

/-- the law is ON: the gradient that feeds it (psi_x, the clock's acceleration) is non-zero somewhere -/
def LawOn (f : Fld) : Prop := ∃ t x, dx (psiF (-1) 1 f) t x ≠ 0

/-- the cold term is ABSENT: the stiffness part of the charge vanishes everywhere -/
def ColdAbsent (K μ : ℝ) (f : Fld) : Prop := ∀ t x, stiffN K μ f t x = 0

/-- falling = the Hamilton-Jacobi equation xi_t = Phi + xi_x^2/2 -/
theorem falling_iff_HJ (f : Fld) :
    Falling f ↔ ∀ t x, dt f.xi t x = f.Phi t x + dx f.xi t x ^ 2 / 2 := by
  constructor
  · intro h t x
    have := h t x
    simp only [psiF, psiG] at this
    linear_combination -this
  · intro h t x
    simp only [psiF, psiG]
    linear_combination -(h t x)

theorem dx_zero_fun : dx (fun _ _ => (0 : ℝ)) = fun _ _ => 0 := by
  funext t x; simp [dx]

theorem psi_zero_of_falling {f : Fld} (hF : Falling f) : psiF (-1) 1 f = fun _ _ => 0 := by
  funext t x; exact hF t x

/-- **B3 (falling)**: if psi vanishes identically, then for EVERY mu_K the stiffness part of the charge vanishes,
    psi_x = 0 and Lap psi = 0 (the gradient that feeds the law vanishes), the charge reduces to -Lap chi / K (no
    clock part), the charge moves with v = -xi_x, and the dust equation is free fall v_t + v v_x = -Phi_x. -/
theorem falling_branch {f : Fld} (h : SmF f) (hF : Falling f) (K : ℝ) :
    ∀ μ t x, stiffN K μ f t x = 0 ∧ dx (psiF (-1) 1 f) t x = 0 ∧ dx (dx (psiF (-1) 1 f)) t x = 0 ∧
      Nch (-1) 1 K μ f t x = -dx (dx f.chi) t x / K ∧
      vel (-1) 1 f.xi t x = -dx f.xi t x ∧
      dt (vel (-1) 1 f.xi) t x + vel (-1) 1 f.xi t x * dx (vel (-1) 1 f.xi) t x = -dx f.Phi t x := by
  have hz := psi_zero_of_falling hF
  have hdz : dx (psiF (-1) 1 f) = fun _ _ => 0 := by rw [hz]; exact dx_zero_fun
  have hU : UF (-1) 1 f = fun t x => -dx f.chi t x := by
    funext t x; simp only [UF, hdz]; ring
  intro μ t x
  refine ⟨?_, by rw [hdz], by rw [hdz, dx_zero_fun], ?_, vel_covariant f.xi t x, ?_⟩
  · simp only [stiffN, hF t x]; ring
  · rw [Nch_split]
    simp only [lawN, stiffN, hU, hF t x]
    have e : dx (fun t x => -dx f.chi t x) t x = -dx (dx f.chi) t x := ((hX (Sm_dx h.chi) t x).neg).deriv
    rw [e]; ring
  · have hdz' : dx (psiG (-1) 1 f.Phi f.xi) = fun _ _ => 0 := hdz
    rw [dust_euler_sq_plus h.Phi h.xi t x, hdz']; ring

/-- on the falling branch the cold term is absent for every K and mu_K -/
theorem falling_cold_absent {f : Fld} (hF : Falling f) (K μ : ℝ) : ColdAbsent K μ f := by
  intro t x; simp only [stiffN, hF t x]; ring

/-- on the falling branch the law is off -/
theorem falling_law_off {f : Fld} (hF : Falling f) : ¬ LawOn f := by
  rintro ⟨t, x, hne⟩
  apply hne
  rw [psi_zero_of_falling hF]; simp [dx]

/-- **B3 (standing)**: on a held clock psi = Phi + C, v = 0, and the stiffness part of the charge is
    -mu_K^2 (Phi + C)/K -/
theorem held_branch {f : Fld} {C : ℝ} (hH : Held f C) (K μ : ℝ) :
    ∀ t x, psiF (-1) 1 f t x = f.Phi t x + C ∧ vel (-1) 1 f.xi t x = 0 ∧
      stiffN K μ f t x = -(μ ^ 2 * (f.Phi t x + C) / K) := by
  intro t x
  have hp : psiF (-1) 1 f t x = f.Phi t x + C := by
    simp only [psiF, psiG, hH.1 t x, hH.2 t x]; ring
  refine ⟨hp, ?_, ?_⟩
  · simp only [vel, hH.1 t x]; ring
  · simp only [stiffN, hp]

/-- on a held clock with the law on, the cold term is absent iff mu_K = 0 -/
theorem held_cold_iff {f : Fld} {C K μ : ℝ} (hK : K ≠ 0) (hH : Held f C) (hL : LawOn f) :
    ColdAbsent K μ f ↔ μ = 0 := by
  constructor
  · intro hc
    by_contra hμ
    obtain ⟨t0, x0, hne⟩ := hL
    have hz : psiF (-1) 1 f = fun _ _ => 0 := by
      funext t x
      have h1 := hc t x
      rw [(held_branch hH K μ t x).2.2] at h1
      have h2 : μ ^ 2 * (f.Phi t x + C) = 0 := by
        rcases div_eq_zero_iff.1 (neg_eq_zero.1 h1) with h | h
        · exact h
        · exact absurd h hK
      rw [(held_branch hH K μ t x).1]
      exact (mul_eq_zero.1 h2).resolve_left (pow_ne_zero 2 hμ)
    apply hne; rw [hz]; simp [dx]
  · intro h t x; simp only [stiffN, h]; ring

/-- **B3 (no third static option)**: within this Lagrangian, a static clock (falling or held) cannot have the law on
    and the cold term absent unless mu_K = 0 -/
theorem no_third_static_option {f : Fld} {C K μ : ℝ} (hK : K ≠ 0) (hst : Falling f ∨ Held f C)
    (hL : LawOn f) (hc : ColdAbsent K μ f) : μ = 0 := by
  rcases hst with hF | hH
  · exact absurd hL (falling_law_off hF)
  · exact (held_cold_iff hK hH hL).1 hc

/-- a falling witness with a non-zero potential: Phi = -x^2/2, xi = x^2/2 (xi_x^2 = -2 Phi, the weak-field
    Painleve tilt) -/
noncomputable def fFall : Fld where
  Phi := fun _ x => -(x ^ 2) / 2
  xi := fun _ x => x ^ 2 / 2
  chi := fun _ _ => 0
  rho := fun _ _ => 0
  sw := fun _ _ => 0
  cham := fun _ _ => 0

theorem fFall_smooth : SmF fFall where
  Phi := by unfold Sm unc fFall; fun_prop
  xi := by unfold Sm unc fFall; fun_prop
  chi := by unfold Sm unc fFall; fun_prop

theorem fFall_dx_xi (t x : ℝ) : dx fFall.xi t x = x := by
  show deriv (fun y : ℝ => y ^ 2 / 2) x = x
  rw [((hasDerivAt_pow 2 x).div_const 2).deriv]; norm_num

theorem fFall_falling : Falling fFall := by
  intro t x
  have h1 : dt fFall.xi t x = 0 := by simp [dt, fFall]
  simp only [psiF, psiG, h1, fFall_dx_xi]
  simp only [fFall]; ring

theorem fFall_dx_Phi (t x : ℝ) : dx fFall.Phi t x = -x := by
  show deriv (fun y : ℝ => -(y ^ 2) / 2) x = -x
  have h : HasDerivAt (fun y : ℝ => -(y ^ 2) / 2) (-(↑(2 : ℕ) * x ^ (2 - 1)) / 2) x :=
    ((hasDerivAt_pow 2 x).neg).div_const 2
  rw [h.deriv]; push_cast; ring

/-- a held witness with the law on: Phi = x, xi = 0, C = 0 -/
def fHeld : Fld where
  Phi := fun _ x => x
  xi := fun _ _ => 0
  chi := fun _ _ => 0
  rho := fun _ _ => 0
  sw := fun _ _ => 0
  cham := fun _ _ => 0

theorem fHeld_held : Held fHeld 0 := by
  refine ⟨fun t x => by simp [dx, fHeld], fun t x => by simp [dt, fHeld]⟩

theorem fHeld_lawOn : LawOn fHeld := by
  refine ⟨0, 0, ?_⟩
  have e : psiF (-1) 1 fHeld = fun _ x => x := by
    funext t x; rw [(held_branch fHeld_held 1 0 t x).1]; simp [fHeld]
  rw [e]; simp [dx]

/-- B3 non-vacuous: the falling branch carries a non-zero field; the held branch with the law on exists, and there
    the cold term is absent at mu_K = 0 and present at every mu_K != 0 -/
theorem branches_nonvacuous (K : ℝ) (hK : K ≠ 0) :
    (Falling fFall ∧ SmF fFall ∧ ∀ t x, dx fFall.Phi t x = -x) ∧
    (Held fHeld 0 ∧ LawOn fHeld ∧ ColdAbsent K 0 fHeld ∧ ∀ μ, μ ≠ 0 → ¬ ColdAbsent K μ fHeld) :=
  ⟨⟨fFall_falling, fFall_smooth, fFall_dx_Phi⟩,
   ⟨fHeld_held, fHeld_lawOn, (held_cold_iff hK fHeld_held fHeld_lawOn).2 rfl,
    fun _ hμ hc => hμ ((held_cold_iff hK fHeld_held fHeld_lawOn).1 hc)⟩⟩

end Branches

/-! ## B1: the hole's premises -/

/-- the hole's geometric mass m = G M / c^2 (a unit conversion) -/
noncomputable def mGeo (G M c : ℝ) : ℝ := G * M / c ^ 2

/-- the exterior: r > 0 and the SdS lapse f = 1 - 2m/r - Lambda r^2/3 positive -/
def Ext (m Λ r : ℝ) : Prop := 0 < r ∧ 0 < BHS1.f m Λ r

/-- **CITED STEP** (BHS1 `bhs1_derive.py` -> `bhs1_derive.out`, sympy; not derived in Lean). The reduced static,
    spherical Euler-Lagrange equations of action (A) for the metric ds^2 = -e^{2A} dt^2 + e^{2B} dr^2 + r^2 dOmega^2
    (Frad = e^{-2B}, Nlap = e^{2A}) and the tilted clock tau = q t + h(r), on the FALLING clock (Q = 1, zero clock
    acceleration sigma = 0, law sector P = 0), carry the law sector only through j1 = J'(0) (stealth residuals
    EL_A = 6 j1 r^2/(Lambda r^3 + 6M - 3r), EL_B = 2 j1 r(-Lambda r^3 - 6M)/(Lambda r^3 + 6M - 3r), EL_h = j1 x (...),
    `bhs1_derive.out` line 9), and the mu_K term and its first variation vanish at Q = 1. So, at j1 = 0, they are
    GR + Lambda's reduced equations (K0 print, lines 6-7): -/
structure StealthEqs (Λ j1 : ℝ) (Frad Nlap : ℝ → ℝ) : Prop where
  /-- EL_A (Hamiltonian constraint): r (e^{-2B})' + e^{-2B} - 1 + Lambda r^2 = 0 on r > 0 -/
  hamiltonian : j1 = 0 → ∀ r, 0 < r → DifferentiableAt ℝ Frad r ∧ r * deriv Frad r + Frad r - 1 + Λ * r ^ 2 = 0
  /-- EL_B - EL_A: (A + B)' = 0, with t normalised so the clock is at rest at infinity: e^{2A} = e^{-2B} on r > 0 -/
  lapse : j1 = 0 → ∀ r, 0 < r → Nlap r = Frad r

/-- **THE HOLE'S PREMISES** (ledger types in `CLOSED_CHAIN.md`, addendum A8) -/
structure BHPremises (P : ClosedPremises) where
  /-- MEASURED: the hole's mass (the chain's units: G M / c^2 is a length) -/
  Mbh : ℝ
  /-- EXISTENCE / REGULARITY (positivity) -/
  Mbh_pos : 0 < Mbh
  /-- MEASURED: the hole's Newton constant -/
  G : ℝ
  /-- tie: the same G as the chain -/
  G_tie : G = P.G
  /-- PRINCIPLE (the law's scale at the hole) -/
  a0 : ℝ
  /-- tie: the same a0 as the chain (P's footing) -/
  a0_tie : a0 = P.a0
  /-- PRINCIPLE (Einstein's equation with Lambda): the hole's cosmological constant (geometric units) -/
  Λ : ℝ
  /-- EXISTENCE / REGULARITY (positivity) -/
  Λ_nonneg : 0 ≤ Λ
  /-- EXISTENCE / REGULARITY: the metric functions e^{-2B}, e^{2A}, the clock rate q and tilt h' -/
  Frad : ℝ → ℝ
  Nlap : ℝ → ℝ
  q : ℝ
  hp : ℝ → ℝ
  /-- CITED STEP (BHS1 D5 / D6): the linear coefficient j1 of the action's J in BHS1's polynomial form is the law's
      J = (a0^2/K)[x - ln(1 + x)], x = |sigma|/a0, differentiated once at 0: j1 = (a0/K) d/dx[x - ln(1+x)](0) -/
  j1 : ℝ
  j1_law : j1 = a0 / P.A.K * deriv (fun x : ℝ => x - Real.log (1 + x)) 0
  /-- CITED STEP: the reduced field equations of action (A) on the falling clock (`StealthEqs`) -/
  fe : StealthEqs Λ j1 Frad Nlap
  /-- MEASURED: the integration constant of the Hamiltonian constraint is the hole's mass, read at one radius r0 -/
  mass_at : ∃ r0, 0 < r0 ∧ r0 * (1 - Frad r0) - Λ * r0 ^ 3 / 3 = 2 * mGeo G Mbh P.c
  /-- RULE (BHS1 D7): the clock is at rest at infinity, q = 1 (E = 1) -/
  q_one : q = 1
  /-- RULE (the falling branch near the hole): Q^2 = q^2 e^{-2A} - h'^2 e^{-2B} = 1 on the exterior -/
  falling : ∀ r, Ext (mGeo G Mbh P.c) Λ r → q ^ 2 / Nlap r - Frad r * hp r ^ 2 = 1

namespace BHPremises

variable {P : ClosedPremises} (B : BHPremises P)

/-- the hole's geometric mass -/
noncomputable def m : ℝ := mGeo B.G B.Mbh P.c

/-- the clock norm Q = sqrt(q^2 e^{-2A} - h'^2 e^{-2B}) (BHS1's Q) -/
noncomputable def Qc (r : ℝ) : ℝ := Real.sqrt (B.q ^ 2 / B.Nlap r - B.Frad r * B.hp r ^ 2)

/-- the clock-charge flux through a sphere, dL/dh' = (mu_K^2/K) r^2 h' e^{A-B} (1/Q - 1) (BHS1 section "What was
    derived"), with e^A = sqrt(e^{2A}), e^{-B} = sqrt(e^{-2B}) -/
noncomputable def flux (μ K r : ℝ) : ℝ :=
  μ ^ 2 / K * r ^ 2 * B.hp r * (Real.sqrt (B.Nlap r) * Real.sqrt (B.Frad r)) * (1 / B.Qc r - 1)

/-- the squared impact parameter of a circular null orbit, b^2 = r^2 / e^{2A} -/
noncomputable def bsq (r : ℝ) : ℝ := r ^ 2 / B.Nlap r

theorem m_pos : 0 < B.m := by
  unfold m mGeo
  have := B.Mbh_pos; have := P.hc; rw [B.G_tie]; have := P.hG; positivity

/-- j1 = 0: the law's J has J'(0) = 0 (BHS1 `lawJ_deriv_zero`) -/
theorem j1_zero : B.j1 = 0 := by
  rw [B.j1_law, BHS1.lawJ_deriv_zero.deriv]; simp

/-- **SdS DERIVED from the cited reduced equations**: e^{-2B} = e^{2A} = 1 - 2m/r - Lambda r^2/3 on r > 0 -/
theorem sds_of_fe : ∀ r, 0 < r → B.Frad r = BHS1.f B.m B.Λ r ∧ B.Nlap r = BHS1.f B.m B.Λ r := by
  have hH := B.fe.hamiltonian B.j1_zero
  set g : ℝ → ℝ := fun r => r * B.Frad r - r + B.Λ * r ^ 3 / 3 with hg
  have hd : ∀ r, 0 < r → HasDerivAt g 0 r := by
    intro r hr
    obtain ⟨hdiff, heq⟩ := hH r hr
    have h1 := ((hasDerivAt_id' r).mul hdiff.hasDerivAt).sub (hasDerivAt_id' r)
    have h2 := ((hasDerivAt_pow 3 r).const_mul B.Λ).div_const 3
    have h3 := h1.add h2
    refine h3.congr_deriv ?_
    push_cast
    linear_combination heq
  have hdon : DifferentiableOn ℝ g (Ioi 0) := fun r hr => (hd r hr).differentiableAt.differentiableWithinAt
  have hd0 : (Ioi (0 : ℝ)).EqOn (deriv g) 0 := fun r hr => (hd r hr).deriv
  obtain ⟨r0, hr0, hm⟩ := B.mass_at
  intro r hr
  have hc := isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi hdon hd0 (show r ∈ Ioi (0 : ℝ) from hr)
    (show r0 ∈ Ioi (0 : ℝ) from hr0)
  simp only [hg] at hc
  have hr' : r ≠ 0 := hr.ne'
  have key : r * B.Frad r = r - B.Λ * r ^ 3 / 3 - 2 * mGeo B.G B.Mbh P.c := by linear_combination hc - hm
  have hF : B.Frad r = BHS1.f B.m B.Λ r := by
    have e1 : B.Frad r = (r * B.Frad r) / r := by field_simp
    rw [e1, key]
    unfold BHS1.f
    show _ = 1 - 2 * mGeo B.G B.Mbh P.c / r - B.Λ * r ^ 2 / 3
    field_simp
    ring
  exact ⟨hF, by rw [B.fe.lapse B.j1_zero r hr, hF]⟩

/-- the Painleve tilt from the falling condition: h'^2 = (1 - f)/f^2 on the exterior -/
theorem tilt_sq (r : ℝ) (hr : Ext B.m B.Λ r) : B.hp r ^ 2 = (1 - BHS1.f B.m B.Λ r) / BHS1.f B.m B.Λ r ^ 2 := by
  have h := B.falling r hr
  obtain ⟨hF, hN⟩ := B.sds_of_fe r hr.1
  have : B.m = mGeo B.G B.Mbh P.c := rfl
  rw [hF, hN, B.q_one] at h
  have hf := hr.2.ne'
  field_simp
  field_simp at h
  linear_combination -h

theorem Qc_one (r : ℝ) (hr : Ext B.m B.Λ r) : B.Qc r = 1 := by
  unfold Qc; rw [B.falling r hr, Real.sqrt_one]

end BHPremises

/-! ## B2: the black-hole block -/

/-- (BH-a) field equations: j1 = 0, and the hole's metric is Schwarzschild-de Sitter (derived from the cited
    reduced equations), with f obeying the reduced Hamiltonian r f' + f - 1 + Lambda r^2 = 0 (BHS1 `hamiltonian`) -/
def FieldHolds {P : ClosedPremises} (B : BHPremises P) : Prop :=
  B.j1 = 0 ∧
  (∀ r, 0 < r → B.Frad r = BHS1.f B.m B.Λ r ∧ B.Nlap r = BHS1.f B.m B.Λ r) ∧
  (∀ r, r ≠ 0 → HasDerivAt (BHS1.f B.m B.Λ) (BHS1.fp B.m B.Λ r) r ∧
    r * BHS1.fp B.m B.Λ r + BHS1.f B.m B.Λ r - 1 + B.Λ * r ^ 2 = 0)

/-- (BH-b) horizons: Killing horizon of e^{2A} (r = 2m at Lambda = 0, BHS1 `killing_horizon`), the sound horizon
    of a mode of speed c_s (BHS1 `sound_horizon`, `sound_horizon_unique`) -/
def HorizonHolds {P : ClosedPremises} (B : BHPremises P) : Prop :=
  (∀ r, 0 < r → (B.Nlap r = 0 ↔ BHS1.f B.m B.Λ r = 0)) ∧
  (B.Λ = 0 → B.Nlap (2 * B.m) = 0 ∧ ∀ r, 0 < r → (B.Nlap r = 0 ↔ r = 2 * B.m)) ∧
  (B.Λ = 0 → ∀ cs, cs ≠ 0 → ∀ r, 0 < r → (B.Nlap r = 1 - cs ^ 2 ↔ r = 2 * B.m / cs ^ 2))

/-- (BH-c) the falling clock: Q = 1, u.chi = u_t = -q/Q = -1 never 0 (no universal horizon, BHS1 `ut_ne_zero`),
    psi = -ln Q = 0 (A6's composite in the strong field), the cold density mu_K^2 (Q - 1)/K and the charge flux 0
    for every mu_K, h'^2 = (1 - f)/f^2, and the Painleve tilt satisfies the falling condition (BHS1 `pg_norm`) -/
def ClockBHHolds {P : ClosedPremises} (B : BHPremises P) : Prop :=
  ∀ r, Ext B.m B.Λ r →
    B.Qc r = 1 ∧ -B.q / B.Qc r = -1 ∧ -B.q / B.Qc r ≠ 0 ∧ -Real.log (B.Qc r) = 0 ∧
    (∀ μ, μ ^ 2 * (B.Qc r - 1) / P.A.K = 0 ∧ B.flux μ P.A.K r = 0) ∧
    B.hp r ^ 2 = (1 - BHS1.f B.m B.Λ r) / BHS1.f B.m B.Λ r ^ 2 ∧
    0 ≤ 1 - BHS1.f B.m B.Λ r ∧
    1 / BHS1.f B.m B.Λ r - BHS1.f B.m B.Λ r * (Real.sqrt (1 - BHS1.f B.m B.Λ r) / BHS1.f B.m B.Λ r) ^ 2 = 1

/-- (BH-d) photon sphere and shadow at Lambda = 0: b^2 = r^2/e^{2A} has derivative r^2 (2r - 6m)/(r - 2m)^2 on
    r > 2m, zero exactly at r = 3m (BHS1 `photon_sphere_numerator`); b_c^2 = 27 m^2 (`shadow_b2`), b_c = 3 sqrt 3 m
    (`shadow_b`); shift 0 against Schwarzschild's lapse 1 - 2m/r -/
def OpticsHolds {P : ClosedPremises} (B : BHPremises P) : Prop :=
  B.Λ = 0 →
    (∀ r, 2 * B.m < r → HasDerivAt B.bsq (r ^ 2 * (2 * r - 6 * B.m) / (r - 2 * B.m) ^ 2) r ∧
      (r ^ 2 * (2 * r - 6 * B.m) / (r - 2 * B.m) ^ 2 = 0 ↔ r = 3 * B.m)) ∧
    B.bsq (3 * B.m) = 27 * B.m ^ 2 ∧
    Real.sqrt (B.bsq (3 * B.m)) = 3 * Real.sqrt 3 * B.m ∧
    Real.sqrt (B.bsq (3 * B.m)) - Real.sqrt ((3 * B.m) ^ 2 / (1 - 2 * B.m / (3 * B.m))) = 0

/-- (BH-e) r_M = sqrt(G M / a0) at the chain's G and a0 (BHS1 `rM_unit`, `rM_sq`), the chain's a0 on its own
    footing (FPC1 `a0_eq`; never pooled) -/
def FarHolds {P : ClosedPremises} (B : BHPremises P) : Prop :=
  P.G * B.Mbh / BHS1.rM (P.G * B.Mbh) P.a0 ^ 2 = P.a0 ∧
  BHS1.rM (P.G * B.Mbh) P.a0 ^ 2 = P.G * B.Mbh / P.a0 ∧
  P.a0 = (P.toFirstPrinciples.toFormB).a0 P.footing

/-- (BH-f) BHR1's relations as algebra at the chain's G and a0: Q = sigma^4/(G M a0) = (r_M / r_infl)^2 (`Q_eq`,
    `rM_sq`); King's weight in form B and the low-sigma factor 1/(1 + a0 R/(2 sigma^2)) (`weight_formB`,
    `weight_formB_R`, `weight_newton`); the Eddington balance (`M_sigma_of_balance`); (r_infl/r_M)^2 on it
    (`rinfl_over_rM_sq`) -/
def BHR1Holds (P : ClosedPremises) : Prop :=
  (∀ σ M : ℝ, 0 < σ → 0 < M →
    BHS1.rM (P.G * M) P.a0 ^ 2 / (P.G * M / σ ^ 2) ^ 2 = σ ^ 4 / (P.G * M * P.a0)) ∧
  (∀ fg σ R : ℝ, 0 < σ → 0 < R →
    fg * (R ^ 2 * ((2 * σ ^ 2 / R) ^ 2 / (P.a0 + 2 * σ ^ 2 / R)) / P.G) * (2 * σ ^ 2 / R)
      = BHR1.WKing fg σ P.G * ((2 * σ ^ 2 / R) / (P.a0 + 2 * σ ^ 2 / R)) ∧
    BHR1.WKing fg σ P.G * ((2 * σ ^ 2 / R) / (P.a0 + 2 * σ ^ 2 / R))
      = BHR1.WKing fg σ P.G / (1 + P.a0 * R / (2 * σ ^ 2)) ∧
    BHR1.WKing fg σ P.G * ((2 * σ ^ 2 / R) / (0 + 2 * σ ^ 2 / R)) = BHR1.WKing fg σ P.G) ∧
  (∀ fg k σ M : ℝ, 0 < k → 4 * π * P.G * M / k = BHR1.WKing fg σ P.G → M = fg * k * σ ^ 4 / (π * P.G ^ 2)) ∧
  (∀ fg k σ : ℝ, 0 < fg → 0 < k → 0 < σ →
    (P.G * (fg * k * σ ^ 4 / (π * P.G ^ 2)) / σ ^ 2) ^ 2 / (P.G * (fg * k * σ ^ 4 / (π * P.G ^ 2)) / P.a0)
      = fg * k * P.a0 / (π * P.G))

/-- (BH-g) the clock's branches (B3) with K the action's: falling (every mu_K), standing, no third static option;
    A5's `L5_cold_iff_muK_zero` for P's sphere, and P's mu_K = 0 -/
def BranchHolds (P : ClosedPremises) : Prop :=
  (∀ f : FPC1A6.Fld, FPC1A6.SmF f → Falling f → ∀ μ t x,
    stiffN P.A.K μ f t x = 0 ∧ FPC1A6.dx (FPC1A6.psiF (-1) 1 f) t x = 0 ∧
    FPC1A6.dx (FPC1A6.dx (FPC1A6.psiF (-1) 1 f)) t x = 0 ∧
    FPC1A6.Nch (-1) 1 P.A.K μ f t x = -FPC1A6.dx (FPC1A6.dx f.chi) t x / P.A.K ∧
    FPC1A6.vel (-1) 1 f.xi t x = -FPC1A6.dx f.xi t x ∧
    FPC1A6.dt (FPC1A6.vel (-1) 1 f.xi) t x + FPC1A6.vel (-1) 1 f.xi t x * FPC1A6.dx (FPC1A6.vel (-1) 1 f.xi) t x
      = -FPC1A6.dx f.Phi t x) ∧
  (∀ (f : FPC1A6.Fld) (C : ℝ), Held f C → ∀ μ t x,
    FPC1A6.psiF (-1) 1 f t x = f.Phi t x + C ∧ FPC1A6.vel (-1) 1 f.xi t x = 0 ∧
    stiffN P.A.K μ f t x = -(μ ^ 2 * (f.Phi t x + C) / P.A.K)) ∧
  (∀ (f : FPC1A6.Fld) (C μ : ℝ), (Falling f ∨ Held f C) → LawOn f → ColdAbsent P.A.K μ f → μ = 0) ∧
  (ColdTermAbsent P.A P.S.φ (Ioi 0) ↔ P.A.μK = 0) ∧ P.A.μK = 0

/-- **the black-hole block** -/
def BHHolds (P : ClosedPremises) (B : BHPremises P) : Prop :=
  FieldHolds B ∧ HorizonHolds B ∧ ClockBHHolds B ∧ OpticsHolds B ∧ FarHolds B ∧ BHR1Holds P ∧ BranchHolds P

namespace BHPremises

variable {P : ClosedPremises} (B : BHPremises P)

theorem field_holds : FieldHolds B :=
  ⟨B.j1_zero, B.sds_of_fe, fun r hr => ⟨BHS1.f_hasDeriv _ _ r hr, BHS1.hamiltonian _ _ r hr⟩⟩

theorem f_zero_iff (r : ℝ) (hr : 0 < r) : BHS1.f B.m 0 r = 0 ↔ r = 2 * B.m := by
  constructor
  · intro h
    have := BHS1.sound_horizon_unique B.m 1 r hr.ne' one_ne_zero (by rw [h]; norm_num)
    simpa using this
  · intro h; rw [h]; exact BHS1.killing_horizon B.m B.m_pos.ne'

theorem horizon_holds : HorizonHolds B := by
  refine ⟨fun r hr => by rw [(B.sds_of_fe r hr).2], fun hΛ => ?_, fun hΛ cs hcs r hr => ?_⟩
  · have h2 : (0 : ℝ) < 2 * B.m := by have := B.m_pos; linarith
    refine ⟨?_, fun r hr => ?_⟩
    · rw [(B.sds_of_fe _ h2).2, hΛ]; exact BHS1.killing_horizon B.m B.m_pos.ne'
    · rw [(B.sds_of_fe r hr).2, hΛ]; exact B.f_zero_iff r hr
  · rw [(B.sds_of_fe r hr).2, hΛ]
    exact ⟨BHS1.sound_horizon_unique B.m cs r hr.ne' hcs, fun h => by
      rw [h]; exact BHS1.sound_horizon B.m cs B.m_pos.ne' hcs⟩

theorem clock_holds : ClockBHHolds B := by
  intro r hr
  have hQ := B.Qc_one r hr
  have h1f : 0 ≤ 1 - BHS1.f B.m B.Λ r := BHS1.one_sub_f_nonneg B.m B.Λ r B.m_pos.le B.Λ_nonneg hr.1
  refine ⟨hQ, ?_, ?_, ?_, fun μ => ⟨?_, ?_⟩, B.tilt_sq r hr, h1f, BHS1.pg_norm _ hr.2.ne' h1f⟩
  · rw [hQ, B.q_one]; ring
  · rw [hQ]; exact BHS1.ut_ne_zero B.q 1 (by rw [B.q_one]; norm_num) one_pos
  · rw [hQ, Real.log_one]; ring
  · rw [hQ]; ring
  · unfold flux; rw [hQ]; ring

theorem bsq_eq (hΛ : B.Λ = 0) (s : ℝ) (hs : 2 * B.m < s) : B.bsq s = s ^ 3 / (s - 2 * B.m) := by
  have hm := B.m_pos
  have hs0 : 0 < s := by linarith
  have hne : s - 2 * B.m ≠ 0 := by linarith
  unfold bsq
  rw [(B.sds_of_fe s hs0).2, hΛ]
  unfold BHS1.f
  have e : (1 - 2 * B.m / s - 0 * s ^ 2 / 3) = (s - 2 * B.m) / s := by field_simp; ring
  rw [e]
  field_simp

theorem photon_crit (hΛ : B.Λ = 0) (r : ℝ) (hr : 2 * B.m < r) :
    HasDerivAt B.bsq (r ^ 2 * (2 * r - 6 * B.m) / (r - 2 * B.m) ^ 2) r ∧
      (r ^ 2 * (2 * r - 6 * B.m) / (r - 2 * B.m) ^ 2 = 0 ↔ r = 3 * B.m) := by
  have hm := B.m_pos
  have hne : r - 2 * B.m ≠ 0 := by linarith
  have hr0 : r ≠ 0 := by linarith
  refine ⟨?_, ?_⟩
  · have h := (hasDerivAt_pow 3 r).div ((hasDerivAt_id' r).sub_const (2 * B.m)) hne
    have heq : B.bsq =ᶠ[𝓝 r] fun s => s ^ 3 / (s - 2 * B.m) := by
      filter_upwards [Ioi_mem_nhds hr] with s hs
      exact B.bsq_eq hΛ s hs
    refine (h.congr_of_eventuallyEq heq).congr_deriv ?_
    push_cast
    rw [← BHS1.photon_sphere_numerator B.m r]
    ring
  · rw [div_eq_zero_iff]
    constructor
    · rintro (h | h)
      · rcases mul_eq_zero.1 h with h' | h'
        · exact absurd (pow_eq_zero_iff (n := 2) (by norm_num) |>.1 h') hr0
        · linarith
      · exact absurd (pow_eq_zero_iff (n := 2) (by norm_num) |>.1 h) hne
    · intro h; left; rw [h]; ring

theorem optics_holds : OpticsHolds B := by
  intro hΛ
  have hm := B.m_pos
  have h3 : 2 * B.m < 3 * B.m := by linarith
  have hb : B.bsq (3 * B.m) = 27 * B.m ^ 2 := by
    rw [B.bsq_eq hΛ _ h3]; exact BHS1.shadow_b2 B.m hm.ne'
  refine ⟨B.photon_crit hΛ, hb, by rw [hb]; exact BHS1.shadow_b B.m hm, ?_⟩
  have e : B.bsq (3 * B.m) = (3 * B.m) ^ 2 / (1 - 2 * B.m / (3 * B.m)) := by
    unfold bsq
    rw [(B.sds_of_fe _ (by linarith)).2, hΛ]
    unfold BHS1.f
    simp
  rw [e]; ring

theorem far_holds : FarHolds B := by
  have hGM : 0 < P.G * B.Mbh := mul_pos P.hG B.Mbh_pos
  exact ⟨BHS1.rM_unit _ _ hGM P.a0_pos, BHS1.rM_sq _ _ hGM P.a0_pos, P.toFirstPrinciples.a0_eq⟩

end BHPremises

theorem bhr1_holds (P : ClosedPremises) : BHR1Holds P := by
  refine ⟨fun σ M hσ hM => ?_, fun fg σ R hσ hR => ⟨?_, ?_, ?_⟩, fun fg k σ M hk h => ?_, fun fg k σ hf hk hσ => ?_⟩
  · have hGM : 0 < P.G * M := mul_pos P.hG hM
    rw [BHS1.rM_sq _ _ hGM P.a0_pos]
    exact BHR1.Q_eq σ P.G M P.a0 hσ P.hG hM P.a0_pos
  · exact BHR1.weight_formB fg σ P.G R P.a0 hσ P.hG hR P.a0_pos.le
  · exact BHR1.weight_formB_R fg σ P.G R P.a0 hσ P.hG hR P.a0_pos.le
  · exact BHR1.weight_newton fg σ P.G R hσ hR
  · exact BHR1.M_sigma_of_balance fg k σ P.G M hk P.hG h
  · exact BHR1.rinfl_over_rM_sq fg k σ P.G P.a0 hf hk hσ P.hG P.a0_pos

theorem branch_holds (P : ClosedPremises) : BranchHolds P := by
  have hK : P.A.K ≠ 0 := P.A.K_pos.ne'
  exact ⟨fun f h hF => falling_branch h hF P.A.K, fun f C hH μ => held_branch hH P.A.K μ,
    fun f C μ hst hL hc => no_third_static_option hK hst hL hc, L5_cold_iff_muK_zero P.A P.S,
    ND_premises_muK_zero P⟩

theorem bh_holds (P : ClosedPremises) (B : BHPremises P) : BHHolds P B :=
  ⟨B.field_holds, B.horizon_holds, B.clock_holds, B.optics_holds, B.far_holds, bhr1_holds P, branch_holds P⟩

/-! ## B2: the master -/

/-- **B2, THE CLOSED CHAIN WITH THE BLACK-HOLE SECTOR.** `closed_chain`'s whole conclusion, unaltered, and the
    black-hole block. -/
theorem closed_chain_bh (P : ClosedPremises) (B : BHPremises P) :
    (T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) ∧ BHHolds P B :=
  ⟨closed_chain P, bh_holds P B⟩

/-! ## B4: one joint witness per footing -/

/-- the stealth hole of mass 1 at Lambda = 0 over a given ClosedPremises -/
noncomputable def bhWitness (P : ClosedPremises) : BHPremises P where
  Mbh := 1
  Mbh_pos := one_pos
  G := P.G
  G_tie := rfl
  a0 := P.a0
  a0_tie := rfl
  Λ := 0
  Λ_nonneg := le_rfl
  Frad := BHS1.f (mGeo P.G 1 P.c) 0
  Nlap := BHS1.f (mGeo P.G 1 P.c) 0
  q := 1
  hp := fun r => Real.sqrt (1 - BHS1.f (mGeo P.G 1 P.c) 0 r) / BHS1.f (mGeo P.G 1 P.c) 0 r
  j1 := P.a0 / P.A.K * deriv (fun x : ℝ => x - Real.log (1 + x)) 0
  j1_law := rfl
  fe := { hamiltonian := fun _ r hr =>
            ⟨(BHS1.f_hasDeriv _ 0 r hr.ne').differentiableAt, by
              rw [(BHS1.f_hasDeriv _ 0 r hr.ne').deriv]
              linear_combination BHS1.hamiltonian (mGeo P.G 1 P.c) 0 r hr.ne'⟩
          lapse := fun _ _ _ => rfl }
  mass_at := ⟨1, one_pos, by unfold BHS1.f; ring⟩
  q_one := rfl
  falling := fun r hr => by
    have hm : 0 ≤ mGeo P.G 1 P.c := by unfold mGeo; have := P.hG; have := P.hc; positivity
    have h1 := BHS1.one_sub_f_nonneg (mGeo P.G 1 P.c) 0 r hm le_rfl hr.1
    rw [one_pow]
    exact BHS1.pg_norm _ hr.2.ne' h1

/-- **B4: ONE JOINT WITNESS** of `ClosedPremises` and `BHPremises` on each footing (FPC1Closed `closed_consistent`
    extended by the stealth hole of mass 1 at Lambda = 0; placeholder numbers, not data) -/
theorem bh_consistent (f : Footing) : ∃ (P : ClosedPremises) (_ : BHPremises P), P.footing = f :=
  let ⟨P, hP⟩ := closed_consistent f; ⟨P, bhWitness P, hP⟩

/-- B4 with the master: on each footing there are premises and the whole extended conclusion holds for them -/
theorem closed_chain_bh_nonvacuous (f : Footing) :
    ∃ (P : ClosedPremises) (B : BHPremises P), P.footing = f ∧
      ((T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) ∧ BHHolds P B) :=
  let ⟨P, hP⟩ := closed_consistent f; ⟨P, bhWitness P, hP, closed_chain_bh P (bhWitness P)⟩

end FPC1BH

#print FPC1BH.BHPremises
#print FPC1BH.StealthEqs

#print axioms FPC1BH.stiffN
#print axioms FPC1BH.lawN
#print axioms FPC1BH.Nch_split
#print axioms FPC1BH.Falling
#print axioms FPC1BH.Held
#print axioms FPC1BH.LawOn
#print axioms FPC1BH.ColdAbsent
#print axioms FPC1BH.falling_iff_HJ
#print axioms FPC1BH.dx_zero_fun
#print axioms FPC1BH.psi_zero_of_falling
#print axioms FPC1BH.falling_branch
#print axioms FPC1BH.falling_cold_absent
#print axioms FPC1BH.falling_law_off
#print axioms FPC1BH.held_branch
#print axioms FPC1BH.held_cold_iff
#print axioms FPC1BH.no_third_static_option
#print axioms FPC1BH.fFall
#print axioms FPC1BH.fFall_smooth
#print axioms FPC1BH.fFall_dx_xi
#print axioms FPC1BH.fFall_falling
#print axioms FPC1BH.fFall_dx_Phi
#print axioms FPC1BH.fHeld
#print axioms FPC1BH.fHeld_held
#print axioms FPC1BH.fHeld_lawOn
#print axioms FPC1BH.branches_nonvacuous
#print axioms FPC1BH.mGeo
#print axioms FPC1BH.Ext
#print axioms FPC1BH.StealthEqs
#print axioms FPC1BH.BHPremises
#print axioms FPC1BH.BHPremises.m
#print axioms FPC1BH.BHPremises.Qc
#print axioms FPC1BH.BHPremises.flux
#print axioms FPC1BH.BHPremises.bsq
#print axioms FPC1BH.BHPremises.m_pos
#print axioms FPC1BH.BHPremises.j1_zero
#print axioms FPC1BH.BHPremises.sds_of_fe
#print axioms FPC1BH.BHPremises.tilt_sq
#print axioms FPC1BH.BHPremises.Qc_one
#print axioms FPC1BH.FieldHolds
#print axioms FPC1BH.HorizonHolds
#print axioms FPC1BH.ClockBHHolds
#print axioms FPC1BH.OpticsHolds
#print axioms FPC1BH.FarHolds
#print axioms FPC1BH.BHR1Holds
#print axioms FPC1BH.BranchHolds
#print axioms FPC1BH.BHHolds
#print axioms FPC1BH.BHPremises.field_holds
#print axioms FPC1BH.BHPremises.f_zero_iff
#print axioms FPC1BH.BHPremises.horizon_holds
#print axioms FPC1BH.BHPremises.clock_holds
#print axioms FPC1BH.BHPremises.bsq_eq
#print axioms FPC1BH.BHPremises.photon_crit
#print axioms FPC1BH.BHPremises.optics_holds
#print axioms FPC1BH.BHPremises.far_holds
#print axioms FPC1BH.bhr1_holds
#print axioms FPC1BH.branch_holds
#print axioms FPC1BH.bh_holds
#print axioms FPC1BH.closed_chain_bh
#print axioms FPC1BH.bhWitness
#print axioms FPC1BH.bh_consistent
#print axioms FPC1BH.closed_chain_bh_nonvacuous
