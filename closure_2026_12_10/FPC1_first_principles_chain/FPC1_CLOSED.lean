import FPC1
import FPC1_A1
import FPC1_A2
import FPC1_A5
import FPC1_A6

/-!
# FPC1 closing addendum A7 ("CLOSED") — one premise structure, one master theorem

Lane FPC1 (criteria `FROZEN_CRITERIA_CLOSED.md`). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED on the gate card; kappa = 1/2 here is a consequence of the
vacuum postulate, which is equivalent to it (`FPC1.T4_iff`). Footings never pooled (one footing per instance; the
master is stated for every footing). The cold component is cold dark energy.

* M1 `ClosedPremises`: every premise of the master in one structure.
* `ClosedPremises.capSphere`: the static sphere of T6 / T8 is BUILT from the action's spherical data (A5's `SphData`)
  with `ColdTermAbsent`, the ties a0 = a0 and K = 4 pi G, and two positivity fields. The identification "the cap
  sphere and the action's sphere are one system" is therefore a construction, not a premise.
* M2 `closed_chain`: (a) `FPC1.T8_full_chain`'s whole conclusion; (b) `FPC1A2.chain_screen_yukawa` at P's L* and m;
  (c) `FPC1A5.L5_link` and the agreement of its law with the cap sphere's law at the same a0; (d) the clock charge's
  covariant conservation (`FPC1A6.xi_conservation_covariant`), its Poisson source, the dust equation of the covariant
  composite and the Jeans sign; (e) kappa = 1/2 from the vacuum postulate and `T4_iff`.
* M3 `closed_consistent`: one joint witness per footing (placeholder numbers, not data).
* M4 section `NotDerived`: what the closure does not contain.
* SCOPE of (d): the clock Lagrangian is A4 / A6's C5-type weak-field carrier with the covariant composite
  psi = Phi - xi_t + xi_x^2/2 (s_q = +1). Form B's adopted action is (A) / v3s, whose record reduction (FLH1, JSS1:
  S = theta_t + theta_x^2/2 + Phi) has the same s_q = +1; that reduction is CITED, not formalised here.
-/

open Filter Topology Real Set

namespace FPC1Closed

open DRV1 FPC1 FPC1A5

/-! ## M1: the premises -/

/-- **THE PREMISES** (every input of `closed_chain`). Ledger types in `CLOSED_CHAIN.md`. -/
structure ClosedPremises extends FirstPrinciples where
  /-- PRINCIPLE (Einstein's equation) + CITED STEPs (clock's zero FRW stress; separate conservation of the non-Lambda
      sector): a flat FRW solution with the same G, H0, X -/
  E : EinsteinFRW G H0 X
  /-- PRINCIPLE (the action's static functional, A5's `ActionStatic`; reduction (A) -> L_static CITED) -/
  A : ActionStatic
  /-- tie: the action's a0 is the principles' a0 -/
  a0_tie : A.a0 = a0
  /-- tie: K = 4 pi G (c = 1) -/
  K_tie : A.K = 4 * π * G
  /-- EXISTENCE / REGULARITY: a spherical solution of the action's EL (A5's `SphData`) -/
  S : SphData A
  /-- RULE 6 read at the static equation (A5): the clock's cold term is absent on r > 0 -/
  cold : ColdTermAbsent A S.φ (Ioi 0)
  /-- EXISTENCE / REGULARITY (positivity): enclosed mass positive -/
  M_pos : ∀ r, 0 < r → 0 < S.M r
  /-- EXISTENCE / REGULARITY (positivity): density non-negative -/
  ρ_nonneg : ∀ r, 0 < r → 0 ≤ S.ρ r
  /-- the lensing potential's radial derivative -/
  dΦ : ℝ → ℝ
  /-- CITED STEP (P12 no slip) for the action's sphere -/
  noSlip : P12NoSlip (deriv S.φ) dΦ
  /-- RULE (the screen key, P14) in A2's Yukawa form: the host response slope m in (0, 1) -/
  m : ℝ
  m_pos : 0 < m
  m_lt_one : m < 1
  /-- EXISTENCE / REGULARITY: the clock sector's fields (A6's `Fld`: Phi, xi, chi, rho_b, S W_Q, chameleon) -/
  clock : FPC1A6.Fld
  /-- EXISTENCE / REGULARITY: Phi, xi, chi smooth (A6's `SmF`) -/
  clock_smooth : FPC1A6.SmF clock

namespace ClosedPremises

variable (P : ClosedPremises)

/-- the static sphere's EL in T6's form, from the action's EL + ColdTermAbsent (A5 `L5_link`) and the ties -/
theorem cap_EL (r : ℝ) (hr : 0 < r) :
    HasDerivAt (fun s => s ^ 2 * (P.μq (deriv P.S.φ s / P.a0) * deriv P.S.φ s))
      (P.G * (4 * π * r ^ 2 * P.S.ρ r)) r := by
  have ha : 0 < P.a0 := P.a0_pos
  have hA := (L5_link P.A P.S P.cold).1 r hr
  unfold AQUALsph at hA
  rw [P.a0_tie, P.K_tie] at hA
  have hg := P.S.g_pos
  have hgd := P.S.g_diff
  have hne : (1 : ℝ) + deriv P.S.φ r / P.a0 ≠ 0 := by have := hg r hr; positivity
  have hdiff : DifferentiableAt ℝ (fun s => s ^ 2 * (muB (deriv P.S.φ s / P.a0) * deriv P.S.φ s)) r := by
    unfold muB
    exact (differentiableAt_id.pow 2).mul
      ((((hgd r hr).div_const _).div (((hgd r hr).div_const _).const_add 1) hne).mul (hgd r hr))
  have heq1 : (fun s => s ^ 2 * (muB (deriv P.S.φ s / P.a0) * deriv P.S.φ s)) =ᶠ[𝓝 r]
      (fun s => s ^ 2 * (muB (|deriv P.S.φ s| / P.a0) * deriv P.S.φ s)) := by
    filter_upwards [Ioi_mem_nhds hr] with s hs
    rw [abs_of_pos (hg s hs)]
  have heq2 : (fun s => s ^ 2 * (P.μq (deriv P.S.φ s / P.a0) * deriv P.S.φ s)) =ᶠ[𝓝 r]
      (fun s => s ^ 2 * (muB (deriv P.S.φ s / P.a0) * deriv P.S.φ s)) := by
    filter_upwards [Ioi_mem_nhds hr] with s hs
    rw [P.toFirstPrinciples.mu_forced _ (div_pos (hg s hs) ha)]
  have hd := hdiff.hasDerivAt
  rw [heq1.deriv_eq, hA] at hd
  refine (hd.congr_of_eventuallyEq heq2).congr_deriv ?_
  ring

/-- the static sphere of T6 / T8, BUILT from the action's spherical data (the cap sphere IS the action's sphere) -/
noncomputable def capSphere : CapSphere P.G P.a0 P.μq where
  g := deriv P.S.φ
  gN := P.S.gN
  M := P.S.M
  ρ := P.S.ρ
  EL := P.cap_EL
  newton := by
    intro r hr
    rw [P.S.newton r hr, P.K_tie]
    have := Real.pi_pos
    field_simp
  mass := P.S.mass
  reg := by
    have h := P.S.reg
    rw [P.a0_tie] at h
    refine h.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    rw [P.toFirstPrinciples.mu_forced _ (div_pos (P.S.g_pos s hs) P.a0_pos)]
  g_pos := P.S.g_pos
  M_pos := P.M_pos
  ρ_nonneg := P.ρ_nonneg

theorem capSphere_g : P.capSphere.g = deriv P.S.φ := rfl
theorem capSphere_gN : P.capSphere.gN = P.S.gN := rfl

end ClosedPremises

/-! ## M3: one joint witness -/

/-- the action's static data with mu_K = 0, C = Lambda = 0 at given a0, K -/
def Acf (a0 K : ℝ) (ha : 0 < a0) (hK : 0 < K) : ActionStatic :=
  { a0 := a0, K := K, μK := 0, C := 0, Λ := 0, a0_pos := ha, K_pos := hK, μK_nonneg := le_rfl }

theorem muB_pos {x : ℝ} (hx : 0 < x) : 0 < muB x := by unfold muB; positivity

/-- the flux of the unit field Phi = r at scale a0: d/dr[r^2 muB(1/a0)] = 2 muB(1/a0) r -/
theorem cf_flux (a0 r : ℝ) :
    deriv (fun s => s ^ 2 * (muB (|deriv (fun t : ℝ => t) s| / a0) * deriv (fun t : ℝ => t) s)) r
      = 2 * muB (1 / a0) * r := by
  have e : (fun s : ℝ => s ^ 2 * (muB (|deriv (fun t : ℝ => t) s| / a0) * deriv (fun t : ℝ => t) s))
      = fun s => muB (1 / a0) * s ^ 2 := by
    funext s; simp; ring
  rw [e]
  have h := (hasDerivAt_pow 2 r).const_mul (muB (1 / a0))
  rw [h.deriv]; push_cast; ring

/-- spherical data of `Acf a0 K`: Phi = r (g = 1), rho = 2 muB(1/a0)/(K r), M = 4 pi muB(1/a0) r^2/K,
    g_N = muB(1/a0) -/
noncomputable def cfData (a0 K : ℝ) (ha : 0 < a0) (hK : 0 < K) : SphData (Acf a0 K ha hK) where
  φ := fun t => t
  ρ := fun r => 2 * muB (1 / a0) / (K * r)
  M := fun r => 4 * π * muB (1 / a0) * r ^ 2 / K
  gN := fun _ => muB (1 / a0)
  EL_zero := by
    intro r hr
    show ELsph a0 K 0 0 0 _ _ r = 0
    rw [ELsph_iff ha hK, cf_flux]
    have : r ≠ 0 := hr.ne'
    field_simp
    ring
  g_pos := by intro r _; simp
  g_diff := by intro r _; simp
  newton := by
    intro r hr
    show muB (1 / a0) = K / (4 * π) * (4 * π * muB (1 / a0) * r ^ 2 / K) / r ^ 2
    have hpi := Real.pi_pos
    field_simp
  mass := by
    intro r hr
    show HasDerivAt (fun r => 4 * π * muB (1 / a0) * r ^ 2 / K) (4 * π * r ^ 2 * (2 * muB (1 / a0) / (K * r))) r
    have h1 := ((hasDerivAt_pow 2 r).const_mul (4 * π * muB (1 / a0))).div_const K
    refine h1.congr_deriv ?_
    have : r ≠ 0 := hr.ne'
    push_cast
    field_simp
  reg := by
    have e : (fun r : ℝ => r ^ 2 * (muB (deriv (fun t : ℝ => t) r / a0) * deriv (fun t : ℝ => t) r
        - muB (1 / a0))) = fun _ => 0 := by
      funext r; simp
    show Tendsto (fun r : ℝ => r ^ 2 * (muB (deriv (fun t : ℝ => t) r / a0) * deriv (fun t : ℝ => t) r
        - muB (1 / a0))) (𝓝[>] 0) (𝓝 0)
    rw [e]
    exact tendsto_const_nhds

/-- **M3: ONE JOINT WITNESS** on each footing: a FirstPrinciples (FPC1's `T6_consistent`, placeholder numbers, not
    data), de Sitter as the Einstein background (A1), the action's static data at the same a0 and K = 4 pi G with
    mu_K = 0 and the unit field Phi = r (the cold term absent), P12 with dPhi := g, m = 1/2, A6's smooth clock
    fields `f0`. All fields of one `ClosedPremises` at once. -/
theorem closed_consistent (f : Footing) : ∃ P : ClosedPremises, P.footing = f := by
  obtain ⟨FP, hf, -, -⟩ := T6_consistent f
  obtain ⟨E⟩ := EinsteinFRW.consistent (H0 := FP.H0) FP.hG FP.X_nonneg (one_pos : (0 : ℝ) < 1)
  have hK : 0 < 4 * π * FP.G := by have := Real.pi_pos; have := FP.hG; positivity
  have hm : 0 < muB (1 / FP.a0) := muB_pos (by have := FP.a0_pos; positivity)
  refine ⟨{ toFirstPrinciples := FP
            E := E
            A := Acf FP.a0 (4 * π * FP.G) FP.a0_pos hK
            a0_tie := rfl
            K_tie := rfl
            S := cfData FP.a0 (4 * π * FP.G) FP.a0_pos hK
            cold := fun r _ => by simp [Acf]
            M_pos := fun r hr => by
              show 0 < 4 * π * muB (1 / FP.a0) * r ^ 2 / (4 * π * FP.G)
              have := Real.pi_pos; positivity
            ρ_nonneg := fun r hr => by
              show 0 ≤ 2 * muB (1 / FP.a0) / ((4 * π * FP.G) * r)
              have := Real.pi_pos; have := FP.hG; positivity
            dΦ := deriv (fun t : ℝ => t)
            noSlip := fun _ _ => rfl
            m := 1 / 2
            m_pos := by norm_num
            m_lt_one := by norm_num
            clock := FPC1A6.f0
            clock_smooth := FPC1A6.f0_smooth }, hf⟩

/-- M3 as `Nonempty` (canonical footing) -/
theorem closed_nonempty : Nonempty ClosedPremises :=
  let ⟨P, _⟩ := closed_consistent Footing.canonical; ⟨P⟩

/-! ## M4: NOT DERIVED (what the closure does not contain; re-exported, machine-checked in the lane) -/

section NotDerived

/-- kappa is free without the vacuum postulate (FPC1 T7a) -/
theorem ND_kappa_free (κ' : ℝ) (hκ : 0 < κ') (f : Footing) :
    ∃ C : Core, C.footing = f ∧ C.X = 541 / 100 ∧
      C.a0 = κ' * C.c * Real.sqrt (C.G * rhoFoot C.G C.H0 C.ΩΛ C.footing) ∧
      Nonempty (CapSphere C.G C.a0 C.μq) ∧ Nonempty (Background C.G C.H0 C.X) ∧
      (VacuumSourced C.a0 C.G (rhoFoot C.G C.H0 C.ΩΛ C.footing) C.c ↔ κ' = 1 / 2) :=
  T7a_kappa_free κ' hκ f

/-- X and L* are free (FPC1 T7b) -/
theorem ND_X_Lstar_free (X' L' : ℝ) (hX : 0 ≤ X') (hL : 0 < L') (f : Footing) :
    ∃ C : Core, C.footing = f ∧ C.X = X' ∧ C.Lstar = L' ∧
      VacuumSourced C.a0 C.G (rhoFoot C.G C.H0 C.ΩΛ C.footing) C.c ∧
      Nonempty (CapSphere C.G C.a0 C.μq) ∧ Nonempty (Background C.G C.H0 C.X) :=
  T7b_X_Lstar_free X' L' hX hL f

/-- the Yukawa form does not fix L* (A2) -/
theorem ND_Lstar_yukawa_free (L' : ℝ) (hL : 0 < L') : ∃ Y : FPC1A2.YukawaScreen, Y.Lstar = L' :=
  FPC1A2.Lstar_free L' hL

/-- rule 6's joint does not contain the cold-term condition (A5) -/
theorem ND_P16_not_enough (J : P16Joint) :
    ∃ (A : ActionStatic) (S : SphData A), 0 < A.μK ∧ ¬ ColdTermAbsent A S.φ (Ioi 0) ∧
      ∀ r, 0 < r → S.gN r ≠ deriv S.φ r ^ 2 / (A.a0 + deriv S.φ r) :=
  L5_P16_not_enough J

/-- inside action (A) the cold-term condition IS mu_K = 0 (A5): the action has one constant mu_K and cannot switch
    it off inside R_3 by itself -/
theorem ND_cold_iff_muK_zero (A : ActionStatic) (S : SphData A) :
    ColdTermAbsent A S.φ (Ioi 0) ↔ A.μK = 0 :=
  L5_cold_iff_muK_zero A S

/-- in particular, P's action has mu_K = 0 (the condition is a premise, rule 6, not an output of (A)) -/
theorem ND_premises_muK_zero (P : ClosedPremises) : P.A.μK = 0 :=
  (L5_cold_iff_muK_zero P.A P.S).1 P.cold

end NotDerived

/-! ## M5 (stretch): form B's own reduction in the record's first-order form (JSS1 MEMBERS.md line 27)

L = -rho S - K rho^2/(2 mu^2) + P d_x S - W(P) - Phi_x^2/(8 pi G) - rho_b Phi, S = theta_t + theta_x^2/2 + Phi.
Jet partials by `HasDerivAt` along one slot (A4 / A6's discipline; the target is never a definition). Result: the
theta Euler-Lagrange expression IS the continuity equation of rho + P_x with velocity theta_x (s_q = +1). -/

section M5

open FPC1A6

noncomputable section

/-- jet slots of JSS1's first-order reduced Lagrangian -/
inductive J5
  | rho | P | Phi | Phix | th | tht | thx | thxt | thxx | W | rhob
  deriving DecidableEq

abbrev Pt5 := J5 → ℝ

/-- JSS1 MEMBERS.md line 27 at a jet point: L = -rho S - K rho^2/(2 mu^2) + P d_x S - W - Phi_x^2/(8 pi G) - rho_b Phi,
    S = theta_t + theta_x^2/2 + Phi, d_x S = theta_xt + theta_x theta_xx + Phi_x; W(P) enters as the slot value W -/
def Lag5 (K mu G : ℝ) (Q : Pt5) : ℝ :=
  -(Q .rho) * (Q .tht + Q .thx ^ 2 / 2 + Q .Phi) - K * Q .rho ^ 2 / (2 * mu ^ 2)
    + Q .P * (Q .thxt + Q .thx * Q .thxx + Q .Phix) - Q .W - Q .Phix ^ 2 / (8 * π * G) - Q .rhob * Q .Phi

/-- its differential at Q in direction v -/
def dLag5 (K mu G : ℝ) (Q v : Pt5) : ℝ :=
  (-(v .rho) * (Q .tht + Q .thx ^ 2 / 2 + Q .Phi) + -(Q .rho) * (v .tht + Q .thx * v .thx + v .Phi))
    - K * (2 * Q .rho * v .rho) / (2 * mu ^ 2)
    + (v .P * (Q .thxt + Q .thx * Q .thxx + Q .Phix) + Q .P * (v .thxt + (v .thx * Q .thxx + Q .thx * v .thxx) + v .Phix))
    - v .W - 2 * Q .Phix * v .Phix / (8 * π * G) - (v .rhob * Q .Phi + Q .rhob * v .Phi)

theorem hasDerivAt_Lag5 (K mu G : ℝ) (γ : ℝ → Pt5) (v : Pt5) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => Lag5 K mu G (γ s)) (dLag5 K mu G (γ s0) v) s0 := by
  have h1 := (hγ .rho).neg.mul (((hγ .tht).add (((hγ .thx).pow 2).div_const 2)).add (hγ .Phi))
  have h2 := (((hγ .rho).pow 2).const_mul K).div_const (2 * mu ^ 2)
  have h3 := (hγ .P).mul (((hγ .thxt).add ((hγ .thx).mul (hγ .thxx))).add (hγ .Phix))
  have h5 := ((hγ .Phix).pow 2).div_const (8 * π * G)
  have h6 := (hγ .rhob).mul (hγ .Phi)
  have hL := ((((h1.sub h2).add h3).sub (hγ .W)).sub h5).sub h6
  refine hL.congr_deriv ?_
  simp only [dLag5, Pi.add_apply, Pi.mul_apply, Pi.neg_apply, Pi.pow_apply]; push_cast; ring

/-- the jet partial in slot k: a `deriv` along that slot alone -/
noncomputable def pd5 (L : Pt5 → ℝ) (k : J5) (Q : Pt5) : ℝ := deriv (fun s => L (Function.update Q k s)) (Q k)

theorem hasDerivAt_update5 (Q : Pt5) (k : J5) :
    ∀ j, HasDerivAt (fun s => Function.update Q k s j) ((Pi.single k (1 : ℝ) : Pt5) j) (Q k) := by
  intro j
  by_cases hj : j = k
  · subst hj
    simp only [Function.update_self, Pi.single_eq_same]
    exact hasDerivAt_id' (Q j)
  · simpa [Function.update_of_ne hj, Pi.single_apply, hj] using hasDerivAt_const (Q k) (Q j)

theorem pd5_eq (K mu G : ℝ) (k : J5) (Q : Pt5) :
    pd5 (Lag5 K mu G) k Q = dLag5 K mu G Q (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_Lag5 K mu G (fun s => Function.update Q k s) (Pi.single k (1 : ℝ)) (Q k)
    (hasDerivAt_update5 Q k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

theorem pd5_th (K mu G : ℝ) (Q : Pt5) : pd5 (Lag5 K mu G) .th Q = 0 := by
  rw [pd5_eq]; simp [dLag5]
theorem pd5_tht (K mu G : ℝ) (Q : Pt5) : pd5 (Lag5 K mu G) .tht Q = -(Q .rho) := by
  rw [pd5_eq]; simp [dLag5]
theorem pd5_thx (K mu G : ℝ) (Q : Pt5) :
    pd5 (Lag5 K mu G) .thx Q = -(Q .rho) * Q .thx + Q .P * Q .thxx := by
  rw [pd5_eq]; simp [dLag5]
theorem pd5_thxt (K mu G : ℝ) (Q : Pt5) : pd5 (Lag5 K mu G) .thxt Q = Q .P := by
  rw [pd5_eq]; simp [dLag5]
theorem pd5_thxx (K mu G : ℝ) (Q : Pt5) : pd5 (Lag5 K mu G) .thxx Q = Q .P * Q .thx := by
  rw [pd5_eq]; simp [dLag5]

/-- fields of the reduced form -/
structure Fld5 where
  rho : ℝ → ℝ → ℝ
  P : ℝ → ℝ → ℝ
  Phi : ℝ → ℝ → ℝ
  theta : ℝ → ℝ → ℝ
  W : ℝ → ℝ → ℝ
  rhob : ℝ → ℝ → ℝ

def jet5 (f : Fld5) (t x : ℝ) : Pt5
  | .rho => f.rho t x
  | .P => f.P t x
  | .Phi => f.Phi t x
  | .Phix => dx f.Phi t x
  | .th => f.theta t x
  | .tht => dt f.theta t x
  | .thx => dx f.theta t x
  | .thxt => dx (dt f.theta) t x
  | .thxx => dx (dx f.theta) t x
  | .W => f.W t x
  | .rhob => f.rhob t x

def Pf5 (L : Pt5 → ℝ) (k : J5) (f : Fld5) : ℝ → ℝ → ℝ := fun t x => pd5 L k (jet5 f t x)

/-- the standard second-order Euler-Lagrange expression in theta (A6's `ELgen1` pattern) -/
def ELth (L : Pt5 → ℝ) (f : Fld5) : ℝ → ℝ → ℝ := fun t x =>
  Pf5 L .th f t x - dt (Pf5 L .tht f) t x - dx (Pf5 L .thx f) t x
    + dt (dx (Pf5 L .thxt f)) t x + dx (dx (Pf5 L .thxx f)) t x

structure SmF5 (f : Fld5) : Prop where
  rho : Sm f.rho
  P : Sm f.P
  theta : Sm f.theta

/-- M5: theta's EL of JSS1's reduction is the continuity equation of rho + P_x with velocity theta_x:
    EL_theta = d_t(rho + P_x) + d_x(theta_x (rho + P_x)) -/
theorem theta_EL {f : Fld5} (h : SmF5 f) (K mu G t x : ℝ) :
    ELth (Lag5 K mu G) f t x
      = dt (fun t x => f.rho t x + dx f.P t x) t x
        + dx (fun t x => dx f.theta t x * (f.rho t x + dx f.P t x)) t x := by
  have sx := Sm_dx h.theta
  have sxx := Sm_dx sx
  have sPx := Sm_dx h.P
  have e1 : Pf5 (Lag5 K mu G) .th f = fun _ _ => 0 := by funext t x; exact pd5_th K mu G _
  have e2 : Pf5 (Lag5 K mu G) .tht f = fun t x => -(f.rho t x) := by funext t x; exact pd5_tht K mu G _
  have e3 : Pf5 (Lag5 K mu G) .thx f = fun t x => -(f.rho t x) * dx f.theta t x + f.P t x * dx (dx f.theta) t x := by
    funext t x; exact pd5_thx K mu G _
  have e4 : Pf5 (Lag5 K mu G) .thxt f = fun t x => f.P t x := by funext t x; exact pd5_thxt K mu G _
  have e5 : Pf5 (Lag5 K mu G) .thxx f = fun t x => f.P t x * dx f.theta t x := by funext t x; exact pd5_thxx K mu G _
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
  have r1 : dt (fun t x => f.rho t x + dx f.P t x) t x = dt f.rho t x + dt (dx f.P) t x :=
    ((hT h.rho t x).add (hT sPx t x)).deriv
  have r2 : dx (fun t x => dx f.theta t x * (f.rho t x + dx f.P t x)) t x
      = dx (dx f.theta) t x * (f.rho t x + dx f.P t x) + dx f.theta t x * (dx f.rho t x + dx (dx f.P) t x) :=
    ((hX sx t x).mul ((hX h.rho t x).add (hX sPx t x))).deriv
  simp only [ELth, e1, e2, e3, e4, e5, d5a]
  rw [d2, d3, d5b, r1, r2]
  ring

end

end M5

/-! ## M2: the conclusion, block by block (each a verbatim copy of the reused theorem's statement) -/

/-- (a) `FPC1.T8_full_chain`'s whole conclusion, for P's principles, the built sphere, P's Einstein background and
    P's lensing potential -/
def T8Holds (P : ClosedPremises) : Prop :=
    T6Holds P.toFirstPrinciples P.capSphere P.E.toBackground ∧
    (∀ t, (P.E.a' t / P.E.a t) ^ 2 = 8 * π * P.G / 3 * (P.E.n t + P.X * P.E.n t + P.E.ρL t)) ∧
    (∀ t, P.E.ρL' t = 0 ∧ P.E.ρL t = P.E.ρL 0) ∧
    (∀ r, 0 < r → (P.dΦ r + P.capSphere.g r) / 2 = nuB (P.capSphere.gN r / P.a0) * P.capSphere.gN r) ∧
    (∀ Mb Mtot : ℝ, 0 < Mb → P15CountedOnce P.X Mb Mtot →
      Mtot = (1 + P.X) * Mb ∧ Mb / Mtot = 1 / (1 + P.X) ∧ Mb / Mtot = 100 / 641) ∧
    (∀ J : P16Joint, J.H0 = P.H0 → ∀ (Mb : ℝ) (Mph : ℝ → ℝ),
      J.outer (P.X * Mb) Mph J.R3 = Mph J.R3 ∧
      (ContinuousAt Mph J.R3 →
        ContinuousAt (fun r => if r ≤ J.R3 then Mph r else J.outer (P.X * Mb) Mph r) J.R3) ∧
      (Monotone Mph → Mph J.R3 ≤ P.X * Mb →
        Monotone (fun r => if r ≤ J.R3 then Mph r else J.outer (P.X * Mb) Mph r)) ∧
      Tendsto (J.outer (P.X * Mb) Mph) atTop (𝓝 (P.X * Mb)) ∧
      Tendsto (fun r => P.X * Mb * J.S r) atTop (𝓝 (P.X * Mb)) ∧
      (0 < J.vstar0 → ∀ z1 z2 : ℝ, 0 < J.Hz z1 → J.Hz z1 ≤ J.Hz z2 → J.vstar z2 ≤ J.vstar z1)) ∧
    (∀ t, a0tie (1 / 2) P.c P.G (P.E.ρL t) = a0tie (1 / 2) P.c P.G (P.E.ρL 0)) ∧
    (P.footing = Footing.canonical → P.E.ρL 0 = P.ΩΛ * rhoCrit P.G P.H0 →
      ∀ t, P.a0 = a0tie (1 / 2) P.c P.G (P.E.ρL t)) ∧
    (∀ t, rhoCrit P.G (P.E.toBackground.H t) = P.E.n t + P.X * P.E.n t + P.E.ρL 0) ∧
    (∀ c1 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → KB ≠ 0 → alpha1FJ c1 c3 c4 = -4 * c14) ∧
    (∀ c1 c2 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → KB ≠ 0 → c2 ≠ 0 → 2 - c14 ≠ 0 →
      alpha2FJ c1 c2 c3 c4 = alpha2closed c14 c2) ∧
    (∀ c1 c3 c4 KB c14 : ℝ, P13ClockMap c1 c3 c4 KB c14 → 1 / (1 - (c1 + c3)) = 1)

/-- (b) the screen at P's L* and slope m: A2's linear kernel form (`kernel_lorentzian`), the range vs step radius
    (`lam_eq_Lstar_iff`), and `FPC1A2.chain_screen_yukawa` for every point mass M, field gN and depth N -/
def ScreenHolds (P : ClosedPremises) : Prop :=
  (∀ k : ℝ, P.m / (1 - P.m + (P.Lstar ^ 2 * P.m / 2) * k ^ 2)
      = FPC1A2.chi0Of P.m / (1 + FPC1A2.lamOf P.Lstar P.m ^ 2 * k ^ 2)) ∧
  (FPC1A2.lamOf P.Lstar P.m = P.Lstar ↔ P.m = 2 / 3) ∧
  ∀ M gN N : ℝ, 0 < M → 0 ≤ N →
    let Y := FPC1A2.chainYukawa P.toFirstPrinciples P.m P.m_pos P.m_lt_one
    Y.toP14 = P.screen ∧ Y.Lstar = P.Lstar ∧
    (∀ r, 0 < r → 0 < FPC1A2.gx (P.G * M * Y.chi0) Y.lam r ∧
      FPC1A2.gx (P.G * M * Y.chi0) Y.lam r ≤ P.G * M / P.Lstar ^ 2) ∧
    (∀ r, r < P.Lstar → P.screen.field P.a0 r gN - gN = 0) ∧
    (∀ r, 0 < r → N * Y.lam ≤ r →
      FPC1A2.gx (P.G * M * Y.chi0) Y.lam r ≤ P.G * M * Y.chi0 / r ^ 2 ∧
      P.G * M * Y.chi0 / r ^ 2 - FPC1A2.gx (P.G * M * Y.chi0) Y.lam r ≤
        (1 + N) * Real.exp (-N) * (P.G * M * Y.chi0 / r ^ 2)) ∧
    (∀ r, P.Lstar ≤ r → P.screen.field P.a0 r gN = DRV1.nuB (gN / P.a0) * gN)

/-- (c) `FPC1A5.L5_link` for P's action data, plus the agreement of the action's law with the cap sphere's law
    (T6 item (2)) at the same a0, and the identity of the two spheres' fields -/
def ActionLawHolds (P : ClosedPremises) : Prop :=
  ((∀ r, 0 < r → AQUALsph P.A.a0 P.A.K P.S.ρ P.S.φ r) ∧
    ∀ r, 0 < r → P.S.gN r = muB (deriv P.S.φ r / P.A.a0) * deriv P.S.φ r ∧
      P.S.gN r = deriv P.S.φ r ^ 2 / (P.A.a0 + deriv P.S.φ r) ∧
      (0 < deriv P.S.φ r - P.S.gN r ∧ 1 / (deriv P.S.φ r - P.S.gN r) = 1 / deriv P.S.φ r + 1 / P.A.a0)) ∧
  (∀ r, 0 < r →
    P.S.gN r = deriv P.S.φ r ^ 2 / (P.a0 + deriv P.S.φ r) ∧
    P.capSphere.g r ^ 2 / (P.a0 + P.capSphere.g r) = P.capSphere.gN r ∧
    P.capSphere.g r = deriv P.S.φ r ∧ P.capSphere.gN r = P.S.gN r) ∧
  (∀ s : ℝ, 0 ≤ s → P.Fq s = 2 * Fj s)

/-- (d) the clock sector (A6), with K and mu_K the action's: covariant conservation, Poisson source +N, the covariant
    composite's dust equation and velocity, and the Jeans sign (growth iff s_q = +1) -/
def ClockHolds (P : ClosedPremises) : Prop :=
  (∀ t x, FPC1A6.dt (FPC1A6.Nch (-1) 1 P.A.K P.A.μK P.clock) t x
      + FPC1A6.dx (fun t x => -(FPC1A6.dx P.clock.xi t x) * FPC1A6.Nch (-1) 1 P.A.K P.A.μK P.clock t x) t x
      + FPC1A6.ELgen1 (FPC1A6.LagG (-1) 1 P.A.K P.A.μK) P.clock t x = 0) ∧
  (∀ t x, FPC1A6.ELPhigen (FPC1A6.LagG (-1) 1 P.A.K P.A.μK) P.clock t x
      = FPC1A6.dx (FPC1A6.dx P.clock.Phi) t x / P.A.K - P.clock.rho t x - FPC1A6.Nch (-1) 1 P.A.K P.A.μK P.clock t x) ∧
  (∀ t x, FPC1A6.dt (FPC1A6.vel (-1) 1 P.clock.xi) t x
      + FPC1A6.vel (-1) 1 P.clock.xi t x * FPC1A6.dx (FPC1A6.vel (-1) 1 P.clock.xi) t x
      = FPC1A6.dx (FPC1A6.psiG (-1) 1 P.clock.Phi P.clock.xi) t x - FPC1A6.dx P.clock.Phi t x) ∧
  (∀ t x, FPC1A6.vel (-1) 1 P.clock.xi t x = -FPC1A6.dx P.clock.xi t x) ∧
  (∀ W2 k μ N0 sq σ : ℝ, W2 * (k ^ 2 + μ ^ 2) = -(sq * σ * P.A.K * N0 * μ ^ 2) → μ ≠ 0 → 0 < σ * N0 →
      (sq = 1 ∨ sq = -1) → (W2 < 0 ↔ sq = 1)) ∧
  (∀ W2 k μ N0 σ : ℝ, W2 * (k ^ 2 + μ ^ 2) = -(1 * σ * P.A.K * N0 * μ ^ 2) → μ ≠ 0 → 0 < σ * N0 → W2 < 0)

/-- (e) kappa = 1/2 FROM THE VACUUM POSTULATE (which is equivalent to it), on P's footing -/
def KappaHolds (P : ClosedPremises) : Prop :=
  P.a0 = 1 / 2 * P.c * Real.sqrt (P.G * rhoFoot P.G P.H0 P.ΩΛ P.footing) ∧
  P.a0 = (P.toFirstPrinciples.toFormB).a0 P.footing ∧
  (∀ κ : ℝ, VacuumSourced (κ * P.c * Real.sqrt (P.G * rhoFoot P.G P.H0 P.ΩΛ P.footing)) P.G
      (rhoFoot P.G P.H0 P.ΩΛ P.footing) P.c ↔ κ = 1 / 2)

/-- (f) P-independent statements of the lane carried as conjuncts so that CHAIN.md's links 9 (consistency) and 10
    (independence) and A1-T5 / A5-L4 sit inside the one master: the premises are jointly satisfiable on each footing
    (M3); kappa, X and L* are free without the vacuum postulate / `X_measured` (T7a, T7b, A2 `Lstar_free`); rule 6's
    joint does not contain the cold-term condition and inside (A) it is mu_K = 0 (A5); the cold term's certified sizes
    (A5 L4); the weak-field null slowness (A1-T5). -/
def ScopeHolds : Prop :=
  (∀ f : Footing, ∃ P : ClosedPremises, P.footing = f) ∧
  (∀ (κ' : ℝ), 0 < κ' → ∀ f : Footing,
    ∃ C : Core, C.footing = f ∧ C.X = 541 / 100 ∧
      C.a0 = κ' * C.c * Real.sqrt (C.G * rhoFoot C.G C.H0 C.ΩΛ C.footing) ∧
      Nonempty (CapSphere C.G C.a0 C.μq) ∧ Nonempty (Background C.G C.H0 C.X) ∧
      (VacuumSourced C.a0 C.G (rhoFoot C.G C.H0 C.ΩΛ C.footing) C.c ↔ κ' = 1 / 2)) ∧
  (∀ (X' L' : ℝ), 0 ≤ X' → 0 < L' → ∀ f : Footing,
    ∃ C : Core, C.footing = f ∧ C.X = X' ∧ C.Lstar = L' ∧
      VacuumSourced C.a0 C.G (rhoFoot C.G C.H0 C.ΩΛ C.footing) C.c ∧
      Nonempty (CapSphere C.G C.a0 C.μq) ∧ Nonempty (Background C.G C.H0 C.X)) ∧
  (∀ L' : ℝ, 0 < L' → ∃ Y : FPC1A2.YukawaScreen, Y.Lstar = L') ∧
  (∀ _J : P16Joint, ∃ (A : ActionStatic) (S : SphData A), 0 < A.μK ∧ ¬ ColdTermAbsent A S.φ (Ioi 0) ∧
      ∀ r, 0 < r → S.gN r ≠ deriv S.φ r ^ 2 / (A.a0 + deriv S.φ r)) ∧
  (∀ (A : ActionStatic) (S : SphData A), ColdTermAbsent A S.φ (Ioi 0) ↔ A.μK = 0) ∧
  (4e12 * opLaw < coldLB muP9 ∧ 3e8 * opLaw < coldLB muBBN ∧ coldLB muKiDS < 2e-8 * opLaw) ∧
  (∀ Φ Ψ : ℝ, |Φ| ≤ 1 / 4 → |Ψ| ≤ 1 / 4 →
    |Real.sqrt ((1 - 2 * Ψ) / (1 + 2 * Φ)) - (1 - (Φ + Ψ))| ≤ 20 * (Φ ^ 2 + Ψ ^ 2)) ∧
  (∀ (f : Fld5), SmF5 f → ∀ K mu G t x : ℝ,
    ELth (Lag5 K mu G) f t x
      = FPC1A6.dt (fun t x => f.rho t x + FPC1A6.dx f.P t x) t x
        + FPC1A6.dx (fun t x => FPC1A6.dx f.theta t x * (f.rho t x + FPC1A6.dx f.P t x)) t x)

theorem scope_holds : ScopeHolds :=
  ⟨closed_consistent, ND_kappa_free, ND_X_Lstar_free, ND_Lstar_yukawa_free, ND_P16_not_enough,
    ND_cold_iff_muK_zero, ⟨L4_P9_ratio, L4_BBN_ratio, L4_KiDS_ratio⟩, fun _ _ h1 h2 => null_slowness h1 h2,
    fun _ h K mu G t x => theta_EL h K mu G t x⟩

/-! ## M2: the master theorem -/

/-- **M2, THE CLOSED CHAIN.** From the one premise structure, every block holds. Proved by the lane's theorems
    (`T8_full_chain`, `chain_screen_yukawa`, `L5_link`, `T6_chain`, `xi_conservation_covariant`,
    `phi_source_general`, `dust_euler_sq_plus`, `vel_covariant`, `jeans_iff_sq_plus`, `T4_kappa_half`, `a0_eq`,
    `T4_iff`); nothing re-proved. -/
theorem closed_chain (P : ClosedPremises) :
    T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds := by
  have hK : 0 < P.A.K := P.A.K_pos
  have hρ := rhoFoot_pos P.hG P.hH0 P.hΩΛ P.footing
  refine ⟨T8_full_chain P.toFirstPrinciples P.capSphere P.E P.dΦ P.noSlip, ?_, ?_, ?_, ?_, scope_holds⟩
  · refine ⟨fun k => FPC1A2.kernel_lorentzian P.Lstar P.m k P.m_pos P.m_lt_one,
      FPC1A2.lam_eq_Lstar_iff P.Lstar P.m P.Lstar_pos P.m_pos P.m_lt_one, ?_⟩
    intro M gN N hM hN
    exact FPC1A2.chain_screen_yukawa P.toFirstPrinciples P.m M gN N P.m_pos P.m_lt_one hM hN
  · have hL := L5_link P.A P.S P.cold
    have h6 := (T6_chain P.toFirstPrinciples P.capSphere P.E.toBackground).2.2.2.1
    refine ⟨hL, fun r hr => ⟨?_, h6 r hr, rfl, rfl⟩,
      (L5_converse P.a0_pos P.Fq_cont P.Fq_zero P.Fq_deriv).1 P.cap⟩
    have := (hL.2 r hr).2.1
    rw [P.a0_tie] at this
    exact this
  · refine ⟨fun t x => FPC1A6.xi_conservation_covariant P.clock_smooth P.A.K P.A.μK t x,
      fun t x => FPC1A6.phi_source_general P.clock_smooth (-1) 1 P.A.K P.A.μK t x,
      fun t x => FPC1A6.dust_euler_sq_plus P.clock_smooth.Phi P.clock_smooth.xi t x,
      fun t x => FPC1A6.vel_covariant P.clock.xi t x,
      fun W2 k μ N0 sq σ h hμ hσ hsq => FPC1A6.jeans_iff_sq_plus W2 k μ P.A.K N0 sq σ h hK hμ hσ hsq,
      fun W2 k μ N0 σ h hμ hσ =>
        (FPC1A6.jeans_iff_sq_plus W2 k μ P.A.K N0 1 σ h hK hμ hσ (Or.inl rfl)).2 rfl⟩
  · exact ⟨T4_kappa_half P.hc P.hG hρ P.vac, P.toFirstPrinciples.a0_eq,
      fun κ => T4_iff P.hc P.hG hρ⟩

/-- M3 with the master: on each footing there are premises and the whole conclusion holds for them -/
theorem closed_chain_nonvacuous (f : Footing) :
    ∃ P : ClosedPremises, P.footing = f ∧
      (T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) :=
  let ⟨P, hP⟩ := closed_consistent f; ⟨P, hP, closed_chain P⟩


end FPC1Closed

#print FPC1Closed.ClosedPremises
#print FPC1.FirstPrinciples
#print FPC1.Core
#print FPC1.EinsteinFRW
#print FPC1A5.ActionStatic
#print FPC1A5.SphData
#print FPC1A6.Fld
#print FPC1A6.SmF

#print axioms FPC1Closed.ClosedPremises.cap_EL
#print axioms FPC1Closed.ClosedPremises.capSphere
#print axioms FPC1Closed.ClosedPremises.capSphere_g
#print axioms FPC1Closed.ClosedPremises.capSphere_gN
#print axioms FPC1Closed.hasDerivAt_Lag5
#print axioms FPC1Closed.hasDerivAt_update5
#print axioms FPC1Closed.pd5_eq
#print axioms FPC1Closed.pd5_th
#print axioms FPC1Closed.pd5_tht
#print axioms FPC1Closed.pd5_thx
#print axioms FPC1Closed.pd5_thxt
#print axioms FPC1Closed.pd5_thxx
#print axioms FPC1Closed.theta_EL
#print axioms FPC1Closed.scope_holds
#print axioms FPC1Closed.closed_chain
#print axioms FPC1Closed.muB_pos
#print axioms FPC1Closed.cf_flux
#print axioms FPC1Closed.cfData
#print axioms FPC1Closed.closed_consistent
#print axioms FPC1Closed.closed_nonempty
#print axioms FPC1Closed.closed_chain_nonvacuous
#print axioms FPC1Closed.ND_kappa_free
#print axioms FPC1Closed.ND_X_Lstar_free
#print axioms FPC1Closed.ND_Lstar_yukawa_free
#print axioms FPC1Closed.ND_P16_not_enough
#print axioms FPC1Closed.ND_cold_iff_muK_zero
#print axioms FPC1Closed.ND_premises_muK_zero
