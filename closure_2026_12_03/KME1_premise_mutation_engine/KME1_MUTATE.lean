import Mathlib
/-!
KME1 MUTATED TWIN (must NOT compile): (i) M2 with the angular count 4 pi in place of 1; (ii) the independence theorem
with premise A added to the library, claimed for every kappa. Both must fail.

KME1 (criteria frozen 3a9276f18d): Lean for the mutation engine on premise A.

(a) Every mutant "X G rho L^2 = c^2 and a = f c^2 / L" gives kappa = f sqrt X; the five consistent exact-1/2 mutants the
    engine found (cone, one unit of count, field or apex potential or apex escape, D = 1, 2, 3) are each EQUIVALENT to
    premise A (`VacuumSourcedPerSteradian`): relabellings (TRIVIAL-A).
(b) INDEPENDENCE: a library of standard relations is satisfiable for EVERY kappa > 0 with the same values of every
    library quantity, so no relation in it, alone or together, fixes kappa.

KFP1's definitions are restated word for word (KFP1's file is not a module of the Lean project).
Premises are hypotheses, never `axiom`s. No `sorry`. kappa = 1/2 stays FITTED; nothing here is derived.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
open Real

namespace KME1

/-! ## KFP1's definitions, restated word for word -/
noncomputable def a0 (κ c G ρ : ℝ) : ℝ := κ * c * √(G * ρ)
def FactorReading (a c L : ℝ) : Prop := c ^ 2 = 2 * a * L
def SolidAngleLength (Ω0 G ρ c L : ℝ) : Prop := 0 < L ∧ Ω0 * (G * ρ * L) = c ^ 2 / L
def PerSteradianLength (G ρ c L : ℝ) : Prop := SolidAngleLength 1 G ρ c L
/-- THE OPEN PREMISE (premise A), as in KFP1. -/
def VacuumSourcedPerSteradian (a G ρ c : ℝ) : Prop := ∃ L, PerSteradianLength G ρ c L ∧ FactorReading a c L

/-! ## (a) the general mutant and its kappa -/

/-- A mutant: a length L > 0 with X G rho L^2 = c^2 (X = m s Q) and the reading a = f c^2 / L. -/
def Mutant (X f a G ρ c : ℝ) : Prop := ∃ L, 0 < L ∧ X * (G * ρ) * L ^ 2 = c ^ 2 ∧ a = f * c ^ 2 / L

/-- M1: every mutant gives kappa = f sqrt X. -/
theorem M1_kappa_of_mutant (X f κ c G ρ : ℝ) (hX : 0 < X) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (h : Mutant X f (a0 κ c G ρ) G ρ c) : κ = f * √X := by
  obtain ⟨L, hL, hEq, ha⟩ := h
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  have hr : 0 < √X := Real.sqrt_pos.2 hX
  have h1 : (√X * √(G * ρ) * L) ^ 2 = c ^ 2 := by
    rw [mul_pow, mul_pow, Real.sq_sqrt hX.le, Real.sq_sqrt (by positivity)]; linarith [hEq]
  have e : √X * √(G * ρ) * L = c := (pow_left_inj₀ (by positivity) hc.le two_ne_zero).1 h1
  unfold a0 at ha
  have h2 : κ * c * √(G * ρ) * L = f * c ^ 2 := by rw [ha]; field_simp
  have key : (κ - f * √X) * (c * √(G * ρ) * L) = 0 := by
    calc (κ - f * √X) * (c * √(G * ρ) * L) = κ * c * √(G * ρ) * L - f * c * (√X * √(G * ρ) * L) := by ring
      _ = f * c ^ 2 - f * c * c := by rw [h2, e]
      _ = 0 := by ring
  rcases mul_eq_zero.1 key with h3 | h3
  · linarith
  · exfalso; have : 0 < c * √(G * ρ) * L := by positivity
    linarith

/-- M2: with X = 1, f = 1/2 the mutant is premise A (TRIVIAL-A), for every a. -/
theorem M2_trivialA_iff (a G ρ c : ℝ) :
    Mutant (4 * π) (1 / 2) a G ρ c ↔ VacuumSourcedPerSteradian a G ρ c := by
  constructor
  · rintro ⟨L, hL, hEq, ha⟩
    refine ⟨L, ⟨hL, ?_⟩, ?_⟩
    · field_simp; nlinarith [hEq]
    · unfold FactorReading; rw [ha]; field_simp
  · rintro ⟨L, ⟨hL, hS⟩, hF⟩
    refine ⟨L, hL, ?_, ?_⟩
    · field_simp at hS; nlinarith [hS]
    · unfold FactorReading at hF; field_simp; linarith [hF]

/-- M3: any mutant with exactly kappa = 1/2 from (X, f) with f sqrt X = 1/2 implies kappa = 1/2 (TRIVIAL-K form). -/
theorem M3_trivialK (X f κ c G ρ : ℝ) (hX : 0 < X) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (hfx : f * √X = 1 / 2) (h : Mutant X f (a0 κ c G ρ) G ρ c) : κ = 1 / 2 :=
  (M1_kappa_of_mutant X f κ c G ρ hX hc hG hρ h).trans hfx

/-! ### The five consistent exact-1/2 mutants, each shown to be premise A -/

/-- The cone integrand per unit of angular count in D space dimensions: G rho r^(D-1) / r^(D-1) = G rho (r ≠ 0).
So the field per unit count of a cone of length L is G rho L in every D (KFP1 C1 at D = 3). -/
theorem cone_integrand_D (D : ℕ) (G ρ r : ℝ) (hr : r ≠ 0) : G * ρ * r ^ (D - 1) / r ^ (D - 1) = G * ρ := by
  have : r ^ (D - 1) ≠ 0 := pow_ne_zero _ hr
  field_simp

/-- Mutants S1.C1.O1.H1.L1.F1.D1 / D2 / D3: field per unit count (one direction, one radian, one steradian) of a cone
of length L equals c^2 / L, and a0 is the rest-to-c acceleration over L. The predicate does not depend on D. -/
def ConeFieldMutant (_D : ℕ) (a G ρ c : ℝ) : Prop :=
  ∃ L, (0 < L ∧ (1 : ℝ) * (G * ρ * L) = c ^ 2 / L) ∧ FactorReading a c L

theorem H_L1_iff (D : ℕ) (a G ρ c : ℝ) : ConeFieldMutant D a G ρ c ↔ VacuumSourcedPerSteradian a G ρ c := Iff.rfl

/-- The apex potential of a cone of length L counted over one unit: the integral of G rho r^2 / r over [0, L]. -/
theorem apex_potential (G ρ L : ℝ) : ∫ r in (0 : ℝ)..L, G * ρ * r ^ 2 / r = G * ρ * L ^ 2 / 2 := by
  have h : ∀ r : ℝ, G * ρ * r ^ 2 / r = G * ρ * r := by
    intro r
    rcases eq_or_ne r 0 with h0 | h0
    · simp [h0]
    · field_simp
  simp_rw [h]
  rw [intervalIntegral.integral_const_mul, integral_id]; ring

/-- Mutant S1.C1.O1.H1.L2b.F1.D3: apex potential (one steradian) equals c^2 / 2. -/
def ApexPotentialMutant (a G ρ c : ℝ) : Prop :=
  ∃ L, 0 < L ∧ (1 : ℝ) * (∫ r in (0 : ℝ)..L, G * ρ * r ^ 2 / r) = c ^ 2 / 2 ∧ FactorReading a c L

/-- Mutant S1.C1.O1.H1.L3.F1.D3: escape speed from the apex equals c, v^2 = 2 Phi. -/
def ApexEscapeMutant (a G ρ c : ℝ) : Prop :=
  ∃ L, 0 < L ∧ 2 * ((1 : ℝ) * (∫ r in (0 : ℝ)..L, G * ρ * r ^ 2 / r)) = c ^ 2 ∧ FactorReading a c L

theorem H_L2b_iff (a G ρ c : ℝ) : ApexPotentialMutant a G ρ c ↔ VacuumSourcedPerSteradian a G ρ c := by
  constructor
  · rintro ⟨L, hL, hP, hF⟩
    rw [apex_potential] at hP
    refine ⟨L, ⟨hL, ?_⟩, hF⟩
    field_simp; nlinarith [hP]
  · rintro ⟨L, ⟨hL, hS⟩, hF⟩
    refine ⟨L, hL, ?_, hF⟩
    rw [apex_potential]; field_simp at hS; nlinarith [hS]

theorem H_L3_iff (a G ρ c : ℝ) : ApexEscapeMutant a G ρ c ↔ VacuumSourcedPerSteradian a G ρ c := by
  constructor
  · rintro ⟨L, hL, hP, hF⟩
    rw [apex_potential] at hP
    refine ⟨L, ⟨hL, ?_⟩, hF⟩
    field_simp; nlinarith [hP]
  · rintro ⟨L, ⟨hL, hS⟩, hF⟩
    refine ⟨L, hL, ?_, hF⟩
    rw [apex_potential]; field_simp at hS; nlinarith [hS]

/-- Each of the five gives kappa = 1/2, through premise A (KFP1 T1 restated via M1 / M2). -/
theorem H_all_give_half (κ c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (h : VacuumSourcedPerSteradian (a0 κ c G ρ) G ρ c) : κ = 1 / 2 := by
  have hm := (M2_trivialA_iff (a0 κ c G ρ) G ρ c).2 h
  have := M1_kappa_of_mutant 1 (1 / 2) κ c G ρ one_pos hc hG hρ hm
  rw [this, Real.sqrt_one]; ring

/-- Conversely (KFP1 T6 transparency): kappa = 1/2 gives each of them; they are kappa = 1/2 in other words. -/
theorem H_half_gives_premise (κ c G ρ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hk : κ = 1 / 2) :
    VacuumSourcedPerSteradian (a0 κ c G ρ) G ρ c := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  refine (M2_trivialA_iff _ G ρ c).1 ⟨c / √(G * ρ), by positivity, ?_, ?_⟩
  · field_simp; rw [Real.sq_sqrt (by positivity)]
  · unfold a0; rw [hk]; field_simp

/-! ## (b) INDEPENDENCE: the library of standard relations does not fix kappa -/

/-- The library (FROZEN section 7): Friedmann rate, Lambda, de Sitter radius and surface gravity, uniform-ball mass and
Poisson field at R, Schwarzschild radius of that mass, homogeneous free-fall time, the w = -1 acceleration equation at R,
Unruh temperature of a0, Gibbons-Hawking temperature, light-crossing time of R. a0 enters only through its definition
and the Unruh temperature it names. -/
structure Library (κ c G ρ ħ kB a0 H Λ R gdS M gball rs tff acc TU TGH tlc : ℝ) : Prop where
  law : a0 = κ * c * √(G * ρ)
  H_pos : 0 < H
  friedmann : H ^ 2 = 8 * π * G * ρ / 3
  lambda : Λ = 8 * π * G * ρ / c ^ 2
  ds_radius : R = c / H
  ds_gravity : gdS = c * H
  ball_mass : M = 4 * π / 3 * ρ * R ^ 3
  ball_field : gball = G * M / R ^ 2
  schwarzschild : rs = 2 * G * M / c ^ 2
  tff_pos : 0 < tff
  free_fall : tff ^ 2 = 3 * π / (32 * G * ρ)
  accel_eq : acc = 8 * π * G * ρ / 3 * R
  unruh : TU = ħ * a0 / (2 * π * c * kB)
  gibbons_hawking : TGH = ħ * H / (2 * π * kB)
  light_crossing : tlc = R / c

/-- The library's quantities other than a0 and TU, as functions of c, G, rho, hbar, k_B only. -/
noncomputable def Hq (G ρ : ℝ) : ℝ := √(8 * π * G * ρ / 3)

/-- I1 INDEPENDENCE: for EVERY kappa > 0 and every c, G, rho, hbar, k_B > 0 the whole library holds. -/
theorem I1_library_any_kappa (κ c G ρ ħ kB : ℝ) (_hκ : 0 < κ) (_hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    Library κ c G ρ ħ kB (κ * c * √(G * ρ)) (Hq G ρ) (8 * π * G * ρ / c ^ 2) (c / Hq G ρ) (c * Hq G ρ)
      (4 * π / 3 * ρ * (c / Hq G ρ) ^ 3) (G * (4 * π / 3 * ρ * (c / Hq G ρ) ^ 3) / (c / Hq G ρ) ^ 2)
      (2 * G * (4 * π / 3 * ρ * (c / Hq G ρ) ^ 3) / c ^ 2) (√(3 * π / (32 * G * ρ)))
      (8 * π * G * ρ / 3 * (c / Hq G ρ)) (ħ * (κ * c * √(G * ρ)) / (2 * π * c * kB))
      (ħ * Hq G ρ / (2 * π * kB)) ((c / Hq G ρ) / c) := by
  have hpi := pi_pos
  refine ⟨rfl, ?_, ?_, rfl, rfl, rfl, rfl, rfl, rfl, ?_, ?_, rfl, rfl, rfl, rfl⟩
  · unfold Hq; exact Real.sqrt_pos.2 (by positivity)
  · unfold Hq; exact Real.sq_sqrt (by positivity)
  · exact Real.sqrt_pos.2 (by positivity)
  · exact Real.sq_sqrt (by positivity)

/-- I2: two different kappas satisfy the same library with the SAME value of every library quantity except a0 and the
Unruh temperature it names: the library cannot tell them apart. -/
theorem I2_same_library_two_kappas (κ₁ κ₂ c G ρ ħ kB : ℝ) (h1 : 0 < κ₁) (h2 : 0 < κ₂) (hc : 0 < c) (hG : 0 < G)
    (hρ : 0 < ρ) :
    ∃ H Λ R gdS M gball rs tff acc TGH tlc : ℝ,
      Library κ₁ c G ρ ħ kB (κ₁ * c * √(G * ρ)) H Λ R gdS M gball rs tff acc
        (ħ * (κ₁ * c * √(G * ρ)) / (2 * π * c * kB)) TGH tlc ∧
      Library κ₂ c G ρ ħ kB (κ₂ * c * √(G * ρ)) H Λ R gdS M gball rs tff acc
        (ħ * (κ₂ * c * √(G * ρ)) / (2 * π * c * kB)) TGH tlc :=
  ⟨_, _, _, _, _, _, _, _, _, _, _, I1_library_any_kappa κ₁ c G ρ ħ kB h1 hc hG hρ,
    I1_library_any_kappa κ₂ c G ρ ħ kB h2 hc hG hρ⟩

/-- I3 COROLLARY: no value k0 is forced by the library: there is no k0 such that every kappa > 0 compatible with the
library (at c = G = rho = hbar = k_B = 1) equals k0. Any sub-collection of the relations is weaker, so it fixes kappa
even less: no relation, alone or together, fixes kappa. -/
theorem I3_library_fixes_no_kappa :
    ¬ ∃ k0 : ℝ, ∀ κ : ℝ, 0 < κ →
      (∃ a0 H Λ R gdS M gball rs tff acc TU TGH tlc : ℝ,
        Library κ 1 1 1 1 1 a0 H Λ R gdS M gball rs tff acc TU TGH tlc) → κ = k0 := by
  rintro ⟨k0, hk⟩
  have e1 := hk 1 one_pos ⟨_, _, _, _, _, _, _, _, _, _, _, _, _,
    I1_library_any_kappa 1 1 1 1 1 1 one_pos one_pos one_pos one_pos⟩
  have e2 := hk 2 two_pos ⟨_, _, _, _, _, _, _, _, _, _, _, _, _,
    I1_library_any_kappa 2 1 1 1 1 1 two_pos one_pos one_pos one_pos⟩
  linarith

/-- I4: adding premise A to the library DOES fix kappa (= 1/2): the library is not stronger than premise A, and
premise A is exactly the missing statement. -/
theorem I4_library_plus_premiseA (κ c G ρ ħ kB a0 H Λ R gdS M gball rs tff acc TU TGH tlc : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ)
    (hL : Library κ c G ρ ħ kB a0 H Λ R gdS M gball rs tff acc TU TGH tlc)
    (hA : VacuumSourcedPerSteradian a0 G ρ c) : κ = 1 / 2 := by
  have : a0 = KME1.a0 κ c G ρ := by rw [hL.law]; rfl
  rw [this] at hA
  exact H_all_give_half κ c G ρ hc hG hρ hA

/-- MUTATION (ii): premise A added to the library, claimed satisfiable for every kappa. Must fail. -/
theorem I1_MUT_library_plus_A_any_kappa (κ c G ρ ħ kB : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    VacuumSourcedPerSteradian (a0 κ c G ρ) G ρ c := by
  have hs : 0 < √(G * ρ) := Real.sqrt_pos.2 (by positivity)
  refine ⟨c / √(G * ρ), ⟨by positivity, ?_⟩, ?_⟩
  · field_simp; rw [Real.sq_sqrt (by positivity)]
  · unfold FactorReading a0; field_simp

end KME1

/-! ## Statements and axioms -/
#check @KME1.M1_kappa_of_mutant
#check @KME1.I1_library_any_kappa
#check @KME1.I3_library_fixes_no_kappa
#print axioms KME1.M1_kappa_of_mutant
#print axioms KME1.M2_trivialA_iff
#print axioms KME1.M3_trivialK
#print axioms KME1.cone_integrand_D
#print axioms KME1.H_L1_iff
#print axioms KME1.apex_potential
#print axioms KME1.H_L2b_iff
#print axioms KME1.H_L3_iff
#print axioms KME1.H_all_give_half
#print axioms KME1.H_half_gives_premise
#print axioms KME1.I1_library_any_kappa
#print axioms KME1.I2_same_library_two_kappas
#print axioms KME1.I3_library_fixes_no_kappa
#print axioms KME1.I4_library_plus_premiseA
