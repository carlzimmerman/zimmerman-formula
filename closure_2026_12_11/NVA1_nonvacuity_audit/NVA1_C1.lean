import ELV1.Radial
import ELV1.Bianchi
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp

/-!
# NVA1 part C, file 1 — witnesses for ELV1's one-dimensional calculus of variations (S2b spherical) and the
# FRW / Bianchi theorems (S9)

Lane NVA1 (closure_2026_12_11/NVA1_nonvacuity_audit/FROZEN_CRITERIA.md).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Each `w_…` theorem applies the record's theorem to explicit arguments that meet every hypothesis at once.
Each `nontrivial_…` theorem shows that a class the record quantifies over holds a non-zero element.
-/

open Set Filter Topology MeasureTheory intervalIntegral

namespace NVA1.C

open ELV1

/-! ## helpers -/

theorem hsq (p : ℝ) : HasDerivAt (fun p : ℝ => p ^ 2) (2 * p) p := by
  simpa using hasDerivAt_pow 2 p

theorem hlin2 (p : ℝ) : HasDerivAt (fun p : ℝ => 2 * p) 2 p := by
  simpa using (hasDerivAt_id' p).const_mul (2 : ℝ)

/-- eta(r) = r (1 - r), eta'(r) = 1 - 2 r -/
theorem heta (r : ℝ) : HasDerivAt (fun r : ℝ => r * (1 - r)) (1 - 2 * r) r :=
  ((hasDerivAt_id' r).mul ((hasDerivAt_id' r).const_sub 1)).congr_deriv (by ring)

/-! ## the 1-D test class `ELV1.IsTest` (C^1 on R, zero at both ends): a non-zero element -/

theorem nontrivial_IsTest :
    ELV1.IsTest 0 1 (fun r => r * (1 - r)) (fun r => 1 - 2 * r) ∧ (fun r : ℝ => r * (1 - r)) (1 / 2) ≠ 0 :=
  ⟨⟨heta, by fun_prop, by norm_num, by norm_num⟩, by norm_num⟩

/-! ## ELV1.first_variation, first_variation_EL, stationary_iff_EL, fundamental_lemma -/

/-- S[psi] = int_0^1 (psi'^2 + r psi), phi = r^2, eta = r (1 - r) -/
theorem w_first_variation : True := by
  have h := ELV1.first_variation (k := fun _ => 1) (j := fun r => r) (L := fun p => p ^ 2) (L' := fun p => 2 * p)
    (φ := fun r => r ^ 2) (φ1 := fun r => 2 * r) (η := fun r => r * (1 - r)) (η1 := fun r => 1 - 2 * r)
    (a := 0) (b := 1) hsq (by fun_prop) continuousOn_const continuousOn_id (fun r _ => hsq r)
    (by fun_prop) heta (by fun_prop)
  trivial

theorem w_first_variation_EL : True := by
  have h := ELV1.first_variation_EL (k := fun _ => 1) (j := fun r => r) (L := fun p => p ^ 2)
    (L' := fun p => 2 * p) (J' := fun _ => 4)
    (φ := fun r => r ^ 2) (φ1 := fun r => 2 * r) (η := fun r => r * (1 - r)) (η1 := fun r => 1 - 2 * r)
    (a := 0) (b := 1) hsq (by fun_prop) continuousOn_const continuousOn_id (fun r _ => hsq r)
    (by fun_prop)
    (fun r _ => by
      have := ((hasDerivAt_id' r).const_mul (2 : ℝ)).const_mul (2 : ℝ)
      simpa [mul_comm, mul_left_comm, mul_assoc] using
        (this.const_mul (1 : ℝ)).congr_deriv (by ring))
    continuousOn_const heta (by fun_prop) (by norm_num) (by norm_num)
  trivial

theorem w_stationary_iff_EL : True := by
  have h := ELV1.stationary_iff_EL (k := fun _ => 1) (j := fun r => r) (L := fun p => p ^ 2)
    (L' := fun p => 2 * p) (J' := fun _ => 4) (φ := fun r => r ^ 2) (φ1 := fun r => 2 * r)
    (a := 0) (b := 1) (by norm_num) hsq (by fun_prop) continuousOn_const continuousOn_id
    (fun r _ => hsq r) (by fun_prop)
    (fun r _ => by
      have := ((hasDerivAt_id' r).const_mul (2 : ℝ)).const_mul (2 : ℝ)
      simpa [mul_comm, mul_left_comm, mul_assoc] using
        (this.const_mul (1 : ℝ)).congr_deriv (by ring))
    continuousOn_const
  trivial

/-- the fundamental lemma's hypothesis forces E = 0 on [a, b] by design (that is its conclusion); the witness is
    E = 0; the class it quantifies over (`IsTest`) is non-trivial (`nontrivial_IsTest`) and separates points (the
    record's `ELV1.bump_test_pos`) -/
theorem w_fundamental_lemma : ∀ r ∈ Icc (0 : ℝ) 1, (fun _ : ℝ => (0 : ℝ)) r = 0 :=
  ELV1.fundamental_lemma (a := 0) (b := 1) (by norm_num) continuousOn_const
    (fun η η1 _ => by simp)

/-- the record's bump lemma, instantiated: a test function with positive integral against E = 1 near 1/2 -/
theorem w_bump_separates : ∃ η η1 : ℝ → ℝ, ELV1.IsTest 0 1 η η1 ∧ 0 < ∫ r in (0 : ℝ)..1, η r * (fun _ => (1 : ℝ)) r :=
  ELV1.bump_test_pos continuousOn_const (r0 := 1 / 2) ⟨by norm_num, by norm_num⟩ one_pos

/-! ## ELV1.Lrad_hasDeriv (parameters only) -/

theorem w_Lrad_hasDeriv : HasDerivAt (Lrad 1 1) (Lrad' 1 1 2) 2 := Lrad_hasDeriv one_pos one_pos 2

/-! ## ELV1.radial_stationary_iff: phi = r^2 on [1, 2] (phi' = 2r > 0), rho = 1 -/

theorem w_radial_stationary_iff : True := by
  have h := ELV1.radial_stationary_iff (G := 1) (a0 := 1) (a := 1) (b := 2) one_pos one_pos (by norm_num)
    (φ := fun r => r ^ 2) (φ1 := fun r => 2 * r) (φ2 := fun _ => 2) (ρ := fun _ => 1)
    (fun r _ => hsq r) (fun r _ => hlin2 r) continuousOn_const
    (fun r hr => by have := hr.1; positivity) continuousOn_const
  trivial

/-! ## a field that is stationary on every [a, b] inside (0, inf): g = 1, rho = 2/(4 pi G (a0 + 1) r) -/

/-- generalises the record's `unit_field_stationary` from [1, 2] to every [a, b] with 0 < a < b -/
theorem unit_field_stationary_all {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) :
    ∀ a b : ℝ, 0 < a → a < b → Stationary (fun r => r ^ 2)
      (fun r => r ^ 2 * (2 / (4 * Real.pi * G * (a0 + 1) * r))) (Lrad G a0) a b (fun r => r) := by
  intro a b ha0 hab
  have hpi := Real.pi_pos
  have hρc : ContinuousOn (fun r : ℝ => 2 / (4 * Real.pi * G * (a0 + 1) * r)) (Icc a b) := by
    refine continuousOn_const.div (by fun_prop) (fun r hr => ?_)
    have : 0 < r := by linarith [hr.1]
    positivity
  rw [radial_stationary_iff (φ1 := fun _ => 1) (φ2 := fun _ => 0) hG ha hab
    (fun r _ => hasDerivAt_id' r) (fun r _ => hasDerivAt_const r 1) continuousOn_const
    (fun _ _ => one_pos) hρc]
  intro r hr
  have hr0 : 0 < r := by linarith [hr.1]
  have h := (hasDerivAt_pow 2 r).mul_const (DRV1.muB (1 / a0) * 1)
  refine h.congr_deriv ?_
  unfold DRV1.muB
  field_simp
  ring

/-- the rho of that field, at G = a0 = 1 -/
noncomputable def rhoU (r : ℝ) : ℝ := 2 / (4 * Real.pi * 1 * (1 + 1) * r)

theorem rhoU_cont : ContinuousOn rhoU (Ioi 0) := by
  have hpi := Real.pi_pos
  refine continuousOn_const.div (by fun_prop) (fun r hr => ?_)
  have : (0 : ℝ) < r := hr
  positivity

theorem statU : ∀ a b : ℝ, 0 < a → a < b → Stationary (fun r => r ^ 2) (fun r => r ^ 2 * rhoU r) (Lrad 1 1) a b
    (fun r => r) := unit_field_stationary_all one_pos one_pos

theorem w_EL_of_stationary : True := by
  have h := ELV1.EL_of_stationary (G := 1) (a0 := 1) one_pos one_pos (φ := fun r => r) (φ1 := fun _ => 1)
    (φ2 := fun _ => 0) (ρ := rhoU) (fun r _ => hasDerivAt_id' r) (fun r _ => hasDerivAt_const r 1)
    continuousOn_const (fun _ _ => one_pos) rhoU_cont statU
  trivial

theorem hM_U : ∀ r : ℝ, 0 < r → HasDerivAt (fun r : ℝ => r ^ 2 / 2) (4 * Real.pi * r ^ 2 * rhoU r) r := by
  intro r hr
  have hpi := Real.pi_pos
  have h := (hasDerivAt_pow 2 r).div_const 2
  refine h.congr_deriv ?_
  unfold rhoU
  field_simp
  ring

theorem hreg_U : Tendsto (fun r : ℝ => r ^ 2 * (DRV1.muB ((fun _ : ℝ => (1 : ℝ)) r / 1) * (fun _ : ℝ => (1 : ℝ)) r
    - (fun _ : ℝ => (1 / 2 : ℝ)) r)) (𝓝[>] 0) (𝓝 0) := by
  have e : (fun r : ℝ => r ^ 2 * (DRV1.muB ((fun _ : ℝ => (1 : ℝ)) r / 1) * (fun _ : ℝ => (1 : ℝ)) r
      - (fun _ : ℝ => (1 / 2 : ℝ)) r)) = fun _ => 0 := by
    funext r; simp [DRV1.muB]; norm_num
  rw [e]; exact tendsto_const_nhds

theorem w_law_of_stationary : ∀ r : ℝ, 0 < r → (fun _ : ℝ => (1 : ℝ)) r =
    DRV1.nuB ((fun _ : ℝ => (1 / 2 : ℝ)) r / 1) * (fun _ : ℝ => (1 / 2 : ℝ)) r :=
  ELV1.law_of_stationary (G := 1) (a0 := 1) one_pos one_pos (φ := fun r => r) (φ1 := fun _ => 1)
    (φ2 := fun _ => 0) (ρ := rhoU) (gN := fun _ => 1 / 2) (M := fun r => r ^ 2 / 2)
    (fun r _ => hasDerivAt_id' r) (fun r _ => hasDerivAt_const r 1)
    continuousOn_const (fun _ _ => one_pos) rhoU_cont statU
    (fun r hr => by field_simp) hM_U hreg_U (fun _ _ => by norm_num)

/-- a `DRV1.StaticSphere` built by the record's `staticSphereOfStationary` from a non-constant potential -/
noncomputable def w_staticSphereOfStationary : DRV1.StaticSphere 1 1 :=
  ELV1.staticSphereOfStationary (G := 1) (a0 := 1) one_pos one_pos (φ := fun r => r) (φ1 := fun _ => 1)
    (φ2 := fun _ => 0) (ρ := rhoU) (gN := fun _ => 1 / 2) (M := fun r => r ^ 2 / 2)
    (fun r _ => hasDerivAt_id' r) (fun r _ => hasDerivAt_const r 1)
    continuousOn_const (fun _ _ => one_pos) rhoU_cont statU
    (fun r hr => by field_simp) hM_U hreg_U (fun r hr => by positivity)
    (fun r hr => by have := Real.pi_pos; unfold rhoU; positivity)

theorem w_staticSphere_nontrivial : w_staticSphereOfStationary.M 2 = 2 := by
  simp [w_staticSphereOfStationary, ELV1.staticSphereOfStationary]; norm_num

/-! ## FRW: a = e^t (de Sitter), a = cosh t (non-constant density) -/

namespace FRWw

open ELV1.FRW

theorem hexp : ∀ t, HasDerivAt Real.exp (Real.exp t) t := Real.hasDerivAt_exp

theorem w_christoffel : Chr Real.exp (fun _ => 0) 0 1 1 = ChrT (Real.exp 0) (Real.exp 0) 0 1 1 :=
  christoffel (fun t => Real.exp_pos t) hexp _ 0 1 1

theorem w_ricci : Ric Real.exp (fun _ => 0) 0 0 = RicT (Real.exp 0) (Real.exp 0) (Real.exp 0) 0 0 :=
  ricci (fun t => Real.exp_pos t) hexp hexp _ 0 0

theorem w_einstein : Gup Real.exp (fun _ => 0) 0 0 = GT (Real.exp 0) (Real.exp 0) (Real.exp 0) 0 0 :=
  einstein (fun t => Real.exp_pos t) hexp hexp _ 0 0

theorem w_bianchi_frw : divF Real.exp (fun y => Gup Real.exp y) (fun _ => 0) 0 = 0 :=
  bianchi_frw (fun t => Real.exp_pos t) hexp hexp _ 0

/-- rho = e^{-3t} -/
theorem hrho3 (t : ℝ) : HasDerivAt (fun t => Real.exp (-3 * t)) (Real.exp (-3 * t) * (-3)) t := by
  simpa using ((hasDerivAt_id t).const_mul (-3 : ℝ)).exp

theorem w_conservation_iff : True := by
  have h := conservation_iff (a := Real.exp) (a' := Real.exp) (ρ := fun t => Real.exp (-3 * t))
    (ρ' := fun t => Real.exp (-3 * t) * (-3)) (p := fun _ => 0) (fun t => Real.exp_pos t) hexp hrho3
  trivial

/-- w = 0 dust on de Sitter: rho = e^{-3t} is conserved -/
theorem cons_dust : ∀ x ν, divT Real.exp (fun t => Real.exp (-3 * t)) (fun t => 0 * Real.exp (-3 * t)) x ν = 0 :=
  (conservation_iff (fun t => Real.exp_pos t) hexp hrho3).mpr (fun t => by
    have := (Real.exp_pos t).ne'
    field_simp; ring)

/-- p = -rho: the conserved component is constant BY DESIGN (that is the theorem's conclusion) -/
theorem cons_lambda : ∀ x ν, divT Real.exp (fun _ => (1 : ℝ)) (fun t => -(fun _ => (1 : ℝ)) t) x ν = 0 :=
  (conservation_iff (fun t => Real.exp_pos t) hexp (fun t => hasDerivAt_const t (1 : ℝ))).mpr
    (fun t => by simp)

theorem w_lambda_rho_const : ∀ t, (fun _ : ℝ => (1 : ℝ)) t = (fun _ : ℝ => (1 : ℝ)) 0 :=
  lambda_rho_const (fun t => Real.exp_pos t) hexp (fun t => hasDerivAt_const t (1 : ℝ)) cons_lambda

theorem w_lambda_a0_const : DRV1.a0tie 1 1 1 ((fun _ : ℝ => (1 : ℝ)) 5) = DRV1.a0tie 1 1 1 ((fun _ : ℝ => (1 : ℝ)) 0) :=
  lambda_a0_const (fun t => Real.exp_pos t) hexp (fun t => hasDerivAt_const t (1 : ℝ)) cons_lambda 1 1 1 5

theorem w_rho_varies : ∃ t, Real.exp (-3 * t) ≠ Real.exp (-3 * 0) :=
  rho_varies (a := Real.exp) (a' := Real.exp) (ρ := fun t => Real.exp (-3 * t))
    (fun t => Real.exp_pos t) hexp hrho3 (w := 0) (by norm_num) cons_dust (t0 := 0)
    (Real.exp_pos 0).ne' (Real.exp_pos _).ne'

theorem w_a0_varies : ∃ t, DRV1.a0tie 1 1 1 (Real.exp (-3 * t)) ≠ DRV1.a0tie 1 1 1 (Real.exp (-3 * 0)) :=
  a0_varies (a := Real.exp) (a' := Real.exp) (ρ := fun t => Real.exp (-3 * t))
    (fun t => Real.exp_pos t) hexp hrho3 (w := 0) (by norm_num) cons_dust (t0 := 0)
    (Real.exp_pos 0).ne' (fun t => Real.exp_pos _) one_pos one_pos one_pos

/-! ### Einstein's equation with a non-constant density: a = cosh t -/

noncomputable def rhoC (t : ℝ) : ℝ := 3 * (Real.sinh t * Real.sinh t) / (Real.cosh t * Real.cosh t)
noncomputable def pC (t : ℝ) : ℝ := -(2 * Real.cosh t / Real.cosh t + Real.sinh t ^ 2 / Real.cosh t ^ 2)

theorem hcosh : ∀ t, HasDerivAt Real.cosh (Real.sinh t) t := Real.hasDerivAt_cosh
theorem hsinh : ∀ t, HasDerivAt Real.sinh (Real.cosh t) t := Real.hasDerivAt_sinh

theorem einstein_cosh : ∀ y μ ν, Gup Real.cosh y μ ν = 1 * TT Real.cosh rhoC pC (y 0) μ ν := by
  intro y μ ν
  rw [einstein (fun t => Real.cosh_pos t) hcosh hsinh y μ ν]
  have hc := (Real.cosh_pos (y 0)).ne'
  fin_cases μ <;> fin_cases ν <;> simp [GT, TT, u, giT, rhoC, pC] <;> field_simp <;> ring

theorem w_conservation_of_einstein : ∀ x ν, divT Real.cosh rhoC pC x ν = 0 :=
  conservation_of_einstein (fun t => Real.cosh_pos t) hcosh hsinh one_ne_zero einstein_cosh

theorem rhoC_not_const : rhoC 1 ≠ rhoC 0 := by
  have h1 : 0 < Real.sinh 1 := Real.sinh_pos_iff.2 one_pos
  have h2 := Real.cosh_pos 1
  simp only [rhoC, Real.sinh_zero, mul_zero, zero_div]
  positivity

/-- rho' -/
noncomputable def rhoC' (t : ℝ) : ℝ :=
  (3 * (Real.cosh t * Real.sinh t + Real.sinh t * Real.cosh t) * (Real.cosh t * Real.cosh t) -
    3 * (Real.sinh t * Real.sinh t) * (Real.sinh t * Real.cosh t + Real.cosh t * Real.sinh t)) /
    (Real.cosh t * Real.cosh t) ^ 2

theorem hrhoC (t : ℝ) : HasDerivAt rhoC (rhoC' t) t :=
  (((hsinh t).mul (hsinh t)).const_mul 3).div ((hcosh t).mul (hcosh t))
    (mul_pos (Real.cosh_pos t) (Real.cosh_pos t)).ne'

/-- total = Lambda (rho_L = 1, p = -1) + the rest (rho_m = rhoC - 1, p_m = pC + 1) -/
theorem einstein_cosh_split : ∀ y μ ν, Gup Real.cosh y μ ν = 1 * TT Real.cosh
    (fun t => (fun _ : ℝ => (1 : ℝ)) t + (fun t => rhoC t - 1) t)
    (fun t => -(fun _ : ℝ => (1 : ℝ)) t + (fun t => pC t + 1) t) (y 0) μ ν := by
  intro y μ ν
  have e1 : (fun t => (fun _ : ℝ => (1 : ℝ)) t + (fun t => rhoC t - 1) t) = rhoC := by funext t; ring
  have e2 : (fun t => -(fun _ : ℝ => (1 : ℝ)) t + (fun t => pC t + 1) t) = pC := by funext t; ring
  rw [e1, e2]; exact einstein_cosh y μ ν

theorem cons_rest : ∀ x ν, divT Real.cosh (fun t => rhoC t - 1) (fun t => pC t + 1) x ν = 0 := by
  have htot := (conservation_iff (fun t => Real.cosh_pos t) hcosh hrhoC).mp w_conservation_of_einstein
  refine (conservation_iff (fun t => Real.cosh_pos t) hcosh (fun t => (hrhoC t).sub_const 1)).mpr (fun t => ?_)
  have := htot t
  linear_combination this

theorem w_lambda_const_of_einstein : ∀ t, (fun _ : ℝ => (1 : ℝ)) t = (fun _ : ℝ => (1 : ℝ)) 0 :=
  lambda_const_of_einstein (a := Real.cosh) (a' := Real.sinh) (a'' := Real.cosh) (ρL := fun _ => 1)
    (ρL' := fun _ => 0) (ρm := fun t => rhoC t - 1) (ρm' := rhoC') (pm := fun t => pC t + 1)
    (fun t => Real.cosh_pos t) hcosh hsinh (fun t => hasDerivAt_const t (1 : ℝ))
    (fun t => (hrhoC t).sub_const 1) one_ne_zero einstein_cosh_split cons_rest

theorem w_a0_const_of_einstein :
    DRV1.a0tie 1 1 1 ((fun _ : ℝ => (1 : ℝ)) 3) = DRV1.a0tie 1 1 1 ((fun _ : ℝ => (1 : ℝ)) 0) :=
  a0_const_of_einstein (a := Real.cosh) (a' := Real.sinh) (a'' := Real.cosh) (ρL := fun _ => 1)
    (ρL' := fun _ => 0) (ρm := fun t => rhoC t - 1) (ρm' := rhoC') (pm := fun t => pC t + 1)
    (fun t => Real.cosh_pos t) hcosh hsinh (fun t => hasDerivAt_const t (1 : ℝ))
    (fun t => (hrhoC t).sub_const 1) one_ne_zero einstein_cosh_split cons_rest 1 1 1 3

/-- the rest density of that witness is not constant (the witness is not a pure-Lambda universe) -/
theorem rest_not_const : (fun t => rhoC t - 1) 1 ≠ (fun t => rhoC t - 1) 0 := by
  intro h; exact rhoC_not_const (by simpa using h)

end FRWw

end NVA1.C
