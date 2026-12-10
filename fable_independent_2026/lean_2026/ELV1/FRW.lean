import DRV1.Scale
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-!
# ELV1.FRW — the covariant conservation law on flat FRW, from the metric (step S9)

Lane ELV1. Carl's decision (2026-12-10). Information only; kappa = 1/2 and 5.41 FITTED.

Coordinates x = (x^0, x^1, x^2, x^3), x^0 = t. The flat FRW metric ds^2 = -dt^2 + a(t)^2 (dx_1^2 + dx_2^2 + dx_3^2),
a > 0 differentiable. A partial derivative d_sigma f(x) is the one-variable derivative of f along the sigma coordinate
line through x (`pd`), so homogeneity (d_i of a function of t alone is 0) is a theorem, not a premise.

* `inverse_metric`: g^{mu sigma} g_{sigma nu} = delta^mu_nu.
* `christoffel` (E3a): the Levi-Civita symbols computed from the metric by
  Gamma^l_{mn} = 1/2 g^{ls} (d_m g_{sn} + d_n g_{sm} - d_s g_{mn}) are
  Gamma^0_{ij} = a a' delta_ij, Gamma^i_{0j} = Gamma^i_{j0} = (a'/a) delta^i_j, and zero otherwise.
* `div_time`, `div_space`, `conservation_iff` (E3b): for the perfect fluid T^{mu nu} = (rho + p) u^mu u^nu + p g^{mu nu}
  with u = (1, 0, 0, 0) (`u_unit`: g_{mu nu} u^mu u^nu = -1), the covariant divergence
  nabla_mu T^{mu nu} = d_mu T^{mu nu} + Gamma^mu_{mu l} T^{l nu} + Gamma^nu_{mu l} T^{mu l}
  has time component rho' + 3 (a'/a)(rho + p) and spatial components 0. So nabla_mu T^{mu nu} = 0 at every point
  iff rho' + 3 H (rho + p) = 0 at every time. The continuity equation is a conclusion here, never a premise.
* `lambda_rho_const`, `lambda_a0_const` (E3c): a separately conserved component with p = -rho has rho constant, and
  a0 = kappa c sqrt(G rho_Lambda) (DRV1's `a0tie`) is the same at every time (through DRV1's `rho_const_of_bianchi`,
  `a0_const`, whose premise P8 is now a theorem on FRW).
* `rho_varies`, `a0_varies` (E3d): p = w rho with w != -1, H != 0 and rho != 0 at one time: rho is not constant, and
  neither is a0.
* MUTATE M-b `half_w_not_const`: p = -rho/2 does not give constant rho (a = e^t, rho = e^{-3t/2} is conserved).

Not claimed here: the Bianchi identity on a general spacetime. The physics premise that the Lambda component is
conserved on its own (it exchanges no energy with other components) is a hypothesis of E3c.
-/

open Finset

namespace ELV1.FRW

open DRV1

/-- spacetime coordinates; x 0 is the time -/
abbrev Pt := Fin 4 → ℝ

/-- the partial derivative d_sigma f at x: the derivative along the sigma coordinate line -/
noncomputable def pd (σ : Fin 4) (f : Pt → ℝ) (x : Pt) : ℝ :=
  deriv (fun s => f (Function.update x σ s)) (x σ)

/-- homogeneity, proved: a function of the time alone has d_0 f = f' and d_i f = 0 -/
theorem pd_timeOnly (h : ℝ → ℝ) (σ : Fin 4) (x : Pt) :
    pd σ (fun y => h (y 0)) x = if σ = 0 then deriv h (x 0) else 0 := by
  unfold pd
  by_cases hσ : σ = 0
  · subst hσ; simp
  · simp only [hσ, ite_false]
    have : (fun s => h (Function.update x σ s 0)) = fun _ => h (x 0) := by
      funext s; rw [Function.update_of_ne (Ne.symm hσ)]
    simp only [this, deriv_const]

/-- the flat FRW metric g_{mu nu}(t) = diag(-1, a^2, a^2, a^2) -/
noncomputable def gT (a : ℝ → ℝ) (t : ℝ) (μ ν : Fin 4) : ℝ :=
  if μ = ν then (if μ = 0 then -1 else a t ^ 2) else 0

/-- its inverse g^{mu nu}(t) = diag(-1, a^-2, a^-2, a^-2) -/
noncomputable def giT (a : ℝ → ℝ) (t : ℝ) (μ ν : Fin 4) : ℝ :=
  if μ = ν then (if μ = 0 then -1 else 1 / a t ^ 2) else 0

theorem inverse_metric {a : ℝ → ℝ} {t : ℝ} (ha : a t ≠ 0) (μ ν : Fin 4) :
    ∑ σ, giT a t μ σ * gT a t σ ν = if μ = ν then 1 else 0 := by
  fin_cases μ <;> fin_cases ν <;> simp [giT, gT] <;> field_simp

/-- d/dt g_{mu nu} -/
theorem deriv_gT {a a' : ℝ → ℝ} (hda : ∀ t, HasDerivAt a (a' t) t) (t : ℝ) (μ ν : Fin 4) :
    deriv (fun s => gT a s μ ν) t = if μ = ν ∧ μ ≠ 0 then 2 * a t * a' t else 0 := by
  have hp : HasDerivAt (fun s => a s ^ 2) (2 * a t * a' t) t :=
    (((hda t).mul (hda t)).congr_deriv (by ring)).congr_of_eventuallyEq
      (Filter.Eventually.of_forall fun s => (by ring : a s ^ 2 = a s * a s))
  unfold gT
  by_cases h1 : μ = ν
  · subst h1
    by_cases h2 : μ = 0
    · subst h2; simp
    · simp [h2]; exact hp.deriv
  · simp [h1]

/-- d_sigma g_{mu nu}: only the time derivative of the spatial diagonal survives -/
theorem pd_g {a a' : ℝ → ℝ} (hda : ∀ t, HasDerivAt a (a' t) t) (σ μ ν : Fin 4) (x : Pt) :
    pd σ (fun y => gT a (y 0) μ ν) x =
      if σ = 0 ∧ μ = ν ∧ μ ≠ 0 then 2 * a (x 0) * a' (x 0) else 0 := by
  rw [pd_timeOnly (fun s => gT a s μ ν) σ x, deriv_gT hda]
  by_cases hσ : σ = 0 <;> simp [hσ]

/-- the Levi-Civita connection of the metric: Gamma^l_{mn} = 1/2 g^{ls} (d_m g_{sn} + d_n g_{sm} - d_s g_{mn}) -/
noncomputable def Chr (a : ℝ → ℝ) (x : Pt) (l m n : Fin 4) : ℝ :=
  (1 / 2) * ∑ s, giT a (x 0) l s *
    (pd m (fun y => gT a (y 0) s n) x + pd n (fun y => gT a (y 0) s m) x - pd s (fun y => gT a (y 0) m n) x)

/-- the table: Gamma^0_{ij} = A A' delta_ij, Gamma^i_{0j} = Gamma^i_{j0} = (A'/A) delta^i_j, zero otherwise -/
noncomputable def ChrT (A A' : ℝ) (l m n : Fin 4) : ℝ :=
  if l = 0 then (if m = n ∧ m ≠ 0 then A * A' else 0)
  else (if (m = 0 ∧ n = l) ∨ (n = 0 ∧ m = l) then A' / A else 0)

/-- E3a: THE CHRISTOFFEL SYMBOLS OF FLAT FRW, computed from the metric -/
theorem christoffel {a a' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (x : Pt) (l m n : Fin 4) : Chr a x l m n = ChrT (a (x 0)) (a' (x 0)) l m n := by
  have hx := (ha (x 0)).ne'
  unfold Chr
  simp only [pd_g hda]
  unfold giT ChrT
  fin_cases l <;> fin_cases m <;> fin_cases n <;> simp [Fin.sum_univ_four] <;>
    (try field_simp)

/-- the fluid's four-velocity, at rest in the comoving frame -/
def u (μ : Fin 4) : ℝ := if μ = 0 then 1 else 0

theorem u_unit (a : ℝ → ℝ) (t : ℝ) : ∑ μ, ∑ ν, gT a t μ ν * u μ * u ν = -1 := by
  simp [gT, u]

/-- the perfect fluid T^{mu nu}(t) = (rho + p) u^mu u^nu + p g^{mu nu} -/
noncomputable def TT (a ρ p : ℝ → ℝ) (t : ℝ) (μ ν : Fin 4) : ℝ :=
  (ρ t + p t) * u μ * u ν + p t * giT a t μ ν

/-- the covariant divergence nabla_mu T^{mu nu} of the fluid, from the connection `Chr` -/
noncomputable def divT (a ρ p : ℝ → ℝ) (x : Pt) (ν : Fin 4) : ℝ :=
  ∑ m, pd m (fun y => TT a ρ p (y 0) m ν) x
    + ∑ m, ∑ l, Chr a x m m l * TT a ρ p (x 0) l ν
    + ∑ m, ∑ l, Chr a x ν m l * TT a ρ p (x 0) m l

theorem TT00 (a ρ p : ℝ → ℝ) : (fun t => TT a ρ p t 0 0) = ρ := by
  funext t; simp [TT, u, giT]

theorem TT0sp (a ρ p : ℝ → ℝ) {ν : Fin 4} (hν : ν ≠ 0) : (fun t => TT a ρ p t 0 ν) = fun _ => 0 := by
  funext t; simp [TT, u, giT, hν, Ne.symm hν]

theorem pd_T_time {a ρ p ρ' : ℝ → ℝ} (hρ : ∀ t, HasDerivAt ρ (ρ' t) t) (m : Fin 4) (x : Pt) :
    pd m (fun y => TT a ρ p (y 0) m 0) x = if m = 0 then ρ' (x 0) else 0 := by
  rw [pd_timeOnly (fun t => TT a ρ p t m 0) m x]
  by_cases hm : m = 0
  · subst hm; simp only [ite_true, TT00, (hρ _).deriv]
  · simp only [hm, ite_false]

theorem pd_T_space (a ρ p : ℝ → ℝ) {ν : Fin 4} (hν : ν ≠ 0) (m : Fin 4) (x : Pt) :
    pd m (fun y => TT a ρ p (y 0) m ν) x = 0 := by
  rw [pd_timeOnly (fun t => TT a ρ p t m ν) m x]
  by_cases hm : m = 0
  · subst hm; simp only [ite_true, TT0sp a ρ p hν, deriv_const]
  · simp only [hm, ite_false]

/-- E3b (time component): nabla_mu T^{mu 0} = rho' + 3 (a'/a)(rho + p) -/
theorem div_time {a a' ρ ρ' p : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hρ : ∀ t, HasDerivAt ρ (ρ' t) t) (x : Pt) :
    divT a ρ p x 0 = ρ' (x 0) + 3 * (a' (x 0) / a (x 0)) * (ρ (x 0) + p (x 0)) := by
  have hx := (ha (x 0)).ne'
  unfold divT
  simp only [christoffel ha hda, pd_T_time hρ]
  simp [Fin.sum_univ_four, ChrT, TT, u, giT]
  field_simp
  ring

/-- E3b (spatial components): nabla_mu T^{mu i} = 0 identically on FRW -/
theorem div_space {a a' ρ p : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (x : Pt) {ν : Fin 4} (hν : ν ≠ 0) : divT a ρ p x ν = 0 := by
  have hx := (ha (x 0)).ne'
  unfold divT
  simp only [christoffel ha hda, pd_T_space a ρ p hν]
  fin_cases ν
  · exact absurd rfl hν
  all_goals simp [Fin.sum_univ_four, ChrT, TT, u, giT]

/-- E3b: COVARIANT CONSERVATION ON FLAT FRW IS THE CONTINUITY EQUATION.
    nabla_mu T^{mu nu} = 0 at every point and for every nu iff rho' + 3 (a'/a)(rho + p) = 0 at every time -/
theorem conservation_iff {a a' ρ ρ' p : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hρ : ∀ t, HasDerivAt ρ (ρ' t) t) :
    (∀ x ν, divT a ρ p x ν = 0) ↔ ∀ t, ρ' t + 3 * (a' t / a t) * (ρ t + p t) = 0 := by
  constructor
  · intro h t
    have := h (fun _ => t) 0
    rwa [div_time ha hda hρ] at this
  · intro h x ν
    by_cases hν : ν = 0
    · subst hν; rw [div_time ha hda hρ]; exact h (x 0)
    · exact div_space ha hda x hν

/-- E3c: a separately conserved component with p = -rho has rho constant (DRV1's P8, now a theorem on FRW) -/
theorem lambda_rho_const {a a' ρ ρ' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hρ : ∀ t, HasDerivAt ρ (ρ' t) t) (hcons : ∀ x ν, divT a ρ (fun t => -ρ t) x ν = 0) :
    ∀ t, ρ t = ρ 0 := by
  have hc := (conservation_iff ha hda hρ).mp hcons
  have h0 : ∀ t, HasDerivAt ρ 0 t := by
    intro t
    have e : ρ' t = 0 := by have := hc t; simp only [add_neg_cancel, mul_zero, add_zero] at this; exact this
    rw [← e]; exact hρ t
  exact rho_const_of_bianchi h0

/-- E3c: with DRV1's S8 tie, a0 = kappa c sqrt(G rho_Lambda) is the same at every time -/
theorem lambda_a0_const {a a' ρ ρ' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hρ : ∀ t, HasDerivAt ρ (ρ' t) t) (hcons : ∀ x ν, divT a ρ (fun t => -ρ t) x ν = 0)
    (κ c G t : ℝ) : a0tie κ c G (ρ t) = a0tie κ c G (ρ 0) := by
  rw [lambda_rho_const ha hda hρ hcons t]

/-- E3d (converse): with p = w rho, w != -1, H(t0) != 0 and rho(t0) != 0, rho is not constant -/
theorem rho_varies {a a' ρ ρ' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hρ : ∀ t, HasDerivAt ρ (ρ' t) t) {w : ℝ} (hw : w ≠ -1)
    (hcons : ∀ x ν, divT a ρ (fun t => w * ρ t) x ν = 0) {t0 : ℝ} (hH : a' t0 ≠ 0) (hρ0 : ρ t0 ≠ 0) :
    ∃ t, ρ t ≠ ρ t0 := by
  by_contra hcon
  push Not at hcon
  have hconst : ρ = fun _ => ρ t0 := funext hcon
  have hd : HasDerivAt ρ 0 t0 := by rw [hconst]; exact hasDerivAt_const _ _
  have e := (hρ t0).unique hd
  have hc := (conservation_iff ha hda hρ).mp hcons t0
  rw [e, zero_add] at hc
  have h1 : a' t0 / a t0 ≠ 0 := div_ne_zero hH (ha t0).ne'
  have h2 : (1 + w) ≠ 0 := by intro h; apply hw; linarith
  have : 3 * (a' t0 / a t0) * ((1 + w) * ρ t0) ≠ 0 :=
    mul_ne_zero (mul_ne_zero (by norm_num) h1) (mul_ne_zero h2 hρ0)
  apply this
  rw [← hc]; ring

/-- E3d: and then a0 = kappa c sqrt(G rho) is not constant either (kappa, c, G > 0, rho > 0) -/
theorem a0_varies {a a' ρ ρ' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hρ : ∀ t, HasDerivAt ρ (ρ' t) t) {w : ℝ} (hw : w ≠ -1)
    (hcons : ∀ x ν, divT a ρ (fun t => w * ρ t) x ν = 0) {t0 : ℝ} (hH : a' t0 ≠ 0)
    (hpos : ∀ t, 0 < ρ t) {κ c G : ℝ} (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) :
    ∃ t, a0tie κ c G (ρ t) ≠ a0tie κ c G (ρ t0) := by
  obtain ⟨t, ht⟩ := rho_varies ha hda hρ hw hcons hH (hpos t0).ne'
  refine ⟨t, fun h => ht ?_⟩
  unfold a0tie at h
  have hkc : κ * c ≠ 0 := (mul_pos hκ hc).ne'
  have hs := mul_left_cancel₀ hkc h
  have := (Real.sqrt_inj (by have := hpos t; positivity) (by have := hpos t0; positivity)).mp hs
  exact mul_left_cancel₀ hG.ne' this

/-! ## MUTATE M-b: p = -rho/2 does not give constant rho -/

/-- a = e^t, rho = e^{-3t/2}, p = -rho/2 is covariantly conserved, and rho(1) != rho(0) -/
theorem half_w_solution :
    (∀ x ν, divT Real.exp (fun t => Real.exp (-(3 / 2) * t))
      (fun t => (-1 / 2) * Real.exp (-(3 / 2) * t)) x ν = 0) ∧
    Real.exp (-(3 / 2) * 1) ≠ Real.exp (-(3 / 2) * 0) := by
  have hρ : ∀ t, HasDerivAt (fun t => Real.exp (-(3 / 2) * t))
      (Real.exp (-(3 / 2) * t) * (-(3 / 2))) t := fun t => by
    simpa using ((hasDerivAt_id t).const_mul (-(3 / 2) : ℝ)).exp
  refine ⟨(conservation_iff (fun t => Real.exp_pos t) (fun t => Real.hasDerivAt_exp t) hρ).mpr
    (fun t => ?_), ?_⟩
  · have := (Real.exp_pos t).ne'
    field_simp; ring
  · rw [mul_zero, Real.exp_zero]
    rw [Ne, Real.exp_eq_one_iff]; norm_num

/-- MUTATE M-b: the claim "a conserved component with p = -rho/2 has constant rho" is FALSE -/
theorem half_w_not_const :
    ¬ ∀ (a a' ρ ρ' : ℝ → ℝ), (∀ t, 0 < a t) → (∀ t, HasDerivAt a (a' t) t) →
      (∀ t, HasDerivAt ρ (ρ' t) t) → (∀ x ν, divT a ρ (fun t => (-1 / 2) * ρ t) x ν = 0) →
      ∀ t, ρ t = ρ 0 := by
  intro h
  have hρ : ∀ t, HasDerivAt (fun t => Real.exp (-(3 / 2) * t))
      (Real.exp (-(3 / 2) * t) * (-(3 / 2))) t := fun t => by
    simpa using ((hasDerivAt_id t).const_mul (-(3 / 2) : ℝ)).exp
  exact half_w_solution.2 (h Real.exp Real.exp _ _ (fun t => Real.exp_pos t)
    (fun t => Real.hasDerivAt_exp t) hρ half_w_solution.1 1)

end ELV1.FRW
