import ELV1.FRW

/-!
# ELV1.Bianchi — the contracted Bianchi identity of flat FRW, and Einstein's equation => conservation (step S9)

Lane ELV1. Carl's decision (2026-12-10). Information only; kappa = 1/2 and 5.41 FITTED.

For the flat FRW metric with a > 0 twice differentiable (a' and a'' named), from the Christoffel symbols of
`ELV1.FRW.christoffel`:

* `ricci` : R_{mn} = d_l Gamma^l_{mn} - d_n Gamma^l_{ml} + Gamma^l_{ls} Gamma^s_{mn} - Gamma^l_{ns} Gamma^s_{ml} is
  R_00 = -3 a''/a, R_ij = (a a'' + 2 a'^2) delta_ij, R_0i = 0.
* `einstein` : G^{mu nu} = g^{mu a} g^{nu b} (R_ab - 1/2 g_ab R) is G^00 = 3 (a'/a)^2,
  G^ij = -(2 a''/a + (a'/a)^2) a^-2 delta_ij, G^0i = 0.
* `bianchi_frw` : THE CONTRACTED BIANCHI IDENTITY ON FLAT FRW, nabla_mu G^{mu nu} = 0 at every point, for every nu,
  computed (not assumed) from the metric.
* `conservation_of_einstein` : if G^{mu nu} = k T^{mu nu} (k != 0) for a perfect fluid, nabla_mu T^{mu nu} = 0, hence
  (`ELV1.FRW.conservation_iff`) rho' + 3H(rho + p) = 0.
* `lambda_const_of_einstein`, `a0_const_of_einstein` : with total fluid = Lambda (p = -rho_Lambda) + the rest, and the
  rest separately conserved, rho_Lambda is constant and a0 = kappa c sqrt(G rho_Lambda) is constant.

Scope: the flat FRW metric only. The Bianchi identity on a general spacetime is NOT claimed. The premise that the
non-Lambda sector is conserved on its own (Lambda exchanges no energy with it) is named as a hypothesis.
-/

open Finset

namespace ELV1.FRW

open DRV1

/-! ## the connection as indicator coefficients, and its time derivative -/

/-- 1 on the Gamma^0_{ii} entries -/
noncomputable def c0 (l m n : Fin 4) : ℝ := if l = 0 ∧ m = n ∧ m ≠ 0 then 1 else 0

/-- 1 on the Gamma^i_{0i} and Gamma^i_{i0} entries -/
noncomputable def c1 (l m n : Fin 4) : ℝ := if l ≠ 0 ∧ ((m = 0 ∧ n = l) ∨ (n = 0 ∧ m = l)) then 1 else 0

theorem ChrT_split (A A' : ℝ) (l m n : Fin 4) :
    ChrT A A' l m n = A * A' * c0 l m n + A' / A * c1 l m n := by
  fin_cases l <;> fin_cases m <;> fin_cases n <;> simp [ChrT, c0, c1]

/-- d/dt of the connection's entries -/
noncomputable def dChrT (A A' A'' : ℝ) (l m n : Fin 4) : ℝ :=
  (A' * A' + A * A'') * c0 l m n + (A'' * A - A' * A') / A ^ 2 * c1 l m n

theorem pd_Chr {a a' a'' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hda' : ∀ t, HasDerivAt a' (a'' t) t) (σ l m n : Fin 4) (x : Pt) :
    pd σ (fun y => Chr a y l m n) x =
      if σ = 0 then dChrT (a (x 0)) (a' (x 0)) (a'' (x 0)) l m n else 0 := by
  have hf : (fun y => Chr a y l m n) = fun y => (fun t => a t * a' t * c0 l m n + a' t / a t * c1 l m n) (y 0) := by
    funext y; rw [christoffel ha hda, ChrT_split]
  rw [hf]
  refine (pd_timeOnly (fun t => a t * a' t * c0 l m n + a' t / a t * c1 l m n) σ x).trans ?_
  by_cases hσ : σ = 0
  · simp only [hσ, ite_true]
    have h : HasDerivAt (fun t => a t * a' t * c0 l m n + a' t / a t * c1 l m n)
        ((a' (x 0) * a' (x 0) + a (x 0) * a'' (x 0)) * c0 l m n +
          (a'' (x 0) * a (x 0) - a' (x 0) * a' (x 0)) / a (x 0) ^ 2 * c1 l m n) (x 0) :=
      (((hda (x 0)).mul (hda' (x 0))).mul_const (c0 l m n)).add
        (((hda' (x 0)).div (hda (x 0)) (ha (x 0)).ne').mul_const (c1 l m n))
    rw [h.deriv]; unfold dChrT; ring
  · simp only [hσ, ite_false]

/-! ## Ricci and Einstein tensors -/

/-- R_{mn} = d_l Gamma^l_{mn} - d_n Gamma^l_{ml} + Gamma^l_{ls} Gamma^s_{mn} - Gamma^l_{ns} Gamma^s_{ml} -/
noncomputable def Ric (a : ℝ → ℝ) (x : Pt) (m n : Fin 4) : ℝ :=
  ∑ l, pd l (fun y => Chr a y l m n) x - ∑ l, pd n (fun y => Chr a y l m l) x
    + ∑ l, ∑ s, Chr a x l l s * Chr a x s m n - ∑ l, ∑ s, Chr a x l n s * Chr a x s m l

/-- the Ricci table of flat FRW -/
noncomputable def RicT (A A' A'' : ℝ) (m n : Fin 4) : ℝ :=
  if m = n then (if m = 0 then -3 * A'' / A else A * A'' + 2 * A' ^ 2) else 0

theorem ricci {a a' a'' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hda' : ∀ t, HasDerivAt a' (a'' t) t) (x : Pt) (m n : Fin 4) :
    Ric a x m n = RicT (a (x 0)) (a' (x 0)) (a'' (x 0)) m n := by
  have hx := (ha (x 0)).ne'
  unfold Ric
  simp only [pd_Chr ha hda hda']
  simp only [christoffel ha hda, ChrT_split]
  fin_cases m <;> fin_cases n <;> simp [Fin.sum_univ_four, RicT, dChrT, c0, c1] <;> field_simp <;> ring

/-- the Ricci scalar -/
noncomputable def Rs (a : ℝ → ℝ) (x : Pt) : ℝ := ∑ α, ∑ β, giT a (x 0) α β * Ric a x α β

/-- the Einstein tensor with both indices up, G^{mu nu} = g^{mu a} g^{nu b} (R_ab - 1/2 g_ab R) -/
noncomputable def Gup (a : ℝ → ℝ) (x : Pt) (μ ν : Fin 4) : ℝ :=
  ∑ α, ∑ β, giT a (x 0) μ α * giT a (x 0) ν β * (Ric a x α β - (1 / 2) * gT a (x 0) α β * Rs a x)

/-- the Einstein table of flat FRW -/
noncomputable def GT (A A' A'' : ℝ) (μ ν : Fin 4) : ℝ :=
  if μ = ν then (if μ = 0 then 3 * (A' * A') / (A * A) else -(2 * A'' / A + A' ^ 2 / A ^ 2) / A ^ 2) else 0

theorem einstein {a a' a'' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hda' : ∀ t, HasDerivAt a' (a'' t) t) (x : Pt) (μ ν : Fin 4) :
    Gup a x μ ν = GT (a (x 0)) (a' (x 0)) (a'' (x 0)) μ ν := by
  have hx := (ha (x 0)).ne'
  unfold Gup Rs
  simp only [ricci ha hda hda']
  fin_cases μ <;> fin_cases ν <;> simp [Fin.sum_univ_four, GT, RicT, giT, gT] <;> field_simp <;> ring

/-! ## the covariant divergence of a symmetric (2,0) field, and the contracted Bianchi identity -/

/-- nabla_mu S^{mu nu} = d_mu S^{mu nu} + Gamma^mu_{mu l} S^{l nu} + Gamma^nu_{mu l} S^{mu l} -/
noncomputable def divF (a : ℝ → ℝ) (S : Pt → Fin 4 → Fin 4 → ℝ) (x : Pt) (ν : Fin 4) : ℝ :=
  ∑ m, pd m (fun y => S y m ν) x + ∑ m, ∑ l, Chr a x m m l * S x l ν + ∑ m, ∑ l, Chr a x ν m l * S x m l

theorem divT_eq_divF (a ρ p : ℝ → ℝ) (x : Pt) (ν : Fin 4) :
    divT a ρ p x ν = divF a (fun y => TT a ρ p (y 0)) x ν := rfl

theorem divF_const_mul (a : ℝ → ℝ) (k : ℝ) (S : Pt → Fin 4 → Fin 4 → ℝ) (x : Pt) (ν : Fin 4) :
    divF a (fun y μ ν => k * S y μ ν) x ν = k * divF a S x ν := by
  unfold divF pd
  simp only [deriv_const_mul_field', Fin.sum_univ_four]
  ring

theorem pd_Gup {a a' a'' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hda' : ∀ t, HasDerivAt a' (a'' t) t) (m ν : Fin 4) (x : Pt) :
    pd m (fun y => Gup a y m ν) x =
      if m = 0 ∧ ν = 0 then
        3 * ((a'' (x 0) * a' (x 0) + a' (x 0) * a'' (x 0)) * (a (x 0) * a (x 0))
          - a' (x 0) * a' (x 0) * (a' (x 0) * a (x 0) + a (x 0) * a' (x 0))) / (a (x 0) * a (x 0)) ^ 2
      else 0 := by
  have hf : (fun y => Gup a y m ν) = fun y => (fun t => GT (a t) (a' t) (a'' t) m ν) (y 0) := by
    funext y; rw [einstein ha hda hda']
  rw [hf]
  refine (pd_timeOnly (fun t => GT (a t) (a' t) (a'' t) m ν) m x).trans ?_
  by_cases hm : m = 0
  · subst hm
    by_cases hν : ν = 0
    · subst hν
      have e : (fun t => GT (a t) (a' t) (a'' t) 0 0) = fun t => 3 * (a' t * a' t) / (a t * a t) := by
        funext t; simp [GT]
      have h : HasDerivAt (fun t => 3 * (a' t * a' t) / (a t * a t))
          ((3 * (a'' (x 0) * a' (x 0) + a' (x 0) * a'' (x 0)) * (a (x 0) * a (x 0)) -
            3 * (a' (x 0) * a' (x 0)) * (a' (x 0) * a (x 0) + a (x 0) * a' (x 0))) /
            (a (x 0) * a (x 0)) ^ 2) (x 0) :=
        (((hda' (x 0)).mul (hda' (x 0))).const_mul 3).div ((hda (x 0)).mul (hda (x 0)))
          (mul_ne_zero (ha (x 0)).ne' (ha (x 0)).ne')
      rw [e, h.deriv]
      simp only [ite_true, and_self]
      ring
    · have e : (fun t => GT (a t) (a' t) (a'' t) 0 ν) = fun _ => 0 := by
        funext t; simp [GT, Ne.symm hν]
      simp [hν, e]
  · simp [hm]

/-- THE CONTRACTED BIANCHI IDENTITY ON FLAT FRW: nabla_mu G^{mu nu} = 0, computed from the metric -/
theorem bianchi_frw {a a' a'' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hda' : ∀ t, HasDerivAt a' (a'' t) t) (x : Pt) (ν : Fin 4) :
    divF a (fun y => Gup a y) x ν = 0 := by
  have hx := (ha (x 0)).ne'
  unfold divF
  simp only [pd_Gup ha hda hda']
  simp only [einstein ha hda hda', christoffel ha hda]
  fin_cases ν <;> simp [Fin.sum_univ_four, GT, ChrT] <;> field_simp <;> ring

/-- EINSTEIN'S EQUATION => COVARIANT CONSERVATION on flat FRW: G^{mu nu} = k T^{mu nu} with k != 0 gives
    nabla_mu T^{mu nu} = 0 -/
theorem conservation_of_einstein {a a' a'' ρ p : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t) {k : ℝ} (hk : k ≠ 0)
    (hE : ∀ y μ ν, Gup a y μ ν = k * TT a ρ p (y 0) μ ν) : ∀ x ν, divT a ρ p x ν = 0 := by
  intro x ν
  have hG : (fun y => Gup a y) = fun y μ ν => k * TT a ρ p (y 0) μ ν := by
    funext y μ ν; exact hE y μ ν
  have h := bianchi_frw ha hda hda' x ν
  rw [hG, divF_const_mul, ← divT_eq_divF] at h
  exact (mul_eq_zero.mp h).resolve_left hk

/-- S9 ON FLAT FRW FROM EINSTEIN'S EQUATION: total fluid = Lambda (pressure -rho_Lambda) + the rest (rho_m, p_m);
    if G^{mu nu} = k T_total^{mu nu} and the rest is conserved on its own, rho_Lambda is constant -/
theorem lambda_const_of_einstein {a a' a'' ρL ρL' ρm ρm' pm : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t)
    (hρL : ∀ t, HasDerivAt ρL (ρL' t) t) (hρm : ∀ t, HasDerivAt ρm (ρm' t) t) {k : ℝ} (hk : k ≠ 0)
    (hE : ∀ y μ ν, Gup a y μ ν = k * TT a (fun t => ρL t + ρm t) (fun t => -ρL t + pm t) (y 0) μ ν)
    (hm : ∀ x ν, divT a ρm pm x ν = 0) : ∀ t, ρL t = ρL 0 := by
  have htot := (conservation_iff ha hda (fun t => (hρL t).add (hρm t))).mp
    (conservation_of_einstein ha hda hda' hk hE)
  have hmat := (conservation_iff ha hda hρm).mp hm
  have h0 : ∀ t, HasDerivAt ρL 0 t := by
    intro t
    have e : ρL' t = 0 := by
      have h1 := htot t; have h2 := hmat t
      simp only [Pi.add_apply] at h1
      linear_combination h1 - h2
    rw [← e]; exact hρL t
  exact rho_const_of_bianchi h0

/-- and a0 = kappa c sqrt(G rho_Lambda) is the same at every time (DRV1's `a0_const`, premise P8 discharged) -/
theorem a0_const_of_einstein {a a' a'' ρL ρL' ρm ρm' pm : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t)
    (hρL : ∀ t, HasDerivAt ρL (ρL' t) t) (hρm : ∀ t, HasDerivAt ρm (ρm' t) t) {k : ℝ} (hk : k ≠ 0)
    (hE : ∀ y μ ν, Gup a y μ ν = k * TT a (fun t => ρL t + ρm t) (fun t => -ρL t + pm t) (y 0) μ ν)
    (hm : ∀ x ν, divT a ρm pm x ν = 0) (κ c G t : ℝ) :
    a0tie κ c G (ρL t) = a0tie κ c G (ρL 0) := by
  rw [lambda_const_of_einstein ha hda hda' hρL hρm hk hE hm t]

end ELV1.FRW
