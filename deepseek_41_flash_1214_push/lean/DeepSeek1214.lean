import Mathlib

/-!
# deepseek_41_flash_1214_push — Lean core

This file is a machine-checked core for the 30 December audit and the first
first-principles doors.  Every theorem is conditional: its hypotheses are in its
type, and nothing here is a physics oracle.  Every proof is complete (no unproved hole).

1. The Tonks free energy `U(D) = -D - log(1-D)`; `U'(D) = D/(1-D)`; the pressure
   `p = D U' - U`; the medium's squared sound speed `c_s^2 = dp/dε = 1/(1-D) > 1`
   for `0 < D < 1` (superluminal; audit F-06).
2. The law from the balance: `D = g/(a0+g)` gives `g_N = g - a0 D = g^2/(a0+g)`;
   equivalently `D` is the unique stationary point of `Phi(D) = U(D) - (g/a0) D`.
3. The odd-power lower bound `U(D) > D^2/2 + D^3/3` for `0 < D < 1` — the `|P|^3`
   the smooth-action test forbids.
4. The a0-line as a 1+1D special-relativistic mass shell.
5. The two-channel mixing integral: `(3/2) ∫_0^1 sqrt(b^2(1-t)+g^2 t) dt - b = g^2/(g+b)`.
6. A finite counterexample to greedy single-bit halo transfer (the record's T4).
7. The eps normalisation: `g_N/g = (1-eps) - a0/(a0+g)`, with limit `1-eps`.
-/

noncomputable section

open Real
open Filter
open scoped Topology

namespace Z1214

/-! ## 1. The Tonks free energy, pressure, and the superluminal sound speed -/

/-- The push energy per unit `a0^2/(4 pi G)`: `U(D) = -D - log(1-D)`. -/
noncomputable def U (D : ℝ) : ℝ := -D - Real.log (1 - D)

/-- The push field `E(D) = U'(D) = D/(1-D)` on the branch `0 < D < 1`. -/
noncomputable def E (D : ℝ) : ℝ := D / (1 - D)

/-- The thermodynamic pressure `p = D U' - U = D/(1-D) + log(1-D)`. -/
noncomputable def P (D : ℝ) : ℝ := D / (1 - D) + Real.log (1 - D)

/-- The source-side combination `Q(D) = U'(D) - D = D^2/(1-D)`. -/
noncomputable def Q (D : ℝ) : ℝ := D ^ 2 / (1 - D)

lemma differentiableAt_one_sub (D : ℝ) : DifferentiableAt ℝ (fun x : ℝ => 1 - x) D := by
  fun_prop

lemma differentiableAt_log_one_sub (D : ℝ) (h : 0 < 1 - D) :
    DifferentiableAt ℝ (fun x : ℝ => Real.log (1 - x)) D :=
  (differentiableAt_one_sub D).log (ne_of_gt h)

lemma differentiableAt_U (D : ℝ) (h : 0 < 1 - D) : DifferentiableAt ℝ U D := by
  have hneg : DifferentiableAt ℝ (fun x : ℝ => -x) D := by fun_prop
  have hlog := differentiableAt_log_one_sub D h
  have hU : U = (fun x : ℝ => -x) - (fun x : ℝ => Real.log (1 - x)) := by
    funext x; simp [U]
  rw [hU]
  exact hneg.sub hlog

/-- `U'(D) = D/(1-D)`. -/
theorem deriv_U (D : ℝ) (h : 0 < 1 - D) : deriv U D = D / (1 - D) := by
  have hd : DifferentiableAt ℝ (fun x : ℝ => -x) D := by fun_prop
  have h1 : DifferentiableAt ℝ (fun x : ℝ => 1 - x) D := differentiableAt_one_sub D
  have h0 : (1 : ℝ) - D ≠ 0 := ne_of_gt h
  have hl : DifferentiableAt ℝ (fun x : ℝ => Real.log (1 - x)) D :=
    differentiableAt_log_one_sub D h
  have hfun : U = (fun x : ℝ => -x) - (fun x : ℝ => Real.log (1 - x)) := by
    funext x; simp [U]
  rw [hfun, deriv_sub hd hl]
  have hcomp : (fun x : ℝ => Real.log (1 - x)) = Real.log ∘ (fun x : ℝ => 1 - x) := rfl
  rw [hcomp, deriv_comp D ((Real.hasDerivAt_log h0).differentiableAt) h1, deriv_neg]
  simp [Real.deriv_log]
  field_simp [h0]
  ring

/-- `E'(D) = 1/(1-D)^2`. -/
theorem deriv_E (D : ℝ) (h : 0 < 1 - D) : deriv E D = 1 / (1 - D) ^ 2 := by
  have hnum : DifferentiableAt ℝ (fun x : ℝ => x) D := differentiableAt_id
  have hden : DifferentiableAt ℝ (fun x : ℝ => 1 - x) D := differentiableAt_one_sub D
  have h0 : (1 : ℝ) - D ≠ 0 := ne_of_gt h
  have hfun : E = (fun x : ℝ => x) / (fun x : ℝ => 1 - x) := by
    funext x; simp [E]
  rw [hfun, deriv_div hnum hden h0]
  simp

/-- `P'(D) = D/(1-D)^2`. -/
theorem deriv_P (D : ℝ) (h : 0 < 1 - D) : deriv P D = D / (1 - D) ^ 2 := by
  have hEfun : E = (fun x : ℝ => x) / (fun x : ℝ => 1 - x) := by
    funext x; simp [E]
  have hE : DifferentiableAt ℝ E D := by
    rw [hEfun]
    exact (differentiableAt_id).div (differentiableAt_one_sub D) (ne_of_gt h)
  have hlog := differentiableAt_log_one_sub D h
  have hP : P = E + (fun x : ℝ => Real.log (1 - x)) := by
    funext x; simp [P, E]
  rw [hP, deriv_add hE hlog, deriv_E D h]
  have h1 : DifferentiableAt ℝ (fun x : ℝ => 1 - x) D := differentiableAt_one_sub D
  have h0 : (1 : ℝ) - D ≠ 0 := ne_of_gt h
  have hcomp : (fun x : ℝ => Real.log (1 - x)) = Real.log ∘ (fun x : ℝ => 1 - x) := rfl
  rw [hcomp, deriv_comp D ((Real.hasDerivAt_log h0).differentiableAt) h1]
  simp [Real.deriv_log]
  field_simp [h0]
  ring

/-- The medium's squared sound speed (units c=1): `dp/dε = P'(D)/U'(D) = 1/(1-D)`. -/
theorem sound_speed_sq (D : ℝ) (h0 : 0 < D) (h1 : D < 1) :
    deriv P D / deriv U D = 1 / (1 - D) := by
  have hpos : 0 < 1 - D := by linarith
  rw [deriv_P D hpos, deriv_U D hpos]
  have hD : D ≠ 0 := ne_of_gt h0
  have h1D : (1 : ℝ) - D ≠ 0 := ne_of_gt hpos
  field_simp

/-- For every `0 < D < 1` the squared sound speed is `> 1`: the effective medium is
superluminal (audit F-06; the same conclusion as the smooth-action no-go in NCC1). -/
theorem sound_speed_sq_gt_one (D : ℝ) (h0 : 0 < D) (h1 : D < 1) :
    1 < deriv P D / deriv U D := by
  rw [sound_speed_sq D h0 h1]
  rw [lt_div_iff₀ (by linarith : (0 : ℝ) < 1 - D)]
  linarith

/-! ## 2. The law from the balance (the variational core) -/

lemma continuousOn_U_Ioo : ContinuousOn U (Set.Ioo 0 1) := by
  have hlog : ContinuousOn (fun x : ℝ => Real.log (1 - x)) (Set.Ioo 0 1) := by
    have hmap : Set.MapsTo (fun x : ℝ => 1 - x) (Set.Ioo 0 1) {x : ℝ | x ≠ 0} := by
      intro x hx; simp only [Set.mem_ofPred_eq]; linarith [hx.2]
    have hcont : ContinuousOn (fun x : ℝ => 1 - x) (Set.Ioo 0 1) := by fun_prop
    simpa [Function.comp_def] using Real.continuousOn_log.comp hcont hmap
  have hfun : U = (fun x : ℝ => -x) - (fun x : ℝ => Real.log (1 - x)) := by
    funext x; simp [U]
  rw [hfun]
  exact (continuous_neg.continuousOn).sub hlog

lemma continuousOn_E_Ioo : ContinuousOn E (Set.Ioo 0 1) := by
  have hnum : ContinuousOn (fun x : ℝ => x) (Set.Ioo 0 1) := continuousOn_id
  have hden : ContinuousOn (fun x : ℝ => 1 - x) (Set.Ioo 0 1) := by fun_prop
  have hE : E = (fun x : ℝ => x) / (fun x : ℝ => 1 - x) := by
    funext x; simp [E]
  rw [hE]
  exact hnum.div hden (by intro x hx; have := hx.2; linarith)

lemma strictMonoOn_E_Ioo : StrictMonoOn E (Set.Ioo 0 1) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioo 0 1) continuousOn_E_Ioo
  intro x hx
  rw [interior_Ioo] at hx
  rw [deriv_E x (by linarith [hx.2])]
  exact div_pos one_pos (sq_pos_of_pos (by linarith [hx.2]))

lemma strictMonoOn_derivU_Ioo : StrictMonoOn (deriv U) (Set.Ioo 0 1) := by
  refine strictMonoOn_E_Ioo.congr ?_
  intro x hx
  exact (deriv_U x (by linarith [hx.2])).symm

/-- `U` is strictly convex on `(0,1)`: the stationary point `D = g/(a0+g)` of
`U(D) - (g/a0) D` is the unique minimum (strict convexity plus the linear term). -/
theorem strictConvexOn_U : StrictConvexOn ℝ (Set.Ioo 0 1) U := by
  refine StrictMonoOn.strictConvexOn_of_deriv (convex_Ioo 0 1) continuousOn_U_Ioo ?_
  rw [interior_Ioo]
  exact strictMonoOn_derivU_Ioo

/-- If `D = g/(a0+g)`, then `D/(1-D) = g/a0` (the push balance `E(D)=g/a0`) and
the remaining source is `g - a0 D = g^2/(a0+g)`. -/
theorem law_from_rest (a0 g : ℝ) (ha : 0 < a0) (hg : 0 < g) :
    (g / (a0 + g)) / (1 - g / (a0 + g)) = g / a0 ∧
      g - a0 * (g / (a0 + g)) = g ^ 2 / (a0 + g) := by
  have hsum : a0 + g ≠ 0 := by positivity
  constructor
  · field_simp [ha.ne', hg.ne', hsum]
    ring
  · field_simp [hsum]
    ring

/-- The same balance written with the push energy: `E0 = g/a0`, `D = E0/(1+E0)` is
`g/(a0+g)`, and `a0 E0 - a0 D = g^2/(a0+g)`. -/
theorem law_from_E (a0 g : ℝ) (ha : 0 < a0) (hg : 0 < g) :
    let E0 := g / a0
    let D := E0 / (1 + E0)
    D = g / (a0 + g) ∧ a0 * E0 - a0 * D = g ^ 2 / (a0 + g) := by
  have hsum : a0 + g ≠ 0 := by positivity
  constructor
  · field_simp [ha.ne', hg.ne', hsum]
  · field_simp [ha.ne', hsum]
    ring

/-- `D` is the stationary point of the one-variable free energy
`Phi(D) = U(D) - (g/a0) D` iff `D = g/(a0+g)`: the law is the Euler-Lagrange
equation of the Tonks free energy with a linear source. -/
theorem equilibrium_iff (a0 g D : ℝ) (ha : 0 < a0) (hg : 0 < g)
    (_hD0 : 0 < D) (hD1 : D < 1) :
    deriv (fun x : ℝ => U x - (g / a0) * x) D = 0 ↔ D = g / (a0 + g) := by
  have hpos : 0 < 1 - D := by linarith
  have hfun : (fun x : ℝ => U x - (g / a0) * x) = U - (fun x : ℝ => (g / a0) * x) := by
    funext x; rfl
  have hlin : deriv (fun x : ℝ => (g / a0) * x) D = g / a0 := by
    have h := deriv_const_mul (g / a0) (differentiableAt_id (x := D))
    simpa using h
  rw [hfun, deriv_sub (differentiableAt_U D hpos) (by fun_prop), deriv_U D hpos, hlin]
  constructor
  · intro h
    have hEq : D / (1 - D) = g / a0 := by linarith
    have h1D : (1 : ℝ) - D ≠ 0 := ne_of_gt hpos
    field_simp [h1D, ha.ne'] at hEq
    field_simp [ha.ne', (by positivity : a0 + g ≠ 0)]
    nlinarith
  · intro h
    rw [h]
    field_simp [ha.ne', (by positivity : a0 + g ≠ 0)]
    ring

/-! ## 3. The odd-power lower bound -/

/-- The residual whose derivative is `D^3/(1-D) > 0`. -/
noncomputable def cubicResidual (D : ℝ) : ℝ := U D - D ^ 2 / 2 - D ^ 3 / 3

lemma deriv_sq_div_two (D : ℝ) : deriv (fun x : ℝ => x ^ 2 / 2) D = D := by
  have hfun : (fun x : ℝ => x ^ 2 / 2) =
      (fun x : ℝ => x ^ 2) / (fun _ : ℝ => (2 : ℝ)) := by
    funext x; rfl
  rw [hfun, deriv_div (by fun_prop : DifferentiableAt ℝ (fun x : ℝ => x ^ 2) D)
    (by fun_prop : DifferentiableAt ℝ (fun _ : ℝ => (2 : ℝ)) D) (by norm_num)]
  simp
  ring

lemma deriv_cube_div_three (D : ℝ) : deriv (fun x : ℝ => x ^ 3 / 3) D = D ^ 2 := by
  have hfun : (fun x : ℝ => x ^ 3 / 3) =
      (fun x : ℝ => x ^ 3) / (fun _ : ℝ => (3 : ℝ)) := by
    funext x; rfl
  rw [hfun, deriv_div (by fun_prop : DifferentiableAt ℝ (fun x : ℝ => x ^ 3) D)
    (by fun_prop : DifferentiableAt ℝ (fun _ : ℝ => (3 : ℝ)) D) (by norm_num)]
  simp
  ring

theorem deriv_cubicResidual (D : ℝ) (h : 0 < 1 - D) :
    deriv cubicResidual D = D ^ 3 / (1 - D) := by
  have hU : DifferentiableAt ℝ U D := differentiableAt_U D h
  have hp2 : DifferentiableAt ℝ (fun x : ℝ => x ^ 2 / 2) D := by fun_prop
  have hp3 : DifferentiableAt ℝ (fun x : ℝ => x ^ 3 / 3) D := by fun_prop
  have hfun : cubicResidual =
      U - (fun x : ℝ => x ^ 2 / 2) - (fun x : ℝ => x ^ 3 / 3) := by
    funext x; simp [cubicResidual]
  rw [hfun, deriv_sub (hU.sub hp2) hp3, deriv_sub hU hp2,
    deriv_sq_div_two D, deriv_cube_div_three D, deriv_U D h]
  have h0 : (1 : ℝ) - D ≠ 0 := ne_of_gt h
  field_simp [h0]
  ring

lemma continuousOn_log_one_sub (D : ℝ) (h : D < 1) :
    ContinuousOn (fun x : ℝ => Real.log (1 - x)) (Set.Icc 0 D) := by
  have hmap : Set.MapsTo (fun x : ℝ => 1 - x) (Set.Icc 0 D) {x : ℝ | x ≠ 0} := by
    intro x hx
    simp only [Set.mem_ofPred_eq]
    have hxD : x ≤ D := hx.2
    linarith
  have hcont : ContinuousOn (fun x : ℝ => 1 - x) (Set.Icc 0 D) := by fun_prop
  simpa [Function.comp_def] using Real.continuousOn_log.comp hcont hmap

theorem continuousOn_cubicResidual (D : ℝ) (h : D < 1) :
    ContinuousOn cubicResidual (Set.Icc 0 D) := by
  have hlog := continuousOn_log_one_sub D h
  have hU : ContinuousOn U (Set.Icc 0 D) := by
    have hfun : U = (fun x : ℝ => -x) - (fun x : ℝ => Real.log (1 - x)) := by
      funext x; simp [U]
    rw [hfun]
    exact (continuous_neg.continuousOn).sub hlog
  have hp2 : ContinuousOn (fun x : ℝ => x ^ 2 / 2) (Set.Icc 0 D) := by fun_prop
  have hp3 : ContinuousOn (fun x : ℝ => x ^ 3 / 3) (Set.Icc 0 D) := by fun_prop
  have hfun : cubicResidual =
      U - (fun x : ℝ => x ^ 2 / 2) - (fun x : ℝ => x ^ 3 / 3) := by
    funext x; simp [cubicResidual]
  rw [hfun]
  exact (hU.sub hp2).sub hp3

/-- For `0 < D < 1`, `U(D) > D^2/2 + D^3/3`: the free energy contains a cubic term
with the positive sign the record's smooth-action test forbids. -/
theorem odd_power_bound (D : ℝ) (h0 : 0 < D) (h1 : D < 1) :
    D ^ 2 / 2 + D ^ 3 / 3 < U D := by
  have hcont : ContinuousOn cubicResidual (Set.Icc 0 D) := continuousOn_cubicResidual D h1
  have hderiv : ∀ x ∈ interior (Set.Icc 0 D), 0 < deriv cubicResidual x := by
    intro x hx
    rw [interior_Icc] at hx
    have hxD : x < D := hx.2
    have hx0 : 0 < x := hx.1
    have hpos : 0 < 1 - x := by linarith
    rw [deriv_cubicResidual x hpos]
    positivity
  have hmono : StrictMonoOn cubicResidual (Set.Icc 0 D) :=
    strictMonoOn_of_deriv_pos (convex_Icc 0 D) hcont hderiv
  have hmem0 : (0 : ℝ) ∈ Set.Icc 0 D := by constructor <;> linarith
  have hmemD : D ∈ Set.Icc 0 D := by constructor <;> linarith
  have hlt := hmono hmem0 hmemD h0
  simp [cubicResidual, U] at hlt
  simp only [U]
  linarith

/-! ## 4. The a0-line as a special-relativistic mass shell -/

/-- If `g_obs = (a0/2) sinh u` and `g_bar = (a0/2)(cosh u - 1)`, then the a0-line
`g_obs^2 - g_bar^2 = a0 g_bar` holds exactly. -/
theorem a0_line_param (a0 u : ℝ) :
    ((a0 / 2) * Real.sinh u) ^ 2 - ((a0 / 2) * (Real.cosh u - 1)) ^ 2
      = a0 * ((a0 / 2) * (Real.cosh u - 1)) := by
  have hs := Real.sinh_sq u
  have hc := Real.cosh_sq u
  have hzero : Real.sinh u ^ 2 - Real.cosh u ^ 2 + 1 = 0 := by linarith
  have hfac : ((a0 / 2) * Real.sinh u) ^ 2 - ((a0 / 2) * (Real.cosh u - 1)) ^ 2
      - a0 * ((a0 / 2) * (Real.cosh u - 1))
      = (a0 ^ 2 / 4) * (Real.sinh u ^ 2 - Real.cosh u ^ 2 + 1) := by ring
  have hfac' : ((a0 / 2) * Real.sinh u) ^ 2 - ((a0 / 2) * (Real.cosh u - 1)) ^ 2
      - a0 * ((a0 / 2) * (Real.cosh u - 1)) = 0 := by rw [hfac, hzero]; ring
  linarith

/-- The same curve as the mass shell `(g_bar + a0/2)^2 - g_obs^2 = (a0/2)^2`. -/
theorem a0_line_mass_shell (a0 u : ℝ) :
    (((a0 / 2) * (Real.cosh u - 1)) + a0 / 2) ^ 2 - ((a0 / 2) * Real.sinh u) ^ 2
      = (a0 / 2) ^ 2 := by
  have hs := Real.sinh_sq u
  have hc := Real.cosh_sq u
  have hzero : Real.cosh u ^ 2 - Real.sinh u ^ 2 - 1 = 0 := by linarith
  have hfac : (((a0 / 2) * (Real.cosh u - 1)) + a0 / 2) ^ 2
      - ((a0 / 2) * Real.sinh u) ^ 2 - (a0 / 2) ^ 2
      = (a0 ^ 2 / 4) * (Real.cosh u ^ 2 - Real.sinh u ^ 2 - 1) := by ring
  have hfac' : (((a0 / 2) * (Real.cosh u - 1)) + a0 / 2) ^ 2
      - ((a0 / 2) * Real.sinh u) ^ 2 - (a0 / 2) ^ 2 = 0 := by rw [hfac, hzero]; ring
  linarith

/-! ## 5. The two-channel mixing integral -/

/-- `(x^2)^(1/2 + 1) = x^3` for `x > 0`. -/
lemma sq_rpow_three_halves (x : ℝ) (hx : 0 < x) :
    (x ^ 2) ^ ((1 / 2 : ℝ) + 1) = x ^ 3 := by
  have hx2 : (0 : ℝ) < x ^ 2 := by positivity
  rw [Real.rpow_add hx2]
  have hsqrt : (x ^ 2) ^ (1 / 2 : ℝ) = x := by
    rw [← Real.sqrt_eq_rpow, Real.sqrt_sq (le_of_lt hx)]
  rw [hsqrt, Real.rpow_one]
  ring

/-- The substitution gives `∫_0^1 sqrt(b²(1-t)+g²t) dt = (2/3)(g³-b³)/(g²-b²)`. -/
lemma integral_sqrt_affine (b g : ℝ) (hb : 0 < b) (hg : 0 < g)
    (hc : g ^ 2 - b ^ 2 ≠ 0) :
    ∫ t in (0 : ℝ)..1, Real.sqrt (b ^ 2 * (1 - t) + g ^ 2 * t)
      = (2 / 3) * (g ^ 3 - b ^ 3) / (g ^ 2 - b ^ 2) := by
  have hsub : ∫ t in (0 : ℝ)..1, Real.sqrt (b ^ 2 * (1 - t) + g ^ 2 * t)
      = (1 / (g ^ 2 - b ^ 2)) * ∫ y in (b ^ 2)..(g ^ 2), Real.sqrt y := by
    have h := intervalIntegral.mul_integral_comp_add_mul (a := (0 : ℝ)) (b := (1 : ℝ))
      (f := Real.sqrt) (g ^ 2 - b ^ 2) (b ^ 2)
    have h' : (g ^ 2 - b ^ 2) * ∫ t in (0 : ℝ)..1,
        Real.sqrt (b ^ 2 + (g ^ 2 - b ^ 2) * t) = ∫ y in (b ^ 2)..(g ^ 2), Real.sqrt y := by
      simpa using h
    have hfun : (fun t : ℝ => Real.sqrt (b ^ 2 * (1 - t) + g ^ 2 * t))
        = (fun t : ℝ => Real.sqrt (b ^ 2 + (g ^ 2 - b ^ 2) * t)) := by
      funext t; ring_nf
    rw [hfun, ← h']
    field_simp [hc]
  have hInt : ∫ y in (b ^ 2)..(g ^ 2), Real.sqrt y
      = (2 / 3) * (g ^ 3 - b ^ 3) := by
    have hsqrt : Set.EqOn (fun y : ℝ => Real.sqrt y) (fun y : ℝ => y ^ (1 / 2 : ℝ))
        (Set.uIcc (b ^ 2) (g ^ 2)) := by
      intro y hy; simpa using Real.sqrt_eq_rpow y
    rw [intervalIntegral.integral_congr hsqrt]
    rw [integral_rpow (a := b ^ 2) (b := g ^ 2) (r := (1 / 2 : ℝ)) (Or.inl (by norm_num))]
    rw [sq_rpow_three_halves g hg, sq_rpow_three_halves b hb]
    norm_num
    ring
  rw [hsub, hInt]
  field_simp [hc]

/-- The exact integral behind the lossless two-channel mixing model:
`(3/2) ∫_0^1 sqrt(b^2 (1-t) + g^2 t) dt - b = g^2/(g+b)` for `b,g>0`. -/
theorem mixing_integral (b g : ℝ) (hb : 0 < b) (hg : 0 < g) :
    (3 / 2) * (∫ t in (0 : ℝ)..1, Real.sqrt (b ^ 2 * (1 - t) + g ^ 2 * t)) - b
      = g ^ 2 / (g + b) := by
  by_cases hgb : g = b
  · subst g
    have hconst : (fun t : ℝ => Real.sqrt (b ^ 2 * (1 - t) + b ^ 2 * t))
        = fun _ : ℝ => b := by
      funext t
      have : b ^ 2 * (1 - t) + b ^ 2 * t = b ^ 2 := by ring
      rw [this, Real.sqrt_sq (le_of_lt hb)]
    rw [hconst, intervalIntegral.integral_const, sub_zero]
    simp
    field_simp [hb.ne']
    ring
  · have hc : g ^ 2 - b ^ 2 ≠ 0 := by
      have h1 : g - b ≠ 0 := sub_ne_zero.mpr hgb
      have h2 : g + b ≠ 0 := by positivity
      have hmul := mul_ne_zero h1 h2
      have hfactor : g ^ 2 - b ^ 2 = (g - b) * (g + b) := by ring
      rw [hfactor]
      exact hmul
    rw [integral_sqrt_affine b g hb hg hc]
    have hgb2 : g + b ≠ 0 := by positivity
    field_simp [hc, hgb2]
    ring

/-! ## 6. A finite counterexample to greedy single-bit halo transfer -/

/-- Four sites; labels `false/true` = halo 0/1; `H1 = 0,-3,-3,0`; interface cost J=2. -/
def H1 : Fin 4 → ℤ := ![0, -3, -3, 0]

/-- The 1D assignment energy with coupling J=2. -/
def Fpot : (Fin 4 → Bool) → ℤ := fun s =>
  (∑ i : Fin 4, if s i then H1 i else 0) +
    2 * (∑ i : Fin 3, if s i.castSucc ≠ s i.succ then 1 else 0)

/-- The all-0 state. -/
def zeroState : Fin 4 → Bool := fun _ => false

/-- The middle block state: true on sites 1 and 2. -/
def blockState : Fin 4 → Bool := fun i => i = 1 ∨ i = 2

theorem block_lower : Fpot blockState < Fpot zeroState := by
  decide

theorem no_single_flip_lowers :
    ∀ i : Fin 4, Fpot (fun j => if j = i then true else false) > Fpot zeroState := by
  decide

/-- A state of lower energy exists, but greedy single-bit descent from all-0 cannot
reach it (the arithmetic core of Door D-05). -/
theorem greedy_counterexample :
    Fpot blockState < Fpot zeroState ∧
      ∀ i : Fin 4, Fpot (fun j => if j = i then true else false) > Fpot zeroState :=
  ⟨block_lower, no_single_flip_lowers⟩

/-! ## 7. The eps normalisation -/

/-- The law with the regularisation `eps`: `g_N = g^2/(a0+g) - eps g`. -/
noncomputable def gN (a0 g eps : ℝ) : ℝ := g ^ 2 / (a0 + g) - eps * g

/-- Exact ratio: `g_N/g = (1 - eps) - a0/(a0+g)`; the large-g limit is `1 - eps`,
the renormalisation `G_eff = G/(1-eps)` of audit F-05. -/
theorem gN_ratio (a0 g eps : ℝ) (hg : 0 < g) (hsum : a0 + g ≠ 0) :
    gN a0 g eps / g = (1 - eps) - a0 / (a0 + g) := by
  unfold gN
  field_simp [hg.ne', hsum]
  ring

/-- As `g -> atTop` with fixed `a0`, `g_N/g -> 1 - eps`. -/
theorem tendsto_gN_ratio (a0 eps : ℝ) :
    Filter.Tendsto (fun g : ℝ => gN a0 g eps / g) Filter.atTop (nhds (1 - eps)) := by
  have h1 : Filter.Tendsto (fun g : ℝ => a0 / (a0 + g)) Filter.atTop (nhds 0) := by
    have h0 : Filter.Tendsto (fun g : ℝ => a0 + g) Filter.atTop Filter.atTop :=
      Filter.tendsto_atTop_add_const_left atTop a0 Filter.tendsto_id
    exact Filter.Tendsto.div_atTop tendsto_const_nhds h0
  have h2 : Filter.Tendsto (fun g : ℝ => (1 - eps) - a0 / (a0 + g)) Filter.atTop
      (nhds (1 - eps)) := by
    have hc : Filter.Tendsto (fun _ : ℝ => (1 - eps)) Filter.atTop (nhds (1 - eps)) :=
      tendsto_const_nhds
    have := hc.sub h1
    simpa using this
  refine Filter.Tendsto.congr' ?_ h2
  filter_upwards [Filter.eventually_gt_atTop (max 0 (-a0))] with g hg
  have hg0 : 0 < g := lt_of_le_of_lt (le_max_left _ _) hg
  have hsum : a0 + g ≠ 0 := by
    have h1' : -a0 < g := lt_of_le_of_lt (le_max_right _ _) hg
    have : 0 < a0 + g := by linarith
    exact ne_of_gt this
  exact (gN_ratio a0 g eps hg0 hsum).symm

/-! ## 8. The kappa = 1/2 arithmetic (conditional on the moment and Friedmann) -/

/-- If the Friedmann density gives `H^2 = 8 pi G rho / 3`, then the record's
`a0 = c H / Z` with `Z = 2 sqrt(8 pi / 3)` equals `(1/2) c sqrt(G rho)`: the
`kappa = 1/2` is the same constant as `Z = 2 sqrt(8 pi / 3)`. -/
theorem a0_from_friedmann (c G rho : ℝ) (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho) :
    let H := Real.sqrt (8 * Real.pi * G * rho / 3)
    c * H / (2 * Real.sqrt (8 * Real.pi / 3)) = (1 / 2) * c * Real.sqrt (G * rho) := by
  intro H
  have hpos : 0 < 8 * Real.pi / 3 := by positivity
  have ha : 8 * Real.pi * G * rho / 3 = (8 * Real.pi / 3) * (G * rho) := by ring
  have hH : H = Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho) := by
    simp only [H]
    rw [ha, Real.sqrt_mul (le_of_lt hpos)]
  rw [hH]
  have hs : Real.sqrt (8 * Real.pi / 3) ≠ 0 := by positivity
  field_simp [hs]

/-- The Gaussian moment of the two-channel model is
`E|A| = b sqrt(8/(3 pi))` for a 3-vector with per-component variance `b^2/3`.
If that is identified with `c H / (2 pi)`, then `b = c H / Z` with
`Z = 2 sqrt(8 pi / 3)`; the step is conditional on the identification. -/
theorem kappa_half_from_moment (H b : ℝ) (hH : 0 < H) (_hb : 0 < b)
    (hm : b * Real.sqrt (8 / (3 * Real.pi)) = H / (2 * Real.pi)) :
    b = H / (2 * Real.sqrt (8 * Real.pi / 3)) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hs : Real.sqrt (8 / (3 * Real.pi)) ≠ 0 := by positivity
  have ht : Real.sqrt (8 * Real.pi / 3) = Real.pi * Real.sqrt (8 / (3 * Real.pi)) := by
    have hsq : (Real.sqrt (8 * Real.pi / 3)) ^ 2
        = (Real.pi * Real.sqrt (8 / (3 * Real.pi))) ^ 2 := by
      rw [Real.sq_sqrt (by positivity), mul_pow, Real.sq_sqrt (by positivity)]
      field_simp [hpi.ne']
    have h1 : 0 ≤ Real.sqrt (8 * Real.pi / 3) := Real.sqrt_nonneg _
    have h2 : 0 ≤ Real.pi * Real.sqrt (8 / (3 * Real.pi)) := by positivity
    nlinarith [hsq]
  rw [ht]
  have hb' : b = H / (2 * Real.pi * Real.sqrt (8 / (3 * Real.pi))) := by
    field_simp [hpi.ne', hs] at hm
    field_simp [hpi.ne', hs]
    ring_nf at hm ⊢
    linarith
  rw [hb']
  field_simp [hpi.ne', hs]

end Z1214
