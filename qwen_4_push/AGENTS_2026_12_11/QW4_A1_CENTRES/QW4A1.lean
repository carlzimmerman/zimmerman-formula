/-
# QW4A1 — the algebraic core of the QW4_A1_CENTRES no-gos

Carl's decision context: Claude A1 (`qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md`, 2e87fa3096),
the missing mass in massive centres. Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Statements frozen in `QW4A1_STATEMENTS_FROZEN.txt` (addendum A1, commit 68ce4d20cb) before any proof existed.
The objects are the record's own: `Lmu`, `Qf`, `Sg`, `det4`, `M4` from `BHS1.Variations` (namespace `BHS1.A6`),
imported unedited.

What this file is for, and what it is not:
* L1-L3 bound the clock's density slot of (A), mu^2 (Q-1)^2/(2K), on the record's own `Lmu`, at the saturation
  value and at the well value Q = 1/(1+Phi). The numbers that decide the clock class are supplied by the lane's
  script `a1_numbers.py`; this file certifies the algebra they rest on.
* L4 makes the well normalisation exact.
* L5-L7 are the algebraic core of the ordering no-go: a mechanism whose amplitude is a monotone function of a
  variable that is monotone in radius cannot take a larger value at a smaller radius (L6), nor a smaller value at
  a larger radius under an antitone key (L7). The record's measured pairs are supplied by the script.
* L8 is the step from a pointwise density bound to an enclosed-mass bound.
-/

import BHS1.Variations

set_option linter.unusedVariables false

namespace QW4A1

open scoped BigOperators
open BHS1.A6

/-! ## The well factor (L4, stated first because L3 rewrites with it) -/

/-- L4: at the well value Q = 1/(1+Phi) the displacement Q - 1 is exactly -Phi/(1+Phi). -/
theorem wellFactor (Phi : ℝ) (hP : 1 + Phi ≠ 0) :
    (1 / (1 + Phi) - 1) ^ 2 = Phi ^ 2 / (1 + Phi) ^ 2 := by
  field_simp
  ring

/-! ## The clock slot of action (A) -/

/-- L1: the clock's density slot is nonnegative on a Lorentzian chart. -/
theorem clockSlot_nonneg (mu K : ℝ) (G : M4) (T : Fin 4 → ℝ)
    (hK : 0 < K) (hd : det4 G < 0) :
    0 ≤ Lmu mu K G T := by
  have hdet : 0 < -det4 G := by linarith
  have hS : 0 ≤ Sg G := by
    rw [Sg]
    exact inv_nonneg.mpr (Real.sqrt_nonneg _)
  rw [Lmu]
  exact mul_nonneg hS (div_nonneg (mul_nonneg (sq_nonneg mu) (sq_nonneg _)) (by linarith))

/-- L2: the saturation bound. For 0 < Q <= 1 the slot is at most Sg * mu^2/(2K).
This is the most generous bound any configuration can give, and no potential well attains it. -/
theorem clockSlot_saturation (mu K : ℝ) (G : M4) (T : Fin 4 → ℝ)
    (hK : 0 < K) (hd : det4 G < 0) (hQ0 : 0 < Qf G T) (hQ1 : Qf G T ≤ 1) :
    Lmu mu K G T ≤ Sg G * (mu ^ 2 / (2 * K)) := by
  have hdet : 0 < -det4 G := by linarith
  have hS : 0 ≤ Sg G := by
    rw [Sg]; exact inv_nonneg.mpr (Real.sqrt_nonneg _)
  have hsq : (Qf G T - 1) ^ 2 ≤ 1 := by
    have hprod : 0 ≤ Qf G T * (2 - Qf G T) :=
      mul_nonneg (le_of_lt hQ0) (by linarith)
    nlinarith
  rw [Lmu]
  refine mul_le_mul_of_nonneg_left ?_ hS
  rw [div_le_div_iff_of_pos_right (by linarith : (0:ℝ) < 2 * K)]
  nlinarith [sq_nonneg mu, hsq, mul_nonneg (sq_nonneg mu) (sub_nonneg.mpr hsq)]

/-- L3: at the well value Q = 1/(1+Phi) the slot is exactly mu^2 Phi^2/(2K(1+Phi)^2). -/
theorem clockSlot_well (mu K Phi : ℝ) (G : M4) (T : Fin 4 → ℝ)
    (hK : 0 < K) (hd : det4 G < 0) (hP : 1 + Phi ≠ 0) (hQ : Qf G T = 1 / (1 + Phi)) :
    Lmu mu K G T = Sg G * (mu ^ 2 * Phi ^ 2 / (2 * K * (1 + Phi) ^ 2)) := by
  rw [Lmu, hQ, wellFactor Phi hP]
  congr 1
  field_simp

/-! ## The ordering core of the monotone-key no-go -/

/-- L5: mu * r is monotone in r for mu > 0. This is the only radial dependence the action's
mu-length can have; it is strictly increasing. -/
theorem mu_r_monotone (mu : ℝ) (hmu : 0 < mu) :
    Monotone (fun r : ℝ => mu * r) := by
  intro r s hrs
  exact mul_le_mul_of_nonneg_left hrs (le_of_lt hmu)

/-- L6: no monotone key can hold a larger value at a smaller radius. -/
theorem no_monotone_key (r1 r2 R1 R2 : ℝ) (h12 : r1 ≤ r2) (hR : R2 < R1) :
    ¬ ∃ f : ℝ → ℝ, Monotone f ∧ f r1 = R1 ∧ f r2 = R2 := by
  rintro ⟨f, hf, h1, h2⟩
  have h := hf h12
  linarith

/-- L7: no antitone key can hold a larger value at a larger radius. -/
theorem no_antitone_key (r1 r2 R1 R2 : ℝ) (h12 : r1 ≤ r2) (hR : R1 < R2) :
    ¬ ∃ f : ℝ → ℝ, Antitone f ∧ f r1 = R1 ∧ f r2 = R2 := by
  rintro ⟨f, hf, h1, h2⟩
  have h := hf h12
  linarith

/-! ## From a density bound to an enclosed-mass bound -/

/-- L8: a pointwise density ceiling bounds the enclosed mass of a shell decomposition. -/
theorem clockMass_le {ι : Type*} (s : Finset ι) (w rho : ι → ℝ) (rhoMax : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h1 : ∀ i ∈ s, 0 ≤ rho i) (h2 : ∀ i ∈ s, rho i ≤ rhoMax) :
    ∑ i ∈ s, w i * rho i ≤ rhoMax * ∑ i ∈ s, w i := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum (fun i hi => ?_)
  calc w i * rho i ≤ w i * rhoMax := mul_le_mul_of_nonneg_left (h2 i hi) (hw i hi)
    _ = rhoMax * w i := by ring

/-! ## Non-vacuity witnesses -/

/-- A Lorentzian chart with one negative time slot. -/
def Dw : M4 := fun i j => if i = 0 ∧ j = 0 then -1 else if i = j then 1 else 0

/-- A clock one-form with Q = 1/2 on `Dw`. -/
noncomputable def Vw : Fin 4 → ℝ := fun a => if a = 0 then 1 / 2 else 0

/-- W1: `Dw` is Lorentzian, `Vw` gives Q = 1/2, and L2's inequality is STRICT there (not 0 <= 0). -/
theorem clockSlot_witness :
    det4 Dw < 0 ∧ Qf Dw Vw = 1 / 2 ∧
    Lmu 1 1 Dw Vw < Sg Dw * (1 ^ 2 / (2 * 1)) := by
  have hdet : det4 Dw = -1 := by simp [det4, Dw]
  have hsum : (∑ a, ∑ b, Dw a b * Vw a * Vw b) = -1 / 4 := by
    rw [Fin.sum_univ_four]
    simp only [Fin.sum_univ_four]
    simp [Dw, Vw]
    norm_num
  have hQ : Qf Dw Vw = 1 / 2 := by
    rw [Qf, hsum]
    norm_num
  have hSg : Sg Dw = 1 := by
    rw [Sg, hdet]
    norm_num
  refine ⟨by rw [hdet]; norm_num, hQ, ?_⟩
  rw [Lmu, hQ, hSg]
  norm_num

/-- W2: the well factor at Phi = -1/2, Q = 2, where both sides are 1 and Q - 1 = 1. -/
theorem wellFactor_witness :
    (1 / (1 + (-1 / 2 : ℝ)) - 1) ^ 2 = (-1 / 2 : ℝ) ^ 2 / (1 + (-1 / 2)) ^ 2 ∧
    (1 / (1 + (-1 / 2 : ℝ)) = 2) := by
  constructor <;> norm_num

/-- W3: L6's excluded object is non-trivial (two distinct values at two radii). -/
theorem no_monotone_key_witness :
    ¬ ∃ f : ℝ → ℝ, Monotone f ∧ f 0 = 2 ∧ f 1 = 1 :=
  no_monotone_key 0 1 2 1 (by norm_num) (by norm_num)

/-- W4: L7's excluded object, the mirror pair. -/
theorem no_antitone_key_witness :
    ¬ ∃ f : ℝ → ℝ, Antitone f ∧ f 0 = 1 ∧ f 1 = 2 :=
  no_antitone_key 0 1 1 2 (by norm_num) (by norm_num)

/-- W5: L8 at two shells, where the bound is strict (2 < 3). -/
theorem clockMass_witness :
    (∑ i ∈ ({0, 1} : Finset ℕ), (fun i => if i = 0 then (1:ℝ) else 2) i *
        (fun i => if i = 0 then (1/2:ℝ) else 3/4) i) <
      1 * ∑ i ∈ ({0, 1} : Finset ℕ), (fun i => if i = 0 then (1:ℝ) else 2) i := by
  norm_num

/-! ## The main statements bite -/

/-- The main statements are not the constant `0 = 0`: L2 is strict on W1's chart and L6 rules out an
object that exists in form. -/
theorem main_statements_bite :
    (Lmu 1 1 Dw Vw < Sg Dw * (1 ^ 2 / (2 * 1))) ∧
    (¬ ∃ f : ℝ → ℝ, Monotone f ∧ f 0 = 2 ∧ f 1 = 1) := by
  exact ⟨clockSlot_witness.2.2, no_monotone_key_witness⟩

end QW4A1
