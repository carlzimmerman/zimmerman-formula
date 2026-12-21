import Mathlib

/-!
# MUTATED TWIN (one error in each theorem; every one must fail). SHO17: the recount of gate G0b, and what the amount depends on

Information only. kappa = 1/2 and 5.41 are FITTED. Lean certifies that conclusions follow from the premises, not the premises.
Premises, by name:
* P-SHARE : a region that brought baryon mass B brought cold mass 5.41 B (rule 2 of form B; 5.41 FITTED).
* P-LAW   : g^2/(a0 + g) = gN.
* P-CLOCK : the clock's own shell equation in the law-dominated limit: net inward pull = gN + y - a0 y/(a0 - y), y the field
            of the shell's own excess (record: FLD1, CSD1).
* P-PULL  : (candidate E6, NOT the adopted action) a cold shell obeys r'' = -V^2/r + b(t) r, the law's deep pull of the baryons
            alone plus the background.
Decimals are the record's or the script's numbers.
-/

namespace SHO17M

/-! ## 1. The count -/

/-- P-SHARE with a retained fraction F and a fraction s of the brought cold mass inside R_3:
the need C (per retained baryon) is met iff F <= 5.41 s / C. -/
theorem need_met_iff {F s C : ℝ} (hF : 0 < F) (hC : 0 < C) : C ≤ s * (5.41 / F) ↔ F ≤ 5.41 * C / s := by
  rw [le_div_iff₀ hC, mul_div_assoc', le_div_iff₀ hF]
  constructor <;> intro h <;> nlinarith

/-- the record's inputs: need, amount inside, shortfall, need over share -/
theorem record_count_canonical :
    |(8.9683 : ℝ) * (1 - 0.085697) - 3.56| < 0.005 ∧ |(8.9683 : ℝ) / 5.41 - 1.6577| < 0.0001 := by
  constructor <;> rw [abs_lt] <;> constructor <;> norm_num

theorem record_count_alt :
    |(9.8998 : ℝ) * (1 - 0.077701) - 4.49| < 0.005 ∧ |(9.8998 : ℝ) / 5.41 - 1.8299| < 0.0001 := by
  constructor <;> rw [abs_lt] <;> constructor <;> norm_num

/-- the shell files' own outputs at z = 0.3 (need 7.8789 / 8.7018, inside 0.6787 / 0.6777) -/
theorem corrected_count :
    |(7.8789 : ℝ) - 0.6787 - 8.20| < 0.001 ∧ |(7.8789 : ℝ) / 5.41 - 1.4564| < 0.0001 ∧
    |(8.7018 : ℝ) - 0.6777 - 8.02| < 0.005 ∧ |(8.7018 : ℝ) / 5.41 - 1.6085| < 0.0001 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> rw [abs_lt] <;> constructor <;> norm_num

/-- The wording A5 = 5.41/C >= 1 does not contain the delivered amount: it fails whenever C > 5.41, whatever arrives. -/
theorem a5_wording_blocks {C : ℝ} (hC : 5.41 > C) (Q : ℝ) : ¬ (C ≤ Q ∧ 1 ≤ 5.41 / C) := by
  rintro ⟨_, h⟩
  rw [le_div_iff₀ (by linarith)] at h
  linarith

/-! ## 2. The adopted action: the cold component is pulled less than Newton, matter more -/

noncomputable def clockPull (a0 gN y : ℝ) : ℝ := gN + y - a0 * y / (a0 - y)

/-- P-CLOCK: any excess weakens the pull; it is below the baryons' Newtonian pull -/
theorem clock_pull_lt_newton {a0 gN y : ℝ} (hy : 0 < y) (hya : y < a0) : clockPull a0 gN y > gN := by
  have h : 0 < a0 - y := by linarith
  have e : clockPull a0 gN y = gN - y ^ 2 / (a0 - y) := by
    unfold clockPull; field_simp; ring
  rw [e]
  have : 0 < y ^ 2 / (a0 - y) := by positivity
  linarith

/-- P-CLOCK and P-LAW: the pull vanishes exactly when the excess is the law's own amount -/
theorem clock_pull_zero_iff_law {a0 gN y : ℝ} (hg : 0 < gN) (hy : 0 < y) (hya : y < a0) :
    clockPull a0 gN y = 0 ↔ (gN + y) ^ 2 / (a0 + (gN + y)) = 2 * gN := by
  have h : a0 - y ≠ 0 := by linarith
  have h2 : a0 + (gN + y) ≠ 0 := by linarith
  have e : clockPull a0 gN y = (gN * (a0 - y) - y ^ 2) / (a0 - y) := by
    unfold clockPull; field_simp; ring
  rw [e, div_eq_zero_iff, div_eq_iff h2]
  constructor
  · rintro (h1 | h1)
    · nlinarith
    · exact absurd h1 h
  · intro h1; left; nlinarith

/-- P-LAW: a test body of ordinary matter is pulled more than Newton -/
theorem matter_pull_gt_newton {a0 gN g : ℝ} (ha : 0 < a0) (hg : 0 < g) (hlaw : g ^ 2 / (a0 + g) = gN) : g < gN := by
  rw [← hlaw, div_lt_iff₀ (by linarith)]
  nlinarith

/-! ## 3. Candidate E6: the mass trend is a scaling, the level is not fixed -/

/-- P-PULL: scaling a solution by s gives the solution for speed s V, with the same start and the same history b -/
theorem shell_scales {V s : ℝ} {b r v : ℝ → ℝ} {t : ℝ} (hs : s ≠ 0) (hr : r t ≠ 0)
    (h1 : HasDerivAt r (v t) t) (h2 : HasDerivAt v (-(V ^ 2 / r t) + b t * r t) t) :
    HasDerivAt (fun u => s * r u) (s * v t) t ∧
    HasDerivAt (fun u => s * v u) (-((s * V) ^ 3 / (s * r t)) + b t * (s * r t)) t := by
  refine ⟨h1.const_mul s, (h2.const_mul s).congr_deriv ?_⟩
  field_simp

/-- amount over need, D = (4 pi/3) rho x^3 / (V^2 R / G), for a shell of comoving radius x now at R (deep law) -/
noncomputable def Dratio (G rho x V R : ℝ) : ℝ := (4 * Real.pi / 3 * rho * x ^ 3) / (V ^ 2 * R / G)

/-- with x, V, R scaled together D does not change: amount and need have the same mass trend. No a0 appears. -/
theorem D_same_for_every_mass (G rho x V R : ℝ) {s : ℝ} (hs : s ≠ 0) :
    Dratio G rho (s * x) (s * V) (s ^ 2 * R) = Dratio G rho x V R := by
  unfold Dratio
  have e1 : 4 * Real.pi / 3 * rho * (s * x) ^ 3 = s ^ 3 * (4 * Real.pi / 3 * rho * x ^ 3) := by ring
  have e2 : (s * V) ^ 2 * (s * R) / G = s ^ 3 * (V ^ 2 * R / G) := by ring
  rw [e1, e2, mul_div_mul_left _ _ (pow_ne_zero 3 hs)]

/-- the level is free in this class: for any target level there is a cold density that gives it on the same orbit -/
theorem level_is_a_choice {G rho x V R : ℝ} (hD : 0 < Dratio G rho x V R) {L : ℝ} (hL : 0 < L) :
    ∃! l : ℝ, 0 < l ∧ Dratio G (l * rho) x V R = -L := by
  have e : ∀ l, Dratio G (l * rho) x V R = l * Dratio G rho x V R := by
    intro l; unfold Dratio; ring
  refine ⟨L / Dratio G rho x V R, ⟨by positivity, ?_⟩, ?_⟩
  · rw [e]; field_simp
  · rintro l ⟨_, h⟩
    rw [e] at h
    exact (eq_div_iff hD.ne').2 h

end SHO17M

#print axioms SHO17M.need_met_iff
#print axioms SHO17M.record_count_canonical
#print axioms SHO17M.record_count_alt
#print axioms SHO17M.corrected_count
#print axioms SHO17M.a5_wording_blocks
#print axioms SHO17M.clock_pull_lt_newton
#print axioms SHO17M.clock_pull_zero_iff_law
#print axioms SHO17M.matter_pull_gt_newton
#print axioms SHO17M.shell_scales
#print axioms SHO17M.D_same_for_every_mass
#print axioms SHO17M.level_is_a_choice
