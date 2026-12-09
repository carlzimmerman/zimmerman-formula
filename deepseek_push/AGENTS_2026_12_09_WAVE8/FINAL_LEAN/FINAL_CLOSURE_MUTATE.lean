/-
FINAL_CLOSURE_MUTATE: the FALSE twin (must not compile).

Every headline expectation of FINAL_CLOSURE is flipped here: the record is claimed to be
11 / 4 / 2, the conditional table 12 / 3 / 2, the template's words to be fails, the 105's
contrast to be positive and its AUC to be above its bar, the q error to be below the
separation and the ratio below 3, the charge to be scale-covariant with lambda (not
lambda^2), the fixed-amplitude quartic to have c_s^2 = +3, G11a's residual to be inside
its 2 sigma line and its bin-1 gap above 3.9, and G13a's requirement to be below +12 %.
The file is the same certificate with those words changed; a green build would mean the
certificate is vacuous.

It certifies nothing.  Zero proof-term sorry (there are no proofs that close).  The point
is the exit code: 1.
-/

import Mathlib

namespace FinalClosureMutate

inductive Word where
  | passes
  | fails
  | undecided
  | ungraded
  | notEvaluable
  deriving DecidableEq, Repr

def tally (ws : List Word) : Nat × Nat × Nat × Nat × Nat :=
  ((ws.filter fun w => w == .passes).length,
   (ws.filter fun w => w == .fails).length,
   (ws.filter fun w => w == .undecided).length,
   (ws.filter fun w => w == .ungraded).length,
   (ws.filter fun w => w == .notEvaluable).length)

def rowsFormB : List Word :=
  [.fails, .passes, .fails, .passes, .passes, .passes, .passes, .passes, .passes,
   .passes, .fails, .fails, .passes, .fails, .passes, .undecided, .undecided]

def setWord : List Word → Nat → Word → List Word
  | [], _, _ => []
  | _ :: t, 0, w => w :: t
  | a :: t, n + 1, w => a :: setWord t n w

/-- FLIPPED: the record is claimed 11 / 4 / 2. -/
theorem formB_tally_mutant : tally rowsFormB = (11, 4, 2, 0, 0) := by decide

def rowsG2Template : List Word := setWord (setWord rowsFormB 2 .passes) 6 .passes

/-- FLIPPED: the conditional table is claimed 12 / 3 / 2. -/
theorem tally_G2_template_mutant : tally rowsG2Template = (12, 3, 2, 0, 0) := by decide

/-- FLIPPED: two passes are claimed to be worth two extra rows on form B. -/
theorem tally_of_two_passes_mutant (w2 w6 : Word) (h2 : w2 = .passes) (h6 : w6 = .passes) :
    tally (setWord (setWord rowsFormB 2 w2) 6 w6) = (12, 3, 2, 0, 0) := by
  rw [h2, h6]
  decide

noncomputable def deltaWB : ℝ := -13 / 1000
noncomputable def deltaWBLo : ℝ := -68 / 1000
noncomputable def deltaWBHi : ℝ := -5 / 1000
noncomputable def pal4Law : ℝ := 1

noncomputable def g2Word (delta : ℝ) : Word :=
  if deltaWBLo ≤ delta ∧ delta ≤ deltaWBHi then .passes else .fails

noncomputable def g6Word (s : ℝ) : Word :=
  if 98 / 100 ≤ s then .passes else .fails

/-- FLIPPED: the template's binary is claimed to fail. -/
theorem g2_template_word_mutant : g2Word deltaWB = .fails := by
  unfold g2Word deltaWBLo deltaWB deltaWBHi
  norm_num

/-- FLIPPED: Pal 4 is claimed to fail G6. -/
theorem g6_template_word_mutant : g6Word pal4Law = .fails := by
  unfold g6Word pal4Law
  norm_num

/-- FLIPPED: the band's ends are claimed reversed. -/
theorem wb_delta_in_band_mutant : deltaWBHi ≤ deltaWB ∧ deltaWB ≤ deltaWBLo := by
  unfold deltaWBLo deltaWB deltaWBHi
  constructor <;> norm_num

noncomputable def d105 : ℝ := -634 / 1000

/-- FLIPPED: the contrast is claimed to be 0.64 dex or more. -/
theorem d105_rounds_mutant : (64 / 100 : ℝ) ≤ -d105 := by
  unfold d105
  norm_num

/-- FLIPPED: the contrast is claimed positive. -/
theorem d105_sign_mutant : (0 : ℝ) < d105 := by
  unfold d105
  norm_num

noncomputable def aucFaint : ℝ := 714 / 1000
noncomputable def aucBar : ℝ := 95 / 100

/-- FLIPPED: the AUC is claimed above its bar. -/
theorem auc_mutant : aucBar < aucFaint := by
  unfold aucBar aucFaint
  norm_num

noncomputable def qErr : ℝ := 52 / 100
noncomputable def qSep : ℝ := 168 / 1000

/-- FLIPPED: the q error is claimed below the separation. -/
theorem q_error_below_separation_mutant : qErr < qSep := by
  unfold qErr qSep
  norm_num

/-- FLIPPED: the ratio is claimed below 3. -/
theorem q_error_ratio_mutant : qErr / qSep < (3 : ℝ) := by
  unfold qErr qSep
  norm_num

/-- FLIPPED: the charge is claimed to scale with lambda, not lambda^2. -/
theorem charge_scales_mutant (lam s w : ℝ) : (lam * s) ^ 2 * w = lam * (s ^ 2 * w) := by
  ring

/-- FLIPPED: the fixed-amplitude quartic is claimed to have c_s^2 = +3. -/
theorem quartic_cs2_mutant (mu beta s : ℝ) (hmu : mu ≠ 0) (hs : s ≠ 0)
    (h : mu ^ 2 * s + beta * s ^ 3 = 0) :
    3 * (beta * s ^ 2) / (3 * (beta * s ^ 2) + 4 * mu ^ 2) = 3 := by
  have h2 : s * (mu ^ 2 + beta * s ^ 2) = 0 := by
    have : s * (mu ^ 2 + beta * s ^ 2) = mu ^ 2 * s + beta * s ^ 3 := by ring
    rw [this]
    exact h
  have h3 : mu ^ 2 + beta * s ^ 2 = 0 := (mul_eq_zero.mp h2).resolve_left hs
  have h1 : beta * s ^ 2 = -(mu ^ 2) := by linarith
  rw [h1]
  have hden : 3 * -(mu ^ 2) + 4 * mu ^ 2 = mu ^ 2 := by ring
  rw [hden]
  field_simp

noncomputable def g11aNeed : ℝ := 142 / 1000
noncomputable def g11aSector : ℝ := 52 / 1000
noncomputable def g11aLine : ℝ := 46 / 1000

/-- FLIPPED: the residual is claimed inside the 2 sigma line. -/
theorem g11a_inside_line_mutant : g11aSector < g11aLine := by
  unfold g11aLine g11aSector
  norm_num

noncomputable def g11aBin1Ratio : ℝ := (378 / 100) / (1017 / 1000)

/-- FLIPPED: the bin-1 gap is claimed above 3.9. -/
theorem g11a_bin1_mutant : (39 / 10 : ℝ) < g11aBin1Ratio := by
  unfold g11aBin1Ratio
  norm_num

noncomputable def g13aPredKLC : ℝ := 1037557 / 1000000
noncomputable def g13aNeedKLC : ℝ := 1227902 / 1000000

/-- FLIPPED: the requirement is claimed below +12 %. -/
theorem g13a_need_mutant : g13aNeedKLC / g13aPredKLC < (1120 / 1000 : ℝ) := by
  unfold g13aNeedKLC g13aPredKLC
  norm_num

noncomputable def g13aDebtFactor : ℝ := 826 / 1000

/-- FLIPPED: the debt is claimed to be no debt at all. -/
theorem g13a_debt_mutant : (1 : ℝ) < 1 - g13aDebtFactor := by
  unfold g13aDebtFactor
  norm_num

/-- FLIPPED: the whole state, with the record claimed 11 / 4 / 2. -/
theorem final_state_mutant :
    tally rowsFormB = (11, 4, 2, 0, 0) ∧
    tally rowsG2Template = (12, 3, 2, 0, 0) ∧
    g2Word deltaWB = .fails ∧
    g6Word pal4Law = .fails := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · decide
  · decide
  · unfold g2Word deltaWBLo deltaWB deltaWBHi; norm_num
  · unfold g6Word pal4Law; norm_num

end FinalClosureMutate
