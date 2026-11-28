/-
CIA1: Lean statements for the rules of the post hoc aperture and window search (FROZEN_CRITERIA.md, c99f30e86b;
AMENDMENT_A1.md, c0d1e01665) and for the arithmetic of the numbers its runs printed. They certify logic and arithmetic,
not the physics, not the data, and no label's meaning.

  ul_ge_three_sigma, ul_ge_flux : the conservative limit max(S,0) + 3 sigma is never below 3 sigma nor below S + 3 sigma.
  ul_primary                    : the primary cell's printed limit, 0.2846 and 0.1183 give 0.6395.
  p_run1, p_run2, p_a1          : (1 + k)/(1 + N) for 16 of 196, 0 of 196 and 0 of 980 positions.
  run1_no_candidate, run2_strong, a1_keeps : the label rule p <= 0.01 (and S/N >= 5 for STRONG) on those numbers.
  cand_cell_above_five, primary_below_five, modeE_above_five, halves_above_two : printed S and sigma, in multiplied form.
  weakened_of_any               : SURVIVES needs all four checks.
  not_confirmed_of_low          : the CO(7-6) rule needs S/N >= 3 on both lattices.
  gbar_invariant, gobs_scales   : rescaling distances by lam (masses by lam^2, lengths by lam) leaves g_bar and divides g_obs by lam.
  implied_a0                    : the law g_N (g + a0) = g^2 gives a0 g_N = g (g - g_N).

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace CIA1

def ul (S sig : ℝ) : ℝ := max S 0 + 3 * sig

theorem ul_ge_three_sigma (S sig : ℝ) : 3 * sig ≤ ul S sig := by
  unfold ul; have h := le_max_right S 0; linarith

theorem ul_ge_flux (S sig : ℝ) : S + 3 * sig ≤ ul S sig := by
  unfold ul; have h := le_max_left S 0; linarith

theorem ul_primary : ul 0.2846 0.1183 = 0.6395 := by
  unfold ul; rw [max_eq_left (by norm_num)]; norm_num

def pglobal (k N : ℚ) : ℚ := (1 + k) / (1 + N)

theorem p_run1 : pglobal 16 196 = 17 / 197 := by unfold pglobal; norm_num
theorem p_run2 : pglobal 0 196 = 1 / 197 := by unfold pglobal; norm_num
theorem p_a1 : pglobal 0 980 = 1 / 981 := by unfold pglobal; norm_num

def candidate (p : ℚ) : Prop := p ≤ 1 / 100
def strong (p : ℚ) (T : ℚ) : Prop := p ≤ 1 / 100 ∧ 5 ≤ T

theorem run1_no_candidate : ¬ candidate (pglobal 16 196) := by unfold candidate pglobal; norm_num
theorem run2_strong : strong (pglobal 0 196) 5.88 := by unfold strong pglobal; constructor <;> norm_num
theorem a1_keeps : strong (pglobal 0 980) 6.27 := by unfold strong pglobal; constructor <;> norm_num

theorem cand_cell_above_five : 5 * 0.0372 ≤ (0.2186 : ℝ) := by norm_num
theorem primary_below_five : (0.2846 : ℝ) < 5 * 0.1183 := by norm_num
theorem modeE_above_five : 5 * 0.0362 ≤ (0.1917 : ℝ) := by norm_num
theorem halves_above_two : 2 * 0.0234 ≤ (0.0623 : ℝ) ∧ 2 * 0.0244 ≤ (0.1295 : ℝ) := by constructor <;> norm_num

def survives (a11 a13 a14 a15 : Prop) : Prop := a11 ∧ a13 ∧ a14 ∧ a15

theorem weakened_of_any (a b c d : Prop) (h : ¬ a ∨ ¬ b ∨ ¬ c ∨ ¬ d) : ¬ survives a b c d := by
  rintro ⟨ha, hb, hc, hd⟩
  rcases h with h | h | h | h
  · exact h ha
  · exact h hb
  · exact h hc
  · exact h hd

def confirmed (sn1 sn2 : ℝ) : Prop := 3 ≤ sn1 ∧ 3 ≤ sn2

theorem not_confirmed_of_low (a b : ℝ) (h : a < 3 ∨ b < 3) : ¬ confirmed a b := by
  rintro ⟨h1, h2⟩
  rcases h with h | h <;> linarith

theorem gbar_invariant (M R lam g : ℝ) (h : g * R ^ 2 = M) : g * (lam * R) ^ 2 = lam ^ 2 * M := by
  rw [← h]; ring

theorem gobs_scales (V R lam g g' : ℝ) (h : g * R = V ^ 2) (h2 : g' * lam = g) : g' * (lam * R) = V ^ 2 := by
  rw [← h, ← h2]; ring

theorem implied_a0 (g gN a0 : ℝ) (h : gN * (g + a0) = g ^ 2) : a0 * gN = g * (g - gN) := by
  linear_combination h

end CIA1
