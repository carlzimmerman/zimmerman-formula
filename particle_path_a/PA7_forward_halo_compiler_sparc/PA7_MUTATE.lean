-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PA7 MUTATED copy (D none Z M-DM rms 0.1114 -> 0.0614); must fail to compile.
PA7 certificate: the threshold comparisons the half-A result rests on, numbers as printed in pa7_A.json (rounded to 4
decimals, rounding direction toward the line where it matters). Arithmetic only. kappa = 1/2 FITTED. Adopts nothing.
-/
import Mathlib

-- known answers: form B law-only full sample reproduces PA6 KA2a within 1e-6
theorem ka1 : |(0.0560465 : ℝ) - 0.056047| < 1e-6 ∧ |(0.0558259 : ℝ) - 0.055826| < 1e-6 := by
  constructor <;> rw [abs_lt] <;> constructor <;> norm_num

-- form B law-only on half A passes T2.SPARC on both footings (rms, U)
theorem formB_halfA : (0.0508 : ℝ) ≤ 0.0660 ∧ (0.0517 : ℝ) ≤ 0.0660 ∧ (0.50 : ℝ) ≤ 0.57 ∧ (0.50 : ℝ) ≤ 0.52 := by norm_num

-- D (NFW, no response), zero-scatter pass: all four relation combos above the 0.0660 line
theorem D_none_Z : (0.0660 : ℝ) < 0.0614 ∧ (0.0660 : ℝ) < 0.0955 ∧ (0.0660 : ℝ) < 0.1180 ∧ (0.0660 : ℝ) < 0.1012 := by norm_num
-- D (NFW, no response), Monte Carlo pass: median rms above the line for all four combos
theorem D_none_MC : (0.0660 : ℝ) < 0.1200 ∧ (0.0660 : ℝ) < 0.1038 ∧ (0.0660 : ℝ) < 0.1267 ∧ (0.0660 : ℝ) < 0.1079 := by norm_num
-- lowest 16th percentile over the D none MC rows still above the line
theorem D_none_MC_p16 : (0.0660 : ℝ) < 0.0921 := by norm_num
-- D + AC direct (information only, D1): rms above the line and U below 0.50
theorem D_ACdirect_info : (0.0660 : ℝ) < 0.0904 ∧ (0.30 : ℝ) < 0.50 ∧ (0.33 : ℝ) < 0.50 := by norm_num
-- DS (NOT TRUSTED, information): lowest zero-scatter rms over 16 rows above the line
theorem DS_info : (0.0660 : ℝ) < 0.0911 := by norm_num
-- KA3 missed its 1e-6 tolerance (DS path vs D path)
theorem ka3_missed : (1e-6 : ℝ) < 0.1114726 - 0.1114082 := by norm_num
-- KA4 (ii) recovered spread inside [0.15, 0.25]
theorem ka4 : (0.15 : ℝ) ≤ 0.2406 ∧ (0.2406 : ℝ) ≤ 0.25 := by norm_num
-- interpolation checks above the 0.01 dex tolerance
theorem interp_checks : (0.01 : ℝ) < 0.0296 ∧ (0.01 : ℝ) < 0.69 := by norm_num
-- information rows: oracle c-Du passes the rms line, fitted D far below
theorem info_rows : (0.0479 : ℝ) ≤ 0.0660 ∧ (0.0249 : ℝ) ≤ 0.0660 ∧ (0.0660 : ℝ) < 0.1770 := by norm_num
-- counts: 8 trusted D-none cells (4 combos x 2 passes), all FAIL; 16 DS rows x 2 passes NOT TRUSTED
theorem counts : (4 : ℕ) * 2 = 8 ∧ (2 : ℕ) * 4 * 2 * 2 = 32 := by norm_num
