/-
RNP1: Lean statements for the arithmetic of lane RNP1_no_power_rows_reread
(closure_2026_11_30/RNP1_no_power_rows_reread: rnp1_galaxy.py, rnp1_groups.py, CRITERIA.md, AMENDMENTS.md).
They certify the word-rule algebra and the arithmetic of the printed margins (each number rounded against its word),
not the physics. TEST lane.

  contain_word       : a body inside R_3 (e ≤ 1) with zero mass change is not an entry; an entry needs e > 1.
  row9_margins       : largest R_max / R_3 of ALP1's discs below v*: 0.1307 / 0.1308 (main), 0.1649 over every
                       bracket (both footings), all below 1: not entered.
  row10_margins      : U4L1's R / R_3 at most 0.2018 / 0.2063, below 1; v_L / v* at most 0.7296 / 0.5988 over the
                       M* brackets, below 1 (every cell below v*): not entered.
  row17_word         : RB1's G-H label FAILS needs lo > 1; every adopted run's lo (largest 0.6375) and even its hi
                       (largest 0.7685) are below 1, and the reference's lo 0.5562 is too: NO POWER on both footings,
                       every bracket.
  row17_twin_bites   : TW2 (R_3 x 0.1) moves the median by 0.1014 / 0.1056, above the line 0.005.
  row18_charge       : |M3(r_ta) / X - 1| ≤ 5e-16 ≤ 1e-9: not entered.
  row26_entered      : MDZ1's window reaches r_win / R_3 = 1.532 / 1.533 > 1 with a mass change of 0.1571 / 0.1358
                       dex > 0.02 (RSC1's line), and v_L / v* ≤ 0.6978 < 1: entered, NO VERDICT (ENTERED, NOT RE-RUN).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

namespace RNP1

/-- entry rule of CRITERIA section 2: entered iff e > 1 and the mass change exceeds the tiny line. -/
def entered (e d tiny : ℝ) : Prop := 1 < e ∧ tiny < d

theorem contain_word (e d tiny : ℝ) (he : e ≤ 1) : ¬ entered e d tiny := by
  intro h; exact absurd h.1 (not_lt.mpr he)

theorem row9_margins : (0.1307 : ℝ) < 1 ∧ (0.1308 : ℝ) < 1 ∧ (0.1649 : ℝ) < 1 := by norm_num

theorem row9_not_entered (e d : ℝ) (he : e ≤ 0.1649) : ¬ entered e d 1e-9 :=
  contain_word e d 1e-9 (by linarith)

theorem row10_margins : (0.2018 : ℝ) < 1 ∧ (0.2063 : ℝ) < 1 ∧ (0.7296 : ℝ) < 1 ∧ (0.5988 : ℝ) < 1 := by norm_num

/-- RB1's class label: FAILS iff lo > 1. -/
def fails (lo : ℝ) : Prop := 1 < lo

theorem row17_word (lo hi : ℝ) (hlo : lo ≤ hi) (hhi : hi ≤ 0.7685) : ¬ fails lo := by
  unfold fails; intro h; linarith

theorem row17_margins : (0.6375 : ℝ) < 1 ∧ (0.7685 : ℝ) < 1 ∧ (0.5562 : ℝ) < 1 := by norm_num

theorem row17_twin_bites : (0.005 : ℝ) < 0.1014 ∧ (0.005 : ℝ) < 0.1056 := by norm_num

theorem row18_charge : (5e-16 : ℝ) ≤ 1e-9 := by norm_num

theorem row26_entered (e d : ℝ) (he : 1.532 ≤ e) (hd : 0.1358 ≤ d) : entered e d 0.02 := by
  unfold entered; constructor <;> linarith

theorem row26_below_vstar : (0.6978 : ℝ) < 1 := by norm_num

end RNP1
