import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Order.Monotone.Basic
import Mathlib.Tactic

/-!
# SLX1 — the small algebra of form B's dark fraction inside an Einstein radius

Lane SLX1, criteria `FROZEN_CRITERIA.md` section 5 (commit 454be97b04). Carl's decision (2026-12-11).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

* `nuB_law`: nu_B(y) = 1/2 + sqrt(1/4 + 1/y) solves the law g^2/(a0 + g) = g_N in units of a0, i.e. nu^2 y = 1 + nu y.
* `nuB_gt_one`, `nuB_antitone`: nu_B > 1 for y > 0, antitone on y > 0.
* `fDM_mem`, `fDM_mono`, `fDM_nuB_antitone`: f = 1 - 1/nu lies in (0, 1) for nu > 1, rises with nu, and so falls with y.
* `fDM_one`: nu = 1 (Newton) gives f = 0.  `fDM_double`: nu' = 2 nu with nu >= 1 gives f >= 1/2 (the MUTATE line).
* `pull_identity`: f_pred - f_obs = (F B - 1)/B with f_pred = 1 - 1/B and f_obs = 1 - F, so the pull read as a
  fraction and as a mass ratio are one number.
-/

namespace SLX1

noncomputable section

def nuB (y : ℝ) : ℝ := 1 / 2 + Real.sqrt (1 / 4 + 1 / y)
def fDM (n : ℝ) : ℝ := 1 - 1 / n

theorem nuB_law (y : ℝ) (hy : 0 < y) : nuB y ^ 2 * y = 1 + nuB y * y := by
  unfold nuB
  have hs : Real.sqrt (1 / 4 + 1 / y) ^ 2 = 1 / 4 + 1 / y :=
    Real.sq_sqrt (by have := one_div_pos.mpr hy; linarith)
  have hy' : 1 / y * y = 1 := by field_simp
  linear_combination y * hs + hy'

theorem half_lt_sqrt (y : ℝ) (hy : 0 < y) : (1 / 2 : ℝ) < Real.sqrt (1 / 4 + 1 / y) := by
  have h4 : (1 / 2 : ℝ) = Real.sqrt (1 / 4) := by
    rw [show (1 / 4 : ℝ) = (1 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  rw [h4]
  exact Real.sqrt_lt_sqrt (by norm_num) (by have := one_div_pos.mpr hy; linarith)

theorem nuB_gt_one (y : ℝ) (hy : 0 < y) : 1 < nuB y := by
  unfold nuB; have := half_lt_sqrt y hy; linarith

theorem nuB_antitone : AntitoneOn nuB (Set.Ioi 0) := by
  intro a ha b _ hab
  unfold nuB
  have h1 : 1 / b ≤ 1 / a := one_div_le_one_div_of_le ha hab
  have h2 : Real.sqrt (1 / 4 + 1 / b) ≤ Real.sqrt (1 / 4 + 1 / a) := Real.sqrt_le_sqrt (by linarith)
  linarith

theorem fDM_mem (n : ℝ) (hn : 1 < n) : 0 < fDM n ∧ fDM n < 1 := by
  unfold fDM
  have hp : 0 < n := by linarith
  have h1 : 1 / n < 1 := by rw [div_lt_one hp]; exact hn
  have h2 : 0 < 1 / n := one_div_pos.mpr hp
  constructor <;> linarith

theorem fDM_mono (m n : ℝ) (hm : 0 < m) (hmn : m ≤ n) : fDM m ≤ fDM n := by
  unfold fDM
  have := one_div_le_one_div_of_le hm hmn
  linarith

theorem fDM_nuB_antitone : AntitoneOn (fun y => fDM (nuB y)) (Set.Ioi 0) := by
  intro a ha b hb hab
  have hb0 : (0 : ℝ) < b := hb
  exact fDM_mono (nuB b) (nuB a) (by linarith [nuB_gt_one b hb0]) (nuB_antitone ha hb hab)

theorem fDM_one : fDM 1 = 0 := by unfold fDM; norm_num

theorem fDM_double (n : ℝ) (hn : 1 ≤ n) : 1 / 2 ≤ fDM (2 * n) := by
  unfold fDM
  have h : 1 / (2 * n) ≤ 1 / (2 * 1) := one_div_le_one_div_of_le (by norm_num) (by linarith)
  norm_num at h ⊢
  linarith

theorem pull_identity (B F : ℝ) (hB : B ≠ 0) : fDM B - (1 - F) = (F * B - 1) / B := by
  unfold fDM
  field_simp
  ring

end

end SLX1
