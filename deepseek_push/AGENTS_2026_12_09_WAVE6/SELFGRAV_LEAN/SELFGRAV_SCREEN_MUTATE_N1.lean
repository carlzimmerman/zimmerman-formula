/-
SELFGRAV_SCREEN_MUTATE_N1: the second mutant. Not `q*` this time but the slope: the
brief's own `n = 1` (with its own `q* = 1/2`), and the certificate's separation step.
It MUST fail: at `n = 1`, `S_boost(1/2, 3/10, 1) = (3/10)/(3/10 + 1/2) = 3/8 = 0.375`,
which is nowhere near the Newtonian threshold 0.02. This is defect (2) of the header,
in executable form: no single `q*` rescues `n = 1` (see `n1_no_separation`).

Run:

    lake env lean SELFGRAV_SCREEN_MUTATE_N1.lean ; echo $?    # must print 1
-/
import Mathlib

namespace SelfGravScreenMutantN1

noncomputable def Sboost (qstar q : ℝ) (n : ℕ) : ℝ := q ^ n / (q ^ n + qstar ^ n)

def InBand (lo hi q : ℝ) : Prop := lo ≤ q ∧ q ≤ hi

theorem Sboost_mono (qstar : ℝ) (hqs : 0 < qstar) (n : ℕ) :
    MonotoneOn (fun q => Sboost qstar q n) (Set.Ioi 0) := by
  intro q1 h1 q2 h2 hle
  have h1' : 0 < q1 := h1
  have h2' : 0 < q2 := h2
  have hp : q1 ^ n ≤ q2 ^ n := pow_le_pow_left₀ h1'.le hle n
  have hqn : (0 : ℝ) < qstar ^ n := pow_pos hqs n
  have hd1 : (0 : ℝ) < q1 ^ n + qstar ^ n := by positivity
  have hd2 : (0 : ℝ) < q2 ^ n + qstar ^ n := by positivity
  unfold Sboost
  rw [div_le_div_iff₀ hd1 hd2]
  nlinarith [mul_le_mul_of_nonneg_right hp hqn.le]

/-- **The mutant's endpoint claim** at the brief's `(q*, n) = (1/2, 1)`: the 105's top
edge must clear `0.02`. It reads `3/8`. This line must fail. -/
theorem S_3_10_le_MUTANT_N1 : Sboost (1 / 2) (3 / 10) 1 ≤ 1 / 50 := by
  unfold Sboost
  norm_num

/-- **The mutant's separation step** at the brief's `(q*, n)`. Must fail. -/
theorem screen_separation_MUTANT_N1
    (qWB q105 : ℝ)
    (hWB : InBand (1 / 10) (1 / 8) qWB)
    (h105b : InBand (1 / 10) (3 / 10) q105) :
    Sboost (1 / 2) qWB 1 ≤ 1 / 50 ∧ Sboost (1 / 2) q105 1 ≤ 1 / 50 := by
  have hWBpos : (0 : ℝ) < qWB := by linarith [hWB.1]
  have hWBtop : qWB ≤ (3 / 10 : ℝ) := by linarith [hWB.2]
  have h105pos : (0 : ℝ) < q105 := by linarith [h105b.1]
  have h105top : q105 ≤ (3 / 10 : ℝ) := h105b.2
  have e1 : Sboost (1 / 2) qWB 1 ≤ Sboost (1 / 2) (3 / 10) 1 :=
    Sboost_mono (1 / 2) (by norm_num) 1
      (Set.mem_Ioi.mpr hWBpos) (Set.mem_Ioi.mpr (by norm_num)) hWBtop
  have e2 : Sboost (1 / 2) q105 1 ≤ Sboost (1 / 2) (3 / 10) 1 :=
    Sboost_mono (1 / 2) (by norm_num) 1
      (Set.mem_Ioi.mpr h105pos) (Set.mem_Ioi.mpr (by norm_num)) h105top
  exact ⟨le_trans e1 S_3_10_le_MUTANT_N1, le_trans e2 S_3_10_le_MUTANT_N1⟩

end SelfGravScreenMutantN1
