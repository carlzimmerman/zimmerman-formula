/-
SELFGRAV_SCREEN_MUTATE: the mutant. `q*` flipped from `1/2` to `1/20` (0.05), with the
same bands, the same slope `n = 8`, and the certificate's own separation step. It MUST
fail to compile: the 105's top edge `q = 3/10` at `q* = 1/20` reads

    S = (3/10)^8 / ((3/10)^8 + (1/20)^8) = 1679616/1679617 > 0.9999,

i.e. the 105 would read BOOSTED, not Newtonian, and the separation is gone.

If this file ever exits 0, the certificate in SELFGRAV_SCREEN.lean is broken. Run:

    lake env lean SELFGRAV_SCREEN_MUTATE.lean ; echo $?    # must print 1
-/
import Mathlib

namespace SelfGravScreenMutant

noncomputable def Sboost (qstar q : ℝ) (n : ℕ) : ℝ := q ^ n / (q ^ n + qstar ^ n)

def InBand (lo hi q : ℝ) : Prop := lo ≤ q ∧ q ≤ hi

/-- The same monotonicity the certificate uses (it is not what the mutant breaks). -/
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

/-- **The mutant's endpoint claim.** With `q* = 1/20` the 105's top edge `3/10` must
still clear `0.02`. It does not: the value is `1679616/1679617`. This line must fail. -/
theorem S_3_10_le_MUTANT : Sboost (1 / 20) (3 / 10) 8 ≤ 1 / 50 := by
  unfold Sboost
  norm_num

/-- **The mutant's separation step**, identical to the certificate's for the two
Newtonian words but with `q* = 1/20`. It must fail, and it fails at the 105's edge. -/
theorem screen_separation_MUTANT
    (qWB q105 : ℝ)
    (hWB : InBand (1 / 10) (1 / 8) qWB)
    (h105b : InBand (1 / 10) (3 / 10) q105) :
    Sboost (1 / 20) qWB 8 ≤ 1 / 50 ∧ Sboost (1 / 20) q105 8 ≤ 1 / 50 := by
  have hWBpos : (0 : ℝ) < qWB := by linarith [hWB.1]
  have hWBtop : qWB ≤ (3 / 10 : ℝ) := by linarith [hWB.2]
  have h105pos : (0 : ℝ) < q105 := by linarith [h105b.1]
  have h105top : q105 ≤ (3 / 10 : ℝ) := h105b.2
  have e1 : Sboost (1 / 20) qWB 8 ≤ Sboost (1 / 20) (3 / 10) 8 :=
    Sboost_mono (1 / 20) (by norm_num) 8
      (Set.mem_Ioi.mpr hWBpos) (Set.mem_Ioi.mpr (by norm_num)) hWBtop
  have e2 : Sboost (1 / 20) q105 8 ≤ Sboost (1 / 20) (3 / 10) 8 :=
    Sboost_mono (1 / 20) (by norm_num) 8
      (Set.mem_Ioi.mpr h105pos) (Set.mem_Ioi.mpr (by norm_num)) h105top
  exact ⟨le_trans e1 S_3_10_le_MUTANT, le_trans e2 S_3_10_le_MUTANT⟩

end SelfGravScreenMutant
