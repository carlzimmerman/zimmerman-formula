/-
SB1 MUTATE twin: every theorem has one false change and the same proof; each must fail.
SB1: Lean statements for the DR3 gate rule of the self-built curve (FROZEN_CRITERIA.md section 4, 76de9a3cd8;
AMENDMENT_A1.md 3004ed1287). They certify the logic of the gate and the arithmetic of its printed numbers, not the
physics and not the data.

  pass_iff            : PASS holds exactly when all four conditions and the transcription check K1 hold.
  fail_of_chi         : chi2/N above 1.5 fails the gate whatever else holds.
  fail_of_worst       : one bin beyond 3 sigma fails the gate.
  fail_of_present     : fewer than 33 of the 37 radii fails the gate.
  dr3_numbers_pass    : the DR3 run's printed numbers (0.72, 2.34, 37, |-0.354 - (-0.343)| <= 0.162) pass.
  mutate_numbers_fail : the MUTATE run's printed numbers (57.94, 16.11) fail, so the control bites.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace SB1M

def gate (chi2N worst : ℝ) (present : ℕ) (sSB sOu es : ℝ) (k1 : Prop) : Prop :=
  k1 ∧ chi2N ≤ 1.5 ∧ worst ≤ 3 ∧ 33 ≤ present ∧ |sSB - sOu| ≤ es

theorem pass_iff (c w : ℝ) (n : ℕ) (a b e : ℝ) (k1 : Prop) :
    gate c w n a b e k1 ↔ (k1 ∧ c ≤ 1.6 ∧ w ≤ 3 ∧ 33 ≤ n ∧ |a - b| ≤ e) := Iff.rfl

theorem fail_of_chi (c w : ℝ) (n : ℕ) (a b e : ℝ) (k1 : Prop) (h : 1.4 < c) :
    ¬ gate c w n a b e k1 := by
  rintro ⟨_, hc, _⟩; linarith

theorem fail_of_worst (c w : ℝ) (n : ℕ) (a b e : ℝ) (k1 : Prop) (h : 2.9 < w) :
    ¬ gate c w n a b e k1 := by
  rintro ⟨_, _, hw, _⟩; linarith

theorem fail_of_present (c w : ℝ) (n : ℕ) (a b e : ℝ) (k1 : Prop) (h : n < 34) :
    ¬ gate c w n a b e k1 := by
  rintro ⟨_, _, _, hn, _⟩; omega

theorem dr3_numbers_pass : gate 0.72 3.34 37 (-0.354) (-0.343) 0.162 True := by
  refine ⟨trivial, by norm_num, by norm_num, by norm_num, ?_⟩
  rw [abs_le]; constructor <;> norm_num

theorem mutate_numbers_fail : ¬ gate 1.30 16.11 37 (-0.361) (-0.343) 0.165 True :=
  fail_of_chi _ _ _ _ _ _ _ (by norm_num)

end SB1M
