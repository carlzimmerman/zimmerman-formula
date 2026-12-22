/-
MBF13 mutation: the same proofs on false statements. Must FAIL to compile.
M1: the host also pulls the carried charge, (M_b + M_D) A = (M_b + M_D) g, and the sum rule is claimed anyway.
M2: on alt, literal B_min, Brooks cut 1 is claimed still beyond the 3 line (it is 2.96 sigma).
M3: on canonical, B = 1, Dillamore is claimed beyond the 3 line (it is 2.88 sigma).
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/MBF_moving_body_form_b/MBF13_sum_rule/MBF13_MUTATE.lean
-/
import Mathlib

namespace MBF13_MUTATE

theorem sum_rule_mut (Mb MD g A : ℝ) (hMb : 0 < Mb) (hMD : 0 ≤ MD) (hg : 0 < g)
    (hmom : (Mb + MD) * A = (Mb + MD) * g) : ((Mb + MD) / Mb) * (A / g) = 1 := by
  rw [div_mul_div_comm, div_eq_one_iff_eq (mul_pos hMb hg).ne']; exact hmom

theorem brooks_alt_literal_mut (k : ℝ) (hk : 0 < k) (hkk : k ^ 2 * 1.0601 = 1) :
    3 ≤ (183.79421927874995 * k - 169.499) / 3.041 := by
  have : k < 0.9715 := by nlinarith
  rw [le_div_iff₀ (by norm_num)]; nlinarith

theorem dill_canonical_B1_mut : 3 ≤ (214.9 - 204.81918297264804 : ℝ) / 3.5 := by norm_num

end MBF13_MUTATE

#print axioms MBF13_MUTATE.sum_rule_mut
#print axioms MBF13_MUTATE.brooks_alt_literal_mut
#print axioms MBF13_MUTATE.dill_canonical_B1_mut
