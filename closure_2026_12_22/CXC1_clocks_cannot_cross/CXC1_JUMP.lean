/-
CXC1, amendment A3, section 5: what a clock may do at a jump.

One clock with n = 1: density r, speed u (measured with the jump at rest), depth h = k r, pressure P = k r^2 / 2, k > 0.
Three things one may ask of a jump between (r1, u1) and (r2, u2):
  mass      r1 u1 = r2 u2
  momentum  P1 + r1 u1^2 = P2 + r2 u2^2          (gravity itself needs this)
  field     u1^2 / 2 + h1 = u2^2 / 2 + h2        (the clock's own field stays continuous)

Proved: all three together allow no jump. Mass and momentum allow one, mass and field allow another.
So after a first shock the clock's equation needs a rule from outside.
Not proved: that a shock forms; anything for other n; anything about where the mass ends up.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace CXC1Jump

/-- What a jump may keep. -/
def KeepsMass (r1 u1 r2 u2 : ℝ) : Prop := r1 * u1 = r2 * u2
def KeepsMomentum (k r1 u1 r2 u2 : ℝ) : Prop := k * r1 ^ 2 / 2 + r1 * u1 ^ 2 = k * r2 ^ 2 / 2 + r2 * u2 ^ 2
def KeepsField (k r1 u1 r2 u2 : ℝ) : Prop := u1 ^ 2 / 2 + k * r1 = u2 ^ 2 / 2 + k * r2

/-- The three demands together leave a cube of the density step, times k: it must vanish. -/
theorem cube_vanishes {k r1 u1 r2 u2 : ℝ} (hm : KeepsMass r1 u1 r2 u2)
    (hp : KeepsMomentum k r1 u1 r2 u2) (hf : KeepsField k r1 u1 r2 u2) :
    k * (r1 - r2) ^ 3 = 0 := by
  unfold KeepsMass at hm
  unfold KeepsMomentum at hp
  unfold KeepsField at hf
  linear_combination 2 * (r1 + r2) * hp - 4 * r1 * r2 * hf - 2 * (r1 * u1 + r2 * u2) * hm

/-- **T5.** A jump of the clock that keeps mass, momentum and its field is no jump. -/
theorem no_jump_keeps_all {k r1 u1 r2 u2 : ℝ} (hk : 0 < k) (h1 : 0 < r1)
    (hm : KeepsMass r1 u1 r2 u2) (hp : KeepsMomentum k r1 u1 r2 u2)
    (hf : KeepsField k r1 u1 r2 u2) : r1 = r2 ∧ u1 = u2 := by
  have hc : k * (r1 - r2) ^ 3 = 0 := cube_vanishes hm hp hf
  have hz : (r1 - r2) ^ 3 = 0 := by
    rcases mul_eq_zero.mp hc with h | h
    · exact absurd h (ne_of_gt hk)
    · exact h
  have hr : r1 = r2 := sub_eq_zero.mp (pow_eq_zero_iff (n := 3) (by norm_num) |>.mp hz)
  refine ⟨hr, ?_⟩
  unfold KeepsMass at hm
  rw [← hr] at hm
  exact mul_left_cancel₀ (ne_of_gt h1) hm

/-- **T6.** Mass and momentum alone do allow a jump: density 1 to 8, speed 6 to 3/4. It breaks the field. -/
theorem jump_with_momentum :
    KeepsMass 1 6 8 (3 / 4) ∧ KeepsMomentum 1 1 6 8 (3 / 4) ∧ ¬ KeepsField 1 1 6 8 (3 / 4) := by
  unfold KeepsMass KeepsMomentum KeepsField
  norm_num

/-- **T7.** Mass and the field alone allow another: density 1 to 7, speed 7/2 to 1/2. It breaks the momentum. -/
theorem jump_with_field :
    KeepsMass 1 (7 / 2) 7 (1 / 2) ∧ KeepsField 1 1 (7 / 2) 7 (1 / 2) ∧
      ¬ KeepsMomentum 1 1 (7 / 2) 7 (1 / 2) := by
  unfold KeepsMass KeepsMomentum KeepsField
  norm_num

end CXC1Jump

#print axioms CXC1Jump.no_jump_keeps_all
#print axioms CXC1Jump.jump_with_momentum
#print axioms CXC1Jump.jump_with_field
