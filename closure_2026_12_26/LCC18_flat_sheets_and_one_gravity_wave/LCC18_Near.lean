import LCC18_Flat
import LCC15_Near
/-! Names for what is asked of a world of flat sheets with straight axes on one slice and near one moment; `Unif`, `Steep`, `CoerN`, `CoerB` are LCC15's. -/
open MeasureTheory Set Filter Topology
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
variable {k : ℕ}
/-- 6 of its square is what energy and clock read of the uneven growth and of the wave's beat -/
noncomputable def Lq (S : Story k) (s x : ℝ) : ℝ := √(LQ S s x ^ 2 + LZ S s x ^ 2 / 3)
lemma Lq_sq (S : Story k) (s x : ℝ) : 6 * Lq S s x ^ 2 = 6 * LQ S s x ^ 2 + 2 * LZ S s x ^ 2 := by unfold Lq; rw [Real.sq_sqrt (by positivity)]; ring
/-- THE MOVING DATA of two slices are the same: the ratio of lengths across and along, psi and its beat at every height, places and momenta of all bits with rest mass, and three numbers -/
structure Mov (K : Fin k → Kind) (A t : ℝ) (S S' : Story k) : Prop where
  r : ∀ x, Lr S' t x = Lr S t x
  z : ∀ x, Lz S' t x = Lz S t x
  Z : ∀ x, LZ S' t x = LZ S t x
  X : ∀ j q, Km K j q ≠ 0 → LX S' j t q = LX S j t q
  w : ∀ j q, Km K j q ≠ 0 → Lw S' j t q = Lw S j t q
  k : Lk S' t = Lk S t
  V : LV S' A t = LV S A t
  Q : Rd A (LQ S' t) = Rd A (LQ S t)
/-- what is smooth on one slice, and what fits the box -/
structure Slc (A t : ℝ) (S : Story k) : Prop where
  B : Tst A (LB S t) (deriv (LB S t))
  N : Tst A (LN S t) (deriv (LN S t))
  Y : Tst A (LY S t) (deriv (LY S t))
  r : Continuous (Lr S t) ∧ Function.Periodic (Lr S t) A ∧ ∀ x, 0 < Lr S t x
  b : (∀ x, 0 < Lb S t x) ∧ ∀ x, Real.exp (LB S t x) = Lb S t x
  N0 : ∀ x, 0 < LN S t x
  Q : Continuous (LQ S t) ∧ Function.Periodic (LQ S t) A
  z : Tst A (Lz S t) (deriv (Lz S t))
  Z : Continuous (LZ S t) ∧ Function.Periodic (LZ S t) A
  U : Continuous (LU S t) ∧ Function.Periodic (LU S t) A
  P : Continuous (LP S t) ∧ Function.Periodic (LP S t) A
  X : ∀ j, Continuous (LX S j t) ∧ ∀ q, LX S j t (q + A) = LX S j t q + A
  w : ∀ j, Continuous (Lw S j t) ∧ Function.Periodic (Lw S j t) A
end LCC18
