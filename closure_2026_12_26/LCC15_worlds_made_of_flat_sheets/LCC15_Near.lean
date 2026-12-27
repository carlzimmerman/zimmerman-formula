import LCC15_Flat
import LCC15_Pull
/-! Names for what is asked of a world of flat sheets on one slice and near one moment. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
/-- f, told by time and height, is continuous in time at t, alike at all heights -/
def Unif (t : ℝ) (f : ℝ → ℝ → ℝ) : Prop := ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝 t, ∀ x, |f s x - f t x| ≤ ε
/-- nowhere steeper along the height than one number, for all times near t -/
def Steep (t : ℝ) (f : ℝ → ℝ → ℝ) : Prop := ∃ L, 0 ≤ L ∧ ∀ᶠ s in 𝓝 t, ∀ x y, |f s x - f s y| ≤ L * |x - y|
/-- THE CLOCK'S EQUATION HAS ONE SIGN: u is a small change of the clock's rate over that rate, f what Y times u is more than the change of Y -/
def CoerN (A G : ℝ) (r b N Y : ℝ → ℝ) (c1 nu : ℝ) : Prop := ∃ c0 > 0, ∃ C0, 0 ≤ C0 ∧ ∀ u u' f f' : ℝ → ℝ, Tst A u u' → Tst A f f' → Rd A (fun x => r x * b x ^ 3 * f x) = 0 →
  c0 * Rd A (fun x => u x ^ 2 + u' x ^ 2) ≤ 2 * Rd A (fun x => b x / r x * N x ^ 2 * u' x ^ 2) + c1 * Rd A (fun x => r x * b x ^ 3 * N x * u x ^ 2)
    - 24 * Real.pi * G * nu * Rd A (fun x => r x * b x ^ 3 * N x * u x * f x) + C0 * Rd A fun x => (f' x - Y x * u' x) ^ 2
/-- THE SHAPE'S EQUATION HAS ONE SIGN: tau is a small change of log b -/
def CoerB (A G : ℝ) (r b N Y H : ℝ → ℝ) (ka c1 nu : ℝ) : Prop := ∃ c0 > 0, ∀ τ τ' : ℝ → ℝ, Tst A τ τ' →
  c0 * Rd A (fun x => τ x ^ 2 + τ' x ^ 2) ≤ 4 * Rd A (fun x => b x * N x / r x * τ' x ^ 2)
    + Rd A fun x => r x * b x ^ 3 * τ x ^ 2 * (-8 * ka * N x - 64 * Real.pi * G * N x * H x + 6 * c1 - 144 * Real.pi * G * nu * Y x)
variable {k : ℕ}
/-- THE MOVING DATA of two slices are the same: the ratio of lengths, places and momenta of all bits with rest mass, and three numbers -/
structure Mov (K : Fin k → Kind) (A t : ℝ) (S S' : Story k) : Prop where
  r : ∀ x, Lr S' t x = Lr S t x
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
  P : Continuous (LP S t) ∧ Function.Periodic (LP S t) A
  X : ∀ j, Continuous (LX S j t) ∧ ∀ q, LX S j t (q + A) = LX S j t q + A
  w : ∀ j, Continuous (Lw S j t) ∧ Function.Periodic (Lw S j t) A
end LCC15
