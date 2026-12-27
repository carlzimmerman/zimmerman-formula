import LCC13_Law
import LCC15_Statement
/-! The push's pull with its sign, along a flux that goes up or down only; its energy. d is the threshold. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC15
open LCC1 LCC2 LCC3 LCC13

/-- the pull along the flux p: a0 times LCC1's push for p > 0, minus that for p < 0 (LCC1's push is zero for a flux below zero) -/
noncomputable def gs (c : Par) (d p : ℝ) : ℝ := c.a0 * push d c.eps (4 * Real.pi * c.G * p / c.a0) - c.a0 * push d c.eps (4 * Real.pi * c.G * -p / c.a0)
/-- the push's energy; the pull times the flux, less the energy; the energy's slope in the threshold -/
noncomputable def Ws (c : Par) (d p : ℝ) : ℝ := Wr c d |p|
noncomputable def Hs (c : Par) (d p : ℝ) : ℝ := gs c d p * p - Ws c d p
noncomputable def Ts (c : Par) (d p : ℝ) : ℝ := deriv (fun x => Ws c x p) d
end LCC15
