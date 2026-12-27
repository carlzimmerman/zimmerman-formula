import LCC13_Slip
import LCC13_Sums
/-! THE NAMES of what a slice holds. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (spread Glued cube slab door)
open LCC10 hiding Same Bump

namespace Story
variable {k : ℕ} (S : Story k) (w : Law)
/-- h^ij -/
noncomputable def q (e : Event) : Shape := qi (S.h e)
/-- k^i_j, and k^i_j k^j_i -/
noncomputable def mb (e : Event) : Shape := up (S.q e) (S.bend e)
noncomputable def kk (e : Event) : ℝ := ∑ i, ∑ j, S.mb e i j * S.mb e j i
/-- N kap -/
noncomputable def kp (e : Event) : ℝ := S.N e * S.F.kap e
/-- how much the helper spreads, per volume -/
noncomputable def sig (e : Event) : ℝ := spread S.l e / S.root e
/-- the flux's size p, the push's energy W and pull W'(p), and p W' - W -/
noncomputable def p (e : Event) : ℝ := √(sq (S.h e) (S.F.P e))
noncomputable def W (e : Event) : ℝ := Wr w.c (w.thr (S.F.mu e)) (S.p e)
noncomputable def pull (e : Event) : ℝ := (w.par (S.F.mu e)).slope (S.p e)
noncomputable def H (e : Event) : ℝ := S.pull w e * S.p e - S.W w e
/-- for the bit of matter that belongs to e: its own time per unit of t; its energy per rest mass gamma = 1/sqrt(1 - speed^2); its momentum per rest mass -/
noncomputable def own (j : Fin k) (e : Event) : ℝ := √(S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e))
noncomputable def gam (j : Fin k) (e : Event) : ℝ := S.N (spot (S.F.v j) e) / S.own j e
noncomputable def mom (j : Fin k) (e : Event) (i : Fin 3) : ℝ := (∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l) / S.own j e
/-- a number of the slice t: -2 dk/dt - 24 pi G (N kap) mu -/
noncomputable def c1 (t : ℝ) : ℝ := -2 * D 0 S.grow (Fin.cons t 0) - 24 * Real.pi * w.c.G * S.kp (Fin.cons t 0) * S.F.mu (Fin.cons t 0)
end Story
end LCC13
