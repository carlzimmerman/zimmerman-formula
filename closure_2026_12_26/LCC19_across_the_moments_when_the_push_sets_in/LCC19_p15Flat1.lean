import LCC15_Flat1
import LCC19_Statement
import LCC19_p13Motion
import LCC19_p13Slip
import LCC19_p13Two6
/-! For the wider class of motions: what LCC15_Flat1 proves of a motion, word for word. Tools for a world made of flat sheets: what is told by time and height alone, its slopes, its sums over the box; shape, volume and slopes by a, b, r, B. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC15
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued cube spread)
open LCC13.LongFlat (three line)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)
/-! ### events and lanes -/
/-! ### sums and tests -/
/-! ### the shape -/
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section shape
variable (M : Motion w K J A S) (F : Flat K J S)
include F
omit F in
lemma h_pos (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : 0 < S.h e i i := (M.h.2 e he).diag_pos
include M
variable (ht : t ∈ J) (x : ℝ)
include ht
end shape
/-! ### slopes of the shape -/
end LCC19
