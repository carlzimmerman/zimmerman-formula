import LCC15_Rate1
import LCC19_Statement
import LCC19_p13Motion
import LCC19_p13Slip
import LCC19_p13Two6
/-! For the wider class of motions: what LCC15_Rate1 proves of a motion, word for word. Tools for the rates in a world made of flat sheets: lines in time and height, lengths a and b as fields, the diagonal shape and what follows from it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19.Rate
open LCC15
open LCC15.Rate hiding a0 a_c2 a_d a_sq hpos
open LCC1 LCC2 LCC3 LCC15
open LCC13
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
/-! ### lines -/
/-! ### lengths as fields -/
section one
variable (M : Motion w K J A S) (F : Flat K J S) {e : Event} (he : e 0 ∈ J)
include M he
lemma hpos (i : Fin 3) : 0 < S.h e i i := by simpa using (M.h.2 e he).diag_pos (i := i)
lemma a0 : 0 < aa S e := Real.sqrt_pos.2 (hpos M he 0)
lemma a_sq : S.h e 0 0 = aa S e ^ 2 := (Real.sq_sqrt (hpos M he 0).le).symm
lemma a_c2 : ContDiffAt ℝ 2 (aa S) e := (M.h2 he 0 0).sqrt (hpos M he 0).ne'
lemma a_d : DifferentiableAt ℝ (aa S) e := (a_c2 M he).differentiableAt (by simp)
include F
end one
end LCC19.Rate
