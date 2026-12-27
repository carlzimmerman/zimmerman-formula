import LCC15_Relabel1
import LCC19_Statement
import LCC19_p13Calm
import LCC19_p13Motion
import LCC19_p13Once
import LCC19_p13Seen
/-! For the wider class of motions: what LCC15_Relabel1 proves of a motion, word for word. Bits of matter without rest mass and without charge do not enter the action: their places can be told otherwise. And a motion stays one on a shorter stretch of times. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC15
open LCC1 LCC2 LCC3
open LCC13
namespace Relabel
open LCC15.Relabel hiding motion_mono
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {I J : Set ℝ} {A : ℝ}
/-- a motion is one on every shorter stretch of times -/
lemma motion_mono {S : Story k} (h : I ⊆ J) (M : Motion w K J A S) : Motion w K I A S where
  told := M.told
  N := ⟨fun e he => M.N.1 e (h he), fun e he => M.N.2 e (h he)⟩
  h := ⟨fun e he => M.h.1 e (h he), fun e he => M.h.2 e (h he)⟩
  l := fun e he => M.l e (h he)
  y := fun e he => M.y e (h he)
  P := fun e he => M.P e (h he)
  even := ⟨fun e he => M.even.1 e (h he), fun e he => M.even.2.1 e (h he), fun e he => M.even.2.2 e (h he)⟩
  keep := ⟨fun e he => M.keep.1 e (h he), fun e he => M.keep.2.1 e (h he), fun e he => M.keep.2.2 e (h he)⟩
  v := fun j => ⟨fun e he => (M.v j).1 e (h he), fun i e he => (M.v j).2 i e (h he)⟩
  slow := fun j e he => M.slow j e (h he)
  glued := M.glued
  thr := fun e he => M.thr e (h he)
  obeys := steady_mono h M.obeys
end Relabel
end LCC19
