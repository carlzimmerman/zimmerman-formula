import LCC18_Course
import LCC19_Statement
import LCC19_p15Ends1
import LCC19_p18Beside
import LCC19_p18Later
/-! For the wider class of motions: what LCC18_Course proves of a motion, changed in 4 places where the wider class asks for it. X1 and X2, LCC18's H1 and H2: one state, one course, a wave let in; near a given world no room beside the matter, the box's numbers and that wave. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC18
open LCC15 hiding H1 H2 beside
open LCC1 LCC2 LCC3
open LCC13 hiding room
/-- H1: the times of one state are closed (`Ends.look_all`), and each has others all around it (`later`); so they are all times of J -/
theorem h1 : LCC19.X1 := by
  intro k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc W s hs
  have a := Ends.look_all cJ M M' ht L fun r hr l => later oJ hr hA hK hC thr M M' F F' l pc W
  have b := look_told oJ hs hA hK hC M M' (pc s hs) (W s hs) (a s hs)
  exact ⟨a s hs, b.1, b.2⟩
/-- H2: at the one moment by `beside`, at other times by H1 -/
theorem h2 : LCC19.X2 := by
  intro k w K J A B t S oJ ht hA hK hC thr M F W
  obtain ⟨eta, pos, h⟩ := beside oJ ht hA hK hC thr M F W
  refine ⟨eta, pos, fun I S' oI tI sI M' F' m b v p c => ?_⟩
  have one := h I S' oI tI sI M' F' m b v p c
  exact ⟨one, fun cI pc W' => h1 k w K I A B t S S' oI cI tI hA hK hC (fun e he => thr e (sI he)) (Relabel.motion_mono sI M) M'
    (Beside.flat_mono sI F) F' one.look pc W'⟩
end LCC19
