import LCC15_Ends1
import LCC15_Later
import LCC15_Beside
/-! H1 and H2: one state, one course; near a given world no room beside the matter and the box's numbers. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13

/-- H1: the times of one state are closed (`Ends.look_all`), and each has others all around it (`later`); so they are all times of J -/
theorem h1 : H1 := by
  intro k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc W s hs
  have a := Ends.look_all cJ M M' ht L fun r hr l => later oJ hr hA hK hC thr M M' F F' l pc W
  have b := look_told oJ hs hA hK hC M M' (pc s hs) (W s hs) (a s hs)
  exact ⟨a s hs, b.1, b.2⟩

/-- H2: at the one moment by `beside`, at other times by H1 -/
theorem h2 : H2 := by
  intro k w K J A B t S oJ ht hA hK hC thr M F W
  obtain ⟨eta, pos, h⟩ := beside oJ ht hA hK hC M F W
  refine ⟨eta, pos, fun I S' oI tI sI M' F' m b p c => ?_⟩
  have one := h I S' oI tI sI M' F' m b p c
  exact ⟨one, fun cI pc W' => h1 k w K I A B t S S' oI cI tI hA hK hC (fun e he => thr e (sI he)) (Relabel.motion_mono sI M) M'
    (Ends.flat_mono sI F) F' one.look pc W'⟩
end LCC15
