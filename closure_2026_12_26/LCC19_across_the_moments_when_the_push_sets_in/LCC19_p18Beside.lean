import LCC18_Beside
import LCC19_Statement
import LCC19_p13Motion
import LCC19_p13Slip
import LCC19_p18Beside2
import LCC19_RateTold
/-! For the wider class of motions: what LCC18_Beside proves of a motion, changed in 7 places where the wider class asks for it. The first half of X2, LCC18's H2, at one moment. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC18
open LCC2 hiding Box
open LCC15 hiding Box H2 LB LQ Mov beside mov_of_box near_of_close one_of_even
open LCC1 LCC3
open LCC13
/-- the first half of H2: near a given world of flat sheets with straight axes the same matter, the same box and the same wave make one world, at that moment -/
theorem beside {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S : Story k} (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B)
    (hthr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (M : Motion w K J A S) (F : Sheets K J S) (W : Within w K A t S) :
    ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Sheets K I S' → Matter K t S S' → LCC18.Box A t S S' → Wave t S S' → Pace A t S S' → Close eta t S S' → One w K t S S' := by
  let ι := {p : Set ℝ × Story k // IsOpen p.1 ∧ t ∈ p.1 ∧ p.1 ⊆ J ∧ Motion w K p.1 A p.2 ∧ Sheets K p.1 p.2 ∧ Matter K t S p.2 ∧ LCC18.Box A t S p.2 ∧ Wave t S p.2 ∧ Pace A t S p.2}
  let S' : ι → Story k := fun i => i.1.2
  have mv : ∀ i : ι, Mov K A t S (S' i) := fun ⟨p, oI, hI, IJ, M', F', m, b, W, pc⟩ =>
    mov_of_box oI hA hK hC (Relabel.motion_mono IJ M) M' (Beside.flat_mono IJ F) F' hI pc m b W
  have nr : ∀ ε : ℝ, 0 < ε → ∀ᶠ i in LCC15.Beside.far t S S', ∀ p, |LCC18.Beside.six t S (S' i) p| ≤ ε := fun ε hε => by
    obtain ⟨eta, e0, h⟩ := near_of_close oJ hA hK M F ht hε
    refine ⟨eta, e0, fun i c p => ?_⟩
    obtain ⟨a1, a2, a3, a4, a5, a6⟩ := h i.1.1 i.1.2 i.2.1 i.2.2.1 i.2.2.2.2.1 i.2.2.2.2.2.1 c p.2
    obtain ⟨n, x⟩ := p
    fin_cases n
    exacts [a1, a2, a3, a4, a5, a6]
  obtain ⟨⟨o, D⟩, cQ⟩ := Beside.duo_of (I := fun i : ι => i.1.1) (S' := S') oJ ht hA hK hC M F W (fun i => i.2.1) (fun i => i.2.2.1) (fun i => i.2.2.2.1) (fun i => i.2.2.2.2.1) (fun i => i.2.2.2.2.2.1) mv
    (fun i => i.2.2.2.2.2.2.2.2.2) nr
  obtain ⟨⟨cB, _⟩, ⟨cN, _⟩, ⟨cY, _⟩, _, _, _⟩ := D.close
  obtain ⟨eta, e0, h⟩ : ∀ᶠ i in LCC15.Beside.far t S S', (∀ x, LB (S' i) t x - LB S t x = 0) ∧ (∀ x, LN (S' i) t x - LN S t x = 0) ∧ (∀ x, LQ (S' i) t x - LQ S t x = 0) ∧ ∀ x, LY (S' i) t x - LY S t x = 0 :=
    (LCC15.Beside.od_back cB).and ((LCC15.Beside.od_back cN).and ((LCC15.Beside.od_back cQ).and (LCC15.Beside.od_back cY)))
  refine ⟨eta, e0, fun I T oI hI IJ M' F' m b W' pc c => ?_⟩
  obtain ⟨zB, zN, zQ, zY⟩ := h ⟨(I, T), oI, hI, IJ, M', F', m, b, W', pc⟩ c
  have mm := mv ⟨(I, T), oI, hI, IJ, M', F', m, b, W', pc⟩
  exact one_of_even oI hA hK hC (Relabel.motion_mono IJ M) M' (Beside.flat_mono IJ F) F' hI pc W (mv ⟨(I, T), oI, hI, IJ, M', F', m, b, W', pc⟩)
    (fun x => sub_eq_zero.1 (zB x)) (fun x => sub_eq_zero.1 (zN x)) (fun x => sub_eq_zero.1 (zQ x))
    (rate_told oI hI hA hK hC (hthr (pt t 0) ht) (Relabel.motion_mono IJ M) M' (Beside.flat_mono IJ F) F' W mm (fun x => sub_eq_zero.1 (zB x)) (fun x => sub_eq_zero.1 (zN x)) fun x => sub_eq_zero.1 (zY x))
end LCC19
