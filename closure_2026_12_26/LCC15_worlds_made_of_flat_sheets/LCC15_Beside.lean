import LCC15_Beside2
import LCC15_Close
/-! The first half of H2, at one moment. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
/-- the sets that hold every i whose slice is near enough to S -/
def Beside.far {ι : Type*} {k : ℕ} (t : ℝ) (S : Story k) (S' : ι → Story k) : Filter ι where
  sets := {s | ∃ eta > 0, ∀ i, Close eta t S (S' i) → i ∈ s}
  univ_sets := ⟨1, one_pos, fun _ _ => trivial⟩
  sets_of_superset := fun ⟨a, a0, h⟩ st => ⟨a, a0, fun i hi => st (h i hi)⟩
  inter_sets := fun ⟨a, a0, h⟩ ⟨b, b0, h'⟩ => ⟨min a b, lt_min a0 b0, fun i c =>
    ⟨h i ⟨fun e he => ⟨(c.clock e he).1.trans (min_le_left _ _), (c.clock e he).2.trans (min_le_left _ _)⟩, fun e he i j => ⟨(c.shape e he i j).1.trans (min_le_left _ _), (c.shape e he i j).2.trans (min_le_left _ _)⟩,
        fun e he => ⟨(c.push e he).1.trans (min_le_left _ _), (c.push e he).2.trans (min_le_left _ _)⟩⟩,
      h' i ⟨fun e he => ⟨(c.clock e he).1.trans (min_le_right _ _), (c.clock e he).2.trans (min_le_right _ _)⟩, fun e he i j => ⟨(c.shape e he i j).1.trans (min_le_right _ _), (c.shape e he i j).2.trans (min_le_right _ _)⟩,
        fun e he => ⟨(c.push e he).1.trans (min_le_right _ _), (c.push e he).2.trans (min_le_right _ _)⟩⟩⟩⟩
/-- the first half of H2: near a given world of flat sheets the same matter and the same box make one world, at that moment -/
theorem beside {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S : Story k} (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B)
    (M : Motion w K J A S) (F : Flat K J S) (W : Within w K A t S) :
    ∃ eta > 0, ∀ (I : Set ℝ) (S' : Story k), IsOpen I → t ∈ I → I ⊆ J → Motion w K I A S' → Flat K I S' → Matter K t S S' → Box A t S S' → Pace A t S S' → Close eta t S S' → One w K t S S' := by
  let ι := {p : Set ℝ × Story k // IsOpen p.1 ∧ t ∈ p.1 ∧ p.1 ⊆ J ∧ Motion w K p.1 A p.2 ∧ Flat K p.1 p.2 ∧ Matter K t S p.2 ∧ Box A t S p.2 ∧ Pace A t S p.2}
  let S' : ι → Story k := fun i => i.1.2
  have mv : ∀ i : ι, Mov K A t S (S' i) := fun ⟨p, oI, hI, IJ, M', F', m, b, pc⟩ =>
    mov_of_box oI hA hK hC (Relabel.motion_mono IJ M) M' (Beside.flat_mono IJ F) F' hI pc m b
  have nr : ∀ ε : ℝ, 0 < ε → ∀ᶠ i in Beside.far t S S', ∀ p, |Beside.six t S (S' i) p| ≤ ε := fun ε hε => by
    obtain ⟨eta, e0, h⟩ := near_of_close oJ hA hK M F ht hε
    refine ⟨eta, e0, fun i c p => ?_⟩
    obtain ⟨a1, a2, a3, a4, a5, a6⟩ := h i.1.1 i.1.2 i.2.1 i.2.2.1 i.2.2.2.2.1 i.2.2.2.2.2.1 c p.2
    obtain ⟨n, x⟩ := p
    fin_cases n
    exacts [a1, a2, a3, a4, a5, a6]
  obtain ⟨o, D⟩ := Beside.duo_of (I := fun i : ι => i.1.1) (S' := S') oJ ht hA hK hC M F W (fun i => i.2.1) (fun i => i.2.2.1) (fun i => i.2.2.2.1) (fun i => i.2.2.2.2.1) (fun i => i.2.2.2.2.2.1) mv
    (fun i => i.2.2.2.2.2.2.2.2) nr
  obtain ⟨⟨cB, _⟩, ⟨cN, _⟩, _, _, cQ, _⟩ := D.close
  obtain ⟨eta, e0, h⟩ : ∀ᶠ i in Beside.far t S S', (∀ x, LB (S' i) t x - LB S t x = 0) ∧ (∀ x, LN (S' i) t x - LN S t x = 0) ∧ ∀ x, LQ (S' i) t x - LQ S t x = 0 :=
    (Beside.od_back cB).and ((Beside.od_back cN).and (Beside.od_back cQ))
  refine ⟨eta, e0, fun I T oI hI IJ M' F' m b pc c => ?_⟩
  obtain ⟨zB, zN, zQ⟩ := h ⟨(I, T), oI, hI, IJ, M', F', m, b, pc⟩ c
  exact one_of_even oI hA hK hC (Relabel.motion_mono IJ M) M' (Beside.flat_mono IJ F) F' hI pc W (mv ⟨(I, T), oI, hI, IJ, M', F', m, b, pc⟩)
    (fun x => sub_eq_zero.1 (zB x)) (fun x => sub_eq_zero.1 (zN x)) fun x => sub_eq_zero.1 (zQ x)
end LCC15
