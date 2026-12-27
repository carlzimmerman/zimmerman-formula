import LCC13_World
/-! G4 follows from G2 and G3. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.World
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube door)
open LCC10 (Shape mix Real3)

variable {k : ℕ}

/-- G4 is a consequence of G2 and G3 with these definitions -/
theorem _root_.LCC13.g4_of (h2 : G2) (h3 : G3) : G4 := by
  intro k w M m f A hlam hL heps hthr hp hM hA
  have hk : 0 < 1 + 3 * w.lam / 2 := by rw [hlam]; norm_num
  have hF := size_fine (w := w) hk hL hM
  have hx := (LCC12.e7 k w M m f (Ioi 0) (fun _ => 1) (size w (∑ j, M j)) _ _ _ _ (fun _ => 0) hlam isOpen_Ioi hF continuousOn_const
    (fun t ht => (contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity) : ContDiffAt ℝ 1 (fun t => (∑ j, m j * f j) / size w (∑ j, M j) t ^ 3) t).continuousAt.continuousWithinAt) continuousOn_const
    (fun t ht => (contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity) : ContDiffAt ℝ 1 (fun t => (∑ j, m j) / size w (∑ j, M j) t ^ 3) t).continuousAt.continuousWithinAt)
    (LCC12.held_zero _)).1 (LCC12.e8 k w M m f hlam hL hM).2.1 |>.1
  have hR := fun t (ht : 0 < t) => reaches (A := A) h3 hF 0 hlam heps hx hM hA (t := t) ht
  refine ⟨stuff hp A, motion 0 hlam hthr isOpen_Ioi one_pos hF hx, hR, fun J t S hJ hs ht hS hE hP e he => ?_⟩
  have hF' : Fine J (fun _ => 1) (size w (∑ j, M j)) := ⟨fun t h => hF.N1 t (hs h), fun t h => hF.a2 t (hs h), fun t h => hF.N0 t (hs h), fun t h => hF.a0 t (hs h)⟩
  have hx' : Expands w M m f J (fun _ => 1) (size w (∑ j, M j)) (fun _ => 0) (fun t => (∑ j, m j * f j) / size w (∑ j, M j) t ^ 3) (fun _ => 0) fun t => (∑ j, m j) / size w (∑ j, M j) t ^ 3 :=
    ⟨fun t h => hx.y t (hs h), fun t h => hx.kap t (hs h), fun t h => hx.nu t (hs h), fun t h => hx.mu t (hs h), fun t h => hx.first t (hs h), fun t h => hx.second t (hs h)⟩
  obtain ⟨T, Mv⟩ := h2 k w _ J A t 1 1 0 _ (cosmos w M m f) S hJ ht hA (stuff hp A) (motion 0 hlam hthr hJ one_pos hF' hx') hS hE hP (hR t (hs ht)).1 (hR t (hs ht)).2
  exact ⟨T.clock e he, T.push e he, (Mv.helper e he).trans (space_div 0 e), Mv.shape e he⟩

end LCC13.World
