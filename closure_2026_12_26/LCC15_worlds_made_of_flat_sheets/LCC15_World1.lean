import LCC15_Statement
import LCC13_World
import LCC13_Long
import LCC13_Seen
/-! The uniform universe as a world made of flat sheets, and H3 from H1 and H2. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15.Uni
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (cube Glued)
open LCC10 (Real3)
open LCC13.World

variable {k : ℕ}

/-- a uniform world is made of flat sheets -/
theorem flat_uni (M m f : Fin k → ℝ) (J : Set ℝ) (N a nu mu : ℝ → ℝ) (l : Event → Space) : Flat (LCC3.spread M m f) J (uni k N a nu mu l) where
  stuff _ _ := ⟨rfl, rfl⟩
  clock _ _ := rfl
  shape _ _ := rfl
  round e _ := ⟨by simp [uni], fun i j h => by simp [uni, h]⟩
  push _ _ := ⟨rfl, rfl, rfl, rfl⟩
  places _ _ _ := ⟨rfl, rfl, rfl⟩

lemma flat_cosmos (w : Law) (M m f : Fin k → ℝ) (J : Set ℝ) : Flat (LCC3.spread M m f) J (cosmos w M m f) := by
  rw [cosmos_is]; exact flat_uni M m f J _ _ _ _ _

theorem carried {M m f : Fin k → ℝ} {B : ℝ} (h : ∀ j, |m j| ≤ B * M j) : Carried (LCC3.spread M m f) B := fun j _ => h j

/-- fine and expanding at fewer times -/
lemma fine_sub {J T : Set ℝ} {N a : ℝ → ℝ} (h : Fine T N a) (s : J ⊆ T) : Fine J N a :=
  ⟨fun t i => h.N1 t (s i), fun t i => h.a2 t (s i), fun t i => h.N0 t (s i), fun t i => h.a0 t (s i)⟩
lemma expands_sub {w : Law} {M m f : Fin k → ℝ} {J T : Set ℝ} {N a y nu kap mu : ℝ → ℝ} (h : Expands w M m f T N a y nu kap mu) (s : J ⊆ T) : Expands w M m f J N a y nu kap mu :=
  ⟨fun t i => h.y t (s i), fun t i => h.kap t (s i), fun t i => h.nu t (s i), fun t i => h.mu t (s i), fun t i => h.first t (s i), fun t i => h.second t (s i)⟩

/-- size and equations of the universe with Lambda -/
lemma cosmos_eqs (w : Law) (M m f : Fin k → ℝ) (h0 : w.lam = 0) (hL : 0 < w.Lam) (hM : 0 < ∑ j, M j) : Fine (Ioi 0) (fun _ => 1) (size w (∑ j, M j)) ∧
    Expands w M m f (Ioi 0) (fun _ => 1) (size w (∑ j, M j)) (fun _ => 0) (fun t => (∑ j, m j * f j) / size w (∑ j, M j) t ^ 3) (fun _ => 0) fun t => (∑ j, m j) / size w (∑ j, M j) t ^ 3 := by
  have hk : 0 < 1 + 3 * w.lam / 2 := by rw [h0]; norm_num
  have hF := size_fine (w := w) hk hL hM
  exact ⟨hF, (LCC12.e7 k w M m f (Ioi 0) (fun _ => 1) (size w (∑ j, M j)) _ _ _ _ (fun _ => 0) h0 isOpen_Ioi hF continuousOn_const
    (fun t ht => (contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity) : ContDiffAt ℝ 1 (fun t => (∑ j, m j * f j) / size w (∑ j, M j) t ^ 3) t).continuousAt.continuousWithinAt) continuousOn_const
    (fun t ht => (contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity) : ContDiffAt ℝ 1 (fun t => (∑ j, m j) / size w (∑ j, M j) t ^ 3) t).continuousAt.continuousWithinAt)
    (LCC12.held_zero _)).1 (LCC12.e8 k w M m f h0 hL hM).2.1 |>.1⟩

lemma cosmos_motion (w : Law) (M m f : Fin k → ℝ) (A : ℝ) (h0 : w.lam = 0) (hL : 0 < w.Lam) (ht : ContDiff ℝ 2 w.thr) (hM : 0 < ∑ j, M j) {J : Set ℝ} (oJ : IsOpen J) (hJ : J ⊆ Ioi 0) :
    Motion w (LCC3.spread M m f) J A (cosmos w M m f) := by
  obtain ⟨hF, hx⟩ := cosmos_eqs w M m f h0 hL hM
  exact motion 0 h0 (ht.of_le (by norm_num)) oJ one_pos (fine_sub hF hJ) (expands_sub hx hJ)

theorem _root_.LCC15.cosmos_in {k : ℕ} (w : Law) (M m f : Fin k → ℝ) (A B : ℝ) (h0 : w.lam = 0) (hL : 0 < w.Lam) (he : w.c.eps ≤ 1) (ht : ContDiff ℝ 2 w.thr) (hK : ∀ j, 0 ≤ M j ∧ 0 ≤ m j * f j ∧ |m j| ≤ B * M j) (hM : 0 < ∑ j, M j) (hA : 0 < A) :
    Stuff (LCC3.spread M m f) A ∧ Carried (LCC3.spread M m f) B ∧ Motion w (LCC3.spread M m f) (Ioi 0) A (cosmos w M m f) ∧ Flat (LCC3.spread M m f) (Ioi 0) (cosmos w M m f) ∧ ∀ t : ℝ, 0 < t → Within w (LCC3.spread M m f) A t (cosmos w M m f) := by
  obtain ⟨hF, hx⟩ := cosmos_eqs w M m f h0 hL hM
  exact ⟨stuff (fun j => ⟨(hK j).1, (hK j).2.1⟩) A, carried fun j => (hK j).2.2, cosmos_motion w M m f A h0 hL ht hM isOpen_Ioi subset_rfl, flat_cosmos w M m f _,
    fun t h => ⟨1, 1, 0, _, reaches g3 hF 0 h0 he hx hM hA h⟩⟩

/-- what `One` says beside the universe -/
lemma read_off {w : Law} {M m f : Fin k → ℝ} {J : Set ℝ} {S : Story k} (h : ∀ s ∈ J, One w (LCC3.spread M m f) s (cosmos w M m f) S) :
    ∀ e, e 0 ∈ J → S.N e = 1 ∧ S.F.y e = 0 ∧ LCC9.spread S.l e = 0 := fun e he =>
  ⟨(h _ he).told.clock e rfl, (h _ he).told.push e rfl, ((h _ he).helper e rfl).trans (space_div 0 e)⟩

theorem _root_.LCC15.h3_of (h1 : H1) (h2 : H2) : H3 := by
  intro k w M m f A B h0 hL he ht hK hM hA K U
  have c := cosmos_in w M m f A B h0 hL he ht hK hM hA
  obtain ⟨cs, cc, cm, cf, cw⟩ := id c
  refine ⟨c, fun J t S oJ pJ hJ tJ MS FS L P => ?_, fun t t0 => ?_⟩
  · have o := h1 k w K J A B t U S oJ pJ tJ hA cs cc (fun _ _ => ht.contDiffAt) (cosmos_motion w M m f A h0 hL ht hM oJ hJ) MS (flat_cosmos w M m f _) FS L P fun s hs => cw s (hJ hs)
    exact ⟨o, read_off o⟩
  · obtain ⟨eta, e0, H⟩ := h2 k w K (Ioi 0) A B t U isOpen_Ioi t0 hA cs cc (fun _ _ => ht.contDiffAt) cm cf (cw t t0)
    refine ⟨eta, e0, fun I S oI pI tI hI MS FS Ma Bo Cl P => ?_⟩
    have o := (H I S oI tI hI MS FS Ma Bo (P t tI) Cl).2 pI P fun s hs => cw s (hI hs)
    exact ⟨o, read_off o⟩

end LCC15.Uni
