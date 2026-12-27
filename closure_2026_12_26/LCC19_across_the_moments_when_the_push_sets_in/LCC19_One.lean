import LCC19_p13Seen
import LCC19_p13Once
import LCC19_p13Calm
/-! ONE SLICE, in the wider class: the state as one would measure it (shape, usual bending, places, speeds) tells k_ij, clock, push, the helper's spreading and the change of the state. No use is made of `Shallow`: when the usual bending is given along with k_ij, their difference is the helper's part. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S S' : Story k}
/-- the same usual bending, the same k_ij and the same clock: the helper's part is the same -/
lemma seen_sig (M : Motion w K J A S) (ht : t ∈ J) (s : Seen t S S') (b : Same t S S') (n : ∀ e, e 0 = t → S'.N e = S.N e) {e : Event} (he : e 0 = t) : S'.sig e = S.sig e := by
  have hJ : e 0 ∈ J := by rwa [he]
  have a := bend_usual S e 0 0; have a' := bend_usual S' e 0 0
  rw [b.bend e he, s.usual e he, s.shape e he, n e he, a] at a'
  have h0 : S.h e 0 0 ≠ 0 := ((M.h.2 e hJ).diag_pos (i := 0)).ne'
  have n0 := (M.N.2 e hJ).ne'
  have b : S.h e 0 0 * (S.sig e / S.N e) = S.h e 0 0 * (S'.sig e / S.N e) := by linarith
  have := mul_left_cancel₀ h0 b
  field_simp at this; exact this.symm
lemma seen_spread (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Seen t S S') (b : Same t S S') (n : ∀ e, e 0 = t → S'.N e = S.N e) (e : Event) (he : e 0 = t) : LCC9.spread S'.l e = LCC9.spread S.l e := by
  have hJ : e 0 ∈ J := by rwa [he]
  rw [sig_root M hJ, sig_root M' hJ, seen_sig M ht s b n he]; unfold Story.root; rw [s.shape e he]
/-- THE STATE OF ONE SLICE, in worlds of any shape -/
theorem slice (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') {lo hi d C : ℝ} (pc : Pace A t S S') (R : Reach w K A t S lo hi d C) (s : Seen t S S') :
    Same t S S' ∧ Told w t S S' ∧ Moves K t S S' := by
  have b := seen_same oJ hA hK M M' ht s pc R
  have T := told oJ hA hK M M' ht b pc R
  exact ⟨b, T, moves oJ hA hK M M' ht b T fun e he => seen_sig M ht s b T.clock he⟩
end LCC19
