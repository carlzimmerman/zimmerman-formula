import LCC13_Seen
/-! Found after the second freeze, by the second reader, and so a theorem of its own beside the frozen G6: with the bending given as one would measure it, `Reach` ALONE is enough for all of G6. `Shallow` is not needed. The helper's spreading is simply read off: G5 gives k_ij, G1 the clock's rate, and the rest of K_ij is the helper's. -/
open MeasureTheory Set
namespace LCC13
open LCC1 LCC2 LCC3
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- the helper's spreading is read off: K_ij, k_ij, N and h are the same -/
theorem sig_seen (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Seen t S S')
    {lo hi d C : ℝ} (pc : Pace A t S S') (R : Reach w K A t S lo hi d C) : ∀ e, e 0 = t → S'.sig e = S.sig e := fun e he => by
  have hJ : e 0 ∈ J := by rwa [he]
  have q := seen_same oJ hA hK M M' ht s pc R
  have T := told oJ hA hK M M' ht q pc R
  have g := grow_usual M ht he; have g' := grow_usual M' ht he
  rw [Alike.s_q s.near he, s.usual e he, T.clock e he, s_grow q he] at g'
  exact (div_left_inj' (M.N.2 e hJ).ne').1 (by linarith)

/-- G6 WITHIN `Reach` ALONE -/
theorem g6_reach_alone (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k) (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A)
    (M : Motion w K J A S) (M' : Motion w K J A S') (s : Seen t S S') (pc : Pace A t S S') (R : Reach w K A t S lo hi d C) : Told w t S S' ∧ Moves K t S S' := by
  have q := seen_same oJ hA hK M M' ht s pc R
  have T := told oJ hA hK M M' ht q pc R
  exact ⟨T, moves oJ hA hK M M' ht q T (sig_seen oJ hA hK M M' ht s pc R)⟩
end LCC13
