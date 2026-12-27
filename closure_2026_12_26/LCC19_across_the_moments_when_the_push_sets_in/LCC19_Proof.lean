import LCC19_p18Course
import LCC19_p18Still
import LCC19_p18Wave2
import LCC19_Acts
import LCC19_More
import LCC19_One
import LCC18_Proof
/-! X0, X5, X6, X8, X9; and F1 to F7, false because LCC18's are. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
/-- X0: LCC13's motions are among them -/
theorem x0 : X0 := fun _ _ _ _ _ _ M => {
  toFits := { told := M.told, N := ⟨fun e he => (M.N.1 e he).of_le (by norm_num), M.N.2⟩, h := M.h, l := fun e he => (M.l e he).of_le (by norm_num), y := M.y, P := M.P, even := M.even, keep := M.keep, v := M.v, slow := M.slow, glued := M.glued, thr := M.thr }
  obeys := M.obeys }
section
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}
/-- X5: the universe that parts; its neighbours may cross any such moment -/
theorem h5 : X5 := by
  intro k w M m f A B p q t0 hl hL he ht hK hM hA h0 K U
  obtain ⟨cs, cc, cm, cf, cw, cp⟩ := LCC18.parting_in w M m f A B p q t0 hl hL he ht hK hM hA h0
  have cm' : Motion w K (Ioi 0) A U := x0 _ _ _ _ _ _ cm
  refine ⟨⟨cs, cc, cm', cf, cw, cp⟩, fun J t S oJ pJ hJ tJ MS FS L P => ?_, fun t t0' => ?_⟩
  · have o := h1 k w K J A B t U S oJ pJ tJ hA cs cc (fun _ _ => ht.contDiffAt) (Relabel.motion_mono hJ cm') MS (LCC18.Uni.par_sheets w M m f p q t0 _) FS L P fun s hs => cw s (hJ hs)
    exact ⟨o, LCC18.Uni.read_off o⟩
  · obtain ⟨eta, e0, H⟩ := h2 k w K (Ioi 0) A B t U isOpen_Ioi t0' hA cs cc (fun _ _ => ht.contDiffAt) cm' cf (cw t t0')
    refine ⟨eta, e0, fun I S oI pI tI hI MS FS Ma Bo Wa Cl P => ?_⟩
    have o := (H I S oI tI hI MS FS Ma Bo Wa (P t tI) Cl).2 pI P fun s hs => cw s (hI hs)
    exact ⟨o, LCC18.Uni.read_off o⟩
end
/-- where two lengths are alike at all times of J they grow alike -/
theorem h6a : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S S' : Story k), IsOpen J → t ∈ J → Motion w K J A S → Motion w K J A S' → Flat K J S → Flat K J S' →
    Sheets K J S ∧ Sheets K J S' ∧ Wave t S S' ∧ (LCC18.Box A t S S' ↔ LCC15.Box A t S S') := by
  intro k w K J A t S S' oJ tJ M M' F F'
  have rS := fun e (he : e 0 = t) => LCC18.Uni.flat_side (M.h.2 e (by rw [he]; exact tJ)) (F.round e (by rw [he]; exact tJ)).1
  have rS' := fun e (he : e 0 = t) => LCC18.Uni.flat_side (M'.h.2 e (by rw [he]; exact tJ)) (F'.round e (by rw [he]; exact tJ)).1
  have g := fun e (he : e 0 = t) => LCC18.Uni.stretch_same oJ (fun e he => (F.round e he).1) (e := e) (by rw [he]; exact tJ)
  have g' := fun e (he : e 0 = t) => LCC18.Uni.stretch_same oJ (fun e he => (F'.round e he).1) (e := e) (by rw [he]; exact tJ)
  have s : ∀ {S : Story k}, (∀ e : Event, e 0 = t → 0 < S.h e 1 1 ∧ side S e = √(S.h e 1 1)) → (∀ e : Event, e 0 = t → stretch S e 1 = stretch S e 2) → LCC18.skew A t S = LCC15.skew A t S := fun {S} r g => by
    unfold LCC18.skew LCC15.skew
    congr 1; funext x
    rw [(r _ rfl).2, ← g _ rfl, add_self_div_two]; rfl
  refine ⟨LCC18.Uni.flat_sheets F, LCC18.Uni.flat_sheets F', ⟨fun e he => ?_, fun e he => ?_⟩, ?_⟩
  · rw [(F.round e (by rw [he]; exact tJ)).1, (F'.round e (by rw [he]; exact tJ)).1]; ring
  · rw [g e he, g' e he]; ring
  · have n : ∀ e, e 0 = t → side S e ^ 2 = S.h e 1 1 ∧ side S' e ^ 2 = S'.h e 1 1 := fun e he =>
      ⟨by rw [(rS e he).2, Real.sq_sqrt (rS e he).1.le], by rw [(rS' e he).2, Real.sq_sqrt (rS' e he).1.le]⟩
    constructor
    · intro b
      exact ⟨fun e he => by have := b.names e he; rwa [(n e he).1, (n e he).2] at this, b.size, b.grow, by rw [← s rS g, ← s rS' g']; exact b.skew⟩
    · intro b
      exact ⟨fun e he => by rw [(n e he).1, (n e he).2]; exact b.names e he, b.size, b.grow, by rw [s rS g, s rS' g']; exact b.skew⟩
/-- X6: LCC15's worlds are those without the wave, and so its H1 and H2 -/
theorem h6 : X6 := by
  refine ⟨h6a, ?_, ?_⟩
  · intro k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc W
    obtain ⟨G, G', -, -⟩ := h6a k w K J A t S S' oJ ht M M' F F'
    exact h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' G G' L pc W
  · intro k w K J A B t S oJ ht hA hK hC thr M F W
    obtain ⟨eta, pos, h⟩ := h2 k w K J A B t S oJ ht hA hK hC thr M (h6a k w K J A t S S oJ ht M M F F).1 W
    refine ⟨eta, pos, fun I S' oI tI sI M' F' m b pc c => ?_⟩
    obtain ⟨-, G', v, bx⟩ := h6a k w K I A t S S' oI tI (Relabel.motion_mono sI M) M' (LCC15.Beside.flat_mono sI F) F'
    exact h I S' oI tI sI M' G' m (bx.2 b) v pc c
theorem x8 : X8 := fun _ _ _ _ _ _ oJ hA hK M => smooth_bend oJ hA hK M
theorem x9 : X9 := fun _ _ _ _ _ _ _ _ _ _ _ _ oJ ht hA hK M M' pc R => ⟨fun s => told oJ hA hK M M' ht s pc R, fun s => slice oJ ht hA hK M M' pc R s⟩
/-! ### the altered statements that LCC18 proved false for the narrower class -/
theorem f1_false : ¬ F1 := fun F => LCC18.f1_false fun k w K J A B t S oJ ht hA hK hB hw M s W => by
  obtain ⟨eta, e0, H⟩ := F k w K J A B t S oJ ht hA hK hB hw (x0 _ _ _ _ _ _ M) s W
  exact ⟨eta, e0, fun I S' oI tI IJ M' => H I S' oI tI IJ (x0 _ _ _ _ _ _ M')⟩
theorem f2_false : ¬ F2 := fun F => LCC18.f2_false fun k w K J A B t S oJ ht hA hK hB hw M s W => by
  obtain ⟨eta, e0, H⟩ := F k w K J A B t S oJ ht hA hK hB hw (x0 _ _ _ _ _ _ M) s W
  exact ⟨eta, e0, fun I S' oI tI IJ M' => H I S' oI tI IJ (x0 _ _ _ _ _ _ M')⟩
theorem f3_false : ¬ F3 := fun F => LCC18.f3_false fun k w K J A B t S S' a b c d e f g M M' => F k w K J A B t S S' a b c d e f g (x0 _ _ _ _ _ _ M) (x0 _ _ _ _ _ _ M')
theorem f4_false : ¬ F4 := fun F => LCC18.f4_false fun k w K J A S a b c M => F k w K J A S a b c (x0 _ _ _ _ _ _ M)
theorem f5_false : ¬ F5 := fun F => LCC18.f5_false fun k w K J A B t S S' a b c d e f g M M' => F k w K J A B t S S' a b c d e f g (x0 _ _ _ _ _ _ M) (x0 _ _ _ _ _ _ M')
theorem f6_false : ¬ F6 := fun F => LCC18.f6_false fun k w K J A B t S S' a b c d e f g M M' => F k w K J A B t S S' a b c d e f g (x0 _ _ _ _ _ _ M) (x0 _ _ _ _ _ _ M')
theorem f7_false : ¬ F7 := fun F => LCC18.f7_false fun k w K J A t c S a b d e f M => F k w K J A t c S a b d e f (x0 _ _ _ _ _ _ M)
end LCC19
