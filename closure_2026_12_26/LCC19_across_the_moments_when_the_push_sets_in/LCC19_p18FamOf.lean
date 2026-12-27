import LCC18_FamOf
import LCC19_Statement
import LCC19_p13Motion
import LCC19_p13Seen
import LCC19_p13Slip
import LCC19_p15Coer2
import LCC19_p15Flat1
import LCC19_p15Rate1
import LCC19_p18Coer2
import LCC19_p18Flat3
import LCC19_p18NearFacts3
/-! For the wider class of motions: what LCC18_FamOf proves of a motion, changed in 1 place where the wider class asks for it. The slices of stories as a family, a wave let in: S i at the time s i; they meet the equations. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC18
open LCC15 hiding Fm LP LQ Lb Lg Lr Slc fam fam_eqs flat_Y flat_charge flat_clock flat_energy flat_push slc
open LCC1 LCC2 LCC3
open LCC13
variable {ι : Type*} {k : ℕ}
theorem fam_eqs {w : Law} {K : Fin k → Kind} {A : ℝ} {S : ι → Story k} {s : ι → ℝ} (hA : 0 < A) (hK : Stuff K A) (h : ∀ i, ∃ J : Set ℝ, IsOpen J ∧ s i ∈ J ∧ Motion w K J A (S i) ∧ Sheets K J (S i)) :
    (fam w S s).Eqs A w.c (Km K) (Kh K) := by
  have key : ∀ i, ∃ J : Set ℝ, IsOpen J ∧ s i ∈ J ∧ Motion w K J A (S i) ∧ Sheets K J (S i) ∧ Slc A (s i) (S i) := fun i => by
    obtain ⟨J, oJ, hs, M, F⟩ := h i; exact ⟨J, oJ, hs, M, F, slc oJ hA hK M F hs⟩
  have bb : ∀ i x, (fam w S s).b i x = Lb (S i) (s i) x := fun i x => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.b.2 x
  have pp : ∀ i x, (fam w S s).p i x = LP (S i) (s i) x / Lb (S i) (s i) x ^ 2 := fun i x => by unfold LCC18.Fm.p; rw [bb]; rfl
  have gg : ∀ i x, (fam w S s).g w.c i x = gs w.c (w.thr ((S i).F.mu (pt (s i) 0))) (LP (S i) (s i) x / Lb (S i) (s i) x ^ 2) := fun i x => by unfold LCC18.Fm.g; rw [pp]; rfl
  have WW : ∀ i x, (fam w S s).W w.c i x = Ws w.c (w.thr ((S i).F.mu (pt (s i) 0))) (LP (S i) (s i) x / Lb (S i) (s i) x ^ 2) := fun i x => by unfold LCC18.Fm.W; rw [pp]; rfl
  have HH : ∀ i x, (fam w S s).H w.c i x = Hs w.c (w.thr ((S i).F.mu (pt (s i) 0))) (LP (S i) (s i) x / Lb (S i) (s i) x ^ 2) := fun i x => by unfold LCC18.Fm.H; rw [pp]; rfl
  have aa : ∀ i j q, (fam w S s).ga i j q = Lg (S i) j (s i) q := fun i j q => by unfold LCC18.Fm.ga; rw [bb]; rfl
  have vv : ∀ i x, (fam w S s).v i x = Lr (S i) (s i) x * Lb (S i) (s i) x ^ 3 := fun i x => by unfold LCC18.Fm.v; rw [bb]; rfl
  have QQ : ∀ i x, 6 * (fam w S s).Q i x ^ 2 = 6 * LQ (S i) (s i) x ^ 2 + 2 * LZ (S i) (s i) x ^ 2 := fun i x => Lq_sq _ _ _
  exact {
    cr := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.r.1
    pr := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.r.2.1
    r0 := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.r.2.2
    tB := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.B
    tN := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.N
    N0 := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.N0
    cQ := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact ((sl.Q.1.pow 2).add ((sl.Z.1.pow 2).div_const 3)).sqrt
    pQ := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact fun x => by show Lq _ _ _ = Lq _ _ _; unfold Lq; rw [sl.Q.2 x, sl.Z.2 x]
    cU := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.U.1
    pU := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.U.2
    cP := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.P.1
    pP := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact sl.P.2
    th0 := fun i => w.pos _
    cX := fun i j => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact (sl.X j).1
    cw := fun i j => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; exact (sl.w j).1
    tY := fun i => by
      obtain ⟨J, oJ, hs, M, F, sl⟩ := key i
      refine sl.Y.congr' fun x => ?_
      rw [(flat_push oJ hA hK M F hs x).deriv, bb, gg]; rfl
    mean := fun i => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; simp only [vv]; exact flat_Y oJ hA hK M F hs
    energy := fun i φ φ' T => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; simp only [bb, WW, aa, QQ]; exact flat_energy oJ hA hK M F hs T
    clock := fun i φ φ' T => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; simp only [bb, vv, HH, aa, QQ]; exact flat_clock oJ hA hK M F hs T
    charge := fun i φ φ' T => by obtain ⟨J, oJ, hs, M, F, sl⟩ := key i; simp only [vv]; exact flat_charge oJ hA hK M F hs T }
end LCC19
