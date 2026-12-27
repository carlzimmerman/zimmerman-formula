import LCC15_Later1
import LCC15_Later4
import LCC15_DuoLater
import LCC15_Close
/-! ONE STATE AT ONE MOMENT, ONE STATE SHORTLY BEFORE AND AFTER. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open Later in
/-- ONE STATE AT ONE MOMENT, ONE STATE SHORTLY BEFORE AND AFTER -/
theorem later {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k} (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B)
    (hthr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Flat K J S) (F' : Flat K J S')
    (L : Look K t S S') (pc : ∀ s ∈ J, Pace A s S S') (W : ∀ s ∈ J, Within w K A s S) : ∀ᶠ s in 𝓝 t, Look K s S S' := by
  have m := (mov_of_look oJ hA hK hC M M' F F' ht (pc t ht) (W t ht) L).1
  have u := mv_u oJ hA hK M M' F F' ht m
  have : Nonempty (Ix K) := ⟨.inl 0⟩
  -- the largest difference of the moving data
  let e : J → ℝ := fun i => top (mv (K := K) A S S') i
  have e0 : ∀ i, 0 ≤ e i := fun i => top0 _ _
  have et : Tendsto e (nearJ J t) (𝓝 0) := (top_to u).comp tendsto_comap
  have le : ∀ᶠ i : J in nearJ J t, ∀ n : Ix K, |mv A S S' n i| ≤ 1 * |e i| := by
    have a : ∀ᶠ i : J in nearJ J t, ∀ n : Ix K, |mv A S S' n i| ≤ top (mv A S S') i := tendsto_comap.eventually (le_top u)
    filter_upwards [a] with i h n
    rw [one_mul, abs_of_nonneg (e0 i)]; exact h n
  have le' := le.mono fun (i : J) h => (mv_all (P := fun y => |y| ≤ 1 * |e i|)).1 h
  have hk : On (nearJ J t) e fun i => Lk S' i - Lk S i := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.1⟩
  have hV : On (nearJ J t) e fun i => LV S' A i - LV S A i := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.2.1⟩
  obtain ⟨o, D⟩ := duo_later oJ ht hA hK hC hthr M M' F F' L pc W e0 et ⟨1, zero_le_one, le'.mono fun i h => h.1⟩ ⟨1, zero_le_one, le'.mono fun i h => h.2.1⟩ ⟨1, zero_le_one, le'.mono fun i h => h.2.2.1⟩
    hk hV ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.2.2⟩
  have H := D.close
  obtain ⟨C, C0, r⟩ := mr_e oJ hA hK M M' F F' ht (hthr _ ht) m.V D H hk hV
  -- so they stay zero for a while
  classical
  have z := settle (f := mv (K := K) A S S') (f' := fun n s => if h : s ∈ J then mr w J A S S' n ⟨s, h⟩ else 0) u oJ ht
    (fun n s hs => by simp only [hs, dite_true]; exact mv_d oJ hA hK M M' F F' n ⟨s, hs⟩)
    ⟨C, C0, by
      filter_upwards [eventually_comap.1 r, oJ.mem_nhds ht] with s h hs n
      simp only [hs, dite_true]
      exact (h ⟨s, hs⟩ rfl n).trans_eq (by rw [abs_of_nonneg (e0 _)])⟩
  -- and with them all the rest
  obtain ⟨⟨C1, _, h1⟩, _⟩ := H.1
  obtain ⟨⟨C2, _, h2⟩, _⟩ := H.2.1
  obtain ⟨C3, _, h3⟩ := H.2.2.2.2.1
  filter_upwards [z, eventually_comap.1 h1, eventually_comap.1 h2, eventually_comap.1 h3, oJ.mem_nhds ht] with s z h1 h2 h3 hs
  have ez : e ⟨s, hs⟩ = 0 := le_antisymm (ciSup_le fun n => by rw [z n, abs_zero]) (e0 _)
  have zero : ∀ {C y : ℝ}, |y| ≤ C * |e ⟨s, hs⟩| → y = 0 := fun h => abs_nonpos_iff.1 (by rwa [ez, abs_zero, mul_zero] at h)
  obtain ⟨a, b, c, d, f, g⟩ := (mv_all (P := fun y => y = 0)).1 z
  have m' : Mov K A s S S' := ⟨fun x => sub_eq_zero.1 (a x), fun j q h => sub_eq_zero.1 (b ⟨(j, q), h⟩), fun j q h => sub_eq_zero.1 (c ⟨(j, q), h⟩), sub_eq_zero.1 d, sub_eq_zero.1 f, sub_eq_zero.1 g⟩
  exact (one_of_even oJ hA hK hC M M' F F' hs (pc s hs) (W s hs) m' (fun x => sub_eq_zero.1 (zero (h1 ⟨s, hs⟩ rfl x))) (fun x => sub_eq_zero.1 (zero (h2 ⟨s, hs⟩ rfl x))) fun x => sub_eq_zero.1 (zero (h3 ⟨s, hs⟩ rfl x))).look
end LCC15
