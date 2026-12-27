import LCC17_Total
/-! S1: A GRAVITY WAVE PASSES THROUGH A WEAK GALAXY WITH A WORKING PUSH. And the three altered statements, which it proves false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD)
open LCC9 (grad spread dir)
/-- the wave keeps the names, and the action allows it -/
theorem rip_kept : Kept gw gk gs Z0 univ (rip 0) where
  allowed _ h := allowed h
  fair := rip_fair 0
  fair' := by rw [rip_rate]; exact rip_fair 1
  far := rip_far 0
  far' := by rw [rip_rate]; exact rip_far 1
  helper t _ := by
    have : (fun x : Space => spread (rip 0).l (Fin.cons t fun i => x i)) = fun _ => 0 := funext fun x => Finset.sum_eq_zero fun i _ => D00 _
    rw [this]; exact tendsto_const_nhds
  across e _ j := rip_across 0 e j
theorem rip_passes : Passes gw gk gs Z0 (rip 0) := ⟨rip_kept, rip_leaves, rip_there, fun _ => ⟨rfl, rfl, rfl, rfl⟩, rip_band⟩
theorem S1_true : S1 := by
  obtain ⟨la, _, W⟩ := ball_weak
  exact ⟨gw, gk, gs, Z0, hw, la, rip 0, galaxy W, rip_passes⟩
/-! ### the altered statements -/
lemma above : ∃ x, (gw.par gs.mu).edge < (gw.par gs.mu).slope (load gs x) := by
  obtain ⟨la, _, W⟩ := ball_weak
  obtain ⟨e, _, h1, h2, _⟩ := rip_there
  exact ⟨place e, ((galaxy W).2.2.2.2.2.2.2.2.2.2 _ h1 h2).2.2.2.1⟩
theorem F1_false : ¬F1 := fun h => by
  obtain ⟨la, _, W⟩ := ball_weak
  obtain ⟨e, _, _, _, n, _⟩ := rip_there
  exact n (h 2 gw gk gs Z0 hw _ la (rip 0) rfl (weak0 W) above rip_kept e)
theorem F2_false : ¬F2 := fun h => by
  obtain ⟨la, _, W⟩ := ball_weak
  obtain ⟨e, _, h1, h2, _, n⟩ := rip_there
  have a := ((galaxy W).2.2.2.2.2.2.2.2.2.2 _ h1 h2).2.2.2.1
  refine n (h 2 gw gk gs Z0 hw _ la (rip 0) rfl (weak0 W) rip_kept e fun k => ?_)
  rw [k] at a
  have b : 0 ≤ (gw.par gs.mu).edge := by change 0 ≤ cc.a0 * cc.D0 / (1 - cc.D0); change (0 : ℝ) ≤ 1 / 2000000 * (741 / 10000) / (1 - 741 / 10000); norm_num
  exact absurd a (not_lt.2 b)
theorem F3_false : ¬F3 := fun h => by
  obtain ⟨la, _, W⟩ := ball_weak
  obtain ⟨e, h0, h1, h2, n, _⟩ := rip_there
  obtain ⟨c, c0, k⟩ := h 2 gw gk gs Z0 hw _ la (rip 0) rfl (weak0 W) above rip_kept ⟨e, h0, h1, h2, n⟩
  choose T hT using fun i j => (rip_leaves.1 i j).1 2 (c / 2) (half_pos c0)
  obtain ⟨e', t, _, r, l⟩ := k (∑ i, ∑ j, |T i j|)
  have b : ‖(rip 0).s e'‖ ≤ c / 2 := by
    refine (pi_norm_le_iff_of_nonneg (half_pos c0).le).2 fun i => (pi_norm_le_iff_of_nonneg (half_pos c0).le).2 fun j => hT i j e' r.le ?_
    have a1 := Finset.single_le_sum (f := fun j => |T i j|) (fun _ _ => abs_nonneg _) (Finset.mem_univ j)
    have a2 := Finset.single_le_sum (f := fun i => ∑ j, |T i j|) (fun _ _ => Finset.sum_nonneg fun _ _ => abs_nonneg _) (Finset.mem_univ i)
    exact (le_abs_self _).trans (a1.trans (a2.trans (t.trans (le_abs_self _))))
  linarith
end LCC17
