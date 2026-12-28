import LCC20_Zero
import LCC20_Pass2
import LCC19_ShutY0
/-! R3 AND R4. Of the first of two worlds the limits are asked, so it passes the moments (R2). Of the second they are not. Take, on one side of t, the moment nearest to t at which it is not yet known that the second world passes. Up to that moment both pass, so by LCC19's Y1 they are one; hence what the second world comes to there from t's side is what stands in the first, and that is within the limits. So the second world passes this moment too. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube door)
open LCC10 (Shape Real3 mix qi up sD)
open LCC15 (Carried Within Look One)
open LCC18 (Sheets)
open LCC19 (Apart Passes Inside)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {I J Z Z' O : Set ℝ} {A B t z : ℝ} {S S' : Story k}

lemma alike_symm (s : L.Alike K z S S') : L.Alike K z S' S := ⟨fun e he => (s.shape e he).symm, fun e he => (s.bend e he).symm, fun j e he m => (s.spots j e he m).symm, fun j e he m => (s.speed j e he m).symm⟩
/-- what is told of one slice by another is told of the other by it -/
lemma told_symm (hA : 0 < A) (hK : Stuff K A) (L1 : L.Leaf w K A z S) (L2 : L.Leaf w K A z S') (s : L.Alike K z S S') (T : Told w z S S') : Told w z S' S where
  clock e he := (T.clock e he).symm
  push e he := (T.push e he).symm
  even e he := ⟨(T.even e he).1.symm, (T.even e he).2.1.symm, (T.even e he).2.2.symm⟩
  flux e he a := by
    rw [(T.even e he).2.2, L.len_p L2] at a
    refine (T.flux e he ?_).symm
    rw [L.len_p L1]
    rcases L.s_p hA hK L1 L2 s he with h | h
    · rwa [h] at a
    · exact absurd h.1 (not_le.2 a)
/-- two worlds that are one at a time grow alike there -/
lemma grow_one {s : ℝ} (o : One w K s S S') {e : Event} (he : e 0 = s) : S'.grow e = S.grow e := by
  have r : S'.root e = S.root e := by unfold Story.root; rw [o.look.shape e he]
  have b : S'.bend e = S.bend e := by
    funext i j
    rw [bend_usual, bend_usual, o.look.usual e he, o.look.shape e he, o.told.clock e he]
    unfold Story.sig; rw [o.helper e he, r]
  have m : S'.mb e = S.mb e := by unfold Story.mb Story.q; rw [o.look.shape e he, b]
  rw [grow_tr, grow_tr, m]

section course
variable (oJ : IsOpen J) (ap : Apart J Z) (hA : 0 < A) (hK : Stuff K A)
include oJ ap hA hK
/-- AT A MOMENT WHERE THE SECOND WORLD COMES, from one side, to what stands in the first: its two sides tell the same -/
theorem told_beside (hz : z ∈ J ∩ Z) (hO : O = Iio z ∨ O = Ioi z) (one : ∀ᶠ s in 𝓝[O] z, One w K s S S') (P : Passes w K J Z A S) (W' : Halves w K J Z A S') (nm' : Names w K J Z A S') (st' : Firm w K J S'.F S'.l)
    (wi : ∀ s ∈ J \ Z, Within w K A s S) (ins : Inside w K A z S) : Told w z (ice (Iio z) z S') (ice (Ioi z) z S') := by
  have oO := LCC19.Shut.open_off oJ ap
  have M' := W'.between
  obtain ⟨H1, H2⟩ := halves oJ ap hA hK W' hz
  have L1 := H1.leaf oO hA hK M'; have L2 := H2.leaf oO hA hK M'
  have s := one_state oJ ap hA hK W' st' hz
  have pc := one_pace oJ ap hA hK W' nm'.paced hz
  have key : ∀ {O : Set ℝ}, Half w (J \ Z) O z S' → (∀ᶠ s in 𝓝[O] z, One w K s S S') → ∃ lo hi d C, Reach w K A z (ice O z S') lo hi d C := fun {O} H one => by
    refine reach_z hA hK oO M' H (fun e he => ?_) ?_ ins
    · have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
      have eZ : e 0 ∈ J ∩ Z := by rw [he]; exact hz
      have ev : ∀ᶠ u in At O e, One w K (u 0) S S' := At_ev (p := fun s => One w K s S S') (by rw [he]; exact one)
      exact ⟨tendsto_nhds_unique (H.lN he) (((P.N e eZ).1.tendsto.mono_left At_le).congr' (ev.mono fun u o => (o.told.clock u rfl).symm)),
        tendsto_nhds_unique (H.ly he) (((P.push e eZ).1.tendsto.mono_left At_le).congr' (ev.mono fun u o => (o.told.push u rfl).symm)),
        tendsto_nhds_unique (H.lh' he) (((P.h e eZ).1.tendsto.mono_left At_le).congr' (ev.mono fun u o => (o.look.shape u rfl).symm))⟩
    · filter_upwards [one, H.near] with s o hs e he
      obtain ⟨_, _, _, _, R, -⟩ := wi s hs
      rw [grow_one o he]; exact R.grows e he
  rcases hO with rfl | rfl
  · obtain ⟨lo, hi, d, C, R⟩ := key H1 one
    exact L.told hA hK L1 L2 s pc R
  · obtain ⟨lo, hi, d, C, R⟩ := key H2 one
    have T : Told w z (ice (Ioi z) z S') (ice (Iio z) z S') := L.told hA hK L2 L1 (alike_symm s) pc.symm R
    exact told_symm hA hK L2 L1 (alike_symm s) T
/-- THE SECOND WORLD PASSES THE MOMENTS TOO -/
theorem passes_too (cJ : IsPreconnected J) (ht : t ∈ J \ Z) (hC : Carried K B) (thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (P : Passes w K J Z A S) (W' : Halves w K J Z A S') (nm' : Names w K J Z A S') (st' : Firm w K J S'.F S'.l)
    (F : Sheets K J S) (F' : Sheets K J S') (Lk : Look K t S S') (pc : ∀ s ∈ J \ Z, Pace A s S S') (wi : ∀ s ∈ J \ Z, Within w K A s S) (ins : ∀ s ∈ J ∩ Z, Inside w K A s S) : Passes w K J Z A S' := by
  refine pass_of oJ ap hA hK W' st' nm' fun z1 h1 => ?_
  by_contra n1
  let bad : Set ℝ := {z | z ∈ Z ∧ z ∈ uIcc t z1 ∧ ¬ Told w z (ice (Iio z) z S') (ice (Ioi z) z S')}
  have sub : uIcc t z1 ⊆ J := cJ.ordConnected.uIcc_subset ht.1 h1.1
  have fin : bad.Finite := (apart_fin ap isCompact_uIcc sub).subset fun z h => ⟨h.1, h.2.1⟩
  obtain ⟨z0, b0, least⟩ := Set.exists_min_image bad (fun z => |z - t|) fin ⟨z1, h1.2, right_mem_uIcc, n1⟩
  have z0J : z0 ∈ J := sub b0.2.1
  have ne : z0 ≠ t := fun q => ht.2 (q ▸ b0.1)
  obtain ⟨δ, δ0, hδ⟩ := Metric.isOpen_iff.1 (LCC19.Shut.open_off oJ ap) t ht
  have near : ∀ s : ℝ, |s - t| < δ → s ∈ J \ Z := fun s hs => hδ (by rwa [Metric.mem_ball, Real.dist_eq])
  refine b0.2.2 ?_
  -- on a stretch I around t that ends at z0 and holds no other moment of which this is not known
  have go : ∀ (I O : Set ℝ), IsOpen I → IsPreconnected I → t ∈ I → I ⊆ J → (∀ᶠ s in 𝓝[O] z0, s ∈ I) → (O = Iio z0 ∨ O = Ioi z0) → (∀ z ∈ I ∩ Z, z ∈ uIcc t z1 ∧ |z - t| < |z0 - t|) → Told w z0 (ice (Iio z0) z0 S') (ice (Ioi z0) z0 S') := fun I O oI cI tI IJ nr hO good => by
    have apI := LCC19.Shut.apart_mono IJ ap
    have P' : Passes w K I Z A S' := pass_of oI apI hA hK (halves_mono IJ W') (firm_mono IJ st') (names_mono IJ nm') fun z hz => by
      by_contra n
      have g := good z hz
      exact absurd (least z ⟨hz.2, g.1, n⟩) (not_le.2 g.2)
    have o := (LCC19.y12 oI cI apI ⟨tI, ht.2⟩ hA hK hC (fun e he => thr e (IJ he)) (LCC19.Shut.passes_mono IJ P) P' (LCC19.Shut.sheets_mono IJ F) (LCC19.Shut.sheets_mono IJ F') Lk (fun s hs => pc s ⟨IJ hs.1, hs.2⟩)
      (fun s hs => wi s ⟨IJ hs.1, hs.2⟩) fun s hs => ins s ⟨IJ hs.1, hs.2⟩).1.1
    have off : ∀ᶠ s in 𝓝[O] z0, s ∈ J \ Z := sid_near oJ ap z0J (Or.inr ⟨b0.1, hO⟩)
    exact told_beside oJ ap hA hK ⟨z0J, b0.1⟩ hO (by filter_upwards [nr, off] with s h h' using o s ⟨h, h'.2⟩) P W' nm' st' wi (ins z0 ⟨z0J, b0.1⟩)
  have at0 := mem_uIcc.1 b0.2.1
  rcases lt_or_gt_of_ne ne with lt | gt
  · have z1lt : z1 ≤ z0 := by rcases at0 with h | h <;> linarith [h.1, h.2]
    refine go (Ioo z0 (t + δ)) (Ioi z0) isOpen_Ioo isPreconnected_Ioo ⟨lt, by linarith⟩ (fun s hs => ?_) (Ioo_mem_nhdsGT (by linarith)) (.inr rfl) fun z hz => ?_
    · rcases le_or_gt s t with h | h
      · exact cJ.ordConnected.out z0J ht.1 ⟨hs.1.le, h⟩
      · exact (near s (by rw [abs_of_pos (by linarith)]; linarith [hs.2])).1
    · have zt : z < t := by
        by_contra h
        exact (near z (by rw [abs_of_nonneg (by linarith)]; linarith [hz.1.2])).2 hz.2
      exact ⟨mem_uIcc.2 (.inr ⟨z1lt.trans hz.1.1.le, zt.le⟩), by rw [abs_of_neg (by linarith), abs_of_neg (by linarith)]; linarith [hz.1.1]⟩
  · have z1gt : z0 ≤ z1 := by rcases at0 with h | h <;> linarith [h.1, h.2]
    refine go (Ioo (t - δ) z0) (Iio z0) isOpen_Ioo isPreconnected_Ioo ⟨by linarith, gt⟩ (fun s hs => ?_) (Ioo_mem_nhdsLT (by linarith)) (.inl rfl) fun z hz => ?_
    · rcases le_or_gt t s with h | h
      · exact cJ.ordConnected.out ht.1 z0J ⟨h, hs.2.le⟩
      · exact (near s (by rw [abs_of_neg (by linarith)]; linarith [hs.1])).1
    · have zt : t < z := by
        by_contra h
        exact (near z (by rw [abs_of_nonpos (by linarith)]; linarith [hz.1.1])).2 hz.2
      exact ⟨mem_uIcc.2 (.inl ⟨zt.le, hz.1.2.le.trans z1gt⟩), by rw [abs_of_pos (by linarith), abs_of_pos (by linarith)]; linarith [hz.1.2]⟩
end course
theorem r3 : R3 := fun _ _ _ _ _ _ _ _ _ _ oJ cJ ap ht hA hK hC thr W W' nm nm' st st' F F' Lk pc wi ins => by
  have P := r2b oJ ap hA hK W st nm wi ins
  have P' := passes_too oJ ap hA hK cJ ht hC thr P W' nm' st' F F' Lk pc wi ins
  have y := LCC19.y12 oJ cJ ap ht hA hK hC thr P P' F F' Lk pc wi ins
  exact ⟨y.1.1, y.1.2, y.2⟩
theorem r4 : R4 := by
  intro k w K J Z A B t S oJ ap ht hA hK hC thr W nm st F wi
  have U := LCC19.Shut.open_off oJ ap
  obtain ⟨eta, e0, H⟩ := LCC19.beside U ht hA hK hC (fun e he => thr e he.1) W.between (LCC19.Shut.sheets_mono sdiff_subset F) wi
  refine ⟨eta, e0, fun I Z' S' oI tI sI ap' nt W' nm' st' F' m b v pc c => ?_⟩
  have apI := LCC19.Shut.apart_mono sI ap
  have both := LCC19.Shut.apart_union apI ap'
  have oU := LCC19.Shut.open_off oI both
  have sub : I \ (Z ∪ Z') ⊆ J \ Z := fun s h => ⟨sI h.1, fun q => h.2 (.inl q)⟩
  have sub' : I \ (Z ∪ Z') ⊆ I \ Z' := fun s h => ⟨h.1, fun q => h.2 (.inr q)⟩
  have tU : t ∈ I \ (Z ∪ Z') := ⟨tI, fun q => q.elim ht.2 nt⟩
  have o := H (I \ (Z ∪ Z')) S' oU tU sub (LCC19.Relabel.motion_mono sub' W'.between) (LCC19.Shut.sheets_mono sdiff_subset F') m b v pc c
  refine ⟨o, fun cI pc' wi' ins' => ?_⟩
  have WI := halves_mono sI W
  have W2 : Halves w K I (Z ∪ Z') A S' := by rw [union_comm]; exact add_moments oI ap' hA hK W'
  have n2 : Names w K I (Z ∪ Z') A S' := by rw [union_comm]; exact add_names oI ap' hA hK W' nm'
  have a := r3 k w K I (Z ∪ Z') A B t S S' oI cI both tU hA hK hC (fun e he => thr e (sI he)) (add_moments oI apI hA hK WI) W2 (add_names oI apI hA hK WI (names_mono sI nm)) n2 (firm_mono sI st) st' (LCC19.Shut.sheets_mono sI F) F' o.look pc' wi' ins'
  exact ⟨a.1, a.2.1⟩
end LCC20
#print axioms LCC20.r3
#print axioms LCC20.r4
