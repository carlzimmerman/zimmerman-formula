import LCC20_Even
import LCC19_ShutG1
/-! F4 IS FALSE. LCC19's universe that parts along its sheets up to the moment 2 and closes again from then on, by a jump in k_ij. It is made of pieces, its names are in order, it is within the limits, and the action allows it at all other times. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20.Shut
open LCC1 LCC2 LCC3 LCC13 LCC18.Uni
open LCC10 (Real3)
open LCC15 (Within)
open LCC18 (room)
open LCC19 (Apart Inside Passes)
open LCC19.Shut.Turn
open LCC13.World (w0 M0 m0 M0p st0 space_div)

/-- k_ij of a universe with straight axes and no helper -/
lemma gw_bend {T : Set ℝ} {X k : Fin 3 → ℝ → ℝ} {V : ℝ → ℝ} (G : Grows w0 DD T X k V) {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : (gw X).bend e i j = if i = j then X i (e 0) * k i (e 0) else 0 := by
  have s : (gw X).sig e = 0 := by unfold Story.sig; rw [show LCC9.spread (gw X).l e = 0 from space_div 0 e, zero_div]
  rw [bend_usual, s, zero_div, mul_zero, sub_zero]; exact gw_usual G he i j
lemma U_bend (p q : ℝ) {e : Event} (he : 0 < e 0) (i j : Fin 3) : (U p q).bend e i j = if i = j then XX w0 DD p q 1 i (e 0) * KK w0 DD p i (e 0) else 0 := by
  have s : (U p q).sig e = 0 := by unfold Story.sig; rw [show LCC9.spread (U p q).l e = 0 from space_div 0 e, zero_div]
  rw [bend_usual, s, zero_div, mul_zero, sub_zero]; exact par_usual p q Lp M0p one_pos he i j
lemma turn_alone : Alone (Ioi 0) 2 (gw Xt) (fun _ => 1) (fun _ => 0) (fun _ => 0) (fun _ => 0) (fun i j t => if i = j then Xt i t else 0) (fun i j t => if i = j then 2 * Xt i t * kt i t else 0)
    (fun i j t => if i = j then Xt i t * kt i t else 0) (fun _ _ => 0) (fun _ _ _ => 0) fun _ _ _ => 0 where
  N _ := rfl
  h _ _ _ := rfl
  y _ := rfl
  P _ _ := rfl
  nu _ := rfl
  kap _ := rfl
  mu _ := rfl
  keep _ := ⟨rfl, rfl, rfl⟩
  v _ _ _ := rfl
  dn _ _ := hasDerivAt_const _ _
  dx i j t ht := by
    by_cases q : i = j
    · simp only [q, ite_true]; exact grows_t.dX j t ht
    · simp only [q, ite_false]; exact hasDerivAt_const _ _
  bend e he i j := gw_bend grows_t he i j
  dv _ _ _ _ := hasDerivAt_const _ _
lemma kt_two (i : Fin 3) : Two 2 (kt i) := .parts (KK_ca 1 i) (KK_ca (-1) i) (fun _ h => ite_eq_left h) fun _ h => ite_eq_right (not_lt.2 (le_of_lt h))
lemma Xt_cx (i j : Fin 3) : ContinuousAt (fun t => if i = j then Xt i t else 0) 2 := by
  by_cases q : i = j
  · simp only [q, ite_true]; exact Xt_ca j
  · simp only [q, ite_false]; exact continuousAt_const
lemma two_in : (2 : ℝ) ∈ Ioi (0 : ℝ) := mem_Ioi.2 two_pos
lemma turn_halves : Halves w0 K0 (Ioi 0) {2} 1 (gw Xt) := by
  refine turn_alone.halves isOpen_Ioi (gw_motion grows_t (isOpen_Ioi.sdiff isClosed_singleton) 1) (.of continuousAt_const) (.of continuousAt_const) Xt_cx (fun e he => gw_real fun i => Xt_pos i (by rw [he]; exact two_pos)) (fun i j => ?_) (fun i j => ?_)
    (fun _ => .of continuousAt_const) (.of continuousAt_const) (.of continuousAt_const) (fun _ _ => continuousAt_const) (fun _ _ => .of continuousAt_const) ⟨1, one_pos, .of_forall fun _ => le_rfl⟩ ⟨0, one_pos, .of_forall fun s j => by simp⟩ two_in contDiff_const
  · by_cases q : i = j
    · simp only [q, ite_true]; exact ((Two.of continuousAt_const).mul (.of (Xt_ca j))).mul (kt_two j)
    · simp only [q, ite_false]; exact .of continuousAt_const
  · by_cases q : i = j
    · simp only [q, ite_true]; exact (Two.of (Xt_ca j)).mul (kt_two j)
    · simp only [q, ite_false]; exact .of continuousAt_const
lemma turn_names : Names w0 K0 (Ioi 0) {2} 1 (gw Xt) where
  now := turn_alone.now tendsto_const_nhds (fun _ => tendsto_const_nhds) continuousAt_const continuousAt_const
  paced := turn_alone.paced continuousAt_const Xt_cx
  still := turn_alone.still fun _ => continuousAt_const
  idle := turn_alone.idle isOpen_Ioi fun _ _ _ _ => rfl
/-- before the moment 2 it is the universe with beat 1, after it the one with beat -1 -/
lemma like {p q t : ℝ} (hX : ∀ i, Xt i t = XX w0 DD p q 1 i t) (e : Event) (he : e 0 = t) : (gw Xt).h e = (U p q).h e := by
  funext i j; rw [U_h]; show (if i = j then Xt i (e 0) else 0) = _; rw [he, hX]
lemma turn_near {p q t : ℝ} (ht : t ∈ Ioi (0 : ℝ) \ {2}) (hX : ∀ i, Xt i t = XX w0 DD p q 1 i t) (hk : ∀ i, kt i t = KK w0 DD p i t) : Within w0 K0 1 t (gw Xt) := by
  have t0 : 0 < t := ht.1
  have W := (U_in p q).2.2.2.2.1 t t0
  refine within_same (S := U p q) (fun e he => ⟨rfl, rfl, like hX e he⟩) (fun e he => ?_) W
  obtain ⟨_, _, _, _, R, _⟩ := W
  rw [grow_same (like hX e he) (by
    funext i j
    rw [gw_bend grows_t (by rw [he]; exact ht), U_bend p q (by rw [he]; exact t0), he, hX, hk])]
  exact R.grows e he
lemma turn_within (t : ℝ) (ht : t ∈ Ioi (0 : ℝ) \ {2}) : Within w0 K0 1 t (gw Xt) := by
  rcases lt_or_gt_of_ne (show t ≠ 2 from ht.2) with h | h
  · exact turn_near (p := 1) (q := 0) ht (fun i => ite_eq_left h) fun i => ite_eq_left h
  · exact turn_near (p := -1) (q := qq) ht (fun i => ite_eq_right (not_lt.2 h.le)) fun i => ite_eq_right (not_lt.2 h.le)
lemma turn_inside (t : ℝ) (ht : t ∈ Ioi (0 : ℝ) ∩ {2}) : Inside w0 K0 1 t (gw Xt) := by
  rw [show t = 2 from ht.2]
  have hX : ∀ i, Xt i 2 = XX w0 DD 1 0 1 i 2 := fun i => by unfold Xt; rw [ite_eq_right (lt_irrefl _)]; exact LCC19.Shut.Turn.join i
  exact inside_same (S := U 1 0) (fun e he => ⟨rfl, rfl, like hX e he⟩) ((U_in 1 0).2.2.2.2.1 2 two_pos)
theorem _root_.LCC20.f4_false : ¬ LCC20.F4 := fun F => by
  have P := F 1 w0 K0 (Ioi 0) {2} 1 (gw Xt) isOpen_Ioi (one_apart _ _) one_pos (st0 1) turn_halves turn_names turn_within turn_inside
  let e : Event := Fin.cons 2 0
  have e2 : e 0 = 2 := rfl
  obtain ⟨y, hy⟩ := (P.bend 1 1).1 e ⟨two_in, rfl⟩
  have nr : ∀ᶠ u : Event in 𝓝 e, u 0 ∈ Ioi (0 : ℝ) := time_cont.continuousAt.eventually (isOpen_Ioi.mem_nhds two_in)
  have x0 : XX w0 DD 1 0 1 1 2 ≠ 0 := (XX_pos 1 0 1 Lp M0p 1 two_pos).ne'
  have lo : y = XX w0 DD 1 0 1 1 2 * KK w0 DD 1 1 2 := by
    have nb : (𝓝[{u : Event | u 0 < e 0}] e).NeBot := At_ne (O := Iio (e 0)) inferInstance
    have c : ContinuousAt (fun u : Event => XX w0 DD 1 0 1 1 (u 0) * KK w0 DD 1 1 (u 0)) e := ContinuousAt.comp (g := fun t => XX w0 DD 1 0 1 1 t * KK w0 DD 1 1 t) (f := fun u : Event => u 0) ((XX_ca 1 0 1).mul (KK_ca 1 1)) time_cont.continuousAt
    refine tendsto_nhds_unique ((hy.mono_left (nhdsWithin_mono e (s := {u : Event | u 0 < e 0}) fun u hu => fun q => (ne_of_lt (show u 0 < 2 from hu)) q)).congr' ?_) (c.tendsto.mono_left nhdsWithin_le_nhds)
    filter_upwards [self_mem_nhdsWithin, nhdsWithin_le_nhds nr] with u hu h0
    have hu : u 0 < 2 := hu
    rw [gw_bend grows_t ⟨h0, ne_of_lt hu⟩, ite_eq_left rfl]; unfold Xt kt; rw [ite_eq_left hu, ite_eq_left hu]
  have hi : y = XX w0 DD 1 0 1 1 2 * KK w0 DD (-1) 1 2 := by
    have nb : (𝓝[{u : Event | e 0 < u 0}] e).NeBot := At_ne (O := Ioi (e 0)) inferInstance
    have c : ContinuousAt (fun u : Event => XX w0 DD (-1) qq 1 1 (u 0) * KK w0 DD (-1) 1 (u 0)) e := ContinuousAt.comp (g := fun t => XX w0 DD (-1) qq 1 1 t * KK w0 DD (-1) 1 t) (f := fun u : Event => u 0) ((XX_ca (-1) qq 1).mul (KK_ca (-1) 1)) time_cont.continuousAt
    rw [← LCC19.Shut.Turn.join]
    refine tendsto_nhds_unique ((hy.mono_left (nhdsWithin_mono e (s := {u : Event | e 0 < u 0}) fun u hu => fun q => (ne_of_gt (show 2 < u 0 from hu)) q)).congr' ?_) (c.tendsto.mono_left nhdsWithin_le_nhds)
    filter_upwards [self_mem_nhdsWithin, nhdsWithin_le_nhds nr] with u hu h0
    have hu : 2 < u 0 := hu
    rw [gw_bend grows_t ⟨h0, ne_of_gt hu⟩, ite_eq_left rfl]; unfold Xt kt; rw [ite_eq_right hu.not_gt, ite_eq_right hu.not_gt]
  have k := mul_left_cancel₀ x0 (lo.symm.trans hi)
  have r3 := (room_pos (w := w0) (D := DD) 1 Lp M0p (t := 2) two_pos).ne'
  unfold KK at k
  rw [rm_same, vd_abs ab1, div_left_inj' r3] at k
  have one : LCC18.Uni.sg 1 = 1 := by simp [LCC18.Uni.sg]
  rw [one] at k
  linarith
end LCC20.Shut
#print axioms LCC20.f4_false
