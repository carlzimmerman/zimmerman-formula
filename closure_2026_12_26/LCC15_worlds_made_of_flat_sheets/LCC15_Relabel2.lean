import LCC15_Relabel1
/-! LCC13's theorems when places and speeds are matched only where there is rest mass: the bits without rest mass are given, in the second motion, the places and speeds of the first. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
namespace Relabel
open LCC9 (Glued)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}

/-- how far the places lie apart at the time t; how far the speeds do -/
noncomputable def off (S S' : Story k) (j : Fin k) (i : Fin 3) (e : Event) : ℝ := S.F.v j e i - S'.F.v j e i
noncomputable def lag (S S' : Story k) (j : Fin k) (i : Fin 3) (e : Event) : ℝ := S.speed j e i * S'.N (spot (S.F.v j) e) - D 0 (fun z => S'.F.v j z i) e
/-- the second motion's places, mended -/
noncomputable def mend (t : ℝ) (S S' : Story k) (j : Fin k) (e : Event) : Space :=
  WithLp.toLp 2 fun i => S'.F.v j e i + LCC13.still t (off S S' j i) e + (e 0 - t) * LCC13.still t (lag S S' j i) e
/-- the second motion with mended places -/
noncomputable def Mended (t : ℝ) (S S' : Story k) : Story k := { S' with F := { S'.F with v := mend t S S' } }

section
variable (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J)
include M M' ht
lemma t_off (j : Fin k) (i : Fin 3) : Test A t (off S S' j i) :=
  ⟨fun e he => (M.v1 (by rwa [he]) j i).sub (M'.v1 (by rwa [he]) j i), (M.glue_v j).pair (M'.glue_v j) fun a b => a i - b i⟩
lemma t_lag (j : Fin k) (i : Fin 3) : Test A t (lag S S' j i) := by
  constructor
  · intro e he
    have h : e 0 ∈ J := by rwa [he]
    exact ((speed_c1 M h j i).mul (at_spot M h j le_rfl fun _ h => (M'.n2 h).of_le (by norm_num))).sub (M'.vd h j i)
  · have a : Glued A fun e => S.speed j e i := (((M.glue_v j).map fun u => u i).D 0).pair (Glued_spot (M.glue_v j) M.glued.1) fun a b => a / b
    exact (a.pair (Glued_spot (M.glue_v j) M'.glued.1) fun a b => a * b).pair (((M'.glue_v j).map fun u => u i).D 0) fun a b => a - b

lemma mend_c1 (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (fun z => mend t S S' j z i) e :=
  ((M'.v1 he j i).add (still_c1 (t_off M M' ht j i) e)).add (((contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt.sub contDiffAt_const).mul (still_c1 (t_lag M M' ht j i) e))

/-- how fast the mended places change -/
lemma mend_rate (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 ∈ J) : D 0 (fun z => mend t S S' j z i) e = D 0 (fun z => S'.F.v j z i) e + LCC13.still t (lag S S' j i) e := by
  have a := D_line ((M'.v1 he j i).differentiableAt (by simp)) 0
  have b := D_line ((still_c1 (t_off M M' ht j i) e).differentiableAt (by simp)) 0
  have c := D_line ((still_c1 (t_lag M M' ht j i) e).differentiableAt (by simp)) 0
  have d : HasDerivAt (fun r : ℝ => (e + r • (Pi.single 0 1 : Event)) 0 - t) 1 0 := by
    have : (fun r : ℝ => (e + r • (Pi.single 0 1 : Event)) 0 - t) = fun r => e 0 + r - t := by funext r; simp
    rw [this]; exact ((hasDerivAt_id (0 : ℝ)).const_add (e 0)).sub_const t
  have m := D_line ((mend_c1 M M' ht j i he).differentiableAt (by simp)) 0
  rw [still_rate (t_off M M' ht j i)] at b
  rw [still_rate (t_lag M M' ht j i)] at c
  have := m.unique ((a.add b).add (d.mul c))
  rw [this]; simp

lemma mend_glue (j : Fin k) : Glued A (mend t S S' j) := fun e i => by
  have a := (M'.glue_v j) e i
  have b : ∀ n, _ := fun n => still_glue (t := t) (t_off M M' ht j n).glue e i
  have c : ∀ n, _ := fun n => still_glue (t := t) (t_lag M M' ht j n).glue e i
  have d : (e + A • (Pi.single i.succ 1 : Event)) 0 = e 0 := by simp
  unfold mend; congr 1; funext n; rw [a, b, c, d]
omit M M' ht in
lemma mend_on (j : Fin k) {e : Event} (he : e 0 = t) : mend t S S' j e = S.F.v j e := by
  ext i
  show S'.F.v j e i + LCC13.still t (off S S' j i) e + (e 0 - t) * LCC13.still t (lag S S' j i) e = _
  rw [still_on he, he]; unfold off; ring
omit M M' ht in
lemma spot_on (j : Fin k) {e : Event} (he : e 0 = t) : spot (mend t S S' j) e = spot (S.F.v j) e := by unfold spot; rw [mend_on j he]
lemma rate_on (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 = t) : D 0 (fun z => mend t S S' j z i) e = S.speed j e i * S'.N (spot (S.F.v j) e) := by
  rw [mend_rate M M' ht j i (by rwa [he]), still_on he]; unfold lag; ring
lemma speed_on (j : Fin k) {e : Event} (he : e 0 = t) : (Mended t S S').speed j e = S.speed j e := by
  funext i
  have n : S'.N (spot (S.F.v j) e) ≠ 0 := (M'.N.2 (spot (S.F.v j) e) (by show e 0 ∈ J; rwa [he])).ne'
  show D 0 (fun z => mend t S S' j z i) e / S'.N (spot (mend t S S' j) e) = _
  rw [rate_on M M' ht j i he, spot_on j he, mul_div_cancel_right₀ _ n]
end

/-- where there is rest mass nothing is changed -/
lemma twin (hK : Stuff K A) (cB : Carried K B) (M' : Motion w K J A S') (ht : t ∈ J)
    (v : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e) (u : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e) :
    Twin K S'.F.v (mend t S S') := fun j e => by
  by_cases h : (K j).M (place e) = 0
  · refine Or.inl ⟨h, ?_⟩
    have := cB j (place e); rw [h, mul_zero] at this
    exact abs_eq_zero.1 (le_antisymm this (abs_nonneg _))
  · refine Or.inr ?_
    have pc : Continuous place := (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => continuous_apply _)
    filter_upwards [((hK.smooth j).1.comp pc).continuousAt.eventually_ne h] with z hz
    have hz' : (K j).M (place (Fin.cons t fun i => z i.succ)) ≠ 0 := hz
    have a := v j (Fin.cons t fun i => z i.succ) rfl hz'
    have b := u j (Fin.cons t fun i => z i.succ) rfl hz'
    ext i
    show S'.F.v j z i + LCC13.still t (off S S' j i) z + (z 0 - t) * LCC13.still t (lag S S' j i) z = _
    have c : LCC13.still t (off S S' j i) z = 0 := by unfold LCC13.still off; rw [a, sub_self]
    have d : LCC13.still t (lag S S' j i) z = 0 := by
      have n : S'.N (spot (S'.F.v j) (Fin.cons t fun i => z i.succ)) ≠ 0 := (M'.N.2 _ ht).ne'
      have s : spot (S.F.v j) (Fin.cons t fun i => z i.succ) = spot (S'.F.v j) (Fin.cons t fun i => z i.succ) := by unfold spot; rw [a]
      unfold LCC13.still lag; rw [← b, s]; unfold Story.speed; rw [div_mul_cancel₀ _ n, sub_self]
    rw [c, d]; ring

/-- the second motion with mended places is a motion for a while -/
lemma mended (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (cB : Carried K B) (M : Motion w K J A S) (M' : Motion w K J A S')
    (h : ∀ e, e 0 = t → S'.h e = S.h e)
    (v : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e) (u : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e) :
    ∃ I, IsOpen I ∧ t ∈ I ∧ I ⊆ J ∧ Motion w K I A (Mended t S S') := by
  let f : Fin k → Event → ℝ := fun j e => S'.N (spot (mend t S S' j) e) ^ 2 - ∑ a, ∑ b, S'.h (spot (mend t S S' j) e) a b * D 0 (fun z => mend t S S' j z a) e * D 0 (fun z => mend t S S' j z b) e
  have vv : ∀ j e, e 0 ∈ J → ContDiffAt ℝ 1 (mend t S S' j) e := fun j e he => (contDiffAt_piLp 2).2 fun i => mend_c1 M M' ht j i he
  have vd : ∀ j i e, e 0 ∈ J → ContDiffAt ℝ 1 (D 0 fun z => mend t S S' j z i) e := fun j i e he => by
    refine ((M'.vd he j i).add (still_c1 (t_lag M M' ht j i) e)).congr_of_eventuallyEq ?_
    filter_upwards [(continuous_apply (0 : Fin 4)).continuousAt.preimage_mem_nhds (oJ.mem_nhds he)] with z hz
    exact mend_rate M M' ht j i hz
  have fc : ∀ j e, e 0 = t → ContinuousAt (f j) e := fun j e he => by
    have hJ : e 0 ∈ J := by rwa [he]
    have sc : ContinuousAt (spot (mend t S S' j)) e := by
      have : spot (mend t S S' j) = fun e => e + LCC4.emb (mend t S S' j e) := funext fun e => LCC4.spot_emb _ _
      rw [this]; exact continuousAt_id.add (LCC4.emb.continuous.continuousAt.comp (vv j e hJ).continuousAt)
    have hs : (spot (mend t S S' j) e) 0 ∈ J := hJ
    refine ContinuousAt.sub (ContinuousAt.pow (ContinuousAt.comp (g := S'.N) (M'.n2 hs).continuousAt sc) 2) ?_
    refine tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => ?_
    exact ((ContinuousAt.comp (g := fun z => S'.h z a b) (M'.h2 hs a b).continuousAt sc).mul (vd j a e hJ).continuousAt).mul (vd j b e hJ).continuousAt
  have fg : ∀ j, Glued A (f j) := fun j e i => by
    have g := mend_glue M M' ht j
    have a := fun n => ((g.map fun u => u n).D 0) e i
    have b := Glued_spot g M'.glued.1 e i
    have c := Glued_spot g M'.glued.2.1 e i
    simp only [f] at *
    simp only [a, b, c]
  have fp : ∀ j e, e 0 = t → 0 < f j e := fun j e he => by
    have hJ : e 0 ∈ J := by rwa [he]
    have n : 0 < S'.N (spot (S.F.v j) e) := M'.N.2 (spot (S.F.v j) e) hJ
    have s := slow_is M hJ j
    have : f j e = S'.N (spot (S.F.v j) e) ^ 2 * (1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e)) := by
      simp only [f, rate_on M M' ht j _ he, spot_on j he, h (spot (S.F.v j) e) he]
      unfold bil; rw [mul_sub, mul_one, Finset.mul_sum]; congr 1
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun b _ => by ring
    rw [this]; positivity
  have ev : ∀ᶠ s in 𝓝 t, s ∈ J ∧ ∀ j, ∀ e, e 0 = s → 0 < f j e := (oJ.eventually_mem ht).and (eventually_all.2 fun j => tube hA (fc j) (fg j) (fp j))
  obtain ⟨I, hI, oI, tI⟩ := eventually_nhds_iff.1 ev
  have IJ : I ⊆ J := fun s hs => (hI s hs).1
  refine ⟨I, oI, tI, IJ, ?_⟩
  have m := motion_mono IJ M'
  exact { told := m.told, N := m.N, h := m.h, l := m.l, y := m.y, P := m.P, even := m.even, keep := m.keep, thr := m.thr
          v := fun j => ⟨fun e he => vv j e (IJ he), fun i e he => vd j i e (IJ he)⟩
          slow := fun j e he => sub_pos.1 ((hI _ he).2 j e rfl)
          glued := by
            obtain ⟨a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, _⟩ := m.glued
            exact ⟨a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, fun j => mend_glue M M' ht j⟩
          obeys := steady_twin (twin hK cB M' ht v u) m.obeys }
end Relabel
open Relabel
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
/-- LCC13's theorems when places and speeds are matched only where there is rest mass -/
theorem look_told (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (cB : Carried K B) (M : Motion w K J A S) (M' : Motion w K J A S') (P : Pace A t S S') (W : Within w K A t S) (L : Look K t S S') :
    Told w t S S' ∧ ∀ e, e 0 = t → LCC9.spread S'.l e = LCC9.spread S.l e := by
  obtain ⟨lo, hi, d, C, R, H⟩ := W
  obtain ⟨I, oI, tI, IJ, m⟩ := mended oJ ht hA hK cB M M' L.shape L.spots L.speed
  have s : Seen t S (Mended t S S') := ⟨L.shape, L.usual, fun j e he => mend_on j he, fun j e he => speed_on M M' ht j he⟩
  obtain ⟨a, b⟩ := g6 k w K I A t lo hi d C S (Mended t S S') oI tI hA hK (motion_mono IJ M) m s P R
  exact ⟨⟨a.clock, a.push, a.flux, a.even⟩, (b H).helper⟩
theorem bend_told (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (cB : Carried K B) (M : Motion w K J A S) (M' : Motion w K J A S') (P : Pace A t S S') (W : Within w K A t S)
    (h : ∀ e, e 0 = t → S'.h e = S.h e) (b : ∀ e, e 0 = t → S'.bend e = S.bend e)
    (v : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e) (u : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e) :
    Told w t S S' ∧ ∀ e, e 0 = t → LCC9.spread S'.l e = LCC9.spread S.l e := by
  obtain ⟨lo, hi, d, C, R, H⟩ := W
  obtain ⟨I, oI, tI, IJ, m⟩ := mended oJ ht hA hK cB M M' h v u
  have s : Same t S (Mended t S S') := ⟨h, b, fun j e he => mend_on j he, fun j e he => speed_on M M' ht j he⟩
  obtain ⟨a, b⟩ := g2 k w K I A t lo hi d C S (Mended t S S') oI tI hA hK (motion_mono IJ M) m s P R H
  exact ⟨⟨a.clock, a.push, a.flux, a.even⟩, b.helper⟩
end LCC15
