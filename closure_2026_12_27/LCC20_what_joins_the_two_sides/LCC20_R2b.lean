import LCC20_Ice5
/-! THE CLOCK'S RATE, THE PUSH AND THE EVEN NUMBERS DO NOT JUMP (towards R2 b). Before and after a moment the world comes to two slices in one state (R2 a). By LCC19's theorem on one state, told on one slice alone, they have the same clock, push and even numbers. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube door)
open LCC10 (Shape Real3 mix qi up sD)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O O' : Set ℝ} {A z : ℝ} {S S' : Story k}

/-- two sides, of one world or of two, in one state -/
lemma alike (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (H : Half w J O z S) (M' : LCC19.Motion w K J A S') (H' : Half w J O' z S')
    (shape : ∀ e, e 0 = z → ∀ i j, val O' (fun u => S'.h u i j) e = val O (fun u => S.h u i j) e) (bend : ∀ e, e 0 = z → ∀ i j, val O' (fun u => S'.bend u i j) e = val O (fun u => S.bend u i j) e)
    (spots : ∀ j e, e 0 = z → (K j).M (place e) ≠ 0 ∨ (K j).m (place e) ≠ 0 → S'.F.v j e = S.F.v j e) (speed : ∀ j e, e 0 = z → (K j).M (place e) ≠ 0 → ∀ i, val O' (fun u => S'.speed j u i) e = val O (fun u => S.speed j u i) e) :
    L.Alike K z (ice O z S) (ice O' z S') where
  shape := fun e he => by
    funext i j
    have a := H.lh i j he; have a' := H'.lh i j he
    rw [← val_eq H.ne he a, ← val_eq H'.ne he a']; exact shape e he i j
  bend := fun e he => by
    funext i j
    rw [H.ibend oJ hA hK M, H'.ibend oJ hA hK M', fz, fz, tl_of he]; exact bend e he i j
  spots := fun j e he m => by rw [H.iv j he, H'.iv j he]; exact spots j e he m
  speed := fun j e he m => by
    funext i
    have a := H.lspeed M j i he; have a' := H'.lspeed M' j i he
    rw [← val_eq H.ne he a, ← val_eq H'.ne he a']; exact speed j e he m i

section ask
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W
/-- the two sides of one world are in one state -/
lemma one_state (st : Firm w K J S.F S.l) (hz : z ∈ J ∩ Z) : L.Alike K z (ice (Iio z) z S) (ice (Ioi z) z S) := by
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  refine alike oO hA hK M H1 M H2 (fun e he i j => ?_) (fun e he i j => bend_same oJ ap hA hK W st hz i j he) (fun _ _ _ _ => rfl) fun j e he m i => speed_same oJ ap hA hK W st hz j i he m
  have c := (W.shape e (by rw [he]; exact hz)).1
  have c' : ContinuousAt (fun u => S.h u i j) e := (by fun_prop : Continuous fun h : Shape => h i j).continuousAt.comp c
  rw [val_eq H1.ne he (c'.tendsto.mono_left At_le), val_eq H2.ne he (c'.tendsto.mono_left At_le)]
omit oJ ap hA hK W in
/-- the pace, read from one side -/
lemma pace_lim (M : LCC19.Motion w K J A S) (H : Half w J O z S) : Tendsto (fun s : ℝ => ∫ x in cube A, S.root (Fin.cons s x) * S.N (Fin.cons s x)) (𝓝[O] z) (𝓝 (Sum A z fun e => (ice O z S).root e * (ice O z S).N e)) :=
  H.sum (fun _ hs => (LCC19.troot M hs).fn.mul (LCC19.tN M hs).fn) fun _ he => (H.lroot he).mul (H.lN he)
/-- both sides at one pace -/
lemma one_pace (pc : Paced J Z A S) (hz : z ∈ J ∩ Z) : Pace A z (ice (Iio z) z S) (ice (Ioi z) z S) := by
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  have a := pc z hz
  have e1 := tendsto_nhds_unique (pace_lim M H1) (a.tendsto.mono_left nhdsWithin_le_nhds)
  have e2 := tendsto_nhds_unique (pace_lim M H2) (a.tendsto.mono_left nhdsWithin_le_nhds)
  exact e2.trans e1.symm
/-- at the moment stands what the world comes to from before -/
lemma before_is (nw : Now J Z S) (hz : z ∈ J ∩ Z) {e : Event} (he : e 0 = z) : (ice (Iio z) z S).N e = S.N e ∧ (ice (Iio z) z S).F.y e = S.F.y e ∧ (∀ i, (ice (Iio z) z S).F.P e i = S.F.P e i) ∧ (ice (Iio z) z S).F.nu e = S.F.nu e ∧ (ice (Iio z) z S).F.kap e = S.F.kap e ∧
    (ice (Iio z) z S).F.mu e = S.F.mu e ∧ (ice (Iio z) z S).h e = S.h e := by
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have nb : (At (Iio z) e).NeBot := At_ne (by rw [he]; exact H1.ne)
  have h := nw e (by rw [he]; exact hz)
  have q : 𝓝[{u : Event | u 0 < e 0}] e = At (Iio z) e := by rw [he]; rfl
  unfold Before at h; rw [q] at h
  refine ⟨tendsto_nhds_unique (H1.lN he) h.1, tendsto_nhds_unique (H1.ly he) h.2.1, fun i => tendsto_nhds_unique (H1.lP i he) (h.2.2.1 i), tendsto_nhds_unique (H1.lnu he) h.2.2.2.1, tendsto_nhds_unique (H1.lkap he) h.2.2.2.2.1, tendsto_nhds_unique (H1.lmu he) h.2.2.2.2.2, ?_⟩
  exact tendsto_nhds_unique (H1.lh' he) ((W.shape e (by rw [he]; exact hz)).1.tendsto.mono_left At_le)
omit oJ ap W in
/-- THE LIMITS for the values that a world S' comes to from one side, if these are what stands in S at the moment, and S' grows fast enough on that side. (S' may be S) -/
lemma reach_z (oO : IsOpen (J \ Z)) (M : LCC19.Motion w K (J \ Z) A S') (H1 : Half w (J \ Z) O z S') (b : ∀ e : Event, e 0 = z → (ice O z S').N e = S.N e ∧ (ice O z S').F.y e = S.F.y e ∧ (ice O z S').h e = S.h e)
    (gr : ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → 3 * w.Lam ≤ S'.grow e ^ 2) (ins : LCC19.Inside w K A z S) : ∃ lo hi d C, Reach w K A z (ice O z S') lo hi d C := by
  obtain ⟨lo, hi, d, C, R, -⟩ := ins
  have r : ∀ e, e 0 = z → (ice O z S').root e = S.root e := fun e he => by unfold Story.root; rw [(b e he).2.2]
  have bk : bulk A z (ice O z S') = bulk A z S := Sum_congr fun e he => r e he
  refine ⟨lo, hi, d, C, ⟨⟨R.rate.1, fun e he => by rw [(b e he).1]; exact R.rate.2 e he⟩, fun e e' he he' => ?_, fun e he => ?_, fun f cf gf z0 => ?_, ?_⟩⟩
  · unfold Story.Y; rw [(b e he).1, (b e he).2.1, (b e' he').1, (b e' he').2.1]; exact R.depth e e' he he'
  · -- how fast the slice grows, from that side
    have nb : (At O e).NeBot := At_ne (by rw [he]; exact H1.ne)
    refine ge_of_tendsto ((H1.lgrow oO hA hK M he).pow 2) ?_
    exact (At_ev (e := e) (p := fun s => ∀ e : Event, e 0 = s → 3 * w.Lam ≤ S'.grow e ^ 2) (by rw [he]; exact gr)).mono fun u hu => hu u rfl
  · have e1 : ∀ g : Event → ℝ, (∫ x in cube A, (ice O z S').root (Fin.cons z x) * g (Fin.cons z x)) = ∫ x in cube A, S.root (Fin.cons z x) * g (Fin.cons z x) := fun g =>
      Sum_congr (A := A) (t := z) (f := fun e => (ice O z S').root e * g e) (g := fun e => S.root e * g e) fun e he => by rw [r e he]
    have e2 : (∫ x in cube A, (ice O z S').root (Fin.cons z x) * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of ((ice O z S').h (Fin.cons z x)))⁻¹ i j * D i.succ f (Fin.cons z x) * D j.succ f (Fin.cons z x)) = ∫ x in cube A, S.root (Fin.cons z x) * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of (S.h (Fin.cons z x)))⁻¹ i j * D i.succ f (Fin.cons z x) * D j.succ f (Fin.cons z x) :=
      Sum_congr (A := A) (t := z) (f := fun e => (ice O z S').root e * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of ((ice O z S').h e))⁻¹ i j * D i.succ f e * D j.succ f e) (g := fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of (S.h e))⁻¹ i j * D i.succ f e * D j.succ f e) fun e he => by rw [r e he, (b e he).2.2]
    have z1 : ∫ x in cube A, S.root (Fin.cons z x) * f (Fin.cons z x) = 0 := by rw [← e1 f]; exact z0
    have L := R.long f cf gf z1
    rw [e2, e1 fun e => f e ^ 2]; exact L
  · have t := R.thin
    unfold calm mass at t ⊢; rw [bk]; exact t
/-- FROM BOTH SIDES ONE CLOCK, ONE PUSH, THE SAME EVEN NUMBERS -/
theorem told_z (st : Firm w K J S.F S.l) (nw : Now J Z S) (pc : Paced J Z A S) (hz : z ∈ J ∩ Z) (wi : ∀ s ∈ J \ Z, LCC15.Within w K A s S) (ins : LCC19.Inside w K A z S) : Told w z (ice (Iio z) z S) (ice (Ioi z) z S) := by
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  obtain ⟨lo, hi, d, C, R⟩ := reach_z hA hK oO M H1 (fun e he => have b := before_is oJ ap hA hK W nw hz he; ⟨b.1, b.2.1, b.2.2.2.2.2.2⟩)
    (H1.near.mono fun s hs e he => by obtain ⟨_, _, _, _, R', -⟩ := wi s hs; exact R'.grows e he) ins
  exact L.told hA hK (H1.leaf oO hA hK M) (H2.leaf oO hA hK M) (one_state oJ ap hA hK W st hz) (one_pace oJ ap hA hK W pc hz) R
end ask
end LCC20
