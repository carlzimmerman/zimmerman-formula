import LCC20_Asks
/-! WHAT THE ACTION ASKS (R2 a): k_ij does not jump, nor do its slopes in space, nor does the speed of matter with rest mass. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole
open LCC4 (HasD D_near)
open LCC10 (Shape Real3 mix qi up)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-- a bending that is paired to nothing with every change of the lengths is none -/
lemma no_bend {h β : Shape} (rh : Real3 h) (sβ : ∀ i j, β i j = β j i)
    (H : ∀ X : Shape, (∀ i j, X i j = X j i) → ∑ i, ∑ j, up (qi h) β i j * up (qi h) X j i - (∑ i, up (qi h) β i i) * ∑ i, up (qi h) X i i = 0) : β = 0 := by
  have d := LCC10.real_det rh
  have sh := LCC10.real_symm rh
  set M : Matrix (Fin 3) (Fin 3) ℝ := Matrix.of h with hM
  set B : Matrix (Fin 3) (Fin 3) ℝ := Matrix.of β with hB
  have MQ : M * M⁻¹ = 1 := Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 d.ne')
  have QM : M⁻¹ * M = 1 := Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 d.ne')
  have sM : M.transpose = M := by ext i j; exact sh j i
  have sB : B.transpose = B := by ext i j; exact sβ j i
  have sQ : (M⁻¹).transpose = M⁻¹ := by rw [Matrix.transpose_nonsing_inv, sM]
  have u : ∀ (X : Shape) i j, up (qi h) X i j = (M⁻¹ * Matrix.of X) i j := fun X i j => by rw [Matrix.mul_apply]; rfl
  have t2 : ∀ P R : Matrix (Fin 3) (Fin 3) ℝ, ∑ i, ∑ j, P i j * R j i = (P * R).trace := fun P R => by simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply]
  have H' : ∀ X : Matrix (Fin 3) (Fin 3) ℝ, X.transpose = X → (M⁻¹ * B * (M⁻¹ * X)).trace - (M⁻¹ * B).trace * (M⁻¹ * X).trace = 0 := fun X sX => by
    have a := H X fun i j => by have := congrFun (congrFun sX j) i; exact this
    have e1 : ∀ i j, up (qi h) β i j = (M⁻¹ * B) i j := u β
    have e2 : ∀ i j, up (qi h) X i j = (M⁻¹ * X) i j := u X
    have b : ∑ i, ∑ j, (M⁻¹ * B) i j * (M⁻¹ * X) j i - (∑ i, (M⁻¹ * B) i i) * ∑ i, (M⁻¹ * X) i i = 0 := by simpa only [e1, e2] using a
    rw [t2] at b; exact b
  have τ : (M⁻¹ * B).trace = 0 := by
    have a := H' M sM
    rw [QM, mul_one, Matrix.trace_one, Fintype.card_fin] at a; push_cast at a; linarith
  have sC : (M⁻¹ * B * M⁻¹).transpose = M⁻¹ * B * M⁻¹ := by rw [Matrix.transpose_mul, Matrix.transpose_mul, sQ, sB, mul_assoc]
  have a := H' (M⁻¹ * B * M⁻¹) sC
  rw [τ, zero_mul, sub_zero, ← mul_assoc, ← t2] at a
  have c0 : ∀ i j, (M⁻¹ * B * M⁻¹) i j = 0 := fun i j => by
    have q : ∑ i, ∑ j, (M⁻¹ * B * M⁻¹) i j ^ 2 = 0 := by
      rw [← a]; refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      have : (M⁻¹ * B * M⁻¹) j i = (M⁻¹ * B * M⁻¹) i j := congrFun (congrFun sC i) j
      rw [this, pow_two]
    have q1 := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => Finset.sum_nonneg fun j _ => sq_nonneg _).1 q i (Finset.mem_univ i)
    have q2 := (Finset.sum_eq_zero_iff_of_nonneg fun j _ => sq_nonneg _).1 q1 j (Finset.mem_univ j)
    exact (pow_eq_zero_iff two_ne_zero).1 q2
  have C0 : M⁻¹ * B * M⁻¹ = 0 := by ext i j; exact c0 i j
  have B0 : B = M * (M⁻¹ * B * M⁻¹) * M := by
    rw [show M * (M⁻¹ * B * M⁻¹) * M = (M * M⁻¹) * B * (M⁻¹ * M) by simp only [mul_assoc], MQ, QM, one_mul, mul_one]
  rw [C0, mul_zero, zero_mul] at B0
  funext i j; exact congrFun (congrFun B0 i) j

section half
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (H : Half w J O z S)
include H
/-- the values from one side: q, sqrt(h), k_ij with one index up, its trace -/
lemma Half.val_mb {e : Event} (he : e 0 = z) {h : Shape} (hh : Tendsto S.h (At O e) (𝓝 h)) (rh : Real3 h) (i j : Fin 3) : Tendsto (fun u => S.mb u i j) (At O e) (𝓝 (up (qi h) (fun a b => val O (fun u => S.bend u a b) e) i j)) := by
  show Tendsto (fun u => ∑ l, S.q u i l * S.bend u l j) (At O e) (𝓝 (∑ l, qi h i l * val O (fun u => S.bend u l j) e))
  refine tendsto_finsetSum _ fun l _ => ?_
  have c : ContinuousAt (fun h : Shape => qi h i l) h := (LCC10.cd_qi (n := 1) (h := fun h : Shape => h) (x := h) (fun i j => by fun_prop) (LCC10.real_det rh) i l).continuousAt
  exact (c.tendsto.comp hh).mul ((H.bend l j).val H.ne he)
include oJ M in
lemma Half.val_shape {X : Shape} (sX : ∀ i j, X i j = X j i) {e : Event} (he : e 0 = z) {h : Shape} (hh : Tendsto S.h (At O e) (𝓝 h)) (rh : Real3 h) :
    val O (LCC20.cov w S (fun a b => mix 0 0 X a b, 0, 0, 0)) e = √(Matrix.of h).det * (∑ i, ∑ j, up (qi h) (fun a b => val O (fun u => S.bend u a b) e) i j * up (qi h) X j i - (∑ i, up (qi h) (fun a b => val O (fun u => S.bend u a b) e) i i) * ∑ i, up (qi h) X i i) / (16 * Real.pi * w.c.G) := by
  have c1 : Tendsto S.root (At O e) (𝓝 √(Matrix.of h).det) := by
    have c : Continuous fun h : Shape => √(Matrix.of h).det := by
      refine Real.continuous_sqrt.comp ?_
      have : Continuous fun h : Shape => (Matrix.of h : Matrix (Fin 3) (Fin 3) ℝ) := continuous_id
      exact this.matrix_det
    exact (c.tendsto h).comp hh
  have c2 : ∀ i j, Tendsto (fun u => up (S.q u) X i j) (At O e) (𝓝 (up (qi h) X i j)) := fun i j => by
    refine tendsto_finsetSum _ fun l _ => ?_
    have c : ContinuousAt (fun h : Shape => qi h i l) h := (LCC10.cd_qi (n := 1) (h := fun h : Shape => h) (x := h) (fun i j => by fun_prop) (LCC10.real_det rh) i l).continuousAt
    exact (c.tendsto.comp hh).mul tendsto_const_nhds
  have c3 := H.val_mb he hh rh
  have c4 : Tendsto S.grow (At O e) (𝓝 (∑ i, up (qi h) (fun a b => val O (fun u => S.bend u a b) e) i i)) := by
    have : S.grow = fun u => ∑ i, S.mb u i i := rfl
    rw [this]; exact tendsto_finsetSum _ fun i _ => c3 i i
  refine val_eq H.ne he (((c1.mul ((tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (c3 i j).mul (c2 j i)).sub (c4.mul (tendsto_finsetSum _ fun i _ => c2 i i)))).div_const _).congr' ?_)
  have nr := At_ev (e := e) (p := fun s => ∀ u : Event, u 0 = s → u 0 ∈ J) (by rw [he]; exact H.near.mono fun s hs u hu => by rw [hu]; exact hs)
  exact nr.mono fun u hu => (cov_shape oJ M (hu u rfl) sX).symm
include oJ M in
lemma Half.bend_symm {e : Event} (he : e 0 = z) (i j : Fin 3) : val O (fun u => S.bend u i j) e = val O (fun u => S.bend u j i) e := by
  refine val_eq H.ne he (((H.bend j i).val H.ne he).congr' ?_)
  have nr := At_ev (e := e) (p := fun s => ∀ u : Event, u 0 = s → u 0 ∈ J) (by rw [he]; exact H.near.mono fun s hs u hu => by rw [hu]; exact hs)
  exact nr.mono fun u hu => (LCC19.bend_symm M (hu u rfl) i j oJ).symm
end half

section ask
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W
/-- K_IJ DOES NOT JUMP -/
theorem bend_same (st : Firm w K J S.F S.l) (hz : z ∈ J ∩ Z) (i j : Fin 3) {e : Event} (he : e 0 = z) : val (Ioi z) (fun u => S.bend u i j) e = val (Iio z) (fun u => S.bend u i j) e := by
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  obtain ⟨ch, rh⟩ := W.shape e (by rw [he]; exact hz)
  have h1 : ∀ O, Tendsto S.h (At O e) (𝓝 (S.h e)) := fun O => ch.tendsto.mono_left At_le
  let β : Shape := fun a b => val (Ioi z) (fun u => S.bend u a b) e - val (Iio z) (fun u => S.bend u a b) e
  have b0 := no_bend (β := β) rh (fun a b => by show _ - _ = _ - _; rw [H2.bend_symm oO M he a b, H1.bend_symm oO M he a b]) fun X sX => by
    have a := firm_lengths oJ ap hA hK W st hz (X := fun a b => mix 0 0 X a b) (fun a b => by
        refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a <;> simp [sX]) (fun a => by refine Fin.cases ?_ (fun j => ?_) a <;> simp) he
    rw [H2.val_shape oO M sX he (h1 _) rh, H1.val_shape oO M sX he (h1 _) rh] at a
    have r0 : 0 < √(Matrix.of (S.h e)).det := Real.sqrt_pos.2 (LCC10.real_det rh)
    have g0 : 0 < 16 * Real.pi * w.c.G := by have := w.c.hG; have := Real.pi_pos; positivity
    rw [div_left_inj' g0.ne'] at a
    have a' := mul_left_cancel₀ r0.ne' a
    have ub : ∀ i j, up (qi (S.h e)) β i j = up (qi (S.h e)) (fun a b => val (Ioi z) (fun u => S.bend u a b) e) i j - up (qi (S.h e)) (fun a b => val (Iio z) (fun u => S.bend u a b) e) i j := fun i j => by
      unfold up; rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun l _ => mul_sub _ _ _
    simp only [ub, sub_mul, Finset.sum_sub_distrib]; linarith
  have := congrFun (congrFun b0 i) j
  exact sub_eq_zero.1 this
/-- nor do its slopes in space -/
theorem dbend_same (st : Firm w K J S.F S.l) (hz : z ∈ J ∩ Z) (c i j : Fin 3) {e : Event} (he : e 0 = z) : val (Ioi z) (D c.succ fun u => S.bend u i j) e = val (Iio z) (D c.succ fun u => S.bend u i j) e := by
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  have df : ∀ {O : Set ℝ}, Half w (J \ Z) O z S → ∀ᶠ s in 𝓝[O] z, ∀ e : Event, e 0 = s → DifferentiableAt ℝ (fun u => S.bend u i j) e := fun H => H.near.mono fun s hs e he => (LCC19.bend_c1 M (by rw [he]; exact hs) oO hA hK i j).differentiableAt (by simp)
  exact slopes_same H2.ne H1.ne c (df H2) (df H1) (H2.bend i j) (H1.bend i j) (H2.dbend c i j) (H1.dbend c i j) (fun e he => bend_same oJ ap hA hK W st hz i j he) he
/-- THE SPEED OF MATTER WITH REST MASS DOES NOT JUMP -/
theorem speed_same (st : Firm w K J S.F S.l) (hz : z ∈ J ∩ Z) (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 = z) (m0 : (K j).M (place e) ≠ 0) : val (Ioi z) (fun u => S.speed j u i) e = val (Iio z) (fun u => S.speed j u i) e := by
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  have n1 := H1.ne; have n2 := H2.ne
  have nb1 : (At (Iio z) e).NeBot := At_ne (by rwa [he]); have nb2 : (At (Ioi z) e).NeBot := At_ne (by rwa [he])
  have key : ∀ {O : Set ℝ}, Half w (J \ Z) O z S → ∃ (a : ℝ) (u : Space), 0 < a ∧ LCC13.sq (S.h (spot (S.F.v j) e)) u < a ^ 2 ∧ (∀ i, val O (mo K S j i) e = (K j).M (place e) * ((∑ l, S.h (spot (S.F.v j) e) i l * u l) / √(a ^ 2 - LCC13.sq (S.h (spot (S.F.v j) e)) u))) ∧ ∀ i, val O (fun u => S.speed j u i) e = u i / a := fun {O} H => by
    have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
    obtain ⟨a, h, u, a0, rh, s, ha, hh, hu⟩ := H.bit j he
    have es : (spot (S.F.v j) e) 0 = z := (spot_time _ e).trans he
    have ch : Tendsto (fun e => S.h (spot (S.F.v j) e)) (At O e) (𝓝 (S.h (spot (S.F.v j) e))) := ((W.shape _ (by rw [es]; exact hz)).1.tendsto.mono_left At_le).comp (spot_at (H.v j e he))
    have hq : h = S.h (spot (S.F.v j) e) := tendsto_nhds_unique hh ch
    subst hq
    refine ⟨a, u, a0, s, fun i => ?_, fun i => ?_⟩
    · refine val_eq H.ne he ((((hK.smooth j).1.comp place_cont).tendsto e |>.mono_left At_le).mul (Tendsto.div (tendsto_finsetSum _ fun l _ => ?_) ?_ (Real.sqrt_pos.2 (sub_pos.2 s)).ne'))
      · exact (((by fun_prop : Continuous fun h : Shape => h i l).tendsto _).comp hh).mul (((PiLp.continuous_apply 2 _ l).tendsto u).comp hu)
      · have c := (sq_cont.tendsto (S.h (spot (S.F.v j) e), u)).comp (hh.prodMk_nhds hu)
        have t1 : Tendsto (fun e => LCC13.sq (S.h (spot (S.F.v j) e)) (LCC13.dash (S.F.v j) e)) (At O e) (𝓝 (LCC13.sq (S.h (spot (S.F.v j) e)) u)) := c
        exact Tendsto.sqrt ((ha.pow 2).sub t1)
    · exact val_eq H.ne he ((((PiLp.continuous_apply 2 _ i).tendsto u).comp hu).div ha a0.ne')
  obtain ⟨a, u, a0, s, mu, sp⟩ := key H1
  obtain ⟨a', u', a0', s', mu', sp'⟩ := key H2
  have rh := (W.shape (spot (S.F.v j) e) (by rw [spot_time, he]; exact hz)).2
  rw [sp', sp]
  refine mom_speed rh a0' a0 s' s (fun i => ?_) i
  have a := firm_places oJ ap hA hK W st hz j i he
  rw [mu, mu'] at a; exact mul_left_cancel₀ m0 a

/-- R2 (a) -/
theorem r2a (st : Firm w K J S.F S.l) : (∀ i j, LCC19.Closes J Z (fun z => S.bend z i j) ∧ ∀ c : Fin 3, LCC19.Closes J Z (D c.succ fun z => S.bend z i j)) ∧
    ∀ j e, e 0 ∈ J ∩ Z → (K j).M (place e) ≠ 0 → ∀ i, ∃ u, Before (fun z => S.speed j z i) e u ∧ After (fun z => S.speed j z i) e u := by
  refine ⟨fun i j => ⟨fun e he => ?_, fun c e he => ?_⟩, fun j e he m0 i => ?_⟩
  all_goals
    have H1 := half_of oJ ap hA hK W he.1 (O := Iio (e 0)) (Or.inr ⟨he.2, Or.inl rfl⟩)
    have H2 := half_of oJ ap hA hK W he.1 (O := Ioi (e 0)) (Or.inr ⟨he.2, Or.inr rfl⟩)
  · refine ⟨val (Iio (e 0)) (fun u => S.bend u i j) e, joins he ((H1.bend i j).val H1.ne rfl) ?_⟩
    rw [← bend_same oJ ap hA hK W st he i j rfl]; exact (H2.bend i j).val H2.ne rfl
  · refine ⟨val (Iio (e 0)) (D c.succ fun u => S.bend u i j) e, joins he ((H1.dbend c i j).val H1.ne rfl) ?_⟩
    rw [← dbend_same oJ ap hA hK W st he c i j rfl]; exact (H2.dbend c i j).val H2.ne rfl
  · refine ⟨val (Iio (e 0)) (fun u => S.speed j u i) e, (H1.speed j i).val H1.ne rfl, ?_⟩
    rw [← speed_same oJ ap hA hK W st he j i rfl m0]; exact (H2.speed j i).val H2.ne rfl
end ask
end LCC20
