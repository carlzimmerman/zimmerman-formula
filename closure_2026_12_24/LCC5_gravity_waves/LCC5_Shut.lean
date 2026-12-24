import LCC5_Cone
/-! Where a wave and its speed are zero at one time, the wave stays zero for as long as light needs to get there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- distance squared from x0 -/
def far (x0 : Space) (e : Event) : ℝ := ∑ i : Fin 3, (e i.succ - x0 i) ^ 2
lemma far_norm (x0 : Space) (e : Event) : far x0 e = ‖place e - x0‖ ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq]; rfl

section
variable (a : ℝ → ℝ) (u : Event → ℝ) (t0 t1 R C : ℝ) (x0 : Space)
/-- how much light's cone still has at the time of e, squared, less the distance squared -/
noncomputable def left (e : Event) : ℝ := (R - reach a t0 (e 0)) ^ 2 - far x0 e
noncomputable def en (e : Event) : ℝ := (a (e 0) ^ 3 * D 0 u e ^ 2 + a (e 0) * ∑ i : Fin 3, D i.succ u e ^ 2) / 2
noncomputable def wt (t : ℝ) : ℝ := (t1 - t) * Real.exp (-(C * t))
/-- energy and its flow, weighted -/
noncomputable def flow (c : Fin 4) (e : Event) : ℝ :=
  Fin.cases (motive := fun _ => ℝ) (wt t1 C (e 0) * (expNegInvGlue (left a t0 R x0 e) * en a u e)) (fun i => wt t1 C (e 0) * (expNegInvGlue (left a t0 R x0 e) * (-(a (e 0)) * (D 0 u e * D i.succ u e)))) c
end

section
variable {a : ℝ → ℝ} {u : Event → ℝ} {t0 t1 R C p q : ℝ} {x0 : Space} (ca : ∀ t ∈ Ioo p q, ContDiffAt ℝ ∞ a t) (pa : ∀ t ∈ Ioo p q, 0 < a t) (h0 : t0 ∈ Ioo p q)
  (cu : ∀ e : Event, e 0 ∈ Ioo p q → ContDiffAt ℝ ∞ u e)
include ca pa h0 cu

lemma flow_cd (c : Fin 4) (e : Event) (he : e 0 ∈ Ioo p q) : ContDiffAt ℝ 1 (flow a u t0 t1 R C x0 c) e := by
  have A : ContDiffAt ℝ 1 (fun z : Event => a (z 0)) e := (time_cd (ca _ he)).of_le (by simp)
  have d := fun c => (cd_D (cu e he) c).of_le (m := 1) (by simp)
  have X : ContDiffAt ℝ 1 (fun z => expNegInvGlue (left a t0 R x0 z)) e := by
    have l : ContDiffAt ℝ 1 (left a t0 R x0) e := by
      unfold left far
      refine ((contDiffAt_const.sub (time_cd (reach_cd ca pa h0 _ he))).pow 2).sub (ContDiffAt.sum fun i _ => ((contDiff_apply ℝ ℝ i.succ).contDiffAt.sub contDiffAt_const).pow 2)
    exact (expNegInvGlue.contDiff (n := 1)).contDiffAt.comp e l
  have w : ContDiffAt ℝ 1 (fun z : Event => wt t1 C (z 0)) e := time_cd (φ := wt t1 C) (by unfold wt; fun_prop)
  refine Fin.cases ?_ (fun i => ?_) c
  · exact w.mul (X.mul ((((A.pow 3).mul ((d 0).pow 2)).add (A.mul (ContDiffAt.sum fun i _ => (d i.succ).pow 2))).div_const 2))
  · exact w.mul (X.mul (A.neg.mul ((d 0).mul (d i.succ))))

lemma flow_net (W : ∀ e : Event, e 0 ∈ Ioo p q → D 0 (D 0 u) e + 3 * hub a (e 0) * D 0 u e = lap u e / a (e 0) ^ 2) {e : Event} (he : e 0 ∈ Ioo p q) (h1 : e 0 ≤ t1) (hL : 0 < R - reach a t0 (e 0)) (hC : 3 * |deriv a (e 0)| ≤ C * a (e 0)) :
    ∑ c, D c (flow a u t0 t1 R C x0 c) e ≤ -(Real.exp (-(C * e 0)) * (expNegInvGlue (left a t0 R x0 e) * en a u e)) := by
  have pp := pa _ he
  have d1 := ((ca _ he).differentiableAt (by simp)).hasDerivAt
  have r1 := reach_deriv ca pa h0 _ he
  have U := fun c => HasD.of (c := c) (cu e he)
  have UU := fun c d => HasD.of (c := c) (cd_D (cu e he) d)
  have dX := ((expNegInvGlue.contDiff (n := 1)).differentiable (by simp) (left a t0 R x0 e)).hasDerivAt
  obtain ⟨X', hX'⟩ : ∃ X', X' = deriv expNegInvGlue (left a t0 R x0 e) := ⟨_, rfl⟩
  rw [← hX'] at dX
  -- slopes of what is left of the cone
  have l0 : HasD 0 (left a t0 R x0) (-(2 * (R - reach a t0 (e 0)) * (a (e 0))⁻¹)) e := by
    have f : HasD 0 (far x0) 0 e := by
      have := HasD.sum (c := 0) (e := e) Finset.univ fun i : Fin 3 => hasD_app (φ := fun s => (s - x0 i) ^ 2) (((hasDerivAt_id (e i.succ)).sub_const (x0 i)).fun_pow 2) (hasD_coord 0 i.succ e)
      refine ⟨this.d, this.v.trans ?_⟩; simp [Fin.succ_ne_zero]
    have t : HasD 0 (fun z : Event => (R - reach a t0 (z 0)) ^ 2) (-(2 * (R - reach a t0 (e 0)) * (a (e 0))⁻¹)) e := by
      have := hasD_app (φ := fun s => (R - reach a t0 s) ^ 2) ((r1.const_sub R).fun_pow 2) (hasD_coord 0 0 e)
      refine ⟨this.d, this.v.trans ?_⟩; simp
    have := t.sub f; rwa [sub_zero] at this
  have ls : ∀ i : Fin 3, HasD i.succ (left a t0 R x0) (-(2 * (e i.succ - x0 i))) e := fun i => by
    have f : HasD i.succ (far x0) (2 * (e i.succ - x0 i)) e := by
      have := HasD.sum (c := i.succ) (e := e) Finset.univ fun l : Fin 3 => hasD_app (φ := fun s => (s - x0 l) ^ 2) (((hasDerivAt_id (e l.succ)).sub_const (x0 l)).fun_pow 2) (hasD_coord i.succ l.succ e)
      refine ⟨this.d, this.v.trans ?_⟩; simp [Fin.succ_inj]
    have t : HasD i.succ (fun z : Event => (R - reach a t0 (z 0)) ^ 2) 0 e := by
      have := hasD_app (φ := fun s => (R - reach a t0 s) ^ 2) ((r1.const_sub R).fun_pow 2) (hasD_coord i.succ 0 e)
      refine ⟨this.d, this.v.trans ?_⟩; simp [(Fin.succ_ne_zero i).symm]
    have := t.sub f; rwa [zero_sub] at this
  have dw : HasDerivAt (wt t1 C) (-Real.exp (-(C * e 0)) - C * wt t1 C (e 0)) (e 0) := by
    have h1 := ((hasDerivAt_id (e 0)).const_sub t1).fun_mul (((hasDerivAt_id (e 0)).const_mul C).fun_neg.exp)
    refine h1.congr_deriv ?_
    simp only [id, wt]; ring
  -- energy in time
  have E1 := ((hasD_mul (hasD_app (φ := fun s => a s ^ 3) (d1.fun_pow 3) (hasD_coord 0 0 e)) (hasD_mul (UU 0 0) (UU 0 0))).add
    (hasD_mul (hasD_app (φ := a) d1 (hasD_coord 0 0 e)) (HasD.sum Finset.univ fun i : Fin 3 => hasD_mul (UU 0 i.succ) (UU 0 i.succ)))).cmul (1 / 2)
  have ee : en a u = fun z => 1 / 2 * (a (z 0) ^ 3 * (D 0 u z * D 0 u z) + a (z 0) * ∑ i : Fin 3, D i.succ u z * D i.succ u z) := by funext z; simp only [en, sq]; ring
  rw [← ee] at E1
  have F0 : D 0 (flow a u t0 t1 R C x0 0) e = _ := (hasD_mul (hasD_app dw (hasD_coord 0 0 e)) (hasD_mul (hasD_app dX l0) E1)).v
  have Fs : ∀ i : Fin 3, D i.succ (flow a u t0 t1 R C x0 i.succ) e = _ := fun i =>
    (hasD_mul (hasD_app dw (hasD_coord i.succ 0 e)) (hasD_mul (hasD_app dX (ls i)) (hasD_mul (hasD_app (φ := a) d1 (hasD_coord i.succ 0 e)).neg (hasD_mul (UU i.succ 0) (UU i.succ i.succ))))).v
  have cm : ∀ i : Fin 3, D i.succ (D 0 u) e = D 0 (D i.succ u) e := fun i => D_comm (cu e he) _ _
  have utt : D 0 (D 0 u) e = lap u e / a (e 0) ^ 2 - 3 * hub a (e 0) * D 0 u e := by linarith [W e he]
  have key := spend (A := a (e 0)) (P := deriv a (e 0)) (C := C) (L := R - reach a t0 (e 0)) (X := expNegInvGlue (left a t0 R x0 e)) (X' := X') (w := wt t1 C (e 0)) (x := Real.exp (-(C * e 0))) (ut := D 0 u e)
    (S2 := ∑ i : Fin 3, D i.succ u e ^ 2) (m := ∑ i : Fin 3, (e i.succ - x0 i) * D i.succ u e) (s := far x0 e) pp hL hC (expNegInvGlue.nonneg _) (by rw [hX']; exact expNegInvGlue.monotone.deriv_nonneg)
    (mul_nonneg (by linarith) (Real.exp_pos _).le) (Real.exp_pos _) (Finset.sum_nonneg fun i _ => sq_nonneg _) (Finset.sum_mul_sq_le_sq_mul_sq _ _ _) (fun z => by
      by_contra n
      refine z ?_
      rw [hX']
      refine IsLocalMin.deriv_eq_zero (Eventually.of_forall fun y => ?_)
      rw [expNegInvGlue.zero_of_nonpos (x := left a t0 R x0 e) (by unfold left; linarith)]; exact expNegInvGlue.nonneg y)
  refine le_trans (le_of_eq ?_) key
  rw [Fin.sum_univ_succ, F0]
  simp only [Fs, cm, utt, en, lap, hub, Fin.sum_univ_three, Fin.succ_ne_zero, (Fin.succ_ne_zero _).symm, ite_true, ite_false]
  push_cast
  field_simp; ring
end
end LCC5
