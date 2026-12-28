import LCC13_Place
/-! Sums over space-time where one factor depends on the height e 1 alone: by parts along the height; slopes in the other directions sum to nothing; and matter that runs along the sheets at a constant pace sees the same sum as matter at rest. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3
open LCC4 (emb spot_emb)

/-- a function of the height, as a function on space-time -/
lemma high_at {φ : ℝ → ℝ} {φ' : ℝ} {e : Event} (h : HasDerivAt φ φ' (e 1)) : HasFDerivAt (fun z : Event => φ (z 1)) (φ' • (ContinuousLinearMap.proj 1 : Event →L[ℝ] ℝ)) e :=
  h.comp_hasFDerivAt (f := fun z : Event => z 1) e (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1).hasFDerivAt
lemma high_D {φ : ℝ → ℝ} {φ' : ℝ} {e : Event} (h : HasDerivAt φ φ' (e 1)) (c : Fin 4) : D c (fun z => φ (z 1)) e = if c = 1 then φ' else 0 := by
  unfold D; rw [(high_at h).fderiv]
  by_cases hc : c = 1
  · subst hc; simp
  · simp [hc, Ne.symm hc]

section
variable {f : Event → ℝ} (hf : ContDiff ℝ 1 f) (cf : HasCompactSupport f)
include hf cf
lemma whole {b : ℝ → ℝ} (hb : Continuous b) : Integrable fun e : Event => b (e 1) * f e :=
  ((hb.comp (continuous_apply 1)).mul hf.continuous).integrable_of_hasCompactSupport cf.mul_left
lemma whole_D {b : ℝ → ℝ} (hb : Continuous b) (c : Fin 4) : Integrable fun e : Event => b (e 1) * D c f e := by
  refine ((hb.comp (continuous_apply 1)).mul ((hf.continuous_fderiv (by simp)).clm_apply continuous_const)).integrable_of_hasCompactSupport ?_
  exact ((cf.fderiv ℝ).comp_left (g := fun l : Event →L[ℝ] ℝ => l (Pi.single c 1)) rfl).mul_left
/-- by parts along the height -/
lemma by_parts {b b' : ℝ → ℝ} (hb : ∀ x, HasDerivAt b (b' x) x) (cb : Continuous b') (c : Fin 4) :
    ∫ e : Event, b (e 1) * D c f e = if c = 1 then -∫ e : Event, b' (e 1) * f e else 0 := by
  have B1 : ContDiff ℝ 1 b := contDiff_one_iff_deriv.2 ⟨fun x => (hb x).differentiableAt, by rw [show deriv b = b' from funext fun x => (hb x).deriv]; exact cb⟩
  have cB : Continuous b := B1.continuous
  have h1 : ContDiff ℝ 1 fun e : Event => b (e 1) * f e := (B1.comp (contDiff_apply ℝ ℝ 1)).mul hf
  have n := (no_net (μ := volume) h1 cf.mul_left (Pi.single c 1)).2
  have e : ∀ x : Event, fderiv ℝ (fun e : Event => b (e 1) * f e) x (Pi.single c 1) = b (x 1) * D c f x + (if c = 1 then b' (x 1) else 0) * f x := fun x => by
    have a := (high_at (hb (x 1))).fun_mul ((hf.differentiable (by simp)) x).hasFDerivAt
    rw [a.fderiv]
    by_cases hc : c = 1
    · subst hc; simp [D]; ring
    · simp [D, hc, Ne.symm hc]
  simp only [e] at n
  by_cases hc : c = 1
  · simp only [hc, ite_true] at n ⊢
    rw [integral_add (whole_D hf cf cB 1) (whole hf cf cb)] at n; linarith
  · simpa only [hc, ite_false, zero_mul, add_zero] using n
end

/-- a kind of matter that runs along a sheet at a constant pace: summed over space-time, it is where the resting one is -/
lemma by_shift (i : Fin 3) (hi : i ≠ 0) (V : ℝ) {g : Event → ℝ} (hg : Continuous g) :
    ∫ e : Event, g (spot (fun z : Event => z 0 • (V • (EuclideanSpace.single i 1 : Space))) e) = ∫ e : Event, g e := by
  let t : Matrix.TransvectionStruct (Fin 4) ℝ := ⟨i.succ, 0, Fin.succ_ne_zero i, V⟩
  have m := Real.volume_preserving_transvectionStruct t
  have s : ∀ e : Event, spot (fun z : Event => z 0 • (V • (EuclideanSpace.single i 1 : Space))) e = Matrix.toLin' t.toMatrix e := fun e => by
    funext c
    refine Fin.cases ?_ (fun j => ?_) c
    · simp [spot, t, Matrix.TransvectionStruct.toMatrix, Matrix.transvection, Matrix.single_mulVec, Function.update, (Fin.succ_ne_zero i).symm]
    · by_cases hj : j = i
      · subst hj; simp [spot, t, Matrix.TransvectionStruct.toMatrix, Matrix.transvection, Matrix.single_mulVec]; ring
      · simp [spot, t, Matrix.TransvectionStruct.toMatrix, Matrix.transvection, Matrix.single_mulVec, hj]
  simp only [s]
  rw [← m.map_eq, integral_map m.measurable.aemeasurable hg.aestronglyMeasurable, m.map_eq]
end LCC21
