import Mathlib
/-! # KTN1 PROVER, STEADY: NOGO's steps on halos, N4 to N7, and its even empty space
* `slope_of_X` (N4): grad X = grad phi + Dv/Dt for X = phi + chi_t + v^2/2, v = grad chi.
* `steady_at_rest` (N5): a steady flow n grad chi with n ≥ 0 of compact support and no source carries no motion: n v^2 = 0 everywhere.
* `fall` (N6): how fast a companion falls when the push on its hung part equals the pull. `scaling` (N7): slow weak fields look the same at every a0.
* `empty_space_lambda` (NOGO theorem 2): with Lambda free every expansion rate goes with every a0.
In N5 compact support stands for "no flux through a far surface". A halo that is fed from outside is not covered.
Lean certifies that this follows from the premises as written, not that galaxies obey them. No kappa is involved. No `sorry`, no `axiom`. -/
open MeasureTheory
noncomputable section
namespace KTN1S

abbrev X4 := Fin 4 → ℝ
abbrev X3 := Fin 3 → ℝ

/-- partial derivative; in X4 index 0 is time -/
def pd {n : ℕ} (f : (Fin n → ℝ) → ℝ) (m : Fin n) (x : Fin n → ℝ) : ℝ := fderiv ℝ f x (Pi.single m 1)

lemma pd_diff {n : ℕ} {f : (Fin n → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) (m : Fin n) : ContDiff ℝ 1 (pd f m) :=
  (hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

/-- the order of two partial derivatives does not matter -/
lemma pd_comm {n : ℕ} {f : (Fin n → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) (a b : Fin n) (x : Fin n → ℝ) : pd (pd f a) b x = pd (pd f b) a x := by
  have hd : DifferentiableAt ℝ (fderiv ℝ f) x := (hf.fderiv_right (m := 1) (by norm_num)).differentiable (by norm_num) x
  have e : ∀ a b : Fin n, pd (pd f a) b x = fderiv ℝ (fderiv ℝ f) x (Pi.single b 1) (Pi.single a 1) := fun a b => by
    show fderiv ℝ (fun y => fderiv ℝ f y (Pi.single a 1)) x (Pi.single b 1) = _
    rw [fderiv_clm_apply hd (differentiableAt_const _)]; simp
  rw [e, e]
  exact (hf.contDiffAt.isSymmSndFDerivAt (by simp)) _ _

/-- the clock's X -/
def Xc (phi chi : X4 → ℝ) (x : X4) : ℝ := phi x + pd chi 0 x + (∑ j : Fin 3, pd chi j.succ x ^ 2) / 2

/-- **N4.** Exactly, with v_i = d_i chi: d_i X = d_i phi + d_t v_i + sum_j v_j d_j v_i -/
theorem slope_of_X {phi chi : X4 → ℝ} (hp : Differentiable ℝ phi) (hc : ContDiff ℝ 2 chi) (i : Fin 3) (x : X4) :
    pd (Xc phi chi) i.succ x = pd phi i.succ x + pd (pd chi i.succ) 0 x + ∑ j : Fin 3, pd chi j.succ x * pd (pd chi i.succ) j.succ x := by
  have d : ∀ m, HasFDerivAt (pd chi m) (fderiv ℝ (pd chi m) x) x := fun m =>
    ((pd_diff hc m).differentiable (by norm_num) x).hasFDerivAt
  have h := ((hp x).hasFDerivAt.add (d 0)).add ((HasFDerivAt.fun_sum fun j (_ : j ∈ Finset.univ) => (d (Fin.succ j)).pow 2).mul_const (1 / 2 : ℝ))
  have e : (phi + pd chi 0 + fun y => (∑ i : Fin 3, pd chi i.succ y ^ 2) * (1 / 2)) = Xc phi chi := by
    funext y; simp only [Xc, Pi.add_apply]; ring
  rw [e] at h
  have c : ∀ m, fderiv ℝ (pd chi m) x (Pi.single i.succ 1) = pd (pd chi i.succ) m x := fun m => pd_comm hc m i.succ x
  have c0 : fderiv ℝ phi x (Pi.single i.succ 1) = pd phi i.succ x := rfl
  show fderiv ℝ (Xc phi chi) x (Pi.single i.succ 1) = _
  rw [h.fderiv]
  simp [Fin.sum_univ_three, c, c0]
  try ring

/-- **N5. Steady means at rest.** -/
theorem steady_at_rest {n chi : X3 → ℝ} (hn : ContDiff ℝ 1 n) (hc : ContDiff ℝ 2 chi) (h0 : ∀ x, 0 ≤ n x) (hs : HasCompactSupport n)
    (hdiv : ∀ x, ∑ i, pd (fun y => n y * pd chi i y) i x = 0) : ∀ x, n x * ∑ i, pd chi i x ^ 2 = 0 := by
  have cJ : ∀ i, ContDiff ℝ 1 (fun y => n y * pd chi i y) := fun i => hn.mul (pd_diff hc i)
  have sJ : ∀ i, HasCompactSupport (fun y => n y * pd chi i y) := fun i => hs.mul_right
  have cd : ∀ i, Continuous (pd (fun y => n y * pd chi i y) i) := fun i =>
    ((cJ i).continuous_fderiv (by norm_num)).clm_apply continuous_const
  have sd : ∀ i, HasCompactSupport (pd (fun y => n y * pd chi i y) i) := fun i => (sJ i).fderiv_apply ℝ _
  have cp : ∀ i, Continuous (pd chi i) := fun i => (pd_diff hc i).continuous
  have I1 : ∀ i, Integrable (fun x => pd chi i x * (n x * pd chi i x)) := fun i =>
    ((cp i).mul (cJ i).continuous).integrable_of_hasCompactSupport (sJ i).mul_left
  have I2 : ∀ i, Integrable (fun x => chi x * pd (fun y => n y * pd chi i y) i x) := fun i =>
    (hc.continuous.mul (cd i)).integrable_of_hasCompactSupport (sd i).mul_left
  have I3 : ∀ i, Integrable (fun x => chi x * (n x * pd chi i x)) := fun i =>
    (hc.continuous.mul (cJ i).continuous).integrable_of_hasCompactSupport (sJ i).mul_left
  have parts : ∀ i, ∫ x, chi x * pd (fun y => n y * pd chi i y) i x = -∫ x, pd chi i x * (n x * pd chi i x) := fun i =>
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (I1 i) (I2 i) (I3 i)
      (fun x _ => hc.differentiable (by norm_num) x) (fun x _ => (cJ i).differentiable (by norm_num) x)
  have tot : ∫ x, ∑ i, pd chi i x * (n x * pd chi i x) = 0 := by
    rw [integral_finsetSum _ fun i _ => I1 i]
    have : ∑ i, ∫ x, chi x * pd (fun y => n y * pd chi i y) i x = 0 := by
      rw [← integral_finsetSum _ fun i _ => I2 i]
      simp only [← Finset.mul_sum, hdiv, mul_zero, integral_zero]
    simp only [parts, Finset.sum_neg_distrib, neg_eq_zero] at this
    exact this
  have ef : (fun x => ∑ i, pd chi i x * (n x * pd chi i x)) = fun x => n x * ∑ i, pd chi i x ^ 2 := by
    funext x; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have hI : Integrable (fun x => n x * ∑ i, pd chi i x ^ 2) := by
    rw [← ef]; exact integrable_finsetSum _ fun i _ => I1 i
  rw [ef] at tot
  have hpos : 0 ≤ fun x => n x * ∑ i, pd chi i x ^ 2 := fun x => mul_nonneg (h0 x) (Finset.sum_nonneg fun i _ => sq_nonneg _)
  have hae := (integral_eq_zero_iff_of_nonneg hpos hI).1 tot
  have hcont : Continuous fun x => n x * ∑ i, pd chi i x ^ 2 :=
    hn.continuous.mul (continuous_finsetSum _ fun i _ => (cp i).pow 2)
  exact fun x => congrFun ((hcont.ae_eq_iff_eq volume continuous_const).1 hae) x

/-- **N6.** The push p on the hung part h, against the inertia of all of it -/
theorem fall {Mb Mt h a g p : ℝ} (hM : 0 < Mb + Mt) (e : (Mb + Mt) * a = (Mb + Mt) * g - h * p) (hp : p = g) :
    a = g * (Mb + Mt - h) / (Mb + Mt) := by
  rw [eq_div_iff hM.ne', ← sub_eq_zero]; rw [hp] at e; linear_combination e

/-- all of it hangs: only the ordinary mass falls -/
theorem fall_all_hung {Mb Mt a g p : ℝ} (hM : 0 < Mb + Mt) (e : (Mb + Mt) * a = (Mb + Mt) * g - Mt * p) (hp : p = g) :
    a = g * Mb / (Mb + Mt) := by
  rw [fall hM e hp]; congr 1; ring

/-- **N7.** X -> t^2 X(r/t), a0 -> t a0, mu -> mu/t, L -> t L leaves X'/a0, mu X/a0 and L X''/a0 unchanged at the matching place -/
theorem scaling (X : ℝ → ℝ) {t a mu L : ℝ} (ht : t ≠ 0) (ha : a ≠ 0) (r : ℝ) :
    let Y : ℝ → ℝ := fun s => t ^ 2 * X (t⁻¹ * s)
    deriv Y (t * r) / (t * a) = deriv X r / a ∧ mu / t * Y (t * r) / (t * a) = mu * X r / a ∧
      t * L * deriv (deriv Y) (t * r) / (t * a) = L * deriv (deriv X) r / a := by
  intro Y
  have r1 : t⁻¹ * (t * r) = r := by field_simp
  have d1 : deriv Y = fun s => t * deriv X (t⁻¹ * s) := by
    funext s; simp only [Y]
    rw [deriv_const_mul_field, deriv_comp_mul_left t⁻¹ X s, smul_eq_mul]; field_simp
  have d2 : deriv (deriv Y) (t * r) = deriv (deriv X) r := by
    rw [d1, deriv_const_mul_field, deriv_comp_mul_left t⁻¹ (deriv X) (t * r), smul_eq_mul, r1]; field_simp
  refine ⟨?_, ?_, ?_⟩
  · rw [d1]; simp only [r1]; field_simp
  · simp only [Y, r1]; field_simp
  · rw [d2]; field_simp

/-- **NOGO theorem 2.** The law may even read the expansion (v any function of H/a0, c = 1): with Lambda free each H goes with each a0 -/
theorem empty_space_lambda (v : ℝ → ℝ) (H a : ℝ) : ∃! Λ : ℝ, 3 * H ^ 2 = Λ + a ^ 2 * v (H / a) :=
  ⟨3 * H ^ 2 - a ^ 2 * v (H / a), by simp, fun Λ h => by simp only at h; linarith⟩

/-! ## Altered copies, proved false -/

/-- altered N4: without the last sum it fails, for chi = x1^2/2, phi = 0 -/
theorem altered_slope : ¬ ∀ (chi : X4 → ℝ), ContDiff ℝ 2 chi → ∀ (i : Fin 3) (x : X4),
    pd (Xc (fun _ => 0) chi) i.succ x = pd (fun _ => 0) i.succ x + pd (pd chi i.succ) 0 x := by
  intro h
  let chi : X4 → ℝ := fun y => y 1 ^ 2 / 2
  have hc : ContDiff ℝ 2 chi := by fun_prop
  have pr : ∀ x : X4, HasFDerivAt (fun y : X4 => y 1) (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1) x := fun x =>
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1).hasFDerivAt
  have p : ∀ m, pd chi m = fun x => if m = 1 then x 1 else 0 := fun m => by
    funext x
    have d := ((pr x).pow 2).mul_const (1 / 2 : ℝ)
    have e : chi = fun y => y 1 ^ 2 * (1 / 2) := by funext y; simp only [chi]; ring
    have d' : HasFDerivAt chi _ x := e ▸ d
    rw [pd, d'.fderiv]
    by_cases hm : m = 1
    · subst hm; simp
    · simp [hm, Pi.single_apply, Ne.symm hm]
  have p1 : ∀ m (x : X4), pd (fun y : X4 => y 1) m x = if m = 1 then 1 else 0 := fun m x => by
    rw [pd, (pr x).fderiv]
    by_cases hm : m = 1
    · subst hm; simp
    · simp [hm, Pi.single_apply, Ne.symm hm]
  have a1 := h chi hc 0 (Pi.single 1 1)
  have a2 := slope_of_X (phi := fun _ => 0) (differentiable_const _) hc 0 (Pi.single 1 1)
  rw [a1] at a2
  have s1 : (Fin.succ (0 : Fin 3)) = (1 : Fin 4) := rfl
  have s2 : (Fin.succ (1 : Fin 3)) = (2 : Fin 4) := rfl
  have s3 : (Fin.succ (2 : Fin 3)) = (3 : Fin 4) := rfl
  have e1 : pd chi 1 = fun x => x 1 := by rw [p]; simp
  simp only [Fin.sum_univ_three, s1, s2, s3, e1, p1] at a2
  have e2 : pd chi 2 = fun _ => 0 := by rw [p]; simp
  have e3 : pd chi 3 = fun _ => 0 := by rw [p]; simp
  simp only [e2, e3] at a2
  simp at a2

/-- altered N6: "a companion falls at the full pull" fails as soon as something hangs -/
theorem altered_fall {Mb Mt a g : ℝ} (hM : 0 < Mb + Mt) (hg : 0 < g) (ht : 0 < Mt) (e : (Mb + Mt) * a = (Mb + Mt) * g - Mt * g) : a ≠ g := by
  intro h; rw [h] at e; nlinarith [mul_pos ht hg]

end KTN1S
#print axioms KTN1S.slope_of_X
#print axioms KTN1S.steady_at_rest
#print axioms KTN1S.fall
#print axioms KTN1S.fall_all_hung
#print axioms KTN1S.scaling
#print axioms KTN1S.empty_space_lambda
#print axioms KTN1S.altered_slope
#print axioms KTN1S.altered_fall
