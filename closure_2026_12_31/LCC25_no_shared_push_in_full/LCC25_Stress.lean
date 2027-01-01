import Mathlib

/-! LCC25, part 1: the stress of a push and its divergence.
Points, fluxes and pushes are triples of real numbers. `D j f x` is the slope of `f` along axis `j`. -/
namespace LCC25
open Finset

/-- a point of space, a flux, a push: three numbers -/
abbrev V := Fin 3 → ℝ

/-- the slope of `f` along axis `j` at the place `x` -/
noncomputable def D (j : Fin 3) (f : V → ℝ) (x : V) : ℝ := fderiv ℝ f x (Pi.single j 1)

/-- the push at `x`: the gradient of the energy `Ψ`, taken at the flux `P x` -/
noncomputable def push (Ψ : V → ℝ) (P : V → V) (x : V) (i : Fin 3) : ℝ := D i Ψ (P x)

/-- the stress `H_i P_j - δ_ij (H·P - Ψ)` as a function of the flux `v` alone, `H = grad Ψ` -/
noncomputable def stress (Ψ : V → ℝ) (v : V) (i j : Fin 3) : ℝ :=
  D i Ψ v * v j - if i = j then (∑ k, D k Ψ v * v k) - Ψ v else 0

/-- the same for fields: a finite family of fluxes `p k` and pushes `η k` and one number `e` at each
place, which stands for `Σ η·p - energy` -/
noncomputable def fam {ι : Type*} [Fintype ι] (p η : ι → V → V) (e : V → ℝ) (x : V) (i j : Fin 3) : ℝ :=
  (∑ k, η k x i * p k x j) - if i = j then e x else 0

section family
variable {ι : Type*} [Fintype ι] {p η : ι → V → V} {e : V → ℝ} {x : V}

/-- the slope of the field stress -/
theorem hasFDerivAt_fam (hp : ∀ k, DifferentiableAt ℝ (p k) x) (hη : ∀ k, DifferentiableAt ℝ (η k) x)
    (he : HasFDerivAt e (∑ k, ∑ l, p k x l • fderiv ℝ (fun z => η k z l) x) x) (i j : Fin 3) :
    HasFDerivAt (fun z => fam p η e z i j)
      ((∑ k, (η k x i • fderiv ℝ (fun z => p k z j) x + p k x j • fderiv ℝ (fun z => η k z i) x))
        - if i = j then ∑ k, ∑ l, p k x l • fderiv ℝ (fun z => η k z l) x else 0) x := by
  have h1 : HasFDerivAt (fun z => ∑ k, η k z i * p k z j)
      (∑ k, (η k x i • fderiv ℝ (fun z => p k z j) x + p k x j • fderiv ℝ (fun z => η k z i) x)) x := by
    refine HasFDerivAt.fun_sum fun k _ => ?_
    exact ((differentiableAt_pi.1 (hη k) i).hasFDerivAt).mul ((differentiableAt_pi.1 (hp k) j).hasFDerivAt)
  unfold fam
  refine h1.sub ?_
  split_ifs
  · exact he
  · exact hasFDerivAt_const (0 : ℝ) x

/-- **Divergence of the field stress.** If the slope of `e` is `Σ p·dη`, then the divergence of
`Σ η_i p_j - δ_ij e` is charge times push, plus what the curl of the push does. -/
theorem div_fam (hp : ∀ k, DifferentiableAt ℝ (p k) x) (hη : ∀ k, DifferentiableAt ℝ (η k) x)
    (he : HasFDerivAt e (∑ k, ∑ l, p k x l • fderiv ℝ (fun z => η k z l) x) x) (i : Fin 3) :
    ∑ j, D j (fun z => fam p η e z i j) x =
      ∑ k, ((∑ j, D j (fun z => p k z j) x) * η k x i
        + ∑ j, (D j (fun z => η k z i) x - D i (fun z => η k z j) x) * p k x j) := by
  have h (j : Fin 3) : D j (fun z => fam p η e z i j) x =
      (∑ k, (η k x i * D j (fun z => p k z j) x + p k x j * D j (fun z => η k z i) x))
        - if i = j then ∑ k, ∑ l, p k x l * D j (fun z => η k z l) x else 0 := by
    unfold D
    rw [(hasFDerivAt_fam hp hη he i j).fderiv]
    split_ifs <;> simp
  simp only [h, sum_sub_distrib, sum_ite_eq, mem_univ, ite_true]
  rw [sum_comm, ← sum_sub_distrib]
  refine sum_congr rfl fun k _ => ?_
  rw [sum_mul, ← sum_sub_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun j _ => by ring

end family

/-- a linear map on triples is the sum of its slopes along the axes -/
theorem apply_eq_sum (A : V →L[ℝ] ℝ) (w : V) : A w = ∑ k, w k * A (Pi.single k 1) := by
  conv_lhs => rw [← Finset.univ_sum_single w]
  rw [map_sum]
  refine sum_congr rfl fun k _ => ?_
  have : (Pi.single k (w k) : V) = w k • Pi.single k (1 : ℝ) := by
    rw [← Pi.single_smul]; simp
  rw [this, map_smul, smul_eq_mul]

/-- The partner energy `H·P - Ψ(P)` has the slope `P·dH`: the slope of `Ψ` has dropped out. -/
theorem hasFDerivAt_partner {Ψ : V → ℝ} {P : V → V} {x : V} (hΨ : DifferentiableAt ℝ Ψ (P x))
    (hP : DifferentiableAt ℝ P x) (hH : DifferentiableAt ℝ (push Ψ P) x) :
    HasFDerivAt (fun z => (∑ l, push Ψ P z l * P z l) - Ψ (P z))
      (∑ l, P x l • fderiv ℝ (fun z => push Ψ P z l) x) x := by
  have h1 : HasFDerivAt (fun z => ∑ l, push Ψ P z l * P z l)
      (∑ l, (push Ψ P x l • fderiv ℝ (fun z => P z l) x + P x l • fderiv ℝ (fun z => push Ψ P z l) x)) x := by
    refine HasFDerivAt.fun_sum fun l _ => ?_
    exact ((differentiableAt_pi.1 hH l).hasFDerivAt).mul ((differentiableAt_pi.1 hP l).hasFDerivAt)
  have h2 : HasFDerivAt (fun z => Ψ (P z)) ((fderiv ℝ Ψ (P x)).comp (fderiv ℝ P x)) x :=
    hΨ.hasFDerivAt.comp x hP.hasFDerivAt
  have h3 : (fderiv ℝ Ψ (P x)).comp (fderiv ℝ P x) = ∑ l, push Ψ P x l • fderiv ℝ (fun z => P z l) x := by
    ext w
    rw [ContinuousLinearMap.comp_apply, apply_eq_sum, _root_.sum_apply]
    refine sum_congr rfl fun l _ => ?_
    rw [smul_apply, fderiv_apply hP l, smul_eq_mul, mul_comm]
    rfl
  have h := h1.sub h2
  rw [h3, sum_add_distrib, add_sub_cancel_left] at h
  exact h

/-- **T1, the divergence of the stress.** Where the fields have slopes and the push is a pure slope
(`d_j H_i = d_i H_j`), the divergence of `T_ij = H_i P_j - δ_ij (H·P - Ψ(P))` is the charge `div P`
times the push `H_i`. -/
theorem stress_divergence {Ψ : V → ℝ} {P : V → V} {x : V} (hΨ : DifferentiableAt ℝ Ψ (P x))
    (hP : DifferentiableAt ℝ P x) (hH : DifferentiableAt ℝ (push Ψ P) x)
    (slope : ∀ i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x) (i : Fin 3) :
    ∑ j, D j (fun z => stress Ψ (P z) i j) x = (∑ j, D j (fun z => P z j) x) * push Ψ P x i := by
  have h := div_fam (ι := Unit) (p := fun _ => P) (η := fun _ => push Ψ P)
    (e := fun z => (∑ l, push Ψ P z l * P z l) - Ψ (P z)) (x := x) (fun _ => hP) (fun _ => hH)
    (by simpa using hasFDerivAt_partner hΨ hP hH) i
  have h0 : ∀ j, (fun z => stress Ψ (P z) i j)
      = fun z => fam (fun _ : Unit => P) (fun _ => push Ψ P) (fun z => (∑ l, push Ψ P z l * P z l) - Ψ (P z)) z i j := by
    intro j; funext z; simp [fam, stress, push]
  simp only [h0, h]
  simp [slope i]

end LCC25
#print axioms LCC25.hasFDerivAt_fam
#print axioms LCC25.div_fam
#print axioms LCC25.apply_eq_sum
#print axioms LCC25.hasFDerivAt_partner
#print axioms LCC25.stress_divergence
