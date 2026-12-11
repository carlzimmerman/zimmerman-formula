import ELV1.Wave4

/-!
# ELV1.IdentityG5 — the Morawetz multiplier identity for a variable symmetric medium (addendum A4, item 3, M1G)

Lane ELV1, addendum A4 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A4.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

For A psi_tt = sum_j d_j (G grad psi)_j (the galaxy medium G(x), symmetric) and M = a . grad psi + b psi:
  (A psi_tt - sum_j d_j (G grad psi)_j) M = d_t(A psi_t M) + sum_j d_j P_j + bulk_G,
  P_j = -(A/2) a_j psi_t^2 - (G grad psi)_j M + (1/2) a_j Q + (1/2) psi^2 (G grad b)_j,  Q = G grad psi . grad psi,
  bulk_G = A(div a/2 - b) psi_t^2 + sum_jk (G grad psi)_j d_j a_k d_k psi + (b - div a/2) Q
           - (1/2) sum_k a_k (d_k G) grad psi . grad psi - (1/2) div(G grad b) psi^2.
Pointwise, at a point where psi is C^2, G is differentiable and symmetric, a is differentiable, b is C^2, and a, b
have zero time derivative. G needs no second derivatives beyond the term div(G grad b).
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- Q = G grad psi . grad psi -/
noncomputable def qform (G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ) (ψ : (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ :=
  ∑ i : Fin 3, ∑ j : Fin 3, G i j y * pdi ψ i.succ y * pdi ψ j.succ y

/-- the spatial current for a variable medium -/
noncomputable def mcurG (A : ℝ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ) (b : (Fin 4 → ℝ) → ℝ)
    (G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ) (ψ : (Fin 4 → ℝ) → ℝ) (j : Fin 3) (y : Fin 4 → ℝ) : ℝ :=
  -(A / 2) * (a j y * pdi ψ 0 y ^ 2) - gflux G ψ j y * mult a b ψ y + (1 / 2) * (a j y * qform G ψ y) +
    (1 / 2) * (ψ y ^ 2 * gflux G b j y)

/-- the bulk for a variable medium -/
noncomputable def bulkG (A : ℝ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ) (b : (Fin 4 → ℝ) → ℝ)
    (G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ) (ψ : (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ :=
  A * (sdiv a y / 2 - b y) * pdi ψ 0 y ^ 2 +
    ∑ j : Fin 3, ∑ k : Fin 3, gflux G ψ j y * pdi (a k) j.succ y * pdi ψ k.succ y +
    (b y - sdiv a y / 2) * qform G ψ y -
    (1 / 2) * ∑ k : Fin 3, a k y * ∑ i : Fin 3, ∑ j : Fin 3,
      pdi (G i j) k.succ y * pdi ψ i.succ y * pdi ψ j.succ y -
    (1 / 2) * (∑ j : Fin 3, pdi (gflux G b j) j.succ y) * ψ y ^ 2

/-- M1G: THE VARIABLE-MEDIUM MORAWETZ IDENTITY -/
theorem morawetz_identity_G (A : ℝ) {a : Fin 3 → (Fin 4 → ℝ) → ℝ} {b ψ : (Fin 4 → ℝ) → ℝ}
    {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ} {x : Fin 4 → ℝ} (hψ : ContDiffAt ℝ 2 ψ x)
    (ha : ∀ j, DifferentiableAt ℝ (a j) x) (hb : ContDiffAt ℝ 2 b x) (hG : ∀ i j, DifferentiableAt ℝ (G i j) x)
    (hsym : ∀ i j, G i j x = G j i x) (ha0 : ∀ j, pdi (a j) 0 x = 0) (hb0 : pdi b 0 x = 0) :
    (A * pdi (pdi ψ 0) 0 x - ∑ j : Fin 3, pdi (gflux G ψ j) j.succ x) * mult a b ψ x =
      pdi (mden A a b ψ) 0 x + ∑ j : Fin 3, pdi (mcurG A a b G ψ j) j.succ x + bulkG A a b G ψ x := by
  have hp : ∀ μ, DifferentiableAt ℝ (pdi ψ μ) x := differentiableAt_pdi hψ
  have hψd : DifferentiableAt ℝ ψ x := hψ.differentiableAt (by norm_num)
  have hbd : DifferentiableAt ℝ b x := hb.differentiableAt (by norm_num)
  have hbp : ∀ μ, DifferentiableAt ℝ (pdi b μ) x := differentiableAt_pdi hb
  have hMd : DifferentiableAt ℝ (mult a b ψ) x := by
    unfold mult
    exact (DifferentiableAt.fun_sum fun j _ => (ha j).mul (hp _)).add (hbd.mul hψd)
  have hFd : ∀ j, DifferentiableAt ℝ (gflux G ψ j) x := fun j => by
    unfold gflux; exact DifferentiableAt.fun_sum fun i _ => (hG j i).mul (hp _)
  have hFb : ∀ j, DifferentiableAt ℝ (gflux G b j) x := fun j => by
    unfold gflux; exact DifferentiableAt.fun_sum fun i _ => (hG j i).mul (hbp _)
  have hQd : DifferentiableAt ℝ (qform G ψ) x := by
    unfold qform
    exact DifferentiableAt.fun_sum fun i _ => DifferentiableAt.fun_sum fun j _ => ((hG i j).mul (hp _)).mul (hp _)
  have hM : ∀ μ, pdi (mult a b ψ) μ x = ∑ j : Fin 3, (pdi (a j) μ x * pdi ψ j.succ x + a j x * pdi (pdi ψ j.succ) μ x)
      + (pdi b μ x * ψ x + b x * pdi ψ μ x) := by
    intro μ
    unfold mult
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_add, pdi_sum, pdi_mul]
  have hQ : ∀ μ, pdi (qform G ψ) μ x = ∑ i : Fin 3, ∑ j : Fin 3,
      ((pdi (G i j) μ x * pdi ψ i.succ x + G i j x * pdi (pdi ψ i.succ) μ x) * pdi ψ j.succ x +
        G i j x * pdi ψ i.succ x * pdi (pdi ψ j.succ) μ x) := by
    intro μ
    unfold qform
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_sum, pdi_mul]
  have hF : ∀ j μ, pdi (gflux G ψ j) μ x = ∑ i : Fin 3, (pdi (G j i) μ x * pdi ψ i.succ x +
      G j i x * pdi (pdi ψ i.succ) μ x) := by
    intro j μ
    unfold gflux
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_sum, pdi_mul]
  have hden : pdi (mden A a b ψ) 0 x = A * (pdi (pdi ψ 0) 0 x * mult a b ψ x +
      pdi ψ 0 x * pdi (mult a b ψ) 0 x) := by
    unfold mden
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_const_mul, pdi_mul]
  have hcur : ∀ j, pdi (mcurG A a b G ψ j) j.succ x =
      -(A / 2) * (pdi (a j) j.succ x * pdi ψ 0 x ^ 2 + a j x * (2 * pdi ψ 0 x * pdi (pdi ψ 0) j.succ x))
      - (pdi (gflux G ψ j) j.succ x * mult a b ψ x + gflux G ψ j x * pdi (mult a b ψ) j.succ x)
      + (1 / 2) * (pdi (a j) j.succ x * qform G ψ x + a j x * pdi (qform G ψ) j.succ x)
      + (1 / 2) * ((2 * ψ x * pdi ψ j.succ x) * gflux G b j x + ψ x ^ 2 * pdi (gflux G b j) j.succ x) := by
    intro j
    unfold mcurG
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_add, pdi_sub, pdi_const_mul, pdi_mul,
      pdi_pow2]
  rw [hden]
  simp only [hcur, hM, hQ, ha0, hb0]
  simp only [bulkG, sdiv, qform, mult, gflux]
  have h3 : (Fin.succ (2 : Fin 3)) = (3 : Fin 4) := rfl
  simp only [Fin.sum_univ_three, Fin.succ_zero_eq_one, Fin.succ_one_eq_two, h3]
  simp only [pdi_symm hψ 1 0, pdi_symm hψ 2 0, pdi_symm hψ 3 0, pdi_symm hψ 2 1, pdi_symm hψ 3 1,
    pdi_symm hψ 3 2, hsym 1 0, hsym 2 0, hsym 2 1]
  ring

end ELV1.D3
