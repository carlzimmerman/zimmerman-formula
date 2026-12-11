import ELV1.Integrate5
import ELV1.IdentityG5
import ELV1.NoGo5

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}

theorem morawetz_identity_G_mutant (A : ℝ) {a : Fin 3 → (Fin 4 → ℝ) → ℝ} {b ψ : (Fin 4 → ℝ) → ℝ}
    {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ} {x : Fin 4 → ℝ} (hψ : ContDiffAt ℝ 2 ψ x)
    (ha : ∀ j, DifferentiableAt ℝ (a j) x) (hb : ContDiffAt ℝ 2 b x) (hG : ∀ i j, DifferentiableAt ℝ (G i j) x)
    (hsym : ∀ i j, G i j x = G j i x) (ha0 : ∀ j, pdi (a j) 0 x = 0) (hb0 : pdi b 0 x = 0) :
    (A * pdi (pdi ψ 0) 0 x - ∑ j : Fin 3, pdi (gflux G ψ j) j.succ x) * mult a b ψ x =
      pdi (mden A a b ψ) 0 x + ∑ j : Fin 3, pdi (mcurG A a b G ψ j) j.succ x + bulkG A a b G ψ x - (1 / 2) * ∑ k : Fin 3, a k x * ∑ i : Fin 3, ∑ j : Fin 3,
        pdi (G i j) k.succ x * pdi ψ i.succ x * pdi ψ j.succ x := by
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
