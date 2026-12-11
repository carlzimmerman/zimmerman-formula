import ELV1.Domain3
import Mathlib.Analysis.Calculus.FDeriv.Symmetric

/-!
# ELV1.Wave4 — pointwise identities for the reduced scalar sector (addendum A3)

Lane ELV1, addendum A3 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A3.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

Calculus of coordinate partials `pdi` (sum, product, constant, coordinate, symmetry of second partials), then, on
spacetime R^4 = Fin 4 -> R with index 0 = time and spatial index i written i.succ:
* `energy_identity` (E1): for K psi_tt = sum_j d_j (sum_i G_ji d_i psi), time-independent C^1 K and symmetric G,
  d_t e - sum_j d_j (psi_t (G grad psi)_j) = psi_t (K psi_tt - div (G grad psi)), with
  e = (1/2)(K psi_t^2 + sum_ij G_ij d_i psi d_j psi).
* `morawetz_identity` (M1): for constants A, B and a multiplier M = sum_j a_j d_j psi + b psi with time-independent
  a, b: (A psi_tt - B Laplacian psi) M = d_t(A psi_t M) + sum_j d_j P_j + bulk.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {n : ℕ}

section Calculus

variable {f g : (Fin (n + 1) → ℝ) → ℝ} {x : Fin (n + 1) → ℝ}

theorem pdi_add (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Fin (n + 1)) :
    pdi (fun y => f y + g y) i x = pdi f i x + pdi g i x := by
  unfold pdi; rw [fderiv_fun_add hf hg]; rfl

theorem pdi_sub (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Fin (n + 1)) :
    pdi (fun y => f y - g y) i x = pdi f i x - pdi g i x := by
  unfold pdi; rw [fderiv_fun_sub hf hg]; rfl

theorem pdi_mul (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Fin (n + 1)) :
    pdi (fun y => f y * g y) i x = pdi f i x * g x + f x * pdi g i x := by
  unfold pdi; rw [fderiv_fun_mul hf hg]
  simp only [add_apply, smul_apply, smul_eq_mul]; ring

theorem pdi_pow2 (hf : DifferentiableAt ℝ f x) (i : Fin (n + 1)) :
    pdi (fun y => f y ^ 2) i x = 2 * f x * pdi f i x := by
  have h : (fun y => f y ^ 2) = fun y => f y * f y := funext fun y => sq _
  rw [h, pdi_mul hf hf]; ring

theorem pdi_const_mul (c : ℝ) (hf : DifferentiableAt ℝ f x) (i : Fin (n + 1)) :
    pdi (fun y => c * f y) i x = c * pdi f i x := by
  unfold pdi
  rw [(show HasFDerivAt (fun y => c * f y) (c • fderiv ℝ f x) x from hf.hasFDerivAt.const_mul c).fderiv]
  rfl

theorem pdi_const (c : ℝ) (i : Fin (n + 1)) : pdi (fun _ => c) i x = 0 := by
  unfold pdi; simp

theorem pdi_sum {ι : Type*} (s : Finset ι) {F : ι → (Fin (n + 1) → ℝ) → ℝ}
    (hF : ∀ k ∈ s, DifferentiableAt ℝ (F k) x) (i : Fin (n + 1)) :
    pdi (fun y => ∑ k ∈ s, F k y) i x = ∑ k ∈ s, pdi (F k) i x := by
  unfold pdi
  rw [fderiv_fun_sum hF]
  simp

theorem pdi_coord (k i : Fin (n + 1)) : pdi (fun y : Fin (n + 1) → ℝ => y k) i x = (Pi.single i (1 : ℝ) : Fin (n + 1) → ℝ) k := by
  unfold pdi
  rw [(hasFDerivAt_apply k x).fderiv]
  rfl

theorem pdi_eventuallyEq (h : f =ᶠ[𝓝 x] g) (i : Fin (n + 1)) : pdi f i x = pdi g i x := by
  unfold pdi; rw [h.fderiv_eq]

theorem differentiableAt_pdi {ψ : (Fin (n + 1) → ℝ) → ℝ} (hψ : ContDiffAt ℝ 2 ψ x) (i : Fin (n + 1)) :
    DifferentiableAt ℝ (pdi ψ i) x :=
  ((hψ.fderiv_right (m := 1) (by norm_num)).differentiableAt one_ne_zero).clm_apply
    (differentiableAt_const _)

/-- symmetry of second partials (Schwarz), from Mathlib's `ContDiffAt.isSymmSndFDerivAt` -/
theorem pdi_symm {ψ : (Fin (n + 1) → ℝ) → ℝ} (hψ : ContDiffAt ℝ 2 ψ x) (i j : Fin (n + 1)) :
    pdi (pdi ψ i) j x = pdi (pdi ψ j) i x := by
  have hd : DifferentiableAt ℝ (fderiv ℝ ψ) x :=
    (hψ.fderiv_right (m := 1) (by norm_num)).differentiableAt one_ne_zero
  have hs := ContDiffAt.isSymmSndFDerivAt hψ (by simp)
  have e : ∀ u v : Fin (n + 1) → ℝ, fderiv ℝ (fun y => fderiv ℝ ψ y u) x v = fderiv ℝ (fderiv ℝ ψ) x v u := by
    intro u v
    rw [fderiv_clm_apply hd (differentiableAt_const u)]
    simp
  unfold pdi
  rw [e, e, hs]

end Calculus

/-! ## Spacetime R^4 = Fin 4 -> R, index 0 = time -/

/-- e = (1/2)(K psi_t^2 + sum_ij G_ij d_i psi d_j psi) -/
noncomputable def eDen (K : (Fin 4 → ℝ) → ℝ) (G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ)
    (ψ : (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ :=
  (1 / 2) * (K y * pdi ψ 0 y ^ 2 + ∑ i : Fin 3, ∑ j : Fin 3, G i j y * pdi ψ i.succ y * pdi ψ j.succ y)

/-- the medium's flux (G grad psi)_j = sum_i G_ji d_i psi -/
noncomputable def gflux (G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ) (ψ : (Fin 4 → ℝ) → ℝ) (j : Fin 3)
    (y : Fin 4 → ℝ) : ℝ :=
  ∑ i : Fin 3, G j i y * pdi ψ i.succ y

/-- the energy current psi_t (G grad psi)_j -/
noncomputable def ecur (G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ) (ψ : (Fin 4 → ℝ) → ℝ) (j : Fin 3)
    (y : Fin 4 → ℝ) : ℝ :=
  pdi ψ 0 y * gflux G ψ j y

theorem gflux_diff {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {x : Fin 4 → ℝ}
    (hψ : ContDiffAt ℝ 2 ψ x) (hG : ∀ i j, DifferentiableAt ℝ (G i j) x) (j : Fin 3) :
    DifferentiableAt ℝ (gflux G ψ j) x := by
  unfold gflux
  exact DifferentiableAt.fun_sum fun i _ => (hG j i).mul (differentiableAt_pdi hψ _)

/-- E1: THE POINTWISE ENERGY IDENTITY for K psi_tt = div(G grad psi), time-independent K, G, G symmetric -/
theorem energy_identity {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ}
    {ψ : (Fin 4 → ℝ) → ℝ} {x : Fin 4 → ℝ} (hψ : ContDiffAt ℝ 2 ψ x) (hK : DifferentiableAt ℝ K x)
    (hG : ∀ i j, DifferentiableAt ℝ (G i j) x) (hK0 : pdi K 0 x = 0) (hG0 : ∀ i j, pdi (G i j) 0 x = 0)
    (hsym : ∀ i j, G i j x = G j i x) :
    pdi (eDen K G ψ) 0 x - ∑ j : Fin 3, pdi (ecur G ψ j) j.succ x =
      pdi ψ 0 x * (K x * pdi (pdi ψ 0) 0 x - ∑ j : Fin 3, pdi (gflux G ψ j) j.succ x) := by
  have hp : ∀ μ, DifferentiableAt ℝ (pdi ψ μ) x := differentiableAt_pdi hψ
  have hgf := gflux_diff hψ hG
  -- d_t e
  have hT : ∀ i j, DifferentiableAt ℝ (fun y => G i j y * pdi ψ i.succ y * pdi ψ j.succ y) x :=
    fun i j => ((hG i j).mul (hp _)).mul (hp _)
  have he : pdi (eDen K G ψ) 0 x = (1 / 2) * (K x * (2 * pdi ψ 0 x * pdi (pdi ψ 0) 0 x) +
      ∑ i : Fin 3, ∑ j : Fin 3, G i j x * (pdi (pdi ψ i.succ) 0 x * pdi ψ j.succ x +
        pdi ψ i.succ x * pdi (pdi ψ j.succ) 0 x)) := by
    unfold eDen
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only
      [pdi_const_mul, pdi_add, pdi_mul, pdi_pow2, pdi_sum, hK0, hG0]
    congr 2
    · ring
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    ring
  have hc : ∀ j : Fin 3, pdi (ecur G ψ j) j.succ x =
      pdi (pdi ψ 0) j.succ x * gflux G ψ j x + pdi ψ 0 x * pdi (gflux G ψ j) j.succ x := fun j => by
    unfold ecur; rw [pdi_mul (hp 0) (hgf j)]
  rw [he]
  simp only [hc]
  simp only [pdi_symm hψ 0, gflux]
  simp only [Fin.sum_univ_three, Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
  rw [hsym 1 0, hsym 2 0, hsym 2 1]
  ring

/-- E1, conservation form: on a solution, d_t e = sum_j d_j (psi_t (G grad psi)_j) -/
theorem local_conservation {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ}
    {ψ : (Fin 4 → ℝ) → ℝ} {x : Fin 4 → ℝ} (hψ : ContDiffAt ℝ 2 ψ x) (hK : DifferentiableAt ℝ K x)
    (hG : ∀ i j, DifferentiableAt ℝ (G i j) x) (hK0 : pdi K 0 x = 0) (hG0 : ∀ i j, pdi (G i j) 0 x = 0)
    (hsym : ∀ i j, G i j x = G j i x)
    (hwave : K x * pdi (pdi ψ 0) 0 x = ∑ j : Fin 3, pdi (gflux G ψ j) j.succ x) :
    pdi (eDen K G ψ) 0 x = ∑ j : Fin 3, pdi (ecur G ψ j) j.succ x := by
  have := energy_identity hψ hK hG hK0 hG0 hsym
  rw [hwave, sub_self, mul_zero] at this
  linarith

/-! ## Morawetz (constant medium) -/

/-- the multiplier M = sum_j a_j d_j psi + b psi -/
noncomputable def mult (a : Fin 3 → (Fin 4 → ℝ) → ℝ) (b ψ : (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ :=
  ∑ j : Fin 3, a j y * pdi ψ j.succ y + b y * ψ y

/-- |grad psi|^2 (spatial) -/
noncomputable def sgrad2 (ψ : (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ := ∑ j : Fin 3, pdi ψ j.succ y ^ 2

/-- the spatial current P_j -/
noncomputable def mcur (A B : ℝ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ) (b ψ : (Fin 4 → ℝ) → ℝ) (j : Fin 3)
    (y : Fin 4 → ℝ) : ℝ :=
  -(A / 2) * (a j y * pdi ψ 0 y ^ 2) - B * (pdi ψ j.succ y * mult a b ψ y) +
    (B / 2) * (a j y * sgrad2 ψ y) + (B / 2) * (pdi b j.succ y * ψ y ^ 2)

/-- the time density A psi_t M -/
noncomputable def mden (A : ℝ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ) (b ψ : (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ :=
  A * (pdi ψ 0 y * mult a b ψ y)

/-- div a (spatial) -/
noncomputable def sdiv (a : Fin 3 → (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ := ∑ j : Fin 3, pdi (a j) j.succ y

/-- Laplacian (spatial) -/
noncomputable def slap (f : (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ := ∑ j : Fin 3, pdi (pdi f j.succ) j.succ y

/-- the bulk term -/
noncomputable def bulk (A B : ℝ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ) (b ψ : (Fin 4 → ℝ) → ℝ) (y : Fin 4 → ℝ) : ℝ :=
  A * (sdiv a y / 2 - b y) * pdi ψ 0 y ^ 2 +
    B * (∑ i : Fin 3, ∑ j : Fin 3, pdi (a j) i.succ y * pdi ψ i.succ y * pdi ψ j.succ y) +
    B * (b y - sdiv a y / 2) * sgrad2 ψ y - (B / 2) * slap b y * ψ y ^ 2

/-- M1: THE MORAWETZ MULTIPLIER IDENTITY (generic, pointwise). For C^2 psi at x, a C^1 and b C^2 at x, both
    time-independent at x: (A psi_tt - B Laplacian psi) M = d_t(A psi_t M) + sum_j d_j P_j + bulk -/
theorem morawetz_identity (A B : ℝ) {a : Fin 3 → (Fin 4 → ℝ) → ℝ} {b ψ : (Fin 4 → ℝ) → ℝ}
    {x : Fin 4 → ℝ} (hψ : ContDiffAt ℝ 2 ψ x) (ha : ∀ j, DifferentiableAt ℝ (a j) x)
    (hb : ContDiffAt ℝ 2 b x) (ha0 : ∀ j, pdi (a j) 0 x = 0) (hb0 : pdi b 0 x = 0) :
    (A * pdi (pdi ψ 0) 0 x - B * slap ψ x) * mult a b ψ x =
      pdi (mden A a b ψ) 0 x + ∑ j : Fin 3, pdi (mcur A B a b ψ j) j.succ x + bulk A B a b ψ x := by
  have hp : ∀ μ, DifferentiableAt ℝ (pdi ψ μ) x := differentiableAt_pdi hψ
  have hψd : DifferentiableAt ℝ ψ x := hψ.differentiableAt (by norm_num)
  have hbd : DifferentiableAt ℝ b x := hb.differentiableAt (by norm_num)
  have hbp : ∀ μ, DifferentiableAt ℝ (pdi b μ) x := differentiableAt_pdi hb
  have hMd : DifferentiableAt ℝ (mult a b ψ) x := by
    unfold mult
    exact (DifferentiableAt.fun_sum fun j _ => (ha j).mul (hp _)).add (hbd.mul hψd)
  have hG2 : DifferentiableAt ℝ (sgrad2 ψ) x := by
    unfold sgrad2; exact DifferentiableAt.fun_sum fun j _ => (hp _).pow 2
  have hM : ∀ μ, pdi (mult a b ψ) μ x = ∑ j : Fin 3, (pdi (a j) μ x * pdi ψ j.succ x + a j x * pdi (pdi ψ j.succ) μ x)
      + (pdi b μ x * ψ x + b x * pdi ψ μ x) := by
    intro μ
    unfold mult
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_add, pdi_sum, pdi_mul]
  have hS : ∀ μ, pdi (sgrad2 ψ) μ x = ∑ j : Fin 3, 2 * pdi ψ j.succ x * pdi (pdi ψ j.succ) μ x := by
    intro μ
    unfold sgrad2
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_sum, pdi_pow2]
  have hsq : ∀ μ ν, pdi (fun y => pdi ψ ν y ^ 2) μ x = 2 * pdi ψ ν x * pdi (pdi ψ ν) μ x := by
    intro μ ν
    have := pdi_mul (hp ν) (hp ν) μ
    simp only [← sq] at this
    rw [this]; ring
  have hψsq : ∀ μ, pdi (fun y => ψ y ^ 2) μ x = 2 * ψ x * pdi ψ μ x := by
    intro μ
    have := pdi_mul hψd hψd μ
    simp only [← sq] at this
    rw [this]
    simp only [pdi] at *; ring
  have hden : pdi (mden A a b ψ) 0 x = A * (pdi (pdi ψ 0) 0 x * mult a b ψ x +
      pdi ψ 0 x * pdi (mult a b ψ) 0 x) := by
    unfold mden
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_const_mul, pdi_mul]
  have hcur : ∀ j, pdi (mcur A B a b ψ j) j.succ x =
      -(A / 2) * (pdi (a j) j.succ x * pdi ψ 0 x ^ 2 + a j x * (2 * pdi ψ 0 x * pdi (pdi ψ 0) j.succ x))
      - B * (pdi (pdi ψ j.succ) j.succ x * mult a b ψ x + pdi ψ j.succ x * pdi (mult a b ψ) j.succ x)
      + (B / 2) * (pdi (a j) j.succ x * sgrad2 ψ x + a j x * pdi (sgrad2 ψ) j.succ x)
      + (B / 2) * (pdi (pdi b j.succ) j.succ x * ψ x ^ 2 + pdi b j.succ x * (2 * ψ x * pdi ψ j.succ x)) := by
    intro j
    unfold mcur
    simp (disch := first | fun_prop | (intro k _; fun_prop)) only [pdi_add, pdi_sub, pdi_const_mul, pdi_mul, pdi_pow2]
  rw [hden]
  simp only [hcur, hM, hS, ha0, hb0]
  simp only [bulk, sdiv, slap, sgrad2, mult]
  have h3 : (Fin.succ (2 : Fin 3)) = (3 : Fin 4) := rfl
  simp only [Fin.sum_univ_three, Fin.succ_zero_eq_one, Fin.succ_one_eq_two, h3]
  simp only [pdi_symm hψ 1 0, pdi_symm hψ 2 0, pdi_symm hψ 3 0, pdi_symm hψ 2 1, pdi_symm hψ 3 1,
    pdi_symm hψ 3 2]
  ring

end ELV1.D3
