import ELV1.Grow7
import Mathlib.Analysis.Matrix.Order
import Mathlib.Analysis.CStarAlgebra.Matrix

/-!
# ELV1.Host7 — integrated Morawetz for the uniform host by x = M y (addendum A6, item 3: U-a to U-w)

Lane ELV1, addendum A6 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A6.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

Uniform host: constant K > 0 and constant symmetric positive definite G. With G = M M^T and
`liftM M (t, y) = (t, M y)`, phi = psi o liftM M.
* U-a `pdiM_zero`, `pdiM_succ`, `pdiM2_zero`, `pdiM2_succ`: the chain rule through liftM, once and twice.
* U-b `host_to_mink`: K psi_tt = div(M M^T grad psi) at (t, M y) gives K phi_tt = Laplacian phi at (t, y).
* U-c `host_supp`: the window support carries over with the compact M^{-1} Ks.
* U-d `eDen_transfer`, `energy_transfer`: E_Mink(phi)(t) = |det M|^{-1} E_host(psi)(t) (`integral_comp_mulVec`).
* U-e `host_morawetz`: int_0^T int bulk(K, 1, aN R, bN R)(phi) <= 2 max(2, 5K) |det M|^{-1} E_host(psi)(0).
* U-f `host_factor`: every positive definite G is M M^T with det M != 0.
* U-w `host_witness_mem`, `host_witness_ne_zero`: psiW o liftM M^{-1} (c = sqrt(1/K)) is a non-zero member of
  the host window class at T = 0 for G = M M^T, for every invertible M.
-/

open Set Filter Topology MeasureTheory Finset Matrix

namespace ELV1.D3

/-- (t, y) -> (t, M y) -/
noncomputable def liftM (M : Matrix (Fin 3) (Fin 3) ℝ) : (Fin 4 → ℝ) →L[ℝ] (Fin 4 → ℝ) :=
  LinearMap.toContinuousLinearMap
    { toFun := fun z => Fin.cons (z 0) (M *ᵥ Fin.tail z)
      map_add' := fun z w => by
        ext i; refine Fin.cases ?_ (fun j => ?_) i
        · simp
        · simp [Fin.tail, mulVec, dotProduct, Finset.sum_add_distrib, mul_add]
      map_smul' := fun c z => by
        ext i; refine Fin.cases ?_ (fun j => ?_) i
        · simp
        · simp [Fin.tail, mulVec, dotProduct, Finset.mul_sum, mul_left_comm] }

theorem liftM_apply (M : Matrix (Fin 3) (Fin 3) ℝ) (z : Fin 4 → ℝ) :
    liftM M z = Fin.cons (z 0) (M *ᵥ Fin.tail z) := rfl

theorem liftM_zero (M : Matrix (Fin 3) (Fin 3) ℝ) (z : Fin 4 → ℝ) : liftM M z 0 = z 0 := rfl

theorem liftM_emb (M : Matrix (Fin 3) (Fin 3) ℝ) (t : ℝ) (y : Fin 3 → ℝ) :
    liftM M (emb t y) = emb t (M *ᵥ y) := by
  rw [liftM_apply, tail_emb]; rfl

theorem liftM_comp {M N : Matrix (Fin 3) (Fin 3) ℝ} (h : N * M = 1) (z : Fin 4 → ℝ) :
    liftM N (liftM M z) = z := by
  rw [liftM_apply, liftM_apply]
  have e1 : (Fin.cons (z 0) (M *ᵥ Fin.tail z) : Fin 4 → ℝ) 0 = z 0 := rfl
  have e2 : Fin.tail (Fin.cons (z 0) (M *ᵥ Fin.tail z) : Fin 4 → ℝ) = M *ᵥ Fin.tail z := Fin.tail_cons _ _
  rw [e1, e2, mulVec_mulVec, h, one_mulVec, Fin.cons_self_tail]

/-! ## U-a: the chain rule -/

theorem fderiv_eq_sum_pdi (f : (Fin 4 → ℝ) → ℝ) (p v : Fin 4 → ℝ) :
    fderiv ℝ f p v = ∑ ν, v ν * pdi f ν p := by
  conv_lhs => rw [pi_eq_sum_univ' v]
  rw [map_sum]
  simp [pdi, smul_eq_mul]

theorem pdiM {M : Matrix (Fin 3) (Fin 3) ℝ} {f : (Fin 4 → ℝ) → ℝ} {z : Fin 4 → ℝ}
    (hf : DifferentiableAt ℝ f (liftM M z)) (μ : Fin 4) :
    pdi (fun w => f (liftM M w)) μ z = fderiv ℝ f (liftM M z) (liftM M (Pi.single μ 1)) := by
  unfold pdi
  rw [show (fun w => f (liftM M w)) = f ∘ liftM M from rfl,
    fderiv_comp z hf (liftM M).differentiableAt, (liftM M).fderiv]
  rfl

theorem pdiM_zero {M : Matrix (Fin 3) (Fin 3) ℝ} {f : (Fin 4 → ℝ) → ℝ} {z : Fin 4 → ℝ}
    (hf : DifferentiableAt ℝ f (liftM M z)) : pdi (fun w => f (liftM M w)) 0 z = pdi f 0 (liftM M z) := by
  rw [pdiM hf]
  have e : liftM M (Pi.single 0 1) = Pi.single 0 1 := by
    rw [liftM_apply]
    ext i; refine Fin.cases ?_ (fun j => ?_) i
    · simp
    · simp [Fin.tail, mulVec, dotProduct]
  rw [e]; rfl

theorem pdiM_succ {M : Matrix (Fin 3) (Fin 3) ℝ} {f : (Fin 4 → ℝ) → ℝ} {z : Fin 4 → ℝ}
    (hf : DifferentiableAt ℝ f (liftM M z)) (a : Fin 3) :
    pdi (fun w => f (liftM M w)) a.succ z = ∑ k, M k a * pdi f k.succ (liftM M z) := by
  rw [pdiM hf, fderiv_eq_sum_pdi, Fin.sum_univ_succ]
  have e0 : liftM M (Pi.single a.succ 1) 0 = 0 := by
    rw [liftM_zero]; simp [Fin.succ_ne_zero]
  have e1 : ∀ k : Fin 3, liftM M (Pi.single a.succ 1) k.succ = M k a := fun k => by
    rw [liftM_apply]
    simp [Fin.tail, mulVec, dotProduct, Pi.single_apply, Fin.succ_inj]
  simp only [e0, e1, zero_mul, zero_add]

theorem pdiM2_zero {M : Matrix (Fin 3) (Fin 3) ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    (z : Fin 4 → ℝ) :
    pdi (pdi (fun w => ψ (liftM M w)) 0) 0 z = pdi (pdi ψ 0) 0 (liftM M z) := by
  have hd : Differentiable ℝ ψ := hψ.differentiable (by norm_num)
  have hpd : ∀ μ, Differentiable ℝ (pdi ψ μ) := fun μ => (contDiff_pdi hψ μ).differentiable one_ne_zero
  have e : pdi (fun w => ψ (liftM M w)) 0 = fun w => pdi ψ 0 (liftM M w) :=
    funext fun w => pdiM_zero (hd _)
  rw [e, pdiM_zero (hpd 0 _)]

theorem pdiM2_succ {M : Matrix (Fin 3) (Fin 3) ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    (a b : Fin 3) (z : Fin 4 → ℝ) :
    pdi (pdi (fun w => ψ (liftM M w)) a.succ) b.succ z =
      ∑ k, M k a * ∑ l, M l b * pdi (pdi ψ k.succ) l.succ (liftM M z) := by
  have hd : Differentiable ℝ ψ := hψ.differentiable (by norm_num)
  have hpd : ∀ μ, Differentiable ℝ (pdi ψ μ) := fun μ => (contDiff_pdi hψ μ).differentiable one_ne_zero
  have e : pdi (fun w => ψ (liftM M w)) a.succ = fun w => ∑ k, M k a * pdi ψ k.succ (liftM M w) :=
    funext fun w => pdiM_succ (hd _) a
  rw [e]
  have hs := pdi_sum (n := 3) (x := z) (F := fun k w => M k a * pdi ψ k.succ (liftM M w)) Finset.univ
    (fun k _ => ((hpd _ _).comp z (liftM M).differentiableAt).const_mul _) b.succ
  refine hs.trans (Finset.sum_congr rfl fun k _ => ?_)
  have h1 := pdi_const_mul (n := 3) (x := z) (f := fun w => pdi ψ k.succ (liftM M w)) (M k a)
    ((hpd _ _).comp z (liftM M).differentiableAt) b.succ
  exact h1.trans (congrArg _ (pdiM_succ (hpd _ _) b))

/-! ## U-b: the host equation becomes Minkowski's -/

/-- the host's divergence with constant G -/
theorem host_div (Gm : Matrix (Fin 3) (Fin 3) ℝ) {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    (z : Fin 4 → ℝ) :
    ∑ j : Fin 3, pdi (gflux (fun i j _ => Gm i j) ψ j) j.succ z =
      ∑ j : Fin 3, ∑ i : Fin 3, Gm j i * pdi (pdi ψ i.succ) j.succ z := by
  have hpd : ∀ μ, Differentiable ℝ (pdi ψ μ) := fun μ => (contDiff_pdi hψ μ).differentiable one_ne_zero
  refine Finset.sum_congr rfl fun j _ => ?_
  have e : gflux (fun i j _ => Gm i j) ψ j = fun y => ∑ i, Gm j i * pdi ψ i.succ y := rfl
  rw [e, pdi_sum _ (fun i _ => (hpd _ _).const_mul _)]
  exact Finset.sum_congr rfl fun i _ => pdi_const_mul _ (hpd _ _) _

/-- U-b: K psi_tt = div(M M^T grad psi) at (t, M y) gives K phi_tt = Laplacian phi at (t, y) -/
theorem host_to_mink {K : ℝ} (M : Matrix (Fin 3) (Fin 3) ℝ) {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    {z : Fin 4 → ℝ}
    (hw : K * pdi (pdi ψ 0) 0 (liftM M z) =
      ∑ j : Fin 3, pdi (gflux (fun i j _ => (M * Mᵀ) i j) ψ j) j.succ (liftM M z)) :
    K * pdi (pdi (fun w => ψ (liftM M w)) 0) 0 z = 1 * slap (fun w => ψ (liftM M w)) z := by
  rw [pdiM2_zero hψ, hw, host_div _ hψ]
  unfold slap
  simp only [pdiM2_succ hψ, one_mul, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three]
  ring

/-- the converse direction, used by the witness: phi Minkowski gives psi = phi o liftM N a host solution for
    G = M M^T when N M = 1 -/
theorem mink_to_host {K : ℝ} {M N : Matrix (Fin 3) (Fin 3) ℝ} (hNM : N * M = 1) {φ : (Fin 4 → ℝ) → ℝ}
    (hφ : ContDiff ℝ 2 φ) {z : Fin 4 → ℝ}
    (hw : K * pdi (pdi φ 0) 0 (liftM N z) = 1 * slap φ (liftM N z)) :
    K * pdi (pdi (fun w => φ (liftM N w)) 0) 0 z =
      ∑ j : Fin 3, pdi (gflux (fun i j _ => (M * Mᵀ) i j) (fun w => φ (liftM N w)) j) j.succ z := by
  have hψ : ContDiff ℝ 2 (fun w => φ (liftM N w)) := hφ.comp (liftM N).contDiff
  rw [host_div _ hψ, pdiM2_zero hφ, hw]
  simp only [pdiM2_succ hφ]
  set D : Fin 3 → Fin 3 → ℝ := fun k l => pdi (pdi φ k.succ) l.succ (liftM N z)
  have step : ∑ j : Fin 3, ∑ i : Fin 3, (M * Mᵀ) j i * ∑ k, N k i * ∑ l, N l j * D k l =
      ∑ k : Fin 3, ∑ l : Fin 3, (N * (M * Mᵀ) * Nᵀ) k l * D k l := by
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three]
    ring
  have hC : N * (M * Mᵀ) * Nᵀ = 1 := by
    rw [← Matrix.mul_assoc, hNM, Matrix.one_mul, ← Matrix.transpose_mul, hNM, Matrix.transpose_one]
  simp only [D] at step
  rw [step, hC]
  unfold slap
  simp [Matrix.one_apply, Fin.sum_univ_three]

/-! ## U-c: the support -/

theorem host_supp {M N : Matrix (Fin 3) (Fin 3) ℝ} (hNM : N * M = 1) {ψ : (Fin 4 → ℝ) → ℝ} {I : Set ℝ}
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : ∀ t ∈ I, ∀ y, y ∉ Ks → ψ (emb t y) = 0) :
    IsCompact ((fun x => N *ᵥ x) '' Ks) ∧
      ∀ t ∈ I, ∀ y, y ∉ (fun x => N *ᵥ x) '' Ks → ψ (liftM M (emb t y)) = 0 := by
  refine ⟨hKs.image (Continuous.matrix_mulVec continuous_const continuous_id), fun t ht y hy => ?_⟩
  rw [liftM_emb]
  refine hS t ht _ fun h => hy ⟨_, h, ?_⟩
  simp only [mulVec_mulVec, hNM, one_mulVec]

/-! ## U-d: the energy -/

theorem integral_comp_mulVec {M : Matrix (Fin 3) (Fin 3) ℝ} (hM : M.det ≠ 0) {g : (Fin 3 → ℝ) → ℝ}
    (hg : Continuous g) : ∫ y, g (M *ᵥ y) = |M.det|⁻¹ * ∫ x, g x := by
  set f := Matrix.toLin' M
  have hf : LinearMap.det f ≠ 0 := by rw [LinearMap.det_toLin']; exact hM
  have hfc : Continuous f := LinearMap.continuous_of_finiteDimensional f
  have hmap := MeasureTheory.Measure.map_linearMap_addHaar_eq_smul_addHaar (μ := volume) hf
  have e : (fun y => g (M *ᵥ y)) = fun y => g (f y) := funext fun y => by simp [f]
  rw [e, ← integral_map hfc.aemeasurable hg.aestronglyMeasurable, hmap, integral_smul_measure,
    LinearMap.det_toLin']
  simp [abs_inv, smul_eq_mul]

theorem eDen_transfer {K : ℝ} (M : Matrix (Fin 3) (Fin 3) ℝ) {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 1 ψ)
    (t : ℝ) (y : Fin 3 → ℝ) :
    eDen (fun _ => K) (fun i j _ => if i = j then 1 else 0) (fun w => ψ (liftM M w)) (emb t y) =
      eDen (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ (emb t (M *ᵥ y)) := by
  have hd : Differentiable ℝ ψ := hψ.differentiable one_ne_zero
  unfold eDen
  rw [pdiM_zero (hd _)]
  simp only [pdiM_succ (hd _), liftM_emb]
  simp only [Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three, Fin.isValue]
  simp
  ring

/-- U-d: E_Mink(phi)(t) = |det M|^{-1} E_host(psi)(t) -/
theorem energy_transfer {K : ℝ} {M : Matrix (Fin 3) (Fin 3) ℝ} (hM : M.det ≠ 0) {ψ : (Fin 4 → ℝ) → ℝ}
    (hψ : ContDiff ℝ 2 ψ) (t : ℝ) :
    energy (fun _ => K) (fun i j _ => if i = j then 1 else 0) (fun w => ψ (liftM M w)) t =
      |M.det|⁻¹ * energy (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ t := by
  have hψ1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  have hpc : ∀ μ, Continuous (pdi ψ μ) := fun μ => continuous_pdi hψ1 μ
  have hc : Continuous fun x => eDen (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ (emb t x) := by
    have : Continuous (eDen (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ) := by
      unfold eDen
      refine continuous_const.mul ((continuous_const.mul ((hpc 0).pow 2)).add ?_)
      exact continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ =>
        (continuous_const.mul (hpc _)).mul (hpc _)
    exact continuous_slice this t
  unfold energy
  simp only [eDen_transfer M hψ1 t]
  exact integral_comp_mulVec hM hc

/-! ## U-e: Morawetz for the host -/

/-- U-e: INTEGRATED MORAWETZ FOR THE UNIFORM HOST, in the adapted coordinates y = M^{-1} x -/
theorem host_morawetz {K R : ℝ} (hK : 0 < K) (hR : 0 < R) {M : Matrix (Fin 3) (Fin 3) ℝ} (hM : M.det ≠ 0)
    (ψ : (Fin 4 → ℝ) → ℝ) (T : ℝ) (hψ : ContDiff ℝ 2 ψ) (hT : 0 ≤ T)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) →
      K * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux (fun i j _ => (M * Mᵀ) i j) ψ j) j.succ z)
    (hsupp : ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧
      ∀ t ∈ Ioo (-1) (T + 1), ∀ y, y ∉ Ks → ψ (emb t y) = 0) :
    ∫ t in (0 : ℝ)..T, ∫ y, bulk K 1 (aN R) (bN R) (fun w => ψ (liftM M w)) (emb t y) ≤
      2 * max 2 (5 * K) * (|M.det|⁻¹ * energy (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ 0) := by
  have hNM : M⁻¹ * M = 1 := Matrix.nonsing_inv_mul M (isUnit_iff_ne_zero.2 hM)
  obtain ⟨Ks, hKs, hS⟩ := hsupp
  obtain ⟨hKs', hS'⟩ := host_supp hNM hKs hS
  have hφ : ContDiff ℝ 2 (fun w => ψ (liftM M w)) := hψ.comp (liftM M).contDiff
  have hb := morawetzW_bound hK one_pos hR (fun w => ψ (liftM M w)) T hφ hT
    (fun z hz => host_to_mink M hψ (hwave _ (by rw [liftM_zero]; exact hz))) ⟨_, hKs', hS'⟩
  rw [div_one, energy_transfer hM hψ] at hb
  exact hb

/-! ## U-f: every positive definite G is M M^T -/

open scoped MatrixOrder in
theorem host_factor {G : Matrix (Fin 3) (Fin 3) ℝ} (hG : G.PosDef) :
    ∃ M : Matrix (Fin 3) (Fin 3) ℝ, M.det ≠ 0 ∧ G = M * Mᵀ := by
  obtain ⟨B, hB⟩ := CStarAlgebra.nonneg_iff_eq_star_mul_self.mp hG.posSemidef.nonneg
  have hB' : G = Bᵀ * B := by
    rw [hB, star_eq_conjTranspose, conjTranspose_eq_transpose_of_trivial]
  refine ⟨Bᵀ, ?_, by rw [transpose_transpose]; exact hB'⟩
  have hd := hG.det_pos
  rw [hB', det_mul, det_transpose] at hd
  rw [det_transpose]
  intro h0; rw [h0, mul_zero] at hd; exact lt_irrefl _ hd

/-! ## U-w: the witness -/

/-- psiW o liftM M^{-1}, c = sqrt(1/K) -/
noncomputable def psiH (K : ℝ) (M : Matrix (Fin 3) (Fin 3) ℝ) (z : Fin 4 → ℝ) : ℝ :=
  psiW (Real.sqrt (1 / K)) (liftM M⁻¹ z)

/-- U-w: the witness is in the host window class at T = 0 for G = M M^T -/
theorem host_witness_mem {K : ℝ} (hK : 0 < K) {M : Matrix (Fin 3) (Fin 3) ℝ} (hM : M.det ≠ 0) :
    ContDiff ℝ 2 (psiH K M) ∧
    (∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) ((0 : ℝ) + 1) →
      K * pdi (pdi (psiH K M) 0) 0 z =
        ∑ j : Fin 3, pdi (gflux (fun i j _ => (M * Mᵀ) i j) (psiH K M) j) j.succ z) ∧
    (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧
      ∀ t ∈ Ioo (-1) ((0 : ℝ) + 1), ∀ y, y ∉ Ks → psiH K M (emb t y) = 0) := by
  have hNM : M⁻¹ * M = 1 := Matrix.nonsing_inv_mul M (isUnit_iff_ne_zero.2 hM)
  have hMN : M * M⁻¹ = 1 := Matrix.mul_nonsing_inv M (isUnit_iff_ne_zero.2 hM)
  obtain ⟨h1, h2, ⟨Ks, hKs, hz⟩⟩ := witness_mem hK one_pos
  have hc : 0 < Real.sqrt (1 / K) := Real.sqrt_pos.2 (by positivity)
  refine ⟨h1.comp (liftM M⁻¹).contDiff, fun z hz => ?_, ?_⟩
  · exact mink_to_host hNM h1 (h2 _ (by rw [liftM_zero]; exact hz))
  · obtain ⟨hK', hS'⟩ := host_supp (ψ := psiW (Real.sqrt (1 / K))) hMN hKs hz
    exact ⟨_, hK', fun t ht y hy => hS' t ht y hy⟩

theorem host_witness_ne_zero {K : ℝ} (hK : 0 < K) {M : Matrix (Fin 3) (Fin 3) ℝ} (hM : M.det ≠ 0) :
    psiH K M ≠ 0 := by
  have hNM : M⁻¹ * M = 1 := Matrix.nonsing_inv_mul M (isUnit_iff_ne_zero.2 hM)
  intro h
  apply witness_ne_zero hK one_pos
  funext w
  have := congrFun h (liftM M w)
  simp only [psiH, Pi.zero_apply, liftM_comp hNM] at this
  simpa using this

end ELV1.D3
