import SOB1.Bases
import SOB1.Link
import Mathlib.Analysis.Calculus.Deriv.Pi

/-!
# SOB1.TestMem — A1-T3 `test_mem_H10` and A1-T4 (SOB1's T10 without its hypothesis)

For eta an ELV1 test function on Q (C^1, compact support in Q): c_k = int phi_k eta, b_k = sqrt(lambda_k) c_k.
* integration by parts (ELV1 `ibpU`): int chi^(i)_m d_i eta = - int eta d_i chi^(i)_m, which is
  ck(k, i) c_k when m = emb_i k (m_i = k_i + 1) and 0 when m_i = 0 (the constant direction);
* Parseval in the Hilbert basis chi^(i), summed over i: ||grad eta||^2 = sum_k lambda_k c_k^2 = sum_k b_k^2;
* <e_k, grad eta> = b_k (the gradient modes are ck * chi), so Grad b = grad eta (equal norms and inner product);
* Parseval / expansion in phi: U b = eta.
-/

open MeasureTheory Real Set

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-! ## Partial derivatives of products -/

theorem pdi_line {f : Pt n → ℝ} {x : Pt n} {i : Fin (n + 1)} {d : ℝ} (hf : DifferentiableAt ℝ f x)
    (h : HasDerivAt (fun t => f (Function.update x i t)) d (x i)) : ELV1.D3.pdi f i x = d := by
  have hu : HasDerivAt (Function.update x i) (Pi.single i (1 : ℝ)) (x i) := hasDerivAt_update x i (x i)
  have hf' : HasFDerivAt f (fderiv ℝ f x) (Function.update x i (x i)) := by
    rw [Function.update_eq_self]; exact hf.hasFDerivAt
  have h2 := hf'.comp_hasDerivAt (x i) hu
  exact h2.unique h

theorem pdi_prod (g : Fin (n + 1) → ℝ → ℝ) (hg : ∀ j, Differentiable ℝ (g j)) (x : Pt n) (i : Fin (n + 1)) :
    ELV1.D3.pdi (fun y => ∏ j, g j (y j)) i x = deriv (g i) (x i) * ∏ j ∈ Finset.univ.erase i, g j (x j) := by
  classical
  have hd : DifferentiableAt ℝ (fun y : Pt n => ∏ j, g j (y j)) x := by fun_prop
  refine pdi_line hd ?_
  set C : ℝ := ∏ j ∈ Finset.univ.erase i, g j (x j)
  have e : (fun t => ∏ j, g j (Function.update x i t j)) = fun t => g i t * C := by
    funext t
    rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ i), Function.update_self]
    congr 1
    refine Finset.prod_congr rfl fun j hj => ?_
    rw [Function.update_of_ne (Finset.ne_of_mem_erase hj)]
  rw [e]
  exact ((hg i) (x i)).hasDerivAt.mul_const C

/-! ## chi: smoothness and its derivative in direction i -/

theorem c0f_contDiff (L : ℝ) (m : ℕ) : ContDiff ℝ 1 (c0f L m) := by
  unfold c0f; split_ifs
  · exact contDiff_const
  · fun_prop

theorem chiF_contDiff (i : Fin (n + 1)) (m : Mode n) (j : Fin (n + 1)) : ContDiff ℝ 1 (B.chiF i m j) := by
  unfold chiF; split_ifs
  · exact c0f_contDiff _ _
  · unfold sf; fun_prop

theorem chi_contDiff (i : Fin (n + 1)) (m : Mode n) : ContDiff ℝ 1 (B.chi i m) := by
  unfold chi
  exact contDiff_prod fun j _ => (B.chiF_contDiff i m j).comp (contDiff_apply ℝ ℝ j)

theorem deriv_c0f_zero (L : ℝ) (t : ℝ) : deriv (c0f L 0) t = 0 := by
  have : c0f L 0 = fun _ => 1 / sqrt L := funext fun s => c0f_zero L s
  rw [this, deriv_const]

theorem deriv_c0f_pos {L : ℝ} (_hL : 0 < L) {m : ℕ} (hm : m ≠ 0) (t : ℝ) :
    deriv (c0f L m) t = -((m : ℝ) * π / L) * sf L m t := by
  have : c0f L m = cf L m := funext fun s => by rw [c0f_pos L hm]; rfl
  rw [this]
  have h1 : HasDerivAt (fun s : ℝ => (m : ℝ) * π * s / L) ((m : ℝ) * π * 1 / L) t :=
    ((hasDerivAt_id t).const_mul ((m : ℝ) * π)).div_const L
  have h2 := (h1.cos).const_mul (sqrt (2 / L))
  have h3 : HasDerivAt (cf L m) (-((m : ℝ) * π / L) * sf L m t) t := by
    unfold cf sf
    refine h2.congr_deriv ?_
    ring
  exact h3.deriv

/-- the i-th partial derivative of chi^(i)_m -/
theorem pdi_chi (i : Fin (n + 1)) (m : Mode n) (x : Pt n) :
    ELV1.D3.pdi (B.chi i m) i x
      = deriv (c0f (B.L i) (m i)) (x i) * ∏ j ∈ Finset.univ.erase i, B.chiF i m j (x j) := by
  have := pdi_prod (B.chiF i m) (fun j => (B.chiF_contDiff i m j).differentiable one_ne_zero) x i
  have hc : B.chiF i m i = c0f (B.L i) (m i) := by funext t; simp [chiF]
  rw [hc] at this
  exact this

/-- emb_i k: raise the i-th index by one -/
def emb (i : Fin (n + 1)) (k : Mode n) : Mode n := fun j => if j = i then k j + 1 else k j

theorem emb_injective (i : Fin (n + 1)) : Function.Injective (emb (n := n) i) := by
  intro k l h
  funext j
  have := congrFun h j
  unfold emb at this
  split_ifs at this <;> omega

theorem emb_of_pos (i : Fin (n + 1)) (m : Mode n) (hm : m i ≠ 0) :
    m = emb i (fun j => if j = i then m j - 1 else m j) := by
  funext j; unfold emb
  by_cases h : j = i
  · subst h; simp only [↓reduceIte]; omega
  · simp [h]

theorem pdi_chi_emb (i : Fin (n + 1)) (k : Mode n) (x : Pt n) :
    ELV1.D3.pdi (B.chi i (emb i k)) i x = -B.ck k i * B.phi k x := by
  rw [pdi_chi]
  have hm : emb i k i = kk k i := by simp [emb, kk]
  rw [hm, deriv_c0f_pos (B.L_pos i) (by simp [kk])]
  unfold phi ck
  rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ i)]
  have hp : ∏ j ∈ Finset.univ.erase i, B.chiF i (emb i k) j (x j)
      = ∏ j ∈ Finset.univ.erase i, sf (B.L j) (kk k j) (x j) := by
    refine Finset.prod_congr rfl fun j hj => ?_
    have hji := Finset.ne_of_mem_erase hj
    simp [chiF, emb, hji, kk]
  rw [hp]; ring

theorem pdi_chi_zero (i : Fin (n + 1)) (m : Mode n) (hm : m i = 0) (x : Pt n) :
    ELV1.D3.pdi (B.chi i m) i x = 0 := by
  rw [pdi_chi, hm, deriv_c0f_zero, zero_mul]

/-- the gradient modes are ck * chi -/
theorem dphi_eq (k : Mode n) (i : Fin (n + 1)) (x : Pt n) : B.dphi k i x = B.ck k i * B.chi i (emb i k) x := by
  unfold dphi chi
  congr 1
  refine Finset.prod_congr rfl fun j _ => ?_
  unfold fac chiF emb
  by_cases h : j = i
  · subst h
    simp only [↓reduceIte]
    rw [c0f_pos _ (by omega)]
    simp [cf, kk]
  · simp [h, kk]

/-! ## Integration by parts against chi -/

theorem chi_ibp {η : Pt n → ℝ} (hη : ELV1.D3.IsTestU B.Q η) (i : Fin (n + 1)) (m : Mode n) :
    ∫ x, B.chi i m x * ELV1.D3.pdi η i x ∂B.μ = - ∫ x, η x * ELV1.D3.pdi (B.chi i m) i x ∂B.μ := by
  classical
  set J : Fin (n + 1) → Pt n → ℝ := fun j x => if j = i then B.chi i m x else 0
  have hJ : ∀ j, ContDiffOn ℝ 1 (J j) Set.univ := by
    intro j
    by_cases h : j = i
    · subst h
      have : J j = B.chi j m := by funext x; simp [J]
      rw [this]; exact (B.chi_contDiff j m).contDiffOn
    · have : J j = fun _ => 0 := by funext x; simp [J, h]
      rw [this]; exact contDiffOn_const
  have h := ELV1.D3.ibpU (Set.subset_univ B.Q) isOpen_univ hη hJ
  have e1 : ∀ x, ∑ j, J j x * ELV1.D3.pdi η j x = B.chi i m x * ELV1.D3.pdi η i x := by
    intro x
    rw [Finset.sum_eq_single i]
    · simp [J]
    · intro j _ hj; simp [J, hj]
    · intro h; exact absurd (Finset.mem_univ i) h
  have e2 : ∀ x, ELV1.D3.divV J x = ELV1.D3.pdi (B.chi i m) i x := by
    intro x
    unfold ELV1.D3.divV
    rw [Finset.sum_eq_single i]
    · have : J i = B.chi i m := by funext y; simp [J]
      rw [this]; rfl
    · intro j _ hj
      have : J j = fun _ => 0 := by funext y; simp [J, hj]
      rw [this]; simp
    · intro h; exact absurd (Finset.mem_univ i) h
  simp_rw [e1, e2] at h
  exact h

/-! ## The coefficients of a test function -/

theorem inner_cont {f g : Pt n → ℝ} (hf : Continuous f) (hg : Continuous g) :
    inner ℝ ((B.memLp_of_continuous hf 2).toLp f) ((B.memLp_of_continuous hg 2).toLp g)
      = ∫ x, f x * g x ∂B.μ := by
  rw [B.inner_toLp hf hg]; simp only [inner_real]

theorem pdi_continuous {η : Pt n → ℝ} (hη : ContDiff ℝ 1 η) (i : Fin (n + 1)) :
    Continuous (ELV1.D3.pdi η i) := by
  unfold ELV1.D3.pdi
  exact (hη.continuous_fderiv one_ne_zero).clm_apply continuous_const

theorem gradVec_continuous {η : Pt n → ℝ} (hη : ContDiff ℝ 1 η) : Continuous (gradVec η) := by
  unfold gradVec
  exact (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => pdi_continuous hη i)

theorem Grad_inner_hasSum (b : V n) (y : B.Y) :
    HasSum (fun k => b k * inner ℝ y (B.gradL k)) (inner ℝ y (B.Grad b)) := by
  have h := (B.Grad_hasSum b).mapL (innerSL ℝ y)
  simpa only [innerSL_apply_apply, inner_smul_right] using h

theorem Grad_coeff (b : V n) (k : Mode n) : inner ℝ (B.gradL k) (B.Grad b) = b k := by
  have h := B.Grad_inner_hasSum b (B.gradL k)
  have hs : HasSum (fun j => b j * inner ℝ (B.gradL k) (B.gradL j)) (b k * inner ℝ (B.gradL k) (B.gradL k)) :=
    hasSum_single k fun j hj => by
      rw [orthonormal_iff_ite.1 B.grad_orthonormal k j, if_neg (Ne.symm hj), mul_zero]
  rw [h.unique hs, orthonormal_iff_ite.1 B.grad_orthonormal k k, if_pos rfl, mul_one]

/-- A1-T3 `test_mem_H10`: every ELV1 test function on Q lies in H^1_0(Q) as realised by the sine series -/
theorem test_mem_H10 : B.TestMemH10 := by
  intro η hη
  have hc1 : ContDiff ℝ 1 η := hη.1
  have hηc : Continuous η := hc1.continuous
  have hD : ∀ i, Continuous (ELV1.D3.pdi η i) := pdi_continuous hc1
  have hG : Continuous (gradVec η) := gradVec_continuous hc1
  set ηL := (B.memLp_of_continuous hηc 2).toLp η
  set DL : Fin (n + 1) → B.L2Q := (fun i => (B.memLp_of_continuous (hD i) 2).toLp _)
  set GE : B.Y := (B.memLp_of_continuous hG 2).toLp _
  set c : Mode n → ℝ := fun k => ∫ x, B.phi k x * η x ∂B.μ
  set b : Mode n → ℝ := fun k => sqrt (B.lam k) * c k
  -- the chi coefficients of d_i eta
  have hchi : ∀ i m, inner ℝ (B.chiL i m) (DL i) = ∫ x, B.chi i m x * ELV1.D3.pdi η i x ∂B.μ :=
    fun i m => B.inner_cont (B.chi_continuous i m) (hD i)
  have hemb : ∀ i k, inner ℝ (B.chiL i (emb i k)) (DL i) = B.ck k i * c k := by
    intro i k
    rw [hchi, B.chi_ibp hη, ← integral_neg]
    simp only [c]
    rw [← integral_const_mul]
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [B.pdi_chi_emb]; ring
  have hzero : ∀ i m, m i = 0 → inner ℝ (B.chiL i m) (DL i) = 0 := by
    intro i m hm
    rw [hchi, B.chi_ibp hη]
    simp [B.pdi_chi_zero i m hm]
  -- Parseval in chi^(i), reindexed by emb_i
  have hpar : ∀ i, HasSum (fun k => (B.ck k i * c k) * (B.ck k i * c k)) (inner ℝ (DL i) (DL i)) := by
    intro i
    have h := (B.chiB i).hasSum_inner_mul_inner (DL i) (DL i)
    rw [B.chiB_coe] at h
    have h' : HasSum (fun m => inner ℝ (B.chiL i m) (DL i) * inner ℝ (B.chiL i m) (DL i))
        (inner ℝ (DL i) (DL i)) := by
      refine h.congr_fun ?_
      intro m; rw [real_inner_comm]
    rw [← (emb_injective i).hasSum_iff] at h'
    · refine h'.congr_fun ?_
      intro k; simp only [Function.comp, hemb]
    · intro m hm
      by_cases h0 : m i = 0
      · rw [hzero i m h0, zero_mul]
      · exact absurd ⟨_, (emb_of_pos i m h0).symm⟩ hm
  have hsum := hasSum_sum (s := Finset.univ) fun i _ => hpar i
  have hGG : inner ℝ GE GE = ∑ i, inner ℝ (DL i) (DL i) := by
    rw [B.inner_toLp hG hG]
    simp only [DL, B.inner_cont (hD _) (hD _)]
    rw [← integral_finsetSum (μ := B.μ) Finset.univ (f := fun i x => ELV1.D3.pdi η i x * ELV1.D3.pdi η i x)
      (fun i _ => B.integrable_of_continuous ((hD i).mul (hD i)))]
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [gradVec, PiLp.inner_apply, inner_real]
  have hb2 : HasSum (fun k => b k * b k) (inner ℝ GE GE) := by
    rw [hGG]
    refine hsum.congr_fun ?_
    intro k
    simp only [b]
    rw [show sqrt (B.lam k) * c k * (sqrt (B.lam k) * c k) = (sqrt (B.lam k) * sqrt (B.lam k)) * (c k * c k) by ring,
      Real.mul_self_sqrt (B.lam_pos k).le, ← B.sum_ck_sq k, Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    ring
  -- b is square-summable
  have hmem : Memℓp b 2 := by
    refine memℓp_gen ?_
    refine hb2.summable.congr fun k => ?_
    simp [Real.norm_eq_abs, sq]
  set bV : V n := ⟨b, hmem⟩
  have hbV : ∀ k, bV k = b k := fun k => rfl
  -- the gradient coefficients of grad eta
  have hgc : ∀ k, inner ℝ (B.gradL k) GE = b k := by
    intro k
    unfold gradL
    rw [B.inner_toLp (B.evec_continuous k) hG]
    have e : ∀ x, inner ℝ (B.evec k x) (gradVec η x)
        = ∑ i, (B.ck k i / sqrt (B.lam k)) * (B.chi i (emb i k) x * ELV1.D3.pdi η i x) := by
      intro x
      simp only [evec, gradVec, PiLp.inner_apply, inner_real, B.dphi_eq]
      refine Finset.sum_congr rfl fun i _ => ?_
      ring
    simp_rw [e]
    rw [integral_finsetSum (μ := B.μ) Finset.univ
      (f := fun i x => B.ck k i / sqrt (B.lam k) * (B.chi i (emb i k) x * ELV1.D3.pdi η i x))
      (fun i _ => (B.integrable_of_continuous ((B.chi_continuous i _).mul (hD i))).const_mul _)]
    simp_rw [integral_const_mul, ← hchi, hemb]
    simp only [b]
    rw [show ∑ i, B.ck k i / sqrt (B.lam k) * (B.ck k i * c k)
        = (∑ i, B.ck k i * B.ck k i) / sqrt (B.lam k) * c k by
          rw [Finset.sum_div, Finset.sum_mul]; refine Finset.sum_congr rfl fun i _ => ?_; ring,
      B.sum_ck_sq]
    have hs := Real.sqrt_pos.2 (B.lam_pos k)
    congr 1
    rw [div_eq_iff hs.ne']; exact (Real.mul_self_sqrt (B.lam_pos k).le).symm
  -- Grad b = grad eta
  have hGradEq : B.Grad bV = GE := by
    have h1 : inner ℝ GE (B.Grad bV) = inner ℝ GE GE := by
      refine (B.Grad_inner_hasSum bV GE).unique ?_
      refine hb2.congr_fun fun k => ?_
      rw [hbV, real_inner_comm, hgc]
    have h2 : inner ℝ (B.Grad bV) (B.Grad bV) = inner ℝ GE GE := by
      refine (B.Grad_inner_hasSum bV (B.Grad bV)).unique ?_
      refine hb2.congr_fun fun k => ?_
      rw [hbV, real_inner_comm, B.Grad_coeff]
    have h3 : inner ℝ (GE - B.Grad bV) (GE - B.Grad bV) = (0 : ℝ) := by
      rw [inner_sub_left, inner_sub_right, inner_sub_right, real_inner_comm GE (B.Grad bV), h1, h2]
      ring
    exact (sub_eq_zero.1 (inner_self_eq_zero.1 h3)).symm
  -- U b = eta
  have hUEq : B.U bV = ηL := by
    have h1 := B.U_hasSum bV
    have h2 := B.phiB.hasSum_repr ηL
    simp only [HilbertBasis.repr_apply_apply, B.phiB_coe] at h2
    refine h1.unique (h2.congr_fun fun k => ?_)
    congr 1
    rw [hbV]
    simp only [b]
    rw [mul_div_cancel_left₀ _ (Real.sqrt_pos.2 (B.lam_pos k)).ne']
    exact (B.inner_cont (B.phi_continuous k) hηc).symm
  refine ⟨bV, ?_, ?_⟩
  · rw [hUEq]; exact MemLp.coeFn_toLp _
  · rw [hGradEq]; exact MemLp.coeFn_toLp _

/-- A1-T4: SOB1's T10 with `test_mem_H10` discharged -/
theorem aqual_stationary_ELV1' {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : Pt n → ℝ} (hρ : Continuous ρ)
    {a : V n}
    (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) a
      ≤ B.Saq (formBCoef hG ha) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) b)
    (hφ : ContDiff ℝ 1 φ) (hrep : (B.Grad a : Pt n → Vec n) =ᵐ[B.μ] gradVec φ) :
    ELV1.D3.StationaryU (fun s => a0 ^ 2 / (8 * π * G) * DRV1.F (s / a0 ^ 2)) ρ B.Q φ :=
  B.aqual_stationary_ELV1 hG ha hρ B.test_mem_H10 hmin hφ hrep

/-- A1-T4 (strong form) -/
theorem aqual_strong_ELV1' {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : Pt n → ℝ} (hρ : Continuous ρ)
    {a : V n}
    (hmin : ∀ b, B.Saq (formBCoef hG ha) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) a
      ≤ B.Saq (formBCoef hG ha) 0 ((B.memLp_of_continuous hρ 2).toLp ρ) b)
    (hφ : ContDiff ℝ 2 φ) (hrep : (B.Grad a : Pt n → Vec n) =ᵐ[B.μ] gradVec φ) :
    ∀ x ∈ B.Q, ELV1.D3.divV (fun i y => DRV1.muB (Real.sqrt (ELV1.D3.gsq φ y) / a0) * ELV1.D3.pdi φ i y) x
      = 4 * π * G * ρ x :=
  B.aqual_strong_ELV1 hG ha hρ B.test_mem_H10 hmin hφ hrep

end Box

end SOB1
