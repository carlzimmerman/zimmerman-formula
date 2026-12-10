import SOB1.TestMem

/-!
# SOB1.Poisson — A2 stage R1: the linear (Newtonian) model, spectrally

* R1-T1 `poisson_existsUnique`: the weak Dirichlet problem Lap u = f on the box has exactly one solution in H^1_0(Q),
  a_k = -c_k(f)/sqrt(lambda_k).
* R1-T2 `poisson_H2`: u has weak second derivatives D2_ij in L^2(Q) (against C^2 test functions on Q), and
  sum_{i,j} ||D2_ij||^2 = ||f||^2 (Miranda-Talenti on the box).
* R1-T3 `sine_shift`: sine-scale H^s data give an H^(s+2) solution.
-/

open MeasureTheory Real Set

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-! ## Generic integration by parts in one slot -/

theorem ibp_slot {F : Pt n → ℝ} (hF : ContDiff ℝ 1 F) {η : Pt n → ℝ} (hη : ELV1.D3.IsTestU B.Q η)
    (i : Fin (n + 1)) :
    ∫ x, F x * ELV1.D3.pdi η i x ∂B.μ = - ∫ x, η x * ELV1.D3.pdi F i x ∂B.μ := by
  classical
  set J : Fin (n + 1) → Pt n → ℝ := fun j x => if j = i then F x else 0
  have hJ : ∀ j, ContDiffOn ℝ 1 (J j) Set.univ := by
    intro j
    by_cases h : j = i
    · subst h
      have : J j = F := by funext x; simp [J]
      rw [this]; exact hF.contDiffOn
    · have : J j = fun _ => 0 := by funext x; simp [J, h]
      rw [this]; exact contDiffOn_const
  have h := ELV1.D3.ibpU (Set.subset_univ B.Q) isOpen_univ hη hJ
  have e1 : ∀ x, ∑ j, J j x * ELV1.D3.pdi η j x = F x * ELV1.D3.pdi η i x := by
    intro x
    rw [Finset.sum_eq_single i]
    · simp [J]
    · intro j _ hj; simp [J, hj]
    · intro h; exact absurd (Finset.mem_univ i) h
  have e2 : ∀ x, ELV1.D3.divV J x = ELV1.D3.pdi F i x := by
    intro x
    unfold ELV1.D3.divV
    rw [Finset.sum_eq_single i]
    · have : J i = F := by funext y; simp [J]
      rw [this]; rfl
    · intro j _ hj
      have : J j = fun _ => 0 := by funext y; simp [J, hj]
      rw [this]; simp
    · intro h; exact absurd (Finset.mem_univ i) h
  simp_rw [e1, e2] at h
  exact h

theorem pdi_const_mul {F : Pt n → ℝ} {x : Pt n} (hF : DifferentiableAt ℝ F x) (c : ℝ) (i : Fin (n + 1)) :
    ELV1.D3.pdi (fun y => c * F y) i x = c * ELV1.D3.pdi F i x := by
  unfold ELV1.D3.pdi
  have h : HasFDerivAt (fun y => c * F y) (c • fderiv ℝ F x) x := hF.hasFDerivAt.const_mul c
  rw [h.fderiv]; simp

/-! ## Second derivatives of the sine modes -/

theorem sf_differentiable (L : ℝ) (j : ℕ) : Differentiable ℝ (sf L j) := by unfold sf; fun_prop
theorem cf_differentiable (L : ℝ) (j : ℕ) : Differentiable ℝ (cf L j) := by unfold cf; fun_prop

theorem deriv_sf (L : ℝ) (j : ℕ) (t : ℝ) : deriv (sf L j) t = (j : ℝ) * π / L * cf L j t :=
  (sf_hasDeriv L j t).deriv

theorem deriv_cf (L : ℝ) (j : ℕ) (t : ℝ) : deriv (cf L j) t = -((j : ℝ) * π / L) * sf L j t := by
  have h1 : HasDerivAt (fun s : ℝ => (j : ℝ) * π * s / L) ((j : ℝ) * π * 1 / L) t :=
    ((hasDerivAt_id t).const_mul ((j : ℝ) * π)).div_const L
  have h2 := (h1.cos).const_mul (sqrt (2 / L))
  have h3 : HasDerivAt (cf L j) (-((j : ℝ) * π / L) * sf L j t) t := by
    unfold cf sf
    refine h2.congr_deriv ?_
    ring
  exact h3.deriv

theorem fac_differentiable (k : Mode n) (i j : Fin (n + 1)) : Differentiable ℝ (B.fac k i j) := by
  unfold fac; split_ifs
  · exact cf_differentiable _ _
  · exact sf_differentiable _ _

theorem phi_contDiff (k : Mode n) : ContDiff ℝ 2 (B.phi k) := by
  unfold phi sf; fun_prop

theorem dphi_contDiff (k : Mode n) (i : Fin (n + 1)) : ContDiff ℝ 1 (B.dphi k i) := by
  unfold dphi
  refine contDiff_const.mul (contDiff_prod fun j _ => ?_)
  have hfac : ContDiff ℝ 1 (B.fac k i j) := by
    unfold fac; split_ifs
    · unfold cf; fun_prop
    · unfold sf; fun_prop
  exact hfac.comp (contDiff_apply ℝ ℝ j)

theorem pdi_phi (k : Mode n) (i : Fin (n + 1)) : ELV1.D3.pdi (B.phi k) i = B.dphi k i := by
  funext x
  have hd : DifferentiableAt ℝ (B.phi k) x := ((B.phi_contDiff k).differentiable (by norm_num)) x
  exact pdi_line hd (B.phi_partial k x i)

/-- the mixed product: cosine in coordinates i and j, sine elsewhere -/
noncomputable def mix (i j : Fin (n + 1)) (k : Mode n) (x : Pt n) : ℝ :=
  ∏ m, if m = i ∨ m = j then cf (B.L m) (kk k m) (x m) else sf (B.L m) (kk k m) (x m)

/-- the second-derivative family: phi_k when i = j, the mixed product otherwise -/
noncomputable def Ffun (i j : Fin (n + 1)) (k : Mode n) (x : Pt n) : ℝ :=
  if i = j then B.phi k x else B.mix i j k x

/-- the scale of the second derivative -/
noncomputable def sc (k : Mode n) (i j : Fin (n + 1)) : ℝ :=
  if i = j then -(B.ck k i) ^ 2 else B.ck k i * B.ck k j

/-- d_j d_i phi_k = sc * Ffun -/
theorem pdi_pdi_phi (k : Mode n) (i j : Fin (n + 1)) (x : Pt n) :
    ELV1.D3.pdi (ELV1.D3.pdi (B.phi k) i) j x = B.sc k i j * B.Ffun i j k x := by
  classical
  rw [B.pdi_phi]
  have hprod : DifferentiableAt ℝ (fun y : Pt n => ∏ m, B.fac k i m (y m)) x := by
    have := fun m => B.fac_differentiable k i m
    fun_prop
  have e : B.dphi k i = fun y => B.ck k i * ∏ m, B.fac k i m (y m) := rfl
  rw [e, pdi_const_mul hprod, pdi_prod _ (B.fac_differentiable k i)]
  unfold sc Ffun
  by_cases h : i = j
  · subst h
    simp only [↓reduceIte]
    have hf : B.fac k i i = cf (B.L i) (kk k i) := by funext t; simp [fac]
    rw [hf, deriv_cf]
    unfold phi ck
    rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ i)]
    have hp : ∏ m ∈ Finset.univ.erase i, B.fac k i m (x m) = ∏ m ∈ Finset.univ.erase i, sf (B.L m) (kk k m) (x m) := by
      refine Finset.prod_congr rfl fun m hm => ?_
      simp [fac, Finset.ne_of_mem_erase hm]
    rw [hp]; ring
  · simp only [if_neg h]
    have hf : B.fac k i j = sf (B.L j) (kk k j) := by
      funext t; simp [fac, Ne.symm h]
    rw [hf, deriv_sf]
    unfold mix ck
    rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ j)]
    have hp : ∏ m ∈ Finset.univ.erase j, B.fac k i m (x m)
        = ∏ m ∈ Finset.univ.erase j, (if m = i ∨ m = j then cf (B.L m) (kk k m) (x m)
            else sf (B.L m) (kk k m) (x m)) := by
      refine Finset.prod_congr rfl fun m hm => ?_
      have hmj := Finset.ne_of_mem_erase hm
      by_cases hmi : m = i
      · simp [fac, hmi]
      · simp [fac, hmi, hmj]
    rw [hp]
    simp only [true_or, or_true, if_true]
    ring

theorem mix_continuous (i j : Fin (n + 1)) (k : Mode n) : Continuous (B.mix i j k) := by
  unfold mix
  refine continuous_finsetProd _ fun m _ => ?_
  split_ifs
  · exact (cf_differentiable _ _).continuous.comp (continuous_apply m)
  · exact (sf_differentiable _ _).continuous.comp (continuous_apply m)

theorem Ffun_continuous (i j : Fin (n + 1)) (k : Mode n) : Continuous (B.Ffun i j k) := by
  unfold Ffun; split_ifs
  · exact B.phi_continuous k
  · exact B.mix_continuous i j k

theorem mix_inner (i j : Fin (n + 1)) (k l : Mode n) :
    ∫ x, B.mix i j k x * B.mix i j l x ∂B.μ = if k = l then 1 else 0 := by
  classical
  set g : Fin (n + 1) → ℝ → ℝ := fun m t =>
    (if m = i ∨ m = j then cf (B.L m) (kk k m) t else sf (B.L m) (kk k m) t) *
    (if m = i ∨ m = j then cf (B.L m) (kk l m) t else sf (B.L m) (kk l m) t)
  have e : (fun x => B.mix i j k x * B.mix i j l x) = fun x => ∏ m, g m (x m) := by
    funext x; unfold mix; rw [← Finset.prod_mul_distrib]
  rw [e, B.integral_prod g, ← prod_ite_eq]
  refine Finset.prod_congr rfl fun m _ => ?_
  by_cases h : m = i ∨ m = j
  · simp only [g, if_pos h]; exact cf_cf (B.L_pos m) _ _ (kk_ge k m) (kk_ge l m)
  · simp only [g, if_neg h]; exact sf_sf (B.L_pos m) _ _ (kk_ge k m) (kk_ge l m)

theorem Ffun_inner (i j : Fin (n + 1)) (k l : Mode n) :
    ∫ x, B.Ffun i j k x * B.Ffun i j l x ∂B.μ = if k = l then 1 else 0 := by
  by_cases h : i = j
  · simp only [Ffun, if_pos h]; exact B.phi_inner k l
  · simp only [Ffun, if_neg h]; exact B.mix_inner i j k l

noncomputable def FL (i j : Fin (n + 1)) (k : Mode n) : B.L2Q :=
  (B.memLp_of_continuous (B.Ffun_continuous i j k) 2).toLp _

theorem FL_orthonormal (i j : Fin (n + 1)) : Orthonormal ℝ (B.FL i j) := by
  rw [orthonormal_iff_ite]
  intro k l
  unfold FL
  rw [B.inner_cont (B.Ffun_continuous i j k) (B.Ffun_continuous i j l)]
  exact B.Ffun_inner i j k l

theorem sc_sq (k : Mode n) (i j : Fin (n + 1)) : B.sc k i j ^ 2 = B.ck k i ^ 2 * B.ck k j ^ 2 := by
  unfold sc; split_ifs with h
  · subst h; ring
  · ring

theorem sum_sc_sq (k : Mode n) : ∑ i, ∑ j, B.sc k i j ^ 2 = B.lam k ^ 2 := by
  simp_rw [B.sc_sq]
  rw [← B.sum_ck_sq, sq, Finset.sum_mul_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  ring

theorem sc_sq_le (k : Mode n) (i j : Fin (n + 1)) : B.sc k i j ^ 2 ≤ B.lam k ^ 2 := by
  rw [← B.sum_sc_sq]
  have h1 : B.sc k i j ^ 2 ≤ ∑ j', B.sc k i j' ^ 2 :=
    Finset.single_le_sum (f := fun j' => B.sc k i j' ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ j)
  have h2 : ∑ j', B.sc k i j' ^ 2 ≤ ∑ i', ∑ j', B.sc k i' j' ^ 2 :=
    Finset.single_le_sum (f := fun i' => ∑ j', B.sc k i' j' ^ 2)
      (fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _) (Finset.mem_univ i)
  linarith

/-! ## R1-T1: the weak Dirichlet Poisson problem -/

/-- c_k(f) = <phi_k, f> -/
noncomputable def cf2 (f : B.L2Q) (k : Mode n) : ℝ := inner ℝ (B.phiL k) f

theorem cf2_sq_summable (f : B.L2Q) : Summable fun k => B.cf2 f k ^ 2 := by
  have := B.phi_orthonormal.inner_products_summable f
  simpa [cf2, Real.norm_eq_abs, sq_abs] using this

theorem cf2_hasSum (f : B.L2Q) : HasSum (fun k => B.cf2 f k ^ 2) (‖f‖ ^ 2) := by
  have h := B.phiB.hasSum_inner_mul_inner f f
  rw [B.phiB_coe] at h
  rw [← real_inner_self_eq_norm_sq]
  refine h.congr_fun fun k => ?_
  simp only [cf2]; rw [real_inner_comm, sq]

theorem memℓp_of_sq {b : Mode n → ℝ} (h : Summable fun k => b k ^ 2) : Memℓp b 2 := by
  refine memℓp_gen ?_
  refine h.congr fun k => ?_
  simp [Real.norm_eq_abs, sq_abs]

/-- the spectral solution a_k = -c_k(f)/sqrt(lambda_k) -/
noncomputable def poissonSol (f : B.L2Q) : V n :=
  ⟨fun k => -B.cf2 f k / sqrt (B.lam k), memℓp_of_sq (by
    refine Summable.of_nonneg_of_le (fun k => sq_nonneg _) (fun k => ?_)
      ((B.cf2_sq_summable f).mul_left (B.lmin⁻¹))
    have hl := B.lam_pos k
    rw [div_pow, Real.sq_sqrt hl.le, neg_sq, div_eq_inv_mul]
    exact mul_le_mul_of_nonneg_right (inv_anti₀ B.lmin_pos (B.lam_ge_lmin k)) (sq_nonneg _))⟩

theorem poissonSol_apply (f : B.L2Q) (k : Mode n) : B.poissonSol f k = -B.cf2 f k / sqrt (B.lam k) := rfl

theorem U_inner_hasSum (f : B.L2Q) (b : V n) :
    HasSum (fun k => b k / sqrt (B.lam k) * B.cf2 f k) (inner ℝ f (B.U b)) := by
  have h := (B.U_hasSum b).mapL (innerSL ℝ f)
  simp only [innerSL_apply_apply, inner_smul_right] at h
  refine h.congr_fun fun k => ?_
  simp only [cf2]; rw [real_inner_comm]

theorem poisson_weak (f : B.L2Q) (b : V n) :
    inner ℝ (B.Grad (B.poissonSol f)) (B.Grad b) = - inner ℝ f (B.U b) := by
  rw [show inner ℝ (B.Grad (B.poissonSol f)) (B.Grad b) = inner ℝ (B.poissonSol f) b from
    B.GradI.inner_map_map _ _]
  have h1 := lp.hasSum_inner (𝕜 := ℝ) (B.poissonSol f) b
  have h2 := (B.U_inner_hasSum f b).neg
  refine h1.unique (h2.congr_fun fun k => ?_)
  simp only [poissonSol_apply, inner_real]
  ring

/-- R1-T1 -/
theorem poisson_existsUnique (f : B.L2Q) :
    ∃! a : V n, ∀ b, inner ℝ (B.Grad a) (B.Grad b) = - inner ℝ f (B.U b) := by
  refine ⟨B.poissonSol f, B.poisson_weak f, fun a ha => ?_⟩
  have h : ∀ b, inner ℝ (B.Grad (a - B.poissonSol f)) (B.Grad b) = 0 := by
    intro b; rw [map_sub, inner_sub_left, ha, B.poisson_weak]; ring
  have h2 := h (a - B.poissonSol f)
  rw [real_inner_self_eq_norm_sq, B.Grad_norm] at h2
  exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff (by norm_num) |>.1 h2))

/-! ## R1-T2: Miranda-Talenti on the box -/

/-- c_k(u) for the solution -/
theorem U_coeff (b : V n) (k : Mode n) : inner ℝ (B.phiL k) (B.U b) = b k / sqrt (B.lam k) := by
  have h := (B.U_hasSum b).mapL (innerSL ℝ (B.phiL k))
  simp only [innerSL_apply_apply, inner_smul_right] at h
  have hs : HasSum (fun j => b j / sqrt (B.lam j) * inner ℝ (B.phiL k) (B.phiL j))
      (b k / sqrt (B.lam k) * inner ℝ (B.phiL k) (B.phiL k)) :=
    hasSum_single k fun j hj => by
      rw [orthonormal_iff_ite.1 B.phi_orthonormal k j, if_neg (Ne.symm hj), mul_zero]
  rw [h.unique hs, orthonormal_iff_ite.1 B.phi_orthonormal k k, if_pos rfl, mul_one]

/-- the coefficients of D2_ij: c_k(u) * sc -/
noncomputable def gam (f : B.L2Q) (i j : Fin (n + 1)) : V n :=
  ⟨fun k => -B.cf2 f k / B.lam k * B.sc k i j, memℓp_of_sq (by
    refine Summable.of_nonneg_of_le (fun k => sq_nonneg _) (fun k => ?_) (B.cf2_sq_summable f)
    have hl := B.lam_pos k
    rw [mul_pow, div_pow, neg_sq]
    calc B.cf2 f k ^ 2 / B.lam k ^ 2 * B.sc k i j ^ 2 ≤ B.cf2 f k ^ 2 / B.lam k ^ 2 * B.lam k ^ 2 :=
          mul_le_mul_of_nonneg_left (B.sc_sq_le k i j) (by positivity)
      _ = B.cf2 f k ^ 2 := by field_simp)⟩

/-- D2_ij = sum_k c_k(u) d_i d_j phi_k in L^2(Q) -/
noncomputable def D2 (f : B.L2Q) (i j : Fin (n + 1)) : B.L2Q :=
  (B.FL_orthonormal i j).orthogonalFamily.linearIsometry (B.gam f i j)

theorem D2_norm_sq (f : B.L2Q) (i j : Fin (n + 1)) :
    HasSum (fun k => (B.cf2 f k / B.lam k * B.sc k i j) ^ 2) (‖B.D2 f i j‖ ^ 2) := by
  unfold D2
  rw [LinearIsometry.norm_map, ← real_inner_self_eq_norm_sq]
  refine (lp.hasSum_inner (𝕜 := ℝ) (B.gam f i j) (B.gam f i j)).congr_fun fun k => ?_
  simp only [gam, inner_real]
  show _ = (-B.cf2 f k / B.lam k * B.sc k i j) * (-B.cf2 f k / B.lam k * B.sc k i j)
  ring

/-- the H^2 identity: sum_{i,j} ||D2_ij||^2 = ||f||^2 -/
theorem miranda_talenti (f : B.L2Q) : ∑ i, ∑ j, ‖B.D2 f i j‖ ^ 2 = ‖f‖ ^ 2 := by
  have h := hasSum_sum (s := Finset.univ) fun i _ => hasSum_sum (s := Finset.univ) fun j _ => B.D2_norm_sq f i j
  refine h.unique ((B.cf2_hasSum f).congr_fun fun k => ?_)
  have hl := B.lam_pos k
  simp only [mul_pow, div_pow]
  rw [show (∑ i, ∑ j, B.cf2 f k ^ 2 / B.lam k ^ 2 * B.sc k i j ^ 2)
      = B.cf2 f k ^ 2 / B.lam k ^ 2 * ∑ i, ∑ j, B.sc k i j ^ 2 by simp [Finset.mul_sum], B.sum_sc_sq]
  field_simp

/-- C^2 test functions on Q -/
def IsTest2 (ψ : Pt n → ℝ) : Prop := ContDiff ℝ 2 ψ ∧ HasCompactSupport ψ ∧ tsupport ψ ⊆ B.Q

theorem test2_pdi {ψ : Pt n → ℝ} (hψ : B.IsTest2 ψ) (j : Fin (n + 1)) :
    ELV1.D3.IsTestU B.Q (ELV1.D3.pdi ψ j) := by
  have hc : ContDiff ℝ 1 (ELV1.D3.pdi ψ j) := by
    unfold ELV1.D3.pdi
    exact (hψ.1.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have hs : tsupport (ELV1.D3.pdi ψ j) ⊆ tsupport ψ := by
    have e : ELV1.D3.pdi ψ j = (fun L : Pt n →L[ℝ] ℝ => L (Pi.single j 1)) ∘ fderiv ℝ ψ := rfl
    rw [e]
    exact (tsupport_comp_subset (by simp) _).trans (tsupport_fderiv_subset ℝ)
  refine ⟨hc, ?_, hs.trans hψ.2.2⟩
  exact hψ.2.1.mono' ((subset_tsupport _).trans hs)

theorem test2_test {ψ : Pt n → ℝ} (hψ : B.IsTest2 ψ) : ELV1.D3.IsTestU B.Q ψ :=
  ⟨hψ.1.of_le (by norm_num), hψ.2.1, hψ.2.2⟩

/-- int phi_k d_i d_j psi = int (d_j d_i phi_k) psi -/
theorem phi_ibp2 {ψ : Pt n → ℝ} (hψ : B.IsTest2 ψ) (k : Mode n) (i j : Fin (n + 1)) :
    ∫ x, B.phi k x * ELV1.D3.pdi (ELV1.D3.pdi ψ j) i x ∂B.μ
      = ∫ x, B.sc k i j * B.Ffun i j k x * ψ x ∂B.μ := by
  rw [B.ibp_slot ((B.phi_contDiff k).of_le (by norm_num)) (B.test2_pdi hψ j) i, B.pdi_phi]
  have h2 := B.ibp_slot (B.dphi_contDiff k i) (B.test2_test hψ) j
  have e1 : ∀ x, ELV1.D3.pdi ψ j x * B.dphi k i x = B.dphi k i x * ELV1.D3.pdi ψ j x := fun x => mul_comm _ _
  simp_rw [e1, h2, neg_neg]
  refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  rw [← B.pdi_phi]
  beta_reduce
  rw [B.pdi_pdi_phi]; ring

/-- R1-T2: the weak second derivatives of the solution -/
theorem poisson_D2 (f : B.L2Q) {i j : Fin (n + 1)} {ψ : Pt n → ℝ} (hψ : B.IsTest2 ψ) (hc2 : Continuous
    (ELV1.D3.pdi (ELV1.D3.pdi ψ j) i)) (hcψ : Continuous ψ) :
    inner ℝ (B.U (B.poissonSol f)) ((B.memLp_of_continuous hc2 2).toLp _)
      = inner ℝ (B.D2 f i j) ((B.memLp_of_continuous hcψ 2).toLp _) := by
  set T := (B.memLp_of_continuous hc2 2).toLp (ELV1.D3.pdi (ELV1.D3.pdi ψ j) i)
  set P := (B.memLp_of_continuous hcψ 2).toLp ψ
  -- left: sum_k c_k(u) <phi_k, T>
  have hL := (B.U_hasSum (B.poissonSol f)).mapL (innerSL ℝ T)
  simp only [innerSL_apply_apply, inner_smul_right] at hL
  -- right: sum_k gam_k <FL_k, P>
  have hR0 : HasSum (fun k => (B.gam f i j) k • B.FL i j k) (B.D2 f i j) :=
    (B.FL_orthonormal i j).orthogonalFamily.hasSum_linearIsometry (B.gam f i j)
  have hR := hR0.mapL (innerSL ℝ P)
  simp only [innerSL_apply_apply] at hR
  rw [real_inner_comm, real_inner_comm P]
  refine hL.unique (hR.congr_fun fun k => ?_)
  simp only [inner_smul_right]
  have eT : inner ℝ T (B.phiL k) = ∫ x, B.sc k i j * B.Ffun i j k x * ψ x ∂B.μ := by
    rw [real_inner_comm]; unfold phiL
    rw [B.inner_cont (B.phi_continuous k) hc2, B.phi_ibp2 hψ k i j]
  have eP : inner ℝ P (B.FL i j k) = ∫ x, B.Ffun i j k x * ψ x ∂B.μ := by
    rw [real_inner_comm]; unfold FL
    rw [B.inner_cont (B.Ffun_continuous i j k) hcψ]
  rw [eT, eP]
  simp_rw [mul_assoc]
  rw [integral_const_mul]
  simp only [gam, poissonSol_apply]
  show _ = (-B.cf2 f k / B.lam k * B.sc k i j) * _
  have hs := Real.sqrt_pos.2 (B.lam_pos k)
  have : -B.cf2 f k / sqrt (B.lam k) / sqrt (B.lam k) = -B.cf2 f k / B.lam k := by
    rw [div_div, Real.mul_self_sqrt (B.lam_pos k).le]
  rw [this]; ring

/-- R1-T2 (bundled): u in H^2(Q) with the Miranda-Talenti identity ||D^2 u||^2 = ||Lap u||^2 -/
theorem poisson_H2 (f : B.L2Q) :
    ∃ D : Fin (n + 1) → Fin (n + 1) → B.L2Q,
      (∀ i j {ψ : Pt n → ℝ} (hψ : B.IsTest2 ψ) (hc2 : Continuous (ELV1.D3.pdi (ELV1.D3.pdi ψ j) i))
        (hcψ : Continuous ψ),
        inner ℝ (B.U (B.poissonSol f)) ((B.memLp_of_continuous hc2 2).toLp _)
          = inner ℝ (D i j) ((B.memLp_of_continuous hcψ 2).toLp _)) ∧
      ∑ i, ∑ j, ‖D i j‖ ^ 2 = ‖f‖ ^ 2 :=
  ⟨B.D2 f, fun _ _ _ hψ hc2 hcψ => B.poisson_D2 f hψ hc2 hcψ, B.miranda_talenti f⟩

/-! ## R1-T3: sine-scale shift -/

theorem U_poisson_coeff (f : B.L2Q) (k : Mode n) :
    inner ℝ (B.phiL k) (B.U (B.poissonSol f)) = -B.cf2 f k / B.lam k := by
  rw [B.U_coeff, poissonSol_apply, div_div, Real.mul_self_sqrt (B.lam_pos k).le]

/-- R1-T3: sine-scale H^s data give an H^(s+2) solution -/
theorem sine_shift (f : B.L2Q) (s : ℝ) (h : Summable fun k => B.lam k ^ s * B.cf2 f k ^ 2) :
    Summable fun k => B.lam k ^ (s + 2) * (inner ℝ (B.phiL k) (B.U (B.poissonSol f))) ^ 2 := by
  refine h.congr fun k => ?_
  have hl := B.lam_pos k
  rw [B.U_poisson_coeff, Real.rpow_add hl, Real.rpow_two, div_pow, neg_sq]
  field_simp

end Box

end SOB1
