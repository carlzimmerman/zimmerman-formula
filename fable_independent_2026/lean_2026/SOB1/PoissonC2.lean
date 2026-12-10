import SOB1.Poisson

/-!
# SOB1.PoissonC2 — A2 stage R1-T4: a C^2 solution when sum_k |c_k(f)| is finite

For coefficients w with sum_k |w_k| lambda_k < infinity, the sine series S(x) = sum_k w_k phi_k(x) converges with its
first and second derivatives uniformly on R^d (bounds |phi_k| <= C, |grad phi_k| <= d sqrt(lambda_k) C,
|D^2 phi_k| <= d^2 lambda_k C), so S is C^2 and is differentiated termwise. Applied to w = -c_k(f)/lambda_k:
`poisson_C2`.
-/

open MeasureTheory Real Set Filter


namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-! ## Uniform bounds -/

/-- C = prod_i sqrt(2/L_i) -/
noncomputable def Cphi : ℝ := ∏ i, sqrt (2 / B.L i)

theorem Cphi_nonneg : 0 ≤ B.Cphi := Finset.prod_nonneg fun _ _ => Real.sqrt_nonneg _

theorem sf_abs_le (L : ℝ) (j : ℕ) (t : ℝ) : |sf L j t| ≤ sqrt (2 / L) := by
  unfold sf; rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
  exact mul_le_of_le_one_right (Real.sqrt_nonneg _) (abs_sin_le_one _)

theorem cf_abs_le (L : ℝ) (j : ℕ) (t : ℝ) : |cf L j t| ≤ sqrt (2 / L) := by
  unfold cf; rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
  exact mul_le_of_le_one_right (Real.sqrt_nonneg _) (abs_cos_le_one _)

theorem prod_abs_le (g : Fin (n + 1) → ℝ) (hg : ∀ m, |g m| ≤ sqrt (2 / B.L m)) : |∏ m, g m| ≤ B.Cphi := by
  rw [Finset.abs_prod]
  exact Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun m _ => hg m

theorem phi_abs_le (k : Mode n) (x : Pt n) : |B.phi k x| ≤ B.Cphi :=
  B.prod_abs_le _ fun m => sf_abs_le _ _ _

theorem Ffun_abs_le (i j : Fin (n + 1)) (k : Mode n) (x : Pt n) : |B.Ffun i j k x| ≤ B.Cphi := by
  unfold Ffun; split_ifs
  · exact B.phi_abs_le k x
  · refine B.prod_abs_le _ fun m => ?_
    split_ifs
    · exact cf_abs_le _ _ _
    · exact sf_abs_le _ _ _

theorem ck_nonneg (k : Mode n) (i : Fin (n + 1)) : 0 ≤ B.ck k i := by
  unfold ck; have := B.L_pos i; have := Real.pi_pos; positivity

theorem ck_le_sqrt (k : Mode n) (i : Fin (n + 1)) : B.ck k i ≤ sqrt (B.lam k) := by
  apply Real.le_sqrt_of_sq_le
  rw [← B.sum_ck_sq, sq]
  exact Finset.single_le_sum (f := fun j => B.ck k j * B.ck k j) (fun j _ => mul_self_nonneg _) (Finset.mem_univ i)

theorem dphi_abs_le (k : Mode n) (i : Fin (n + 1)) (x : Pt n) : |B.dphi k i x| ≤ sqrt (B.lam k) * B.Cphi := by
  unfold dphi
  rw [abs_mul, abs_of_nonneg (B.ck_nonneg k i)]
  refine mul_le_mul (B.ck_le_sqrt k i) (B.prod_abs_le _ fun m => ?_) (abs_nonneg _) (Real.sqrt_nonneg _)
  unfold fac; split_ifs
  · exact cf_abs_le _ _ _
  · exact sf_abs_le _ _ _

theorem sc_abs_le (k : Mode n) (i j : Fin (n + 1)) : |B.sc k i j| ≤ B.lam k := by
  have h := B.sc_sq_le k i j
  rw [← Real.sqrt_sq (B.lam_pos k).le, ← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt h

/-! ## Operator norms on R^d (sup norm) -/

theorem opNorm_le_sum {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (T : Pt n →L[ℝ] E) :
    ‖T‖ ≤ ∑ i, ‖T (Pi.single i 1)‖ := by
  refine T.opNorm_le_bound (Finset.sum_nonneg fun _ _ => norm_nonneg _) fun v => ?_
  have hv : v = ∑ i, v i • (Pi.single i (1 : ℝ) : Pt n) := by
    funext m; simp [Finset.sum_apply, Pi.single_apply]
  calc ‖T v‖ = ‖∑ i, v i • T (Pi.single i 1)‖ := by
        conv_lhs => rw [hv]
        rw [map_sum]; simp only [map_smul]
    _ ≤ ∑ i, ‖v i • T (Pi.single i 1)‖ := norm_sum_le _ _
    _ ≤ ∑ i, ‖v‖ * ‖T (Pi.single i 1)‖ := by
        refine Finset.sum_le_sum fun i _ => ?_
        rw [norm_smul]
        exact mul_le_mul_of_nonneg_right (norm_le_pi_norm v i) (norm_nonneg _)
    _ = (∑ i, ‖T (Pi.single i 1)‖) * ‖v‖ := by rw [Finset.sum_mul]; simp [mul_comm]

theorem phi_hasFDerivAt (k : Mode n) (y : Pt n) : HasFDerivAt (B.phi k) (fderiv ℝ (B.phi k) y) y :=
  (((B.phi_contDiff k).differentiable (by norm_num)) y).hasFDerivAt

theorem fderiv_phi_le (k : Mode n) (y : Pt n) :
    ‖fderiv ℝ (B.phi k) y‖ ≤ (n + 1) * (sqrt (B.lam k) * B.Cphi) := by
  refine (opNorm_le_sum _).trans ?_
  have : ∀ i, ‖fderiv ℝ (B.phi k) y (Pi.single i 1)‖ ≤ sqrt (B.lam k) * B.Cphi := by
    intro i
    have e : fderiv ℝ (B.phi k) y (Pi.single i 1) = B.dphi k i y := by
      rw [← B.pdi_phi]; rfl
    rw [e, Real.norm_eq_abs]; exact B.dphi_abs_le k i y
  refine (Finset.sum_le_sum fun i _ => this i).trans ?_
  simp

theorem pdi_dphi_le (k : Mode n) (i j : Fin (n + 1)) (y : Pt n) :
    |ELV1.D3.pdi (B.dphi k i) j y| ≤ B.lam k * B.Cphi := by
  rw [← B.pdi_phi, B.pdi_pdi_phi, abs_mul]
  exact mul_le_mul (B.sc_abs_le k i j) (B.Ffun_abs_le i j k y) (abs_nonneg _) (B.lam_pos k).le

theorem fderiv_dphi_le (k : Mode n) (i : Fin (n + 1)) (y : Pt n) :
    ‖fderiv ℝ (B.dphi k i) y‖ ≤ (n + 1) * (B.lam k * B.Cphi) := by
  refine (opNorm_le_sum _).trans ?_
  have : ∀ j, ‖fderiv ℝ (B.dphi k i) y (Pi.single j 1)‖ ≤ B.lam k * B.Cphi := fun j => by
    rw [Real.norm_eq_abs]; exact B.pdi_dphi_le k i j y
  refine (Finset.sum_le_sum fun j _ => this j).trans ?_
  simp

/-! ## The series -/

theorem sqrt_lam_le (k : Mode n) : sqrt (B.lam k) ≤ B.lam k / sqrt B.lmin := by
  have hm := Real.sqrt_pos.2 B.lmin_pos
  rw [le_div_iff₀ hm]
  calc sqrt (B.lam k) * sqrt B.lmin ≤ sqrt (B.lam k) * sqrt (B.lam k) :=
        mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (B.lam_ge_lmin k)) (Real.sqrt_nonneg _)
    _ = B.lam k := Real.mul_self_sqrt (B.lam_pos k).le

theorem one_le_lam (k : Mode n) : 1 ≤ B.lam k / B.lmin := by
  rw [le_div_iff₀ B.lmin_pos, one_mul]; exact B.lam_ge_lmin k

variable {w : Mode n → ℝ}

theorem sum_abs (hw : Summable fun k => |w k| * B.lam k) : Summable fun k => |w k| := by
  refine Summable.of_nonneg_of_le (fun _ => abs_nonneg _) (fun k => ?_) (hw.mul_right B.lmin⁻¹)
  have := B.one_le_lam k
  calc |w k| = |w k| * 1 := (mul_one _).symm
    _ ≤ |w k| * (B.lam k / B.lmin) := mul_le_mul_of_nonneg_left this (abs_nonneg _)
    _ = |w k| * B.lam k * B.lmin⁻¹ := by ring

theorem sum_abs_sqrt (hw : Summable fun k => |w k| * B.lam k) :
    Summable fun k => |w k| * sqrt (B.lam k) := by
  refine Summable.of_nonneg_of_le (fun _ => mul_nonneg (abs_nonneg _) (Real.sqrt_nonneg _)) (fun k => ?_)
    (hw.mul_right (sqrt B.lmin)⁻¹)
  calc |w k| * sqrt (B.lam k) ≤ |w k| * (B.lam k / sqrt B.lmin) :=
        mul_le_mul_of_nonneg_left (B.sqrt_lam_le k) (abs_nonneg _)
    _ = |w k| * B.lam k * (sqrt B.lmin)⁻¹ := by ring

/-- S = sum_k w_k phi_k -/
noncomputable def Ser (w : Mode n → ℝ) (x : Pt n) : ℝ := ∑' k, w k * B.phi k x
noncomputable def Ser1 (w : Mode n → ℝ) (x : Pt n) : Pt n →L[ℝ] ℝ := ∑' k, w k • fderiv ℝ (B.phi k) x

theorem summ0 (hw : Summable fun k => |w k| * B.lam k) (x : Pt n) : Summable fun k => w k * B.phi k x :=
  Summable.of_norm_bounded ((B.sum_abs hw).mul_right B.Cphi) fun k => by
    rw [Real.norm_eq_abs, abs_mul]; exact mul_le_mul_of_nonneg_left (B.phi_abs_le k x) (abs_nonneg _)

theorem bound1 (k : Mode n) (x : Pt n) :
    ‖w k • fderiv ℝ (B.phi k) x‖ ≤ |w k| * sqrt (B.lam k) * ((n + 1) * B.Cphi) := by
  rw [norm_smul, Real.norm_eq_abs]
  calc |w k| * ‖fderiv ℝ (B.phi k) x‖ ≤ |w k| * ((n + 1) * (sqrt (B.lam k) * B.Cphi)) :=
        mul_le_mul_of_nonneg_left (B.fderiv_phi_le k x) (abs_nonneg _)
    _ = _ := by ring

theorem Ser_hasFDerivAt (hw : Summable fun k => |w k| * B.lam k) (x : Pt n) :
    HasFDerivAt (B.Ser w) (B.Ser1 w x) x := by
  refine hasFDerivAt_tsum (f := fun k y => w k * B.phi k y) (f' := fun k y => w k • fderiv ℝ (B.phi k) y)
    ((B.sum_abs_sqrt hw).mul_right ((n + 1) * B.Cphi)) (fun k y => ?_) (fun k y => B.bound1 (w := w) k y)
    (B.summ0 hw x) x
  exact (B.phi_hasFDerivAt k y).const_mul (w k)

/-- the i-th partial as its own series -/
noncomputable def SerG (w : Mode n → ℝ) (i : Fin (n + 1)) (x : Pt n) : ℝ := ∑' k, w k * B.dphi k i x
noncomputable def SerG1 (w : Mode n → ℝ) (i : Fin (n + 1)) (x : Pt n) : Pt n →L[ℝ] ℝ :=
  ∑' k, w k • fderiv ℝ (B.dphi k i) x

theorem boundG (k : Mode n) (i : Fin (n + 1)) (x : Pt n) :
    ‖w k • fderiv ℝ (B.dphi k i) x‖ ≤ |w k| * B.lam k * ((n + 1) * B.Cphi) := by
  rw [norm_smul, Real.norm_eq_abs]
  calc |w k| * ‖fderiv ℝ (B.dphi k i) x‖ ≤ |w k| * ((n + 1) * (B.lam k * B.Cphi)) :=
        mul_le_mul_of_nonneg_left (B.fderiv_dphi_le k i x) (abs_nonneg _)
    _ = _ := by ring

theorem summG (hw : Summable fun k => |w k| * B.lam k) (i : Fin (n + 1)) (x : Pt n) :
    Summable fun k => w k * B.dphi k i x :=
  Summable.of_norm_bounded ((B.sum_abs_sqrt hw).mul_right B.Cphi) fun k => by
    rw [Real.norm_eq_abs, abs_mul]
    calc |w k| * |B.dphi k i x| ≤ |w k| * (sqrt (B.lam k) * B.Cphi) :=
          mul_le_mul_of_nonneg_left (B.dphi_abs_le k i x) (abs_nonneg _)
      _ = |w k| * sqrt (B.lam k) * B.Cphi := by ring

theorem SerG_hasFDerivAt (hw : Summable fun k => |w k| * B.lam k) (i : Fin (n + 1)) (x : Pt n) :
    HasFDerivAt (B.SerG w i) (B.SerG1 w i x) x := by
  refine hasFDerivAt_tsum (f := fun k y => w k * B.dphi k i y)
    (f' := fun k y => w k • fderiv ℝ (B.dphi k i) y)
    (hw.mul_right ((n + 1) * B.Cphi)) (fun k y => ?_) (fun k y => B.boundG (w := w) k i y) (B.summG hw i x) x
  exact (((B.dphi_contDiff k i).differentiable (by norm_num)) y).hasFDerivAt.const_mul (w k)

theorem SerG1_continuous (hw : Summable fun k => |w k| * B.lam k) (i : Fin (n + 1)) :
    Continuous (B.SerG1 w i) :=
  continuous_tsum (fun k => ((B.dphi_contDiff k i).continuous_fderiv (by norm_num)).const_smul (w k))
    (hw.mul_right ((n + 1) * B.Cphi)) fun k y => B.boundG (w := w) k i y

theorem SerG_contDiff (hw : Summable fun k => |w k| * B.lam k) (i : Fin (n + 1)) :
    ContDiff ℝ 1 (B.SerG w i) :=
  contDiff_one_iff_hasFDerivAt.2 ⟨_, B.SerG1_continuous hw i, B.SerG_hasFDerivAt hw i⟩

/-- the first derivative assembled from the partial series -/
theorem Ser1_eq (hw : Summable fun k => |w k| * B.lam k) (x : Pt n) :
    B.Ser1 w x = ∑ i, B.SerG w i x • (ContinuousLinearMap.proj i : Pt n →L[ℝ] ℝ) := by
  ext v
  have hs : HasSum (fun k => w k • fderiv ℝ (B.phi k) x) (B.Ser1 w x) :=
    (Summable.of_norm_bounded ((B.sum_abs_sqrt hw).mul_right ((n + 1) * B.Cphi))
      fun k => B.bound1 (w := w) k x).hasSum
  have h1 := hs.mapL (ContinuousLinearMap.apply ℝ ℝ v)
  simp only [ContinuousLinearMap.apply_apply, ContinuousLinearMap.smul_apply, smul_eq_mul] at h1
  refine h1.unique ?_
  rw [ContinuousLinearMap.sum_apply]
  simp only [ContinuousLinearMap.smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul]
  have h2 := hasSum_sum (s := Finset.univ) fun i _ => ((B.summG hw i x).hasSum.mul_right (v i))
  refine h2.congr_fun fun k => ?_
  have hv : v = ∑ i, v i • (Pi.single i (1 : ℝ) : Pt n) := by
    funext m; simp [Finset.sum_apply, Pi.single_apply]
  conv_lhs => rw [hv]
  rw [map_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e : fderiv ℝ (B.phi k) x (Pi.single i 1) = B.dphi k i x := congrFun (B.pdi_phi k i) x
  rw [map_smul, smul_eq_mul, e]; ring

theorem Ser_contDiff (hw : Summable fun k => |w k| * B.lam k) : ContDiff ℝ 2 (B.Ser w) := by
  have h1 : ContDiff ℝ 1 fun x => ∑ i, B.SerG w i x • (ContinuousLinearMap.proj i : Pt n →L[ℝ] ℝ) :=
    ContDiff.sum fun i _ => (B.SerG_contDiff hw i).smul contDiff_const
  refine (contDiff_succ_iff_hasFDerivAt (n := 1)).2 ⟨_, h1, fun x => ?_⟩
  rw [← B.Ser1_eq hw x]; exact B.Ser_hasFDerivAt hw x

theorem pdi_Ser (hw : Summable fun k => |w k| * B.lam k) (j : Fin (n + 1)) :
    ELV1.D3.pdi (B.Ser w) j = B.SerG w j := by
  funext y
  unfold ELV1.D3.pdi
  rw [(B.Ser_hasFDerivAt hw y).fderiv, B.Ser1_eq hw y, ContinuousLinearMap.sum_apply]
  simp [Pi.single_apply]

/-- termwise second partials -/
theorem Ser_pdi2 (hw : Summable fun k => |w k| * B.lam k) (x : Pt n) (i j : Fin (n + 1)) :
    HasSum (fun k => w k * (B.sc k j i * B.Ffun j i k x))
      (ELV1.D3.pdi (ELV1.D3.pdi (B.Ser w) j) i x) := by
  rw [B.pdi_Ser hw j]
  have hs : HasSum (fun k => w k • fderiv ℝ (B.dphi k j) x) (B.SerG1 w j x) :=
    (Summable.of_norm_bounded (hw.mul_right ((n + 1) * B.Cphi)) fun k => B.boundG (w := w) k j x).hasSum
  have h2 := hs.mapL (ContinuousLinearMap.apply ℝ ℝ (Pi.single i (1 : ℝ) : Pt n))
  have e : ELV1.D3.pdi (B.SerG w j) i x = B.SerG1 w j x (Pi.single i 1) := by
    unfold ELV1.D3.pdi; rw [(B.SerG_hasFDerivAt hw j x).fderiv]
  rw [e]
  refine h2.congr_fun fun k => ?_
  simp only [ContinuousLinearMap.apply_apply, ContinuousLinearMap.smul_apply, smul_eq_mul]
  rw [← B.pdi_pdi_phi, B.pdi_phi]; rfl

theorem sum_sc_diag (k : Mode n) : ∑ i, B.sc k i i = -B.lam k := by
  rw [← B.sum_ck_sq, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [sc, sq]

/-- the Laplacian of the series, termwise -/
theorem Ser_lap (hw : Summable fun k => |w k| * B.lam k) (x : Pt n) :
    HasSum (fun k => -(w k * B.lam k) * B.phi k x)
      (∑ i, ELV1.D3.pdi (ELV1.D3.pdi (B.Ser w) i) i x) := by
  have h := hasSum_sum (s := Finset.univ) fun i _ => B.Ser_pdi2 hw x i i
  refine h.congr_fun fun k => ?_
  simp only [Ffun, ↓reduceIte]
  rw [show (∑ i, w k * (B.sc k i i * B.phi k x)) = w k * B.phi k x * ∑ i, B.sc k i i by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring, B.sum_sc_diag]
  ring

theorem Ser_face (x : Pt n) (i : Fin (n + 1)) (hx : x i = 0 ∨ x i = B.L i) : B.Ser w x = 0 := by
  unfold Ser
  simp [B.phi_face_zero _ x i hx]

/-- the coefficients of a uniformly convergent sine series -/
theorem Ser_coeff (hw1 : Summable fun k => |w k|) (hc : Continuous fun x => ∑' k, w k * B.phi k x) (k : Mode n) :
    inner ℝ (B.phiL k) ((B.memLp_of_continuous hc 2).toLp _) = w k := by
  unfold phiL
  rw [B.inner_cont (B.phi_continuous k) hc]
  have hint : ∀ j, Integrable (fun x => B.phi k x * (w j * B.phi j x)) B.μ := fun j =>
    B.integrable_of_continuous ((B.phi_continuous k).mul (continuous_const.mul (B.phi_continuous j)))
  have hnorm : Summable fun j => ∫ x, ‖B.phi k x * (w j * B.phi j x)‖ ∂B.μ := by
    refine Summable.of_nonneg_of_le (fun j => integral_nonneg fun _ => norm_nonneg _) (fun j => ?_)
      (hw1.mul_right (B.Cphi * B.Cphi * B.μ.real univ))
    calc ∫ x, ‖B.phi k x * (w j * B.phi j x)‖ ∂B.μ ≤ ∫ _x, |w j| * (B.Cphi * B.Cphi) ∂B.μ := by
          refine integral_mono (hint j).norm (integrable_const _) fun x => ?_
          simp only [Real.norm_eq_abs, abs_mul]
          have h1 := B.phi_abs_le k x
          have h2 := B.phi_abs_le j x
          have := B.Cphi_nonneg
          calc |B.phi k x| * (|w j| * |B.phi j x|) ≤ B.Cphi * (|w j| * B.Cphi) := by gcongr
            _ = |w j| * (B.Cphi * B.Cphi) := by ring
      _ = |w j| * (B.Cphi * B.Cphi * B.μ.real univ) := by
          rw [integral_const, smul_eq_mul]; ring
  have h := integral_tsum_of_summable_integral_norm hint hnorm
  have e : ∀ x, ∑' j, B.phi k x * (w j * B.phi j x) = B.phi k x * ∑' j, w j * B.phi j x := fun x =>
    tsum_mul_left
  simp_rw [e] at h
  rw [← h]
  have e2 : ∀ j, ∫ x, B.phi k x * (w j * B.phi j x) ∂B.μ = if j = k then w k else 0 := by
    intro j
    have : (fun x => B.phi k x * (w j * B.phi j x)) = fun x => w j * (B.phi k x * B.phi j x) := by
      funext x; ring
    rw [this, integral_const_mul, B.phi_inner k j]
    split_ifs with h1 h2 h2
    · subst h2; ring
    · exact absurd h1.symm h2
    · exact absurd h2.symm h1
    · ring
  simp_rw [e2]
  exact tsum_ite_eq k (fun _ => w k)

/-- equality in L^2 from equal sine coefficients -/
theorem eq_of_coeff {f g : B.L2Q} (h : ∀ k, inner ℝ (B.phiL k) f = inner ℝ (B.phiL k) g) : f = g := by
  have := B.phi_complete (f - g) fun k => by rw [inner_sub_right, h, sub_self]
  exact sub_eq_zero.1 this

/-- R1-T4: if sum_k |c_k(f)| < infinity, the Poisson solution has a C^2 representative, zero on the faces, whose
Laplacian is the continuous representative of f at every point -/
theorem poisson_C2 (f : B.L2Q) (hf : Summable fun k => |B.cf2 f k|) :
    ∃ ut ft : Pt n → ℝ, ContDiff ℝ 2 ut ∧ Continuous ft ∧
      (B.U (B.poissonSol f) : Pt n → ℝ) =ᵐ[B.μ] ut ∧ (f : Pt n → ℝ) =ᵐ[B.μ] ft ∧
      (∀ x i, x i = 0 ∨ x i = B.L i → ut x = 0) ∧
      ∀ x, ∑ i, ELV1.D3.pdi (ELV1.D3.pdi ut i) i x = ft x := by
  set w : Mode n → ℝ := fun k => -B.cf2 f k / B.lam k
  have hw : Summable fun k => |w k| * B.lam k := by
    refine hf.congr fun k => ?_
    have hl := B.lam_pos k
    simp only [w, abs_div, abs_neg, abs_of_pos hl]
    field_simp
  have hw1 := B.sum_abs hw
  have hcu : Continuous (B.Ser w) := (B.Ser_contDiff hw).continuous
  have hcf : Continuous fun x => ∑' k, B.cf2 f k * B.phi k x := by
    refine continuous_tsum (fun k => continuous_const.mul (B.phi_continuous k)) (hf.mul_right B.Cphi) fun k x => ?_
    rw [Real.norm_eq_abs, abs_mul]; exact mul_le_mul_of_nonneg_left (B.phi_abs_le k x) (abs_nonneg _)
  refine ⟨B.Ser w, fun x => ∑' k, B.cf2 f k * B.phi k x, B.Ser_contDiff hw, hcf, ?_, ?_,
    fun x i hx => B.Ser_face x i hx, fun x => ?_⟩
  · have hE : B.U (B.poissonSol f) = (B.memLp_of_continuous hcu 2).toLp _ := by
      refine B.eq_of_coeff fun k => ?_
      rw [B.U_poisson_coeff]
      exact (B.Ser_coeff hw1 hcu k).symm
    rw [hE]; exact MemLp.coeFn_toLp _
  · have hE : f = (B.memLp_of_continuous hcf 2).toLp _ := by
      refine B.eq_of_coeff fun k => ?_
      exact (B.Ser_coeff (w := B.cf2 f) hf hcf k).symm
    conv_lhs => rw [hE]
    exact MemLp.coeFn_toLp _
  · have hs : HasSum (fun k => B.cf2 f k * B.phi k x) (∑' k, B.cf2 f k * B.phi k x) :=
      (Summable.of_norm_bounded (hf.mul_right B.Cphi) fun k => by
        rw [Real.norm_eq_abs, abs_mul]
        exact mul_le_mul_of_nonneg_left (B.phi_abs_le k x) (abs_nonneg _)).hasSum
    refine (B.Ser_lap hw x).unique (hs.congr_fun fun k => ?_)
    have hl := B.lam_pos k
    simp only [w]; field_simp

end Box

end SOB1
