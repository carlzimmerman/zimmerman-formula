import OPR4_Defs

/-!
# OPR4_Quad: the linear static system from the varied quadratic action on R^3 (T6)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace OPR4
open Set Filter Topology MeasureTheory ELV1.D3

variable {O : Set (Fin 3 → ℝ)} {rho n z a b : (Fin 3 → ℝ) → ℝ}

lemma sum3 (f : Fin (2 + 1) → ℝ) : ∑ i, f i = f 0 + f 1 + f 2 := Fin.sum_univ_three f

lemma pdi_cd {f : (Fin 3 → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) (i : Fin 3) : ContDiff ℝ 1 (pdi f i) :=
  (hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

lemma pdi_diff {f : (Fin 3 → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) (i : Fin 3) : Differentiable ℝ (pdi f i) :=
  (pdi_cd hf i).differentiable one_ne_zero

lemma divV_cont {f : (Fin 3 → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) : Continuous (divV fun i => pdi f i) := by
  unfold divV
  exact continuous_finsetSum _ fun i _ => ((pdi_cd hf i).continuous_fderiv one_ne_zero).clm_apply continuous_const

lemma divV_lin {f g : (Fin 3 → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) (hg : ContDiff ℝ 2 g) (c d : ℝ) (x : Fin 3 → ℝ) :
    divV (fun i y => c * pdi f i y + d * pdi g i y) x =
      c * divV (fun i => pdi f i) x + d * divV (fun i => pdi g i) x := by
  unfold divV
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have h := ((pdi_diff hf i x).hasFDerivAt.const_mul c).add ((pdi_diff hg i x).hasFDerivAt.const_mul d)
  have h' : HasFDerivAt (fun y => c * pdi f i y + d * pdi g i y) _ x := h
  rw [h'.fderiv]; simp

theorem dens3_ibp (alpha : ℝ) (hn : ContDiff ℝ 2 n) (hz : ContDiff ℝ 2 z) (x : Fin 3 → ℝ) :
    dens3 alpha n z x = dens3F alpha n z x - divV (fun i y => 4 * Real.exp (n y + z y) * pdi z i y) x := by
  have hnd := (hn.differentiable two_ne_zero x).hasFDerivAt
  have hzd := (hz.differentiable two_ne_zero x).hasFDerivAt
  have key : ∀ i : Fin 3, fderiv ℝ (fun y => 4 * Real.exp (n y + z y) * pdi z i y) x (Pi.single i 1) =
      4 * Real.exp (n x + z x) * ((pdi n i x + pdi z i x) * pdi z i x + fderiv ℝ (pdi z i) x (Pi.single i 1)) := by
    intro i
    have h := (((hnd.add hzd).exp).const_mul 4).mul (pdi_diff hz i x).hasFDerivAt
    have h' : HasFDerivAt (fun y => 4 * Real.exp (n y + z y) * pdi z i y) _ x := h
    rw [h'.fderiv]
    simp [pdi]; ring
  unfold dens3 dens3F divV gsq
  simp only [key, sum3]
  ring

theorem dens3_quadratic (alpha : ℝ) (hn : ContDiff ℝ 1 n) (hz : ContDiff ℝ 1 z) (x : Fin 3 → ℝ) :
    Filter.Tendsto (fun s : ℝ => dens3F alpha (fun y => s * n y) (fun y => s * z y) x / s ^ 2)
      (nhdsWithin 0 {0}ᶜ) (nhds (quad3 0 alpha rho n z x)) := by
  have hp : ∀ {f : (Fin 3 → ℝ) → ℝ}, ContDiff ℝ 1 f → ∀ (s : ℝ) i, pdi (fun y => s * f y) i x = s * pdi f i x := by
    intro f hf s i
    have h : HasFDerivAt (fun y => s * f y) _ x := ((hf.differentiable one_ne_zero x).hasFDerivAt).const_mul s
    unfold pdi; rw [h.fderiv]; simp
  have hc : Tendsto (fun s : ℝ => Real.exp (s * n x + s * z x) * quad3 0 alpha rho n z x) (𝓝 0)
      (𝓝 (quad3 0 alpha rho n z x)) := by
    have : Continuous fun s : ℝ => Real.exp (s * n x + s * z x) * quad3 0 alpha rho n z x := by fun_prop
    simpa using this.tendsto 0
  refine (hc.mono_left nhdsWithin_le_nhds).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  have hs0 : s ≠ 0 := hs
  unfold dens3F quad3 gsq
  simp only [hp hn, hp hz, sum3]
  field_simp; ring

/-- the linear part of the quadratic action's change. -/
def lin3 (G alpha : ℝ) (rho n z a b : (Fin 3 → ℝ) → ℝ) (x : Fin 3 → ℝ) : ℝ :=
  (∑ i, (4 * pdi z i x + 2 * alpha * pdi n i x) * pdi a i x) + (∑ i, (4 * pdi n i x + 4 * pdi z i x) * pdi b i x) -
    16 * Real.pi * G * (rho x * a x)

lemma quad3_line (G alpha : ℝ) (hn : ContDiff ℝ 2 n) (hz : ContDiff ℝ 2 z) (ha : ContDiff ℝ 1 a) (hb : ContDiff ℝ 1 b)
    (ε : ℝ) (x : Fin 3 → ℝ) :
    quad3 G alpha rho (fun y => n y + ε * a y) (fun y => z y + ε * b y) x - quad3 G alpha rho n z x =
      ε * lin3 G alpha rho n z a b x + ε ^ 2 * quad3 0 alpha rho a b x := by
  unfold quad3 lin3 gsq
  simp only [pdi_var (hn.differentiable two_ne_zero) (ha.differentiable one_ne_zero),
    pdi_var (hz.differentiable two_ne_zero) (hb.differentiable one_ne_zero), sum3]
  ring

lemma int_mul_test {f g : (Fin 3 → ℝ) → ℝ} (hf : ContinuousOn f O) (ha : IsTestU O g) :
    Integrable (fun x => f x * g x) :=
  integrable_of_zero_off ha.2.1 ((hf.mono ha.2.2).mul ha.1.continuous.continuousOn)
    fun x hx => by rw [testU_zero_off hx, mul_zero]

lemma int_mul_pdi {f g : (Fin 3 → ℝ) → ℝ} (hf : Continuous f) (ha : IsTestU O g) (i : Fin 3) :
    Integrable (fun x => f x * pdi g i x) :=
  integrable_of_zero_off ha.2.1 (hf.continuousOn.mul (continuous_pdi ha.1 i).continuousOn)
    fun x hx => by rw [pdi_zero_off hx, mul_zero]

lemma ibp_whole {J : Fin 3 → (Fin 3 → ℝ) → ℝ} (hJ : ∀ i, ContDiff ℝ 1 (J i)) (ha : IsTestU O a) :
    ∫ x, ∑ i, J i x * pdi a i x = -∫ x, a x * divV J x := by
  have h := ibpU (n := 2) (U := univ) (V := univ) subset_rfl isOpen_univ
    (⟨ha.1, ha.2.1, subset_univ _⟩ : IsTestU univ a) (fun i => (hJ i).contDiffOn)
  simpa using h

lemma lin3_int (G alpha : ℝ) (hrho : ContinuousOn rho O) (hn : ContDiff ℝ 2 n) (hz : ContDiff ℝ 2 z)
    (ha : IsTestU O a) (hb : IsTestU O b) :
    Integrable (lin3 G alpha rho n z a b) ∧ ∫ x, lin3 G alpha rho n z a b x =
      -(∫ x, a x * (4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x +
          16 * Real.pi * G * rho x)) -
        ∫ x, b x * (4 * divV (fun i => pdi n i) x + 4 * divV (fun i => pdi z i) x) := by
  have cJ1 : ∀ i, ContDiff ℝ 1 (fun x => 4 * pdi z i x + 2 * alpha * pdi n i x) := fun i =>
    (contDiff_const.mul (pdi_cd hz i)).add (contDiff_const.mul (pdi_cd hn i))
  have cJ2 : ∀ i, ContDiff ℝ 1 (fun x => 4 * pdi n i x + 4 * pdi z i x) := fun i =>
    (contDiff_const.mul (pdi_cd hn i)).add (contDiff_const.mul (pdi_cd hz i))
  have i1 : Integrable (fun x => ∑ i, (4 * pdi z i x + 2 * alpha * pdi n i x) * pdi a i x) :=
    integrable_finsetSum _ fun i _ => int_mul_pdi (cJ1 i).continuous ha i
  have i2 : Integrable (fun x => ∑ i, (4 * pdi n i x + 4 * pdi z i x) * pdi b i x) :=
    integrable_finsetSum _ fun i _ => int_mul_pdi (cJ2 i).continuous hb i
  have i3 : Integrable (fun x => 16 * Real.pi * G * (rho x * a x)) := (int_mul_test hrho ha).const_mul _
  refine ⟨(i1.add i2).sub i3, ?_⟩
  have e : ∫ x, lin3 G alpha rho n z a b x = (∫ x, ∑ i, (4 * pdi z i x + 2 * alpha * pdi n i x) * pdi a i x) +
      (∫ x, ∑ i, (4 * pdi n i x + 4 * pdi z i x) * pdi b i x) - ∫ x, 16 * Real.pi * G * (rho x * a x) :=
    (integral_sub (i1.add i2) i3).trans (congrArg (· - _) (integral_add i1 i2))
  rw [e, ibp_whole cJ1 ha, ibp_whole cJ2 hb]
  simp only [divV_lin hz hn, divV_lin hn hz]
  have c1 : Continuous fun x => 4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x :=
    (continuous_const.mul (divV_cont hz)).add (continuous_const.mul (divV_cont hn))
  have j1 : Integrable (fun x => a x * (4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x)) :=
    (int_mul_test (O := O) c1.continuousOn ha).congr (Eventually.of_forall fun x => mul_comm _ _)
  have : ∫ x, a x * (4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x +
      16 * Real.pi * G * rho x) =
      (∫ x, a x * (4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x)) +
        ∫ x, 16 * Real.pi * G * (rho x * a x) := by
    rw [← integral_add j1 i3]; congr 1; funext x; ring
  rw [this]; ring

lemma quad3_int (alpha : ℝ) (ha : IsTestU O a) (hb : IsTestU O b) : Integrable (quad3 0 alpha rho a b) := by
  have h : ∀ {f g : (Fin 3 → ℝ) → ℝ}, IsTestU O f → IsTestU O g → ∀ i, Integrable (fun x => pdi f i x * pdi g i x) :=
    fun hf hg i => int_mul_pdi (continuous_pdi hf.1 i) hg i
  have e : quad3 0 alpha rho a b = fun x => (4 * (∑ i, pdi a i x * pdi b i x) + 2 * ∑ i, pdi b i x * pdi b i x) +
      alpha * ∑ i, pdi a i x * pdi a i x := by
    funext x; unfold quad3 gsq; simp only [sum3]; ring
  rw [e]
  exact (((integrable_finsetSum _ fun i _ => h ha hb i).const_mul 4).add
    ((integrable_finsetSum _ fun i _ => h hb hb i).const_mul 2)).add
      ((integrable_finsetSum _ fun i _ => h ha ha i).const_mul alpha)

/-- the first variation of the quadratic action. -/
theorem quad3_first_variation (G alpha : ℝ) (hrho : ContinuousOn rho O) (hn : ContDiff ℝ 2 n) (hz : ContDiff ℝ 2 z)
    (ha : IsTestU O a) (hb : IsTestU O b) :
    HasDerivAt (dS3 G alpha rho n z a b)
      (-(∫ x, a x * (4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x +
          16 * Real.pi * G * rho x)) -
        ∫ x, b x * (4 * divV (fun i => pdi n i) x + 4 * divV (fun i => pdi z i) x)) 0 := by
  obtain ⟨hi, he⟩ := lin3_int G alpha hrho hn hz ha hb
  have hq := quad3_int (rho := rho) alpha ha hb
  have hf : dS3 G alpha rho n z a b = fun ε => ε * (∫ x, lin3 G alpha rho n z a b x) +
      ε ^ 2 * ∫ x, quad3 0 alpha rho a b x := by
    funext ε
    unfold dS3
    simp only [quad3_line G alpha hn hz ha.1 hb.1]
    rw [integral_add (hi.const_mul ε) (hq.const_mul (ε ^ 2)), integral_const_mul, integral_const_mul]
  rw [hf, ← he]
  refine (((hasDerivAt_id (0 : ℝ)).mul_const _).add ((hasDerivAt_pow 2 (0 : ℝ)).mul_const _)).congr_deriv ?_
  simp

lemma test_zero : IsTestU O (fun _ => 0) := ⟨contDiff_const, HasCompactSupport.zero, by
  have : tsupport (fun _ : Fin 3 → ℝ => (0 : ℝ)) = ∅ := by
    rw [tsupport_eq_empty_iff]; rfl
  rw [this]; exact empty_subset _⟩

theorem quad3_stationary_iff (G alpha : ℝ) (hO : IsOpen O) (hrho : ContinuousOn rho O) (hn : ContDiff ℝ 2 n)
    (hz : ContDiff ℝ 2 z) :
    (∀ a b, IsTestU O a → IsTestU O b → HasDerivAt (dS3 G alpha rho n z a b) 0 0) ↔
      ∀ x ∈ O, 4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x + 16 * Real.pi * G * rho x = 0 ∧
        4 * divV (fun i => pdi n i) x + 4 * divV (fun i => pdi z i) x = 0 := by
  have hon : ∀ (g f : (Fin 3 → ℝ) → ℝ), IsTestU O g → ∫ x in O, g x * f x = ∫ x, g x * f x := fun g f hg =>
    setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by
      rw [testU_zero_off fun h => hx (hg.2.2 h), zero_mul]
  constructor
  · intro h
    have h1 := fundamental_lemmaU hO
      (f := fun x => 4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x + 16 * Real.pi * G * rho x)
      ((((continuous_const.mul (divV_cont hz)).add (continuous_const.mul (divV_cont hn))).continuousOn).add
        (continuousOn_const.mul hrho)) (fun η hη => by
          have := (quad3_first_variation G alpha hrho hn hz hη test_zero).unique (h _ _ hη test_zero)
          rw [hon _ _ hη]; simp only [zero_mul, integral_zero] at this; linarith)
    have h2 := fundamental_lemmaU hO
      (f := fun x => 4 * divV (fun i => pdi n i) x + 4 * divV (fun i => pdi z i) x)
      ((continuous_const.mul (divV_cont hn)).add (continuous_const.mul (divV_cont hz))).continuousOn (fun η hη => by
          have := (quad3_first_variation G alpha hrho hn hz test_zero hη).unique (h _ _ test_zero hη)
          rw [hon _ _ hη]; simp only [zero_mul, integral_zero] at this; linarith)
    exact fun x hx => ⟨h1 x hx, h2 x hx⟩
  · intro h a b ha hb
    refine (quad3_first_variation G alpha hrho hn hz ha hb).congr_deriv ?_
    have z1 : ∀ (g f : (Fin 3 → ℝ) → ℝ), IsTestU O g → (∀ x ∈ O, f x = 0) → ∫ x, g x * f x = 0 := fun g f hg hf => by
      rw [← hon g f hg, setIntegral_congr_fun hO.measurableSet (g := fun _ => (0 : ℝ)) fun x hx => by simp [hf x hx]]
      simp
    rw [z1 _ _ ha fun x hx => (h x hx).1, z1 _ _ hb fun x hx => (h x hx).2]; simp

/-! ## plane waves -/

section wave
variable (k : Fin 3 → ℝ)

lemma wave_cd (A : ℝ) : ContDiff ℝ 2 (fun x : Fin 3 → ℝ => A * Real.cos (∑ i, k i * x i)) := by fun_prop

lemma phase_fd (x : Fin 3 → ℝ) : HasFDerivAt (fun x : Fin 3 → ℝ => ∑ i, k i * x i)
    (∑ i, k i • (ContinuousLinearMap.proj i : (Fin 3 → ℝ) →L[ℝ] ℝ)) x :=
  HasFDerivAt.fun_sum fun i _ => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt.const_mul (k i)

lemma wave_lap (A : ℝ) (x : Fin 3 → ℝ) :
    divV (fun i => pdi (fun x : Fin 3 → ℝ => A * Real.cos (∑ i, k i * x i)) i) x =
      -(∑ i, k i ^ 2) * (A * Real.cos (∑ i, k i * x i)) := by
  have h1 : ∀ i, pdi (fun x : Fin 3 → ℝ => A * Real.cos (∑ i, k i * x i)) i =
      fun y => -(A * k i) * Real.sin (∑ i, k i * y i) := by
    intro i; funext y
    have h : HasFDerivAt (fun x : Fin 3 → ℝ => A * Real.cos (∑ i, k i * x i)) _ y := ((phase_fd k y).cos).const_mul A
    unfold pdi; rw [h.fderiv]
    simp [Pi.single_apply]; ring
  have h2 : ∀ i, fderiv ℝ (fun y : Fin 3 → ℝ => -(A * k i) * Real.sin (∑ i, k i * y i)) x (Pi.single i 1) =
      -(k i ^ 2) * (A * Real.cos (∑ i, k i * x i)) := by
    intro i
    have h : HasFDerivAt (fun y : Fin 3 → ℝ => -(A * k i) * Real.sin (∑ i, k i * y i)) _ x :=
      ((phase_fd k x).sin).const_mul _
    rw [h.fderiv]
    simp [Pi.single_apply]; ring
  unfold divV
  simp only [h1, h2]
  rw [← Finset.sum_mul, Finset.sum_neg_distrib]

theorem quad3_plane_wave (G alpha A B R : ℝ) (k : Fin 3 → ℝ) (κ : ℝ) (hκ : κ ^ 2 = ∑ i, k i ^ 2) :
    (∀ a b, IsTestU Set.univ a → IsTestU Set.univ b →
        HasDerivAt (dS3 G alpha (fun x => R * Real.cos (∑ i, k i * x i)) (fun x => A * Real.cos (∑ i, k i * x i))
          (fun x => -B * Real.cos (∑ i, k i * x i)) a b) 0 0) ↔
      DRV1.ppnH G κ alpha R A B = 0 ∧ DRV1.ppnT κ A B = 0 := by
  rw [quad3_stationary_iff G alpha isOpen_univ (wave_cd k R).continuous.continuousOn (wave_cd k A) (wave_cd k (-B))]
  simp only [wave_lap, ← hκ]
  have e1 : ∀ x : Fin 3 → ℝ, 4 * (-κ ^ 2 * (-B * Real.cos (∑ i, k i * x i))) +
      2 * alpha * (-κ ^ 2 * (A * Real.cos (∑ i, k i * x i))) + 16 * Real.pi * G * (R * Real.cos (∑ i, k i * x i)) =
      -(DRV1.ppnH G κ alpha R A B) * Real.cos (∑ i, k i * x i) := fun x => by unfold DRV1.ppnH; ring
  have e2 : ∀ x : Fin 3 → ℝ, 4 * (-κ ^ 2 * (A * Real.cos (∑ i, k i * x i))) +
      4 * (-κ ^ 2 * (-B * Real.cos (∑ i, k i * x i))) = DRV1.ppnT κ A B * Real.cos (∑ i, k i * x i) := fun x => by
    unfold DRV1.ppnT; ring
  constructor
  · intro h
    have h0 := h 0 trivial
    rw [e1, e2] at h0
    simpa using h0
  · rintro ⟨h1, h2⟩ x _
    rw [e1, e2, h1, h2]; simp

end wave

end OPR4
end
