import ELV1.Window6
import ELV1.NoGo5

/-!
# ELV1.Witness6 — the window class has a non-zero wave, and the bound is not trivial (addendum A5, V-a, V-b)

Lane ELV1, addendum A5 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A5.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

For A, B > 0 let c = sqrt(B/A). The incoming spherical wave
  psiW(t, x) = chi(t) G(c t + r)/r,  G(u) = phi(u - 3c),  phi(v) = S(v) S(1 - v),  chi(t) = 1 - S(t - 1)
(S = `Real.smoothTransition`) vanishes for r < c, so it is C^2 on R^4. It solves A psi_tt = B Laplacian psi for t < 1,
since Laplacian(G(ct + r)/r) = G''/r. For t in (-1, 1) its support lies in r <= 4c + 1.
* `witness_mem` (V-a): psiW is in `MorawetzIntegrationW`'s class at T = 0, and `witness_ne_zero`: it is not 0.
* `witness_energy_pos`, `morawetzW_not_neg` (V-b): E(0) > 0, so the window bound fails with C = -1. Unlike A3's class
  (NVA1), the window class does not make the inequality true with every constant.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

noncomputable def phiW (v : ℝ) : ℝ := Real.smoothTransition v * Real.smoothTransition (1 - v)

noncomputable def chiW (t : ℝ) : ℝ := 1 - Real.smoothTransition (t - 1)

noncomputable def GW (c u : ℝ) : ℝ := phiW (u - 3 * c)

theorem contDiff_phiW {n : ℕ∞} : ContDiff ℝ n phiW := by
  unfold phiW
  exact Real.smoothTransition.contDiff.mul (Real.smoothTransition.contDiff.comp (contDiff_const.sub contDiff_id))

theorem contDiff_GW (c : ℝ) {n : ℕ∞} : ContDiff ℝ n (GW c) :=
  contDiff_phiW.comp (contDiff_id.sub contDiff_const)

theorem contDiff_chiW {n : ℕ∞} : ContDiff ℝ n chiW := by
  unfold chiW; exact contDiff_const.sub (Real.smoothTransition.contDiff.comp (contDiff_id.sub contDiff_const))

theorem phiW_zero_of_nonpos {v : ℝ} (h : v ≤ 0) : phiW v = 0 := by
  simp [phiW, Real.smoothTransition.zero_of_nonpos h]

theorem phiW_zero_of_one_le {v : ℝ} (h : 1 ≤ v) : phiW v = 0 := by
  simp [phiW, Real.smoothTransition.zero_of_nonpos (by linarith : 1 - v ≤ 0)]

theorem phiW_half_pos : 0 < phiW (1 / 2) := by
  unfold phiW
  exact mul_pos (Real.smoothTransition.pos_of_pos (by norm_num)) (Real.smoothTransition.pos_of_pos (by norm_num))

theorem chiW_one {t : ℝ} (h : t ≤ 1) : chiW t = 1 := by
  simp [chiW, Real.smoothTransition.zero_of_nonpos (by linarith : t - 1 ≤ 0)]

theorem chiW_zero {t : ℝ} (h : 2 ≤ t) : chiW t = 0 := by
  simp [chiW, Real.smoothTransition.one_of_one_le (by linarith : 1 ≤ t - 1)]

/-- the radial profile off the axis -/
noncomputable def fW (c : ℝ) (z : Fin 4 → ℝ) : ℝ := GW c (c * z 0 + sE 0 z) * (sE 0 z)⁻¹

/-- the witness -/
noncomputable def psiW (c : ℝ) (z : Fin 4 → ℝ) : ℝ := chiW (z 0) * fW c z

theorem sE0_eq (z : Fin 4 → ℝ) : sE 0 z = Real.sqrt (rsq z) := by simp [sE]

theorem pos0 {z : Fin 4 → ℝ} (h : 0 < rsq z) : 0 < rsq z + (0 : ℝ) ^ 2 := by simpa using h

theorem sE0_sq (z : Fin 4 → ℝ) : sE 0 z ^ 2 = rsq z := by rw [sE_sq]; ring

/-- psiW vanishes where r < c -/
theorem psiW_zero_near_axis {c : ℝ} (hc : 0 < c) {z : Fin 4 → ℝ} (hz : rsq z < c ^ 2) : psiW c z = 0 := by
  unfold psiW fW GW
  by_cases ht : 2 ≤ z 0
  · rw [chiW_zero ht, zero_mul]
  · have hs : sE 0 z < c := by
      rw [sE0_eq]; calc Real.sqrt (rsq z) < Real.sqrt (c ^ 2) := Real.sqrt_lt_sqrt (rsq_nonneg z) hz
        _ = c := Real.sqrt_sq hc.le
    rw [phiW_zero_of_nonpos (by nlinarith), zero_mul, mul_zero]

theorem isOpen_axis (c : ℝ) : IsOpen {z : Fin 4 → ℝ | rsq z < c ^ 2} :=
  isOpen_lt contDiff_rsq.continuous continuous_const

theorem isOpen_pos : IsOpen {z : Fin 4 → ℝ | 0 < rsq z} :=
  isOpen_lt continuous_const contDiff_rsq.continuous

theorem contDiffAt_sE0 {z : Fin 4 → ℝ} (h : 0 < rsq z) {n : WithTop ℕ∞} : ContDiffAt ℝ n (sE 0) z := by
  unfold sE
  exact (contDiff_rsq'.add contDiff_const).contDiffAt.sqrt (pos0 h).ne'

theorem contDiffAt_fW (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) : ContDiffAt ℝ 2 (fW c) z := by
  have hs := contDiffAt_sE0 (n := 2) h
  have hs0 : sE 0 z ≠ 0 := (sE_pos (pos0 h)).ne'
  unfold fW
  exact ((contDiff_GW c (n := 2)).contDiffAt.comp z
    ((contDiffAt_const.mul (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt).add hs)).mul (hs.inv hs0)

/-- V-a: psiW is C^2 on R^4 -/
theorem contDiff_psiW {c : ℝ} (hc : 0 < c) : ContDiff ℝ 2 (psiW c) := by
  rw [contDiff_iff_contDiffAt]
  intro z
  by_cases hz : rsq z < c ^ 2
  · have hev : psiW c =ᶠ[𝓝 z] fun _ => 0 :=
      eventually_of_mem ((isOpen_axis c).mem_nhds hz) fun y hy => psiW_zero_near_axis hc hy
    exact contDiffAt_const.congr_of_eventuallyEq hev
  · have hpos : 0 < rsq z := lt_of_lt_of_le (by positivity) (not_lt.1 hz)
    exact ((contDiff_chiW (n := 2)).contDiffAt.comp z (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt).mul
      (contDiffAt_fW c hpos)

/-! ## derivatives of the profile off the axis -/

section deriv
variable {c : ℝ}

noncomputable def G1 (c : ℝ) : ℝ → ℝ := deriv (GW c)
noncomputable def G2 (c : ℝ) : ℝ → ℝ := deriv (G1 c)

theorem hasDerivAt_GW (c u : ℝ) : HasDerivAt (GW c) (G1 c u) u :=
  ((contDiff_GW c (n := 1)).differentiable one_ne_zero u).hasDerivAt

theorem contDiff_G1 (c : ℝ) : ContDiff ℝ 2 (G1 c) := by
  have h : ContDiff ℝ (2 + 1) (GW c) := contDiff_GW c (n := 3)
  exact (contDiff_succ_iff_deriv.1 h).2.2

theorem hasDerivAt_G1 (c u : ℝ) : HasDerivAt (G1 c) (G2 c u) u :=
  (((contDiff_G1 c).differentiable (by norm_num)) u).hasDerivAt

noncomputable def uW (c : ℝ) (z : Fin 4 → ℝ) : ℝ := c * z 0 + sE 0 z

theorem uW_diff (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) : DifferentiableAt ℝ (uW c) z :=
  ((differentiableAt_apply _ _).const_mul c).add (sE_diff (pos0 h))

theorem pdi_uW_zero (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) : pdi (uW c) 0 z = c := by
  unfold uW
  rw [pdi_add ((differentiableAt_apply _ _).const_mul c) (sE_diff (pos0 h)),
    pdi_const_mul _ (differentiableAt_apply _ _), pdi_coord, pdi_sE_zero (pos0 h)]
  simp

theorem pdi_uW_succ (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) (i : Fin 3) :
    pdi (uW c) i.succ z = z i.succ / sE 0 z := by
  unfold uW
  rw [pdi_add ((differentiableAt_apply _ _).const_mul c) (sE_diff (pos0 h)),
    pdi_const_mul _ (differentiableAt_apply _ _), pdi_coord, pdi_sE_succ (pos0 h)]
  simp [Pi.single_apply, Fin.succ_ne_zero]

/-- d/dz of s^-n -/
theorem pdi_sinv (n : ℕ) {z : Fin 4 → ℝ} (h : 0 < rsq z) (μ : Fin 4) :
    pdi (fun y => (sE 0 y ^ n)⁻¹) μ z = -((n : ℝ) * sE 0 z ^ (n - 1) / (sE 0 z ^ n) ^ 2) * pdi (sE 0) μ z := by
  have hs := sE_pos (pos0 h)
  have hd : HasDerivAt (fun s : ℝ => (s ^ n)⁻¹) (-((n : ℝ) * sE 0 z ^ (n - 1) / (sE 0 z ^ n) ^ 2)) (sE 0 z) := by
    have := (hasDerivAt_pow n (sE 0 z)).inv (pow_ne_zero n hs.ne')
    simp only [neg_div] at this ⊢
    exact this
  exact pdi_comp hd (sE_diff (pos0 h)) μ

theorem sinv_diff (n : ℕ) {z : Fin 4 → ℝ} (h : 0 < rsq z) : DifferentiableAt ℝ (fun y => (sE 0 y ^ n)⁻¹) z :=
  ((sE_diff (pos0 h)).pow n).inv (pow_ne_zero n (sE_pos (pos0 h)).ne')

theorem GWu_diff (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) : DifferentiableAt ℝ (fun y => GW c (uW c y)) z :=
  (hasDerivAt_GW c _).differentiableAt.comp z (uW_diff c h)

theorem G1u_diff (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) : DifferentiableAt ℝ (fun y => G1 c (uW c y)) z :=
  (hasDerivAt_G1 c _).differentiableAt.comp z (uW_diff c h)

theorem pdi_GWu (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) (μ : Fin 4) :
    pdi (fun y => GW c (uW c y)) μ z = G1 c (uW c z) * pdi (uW c) μ z :=
  pdi_comp (hasDerivAt_GW c _) (uW_diff c h) μ

theorem pdi_G1u (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) (μ : Fin 4) :
    pdi (fun y => G1 c (uW c y)) μ z = G2 c (uW c z) * pdi (uW c) μ z :=
  pdi_comp (hasDerivAt_G1 c _) (uW_diff c h) μ

theorem fW_eq (c : ℝ) : fW c = fun y => GW c (uW c y) * (sE 0 y ^ 1)⁻¹ := by
  funext y; simp [fW, uW]

/-- first time derivative off the axis -/
theorem pdi_fW_zero (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) :
    pdi (fW c) 0 z = c * G1 c (uW c z) * (sE 0 z)⁻¹ := by
  rw [fW_eq, pdi_mul (GWu_diff c h) (sinv_diff 1 h), pdi_GWu c h, pdi_sinv 1 h, pdi_uW_zero c h,
    pdi_sE_zero (pos0 h)]
  ring

/-- first space derivative off the axis -/
theorem pdi_fW_succ (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) (i : Fin 3) :
    pdi (fW c) i.succ z =
      z i.succ * (G1 c (uW c z) * (sE 0 z ^ 2)⁻¹ - GW c (uW c z) * (sE 0 z ^ 3)⁻¹) := by
  have hs := sE_pos (pos0 h)
  rw [fW_eq, pdi_mul (GWu_diff c h) (sinv_diff 1 h), pdi_GWu c h, pdi_sinv 1 h, pdi_uW_succ c h,
    pdi_sE_succ (pos0 h)]
  field_simp
  ring

theorem time_second (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) :
    pdi (pdi (fW c) 0) 0 z = c ^ 2 * G2 c (uW c z) * (sE 0 z)⁻¹ := by
  have hev : pdi (fW c) 0 =ᶠ[𝓝 z] fun y => c * G1 c (uW c y) * (sE 0 y ^ 1)⁻¹ :=
    eventually_of_mem (isOpen_pos.mem_nhds h) fun y hy => by rw [pdi_fW_zero c hy]; simp
  rw [pdi_eventuallyEq hev, pdi_mul ((G1u_diff c h).const_mul c) (sinv_diff 1 h),
    pdi_const_mul _ (G1u_diff c h), pdi_G1u c h, pdi_sinv 1 h, pdi_uW_zero c h, pdi_sE_zero (pos0 h)]
  ring

theorem space_second (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) (i : Fin 3) :
    pdi (pdi (fW c) i.succ) i.succ z =
      (G1 c (uW c z) * (sE 0 z ^ 2)⁻¹ - GW c (uW c z) * (sE 0 z ^ 3)⁻¹) +
        z i.succ * (G2 c (uW c z) * (z i.succ / sE 0 z) * (sE 0 z ^ 2)⁻¹ +
          G1 c (uW c z) * (-(2 * sE 0 z / (sE 0 z ^ 2) ^ 2) * (z i.succ / sE 0 z)) -
          (G1 c (uW c z) * (z i.succ / sE 0 z) * (sE 0 z ^ 3)⁻¹ +
            GW c (uW c z) * (-(3 * sE 0 z ^ 2 / (sE 0 z ^ 3) ^ 2) * (z i.succ / sE 0 z)))) := by
  have hev : pdi (fW c) i.succ =ᶠ[𝓝 z] fun y => y i.succ *
      (G1 c (uW c y) * (sE 0 y ^ 2)⁻¹ - GW c (uW c y) * (sE 0 y ^ 3)⁻¹) :=
    eventually_of_mem (isOpen_pos.mem_nhds h) fun y hy => pdi_fW_succ c hy i
  have d1 : DifferentiableAt ℝ (fun y => G1 c (uW c y) * (sE 0 y ^ 2)⁻¹) z := (G1u_diff c h).mul (sinv_diff 2 h)
  have d2 : DifferentiableAt ℝ (fun y => GW c (uW c y) * (sE 0 y ^ 3)⁻¹) z := (GWu_diff c h).mul (sinv_diff 3 h)
  have d12 : DifferentiableAt ℝ (fun y => G1 c (uW c y) * (sE 0 y ^ 2)⁻¹ - GW c (uW c y) * (sE 0 y ^ 3)⁻¹) z :=
    d1.sub d2
  have hsub := pdi_sub d1 d2 i.succ
  have hm1 := pdi_mul (G1u_diff c h) (sinv_diff 2 h) i.succ
  have hm2 := pdi_mul (GWu_diff c h) (sinv_diff 3 h) i.succ
  rw [pdi_eventuallyEq hev, pdi_mul (differentiableAt_apply _ _) d12, pdi_coord, hsub, hm1, hm2,
    pdi_G1u c h, pdi_GWu c h, pdi_sinv 2 h, pdi_sinv 3 h, pdi_uW_succ c h, pdi_sE_succ (pos0 h)]
  simp only [Pi.single_eq_same, one_mul]
  push_cast
  ring

/-- the radial Laplacian: Laplacian (G(u)/s) = G''(u)/s off the axis -/
theorem slap_fW (c : ℝ) {z : Fin 4 → ℝ} (h : 0 < rsq z) : slap (fW c) z = G2 c (uW c z) * (sE 0 z)⁻¹ := by
  have hs := sE_pos (pos0 h)
  have hs2 := sE0_sq z
  have key : ∀ i : Fin 3, pdi (pdi (fW c) i.succ) i.succ z =
      (G1 c (uW c z) * (sE 0 z ^ 2)⁻¹ - GW c (uW c z) * (sE 0 z ^ 3)⁻¹) + z i.succ ^ 2 *
        (G2 c (uW c z) * (sE 0 z ^ 3)⁻¹ - 3 * G1 c (uW c z) * (sE 0 z ^ 4)⁻¹ +
          3 * GW c (uW c z) * (sE 0 z ^ 5)⁻¹) := by
    intro i
    rw [space_second c h]
    field_simp
    ring
  unfold slap
  simp only [key]
  rw [Finset.sum_add_distrib, ← Finset.sum_mul]
  have hr : ∑ i : Fin 3, z i.succ ^ 2 = sE 0 z ^ 2 := hs2.symm
  rw [hr]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp
  ring

end deriv

/-- psiW equals the profile where t < 1 and r > 0 -/
theorem psiW_eq_fW {c : ℝ} {z : Fin 4 → ℝ} (ht : z 0 < 1) : psiW c z = fW c z := by
  simp [psiW, chiW_one ht.le]

theorem isOpen_V : IsOpen {z : Fin 4 → ℝ | 0 < rsq z ∧ z 0 < 1} :=
  isOpen_pos.inter (isOpen_lt (continuous_apply 0) continuous_const)

/-- V-a: the wave equation for t < 1 -/
theorem psiW_wave {A B : ℝ} (hA : 0 < A) (hB : 0 < B) {z : Fin 4 → ℝ} (ht : z 0 < 1) :
    A * pdi (pdi (psiW (Real.sqrt (B / A))) 0) 0 z = B * slap (psiW (Real.sqrt (B / A))) z := by
  set c := Real.sqrt (B / A) with hcdef
  have hc : 0 < c := Real.sqrt_pos.2 (div_pos hB hA)
  have hc2 : A * c ^ 2 = B := by rw [hcdef, Real.sq_sqrt (div_pos hB hA).le]; field_simp
  by_cases hz : rsq z < c ^ 2
  · have h0 : ∀ y ∈ {y : Fin 4 → ℝ | rsq y < c ^ 2}, psiW c y = 0 := fun y hy => psiW_zero_near_axis hc hy
    have h1 := fun μ => pdi_zero_on (isOpen_axis c) h0 μ
    have h2 := fun μ ν => pdi_zero_on (isOpen_axis c) (h1 μ) ν
    unfold slap
    simp [h2 _ _ z hz]
  · have hpos : 0 < rsq z := lt_of_lt_of_le (by positivity) (not_lt.1 hz)
    have hev : psiW c =ᶠ[𝓝 z] fW c :=
      eventually_of_mem (isOpen_V.mem_nhds ⟨hpos, ht⟩) fun y hy => psiW_eq_fW hy.2
    have hev1 : ∀ μ, pdi (psiW c) μ =ᶠ[𝓝 z] pdi (fW c) μ := fun μ =>
      eventually_of_mem (isOpen_V.mem_nhds ⟨hpos, ht⟩) fun y hy =>
        pdi_eventuallyEq (eventually_of_mem (isOpen_V.mem_nhds hy) fun w hw => psiW_eq_fW hw.2) μ
    have e1 : pdi (pdi (psiW c) 0) 0 z = pdi (pdi (fW c) 0) 0 z := pdi_eventuallyEq (hev1 0) 0
    have e2 : slap (psiW c) z = slap (fW c) z := by
      unfold slap; exact Finset.sum_congr rfl fun j _ => pdi_eventuallyEq (hev1 _) _
    rw [e1, e2, time_second c hpos, slap_fW c hpos, ← hc2]
    ring

/-- V-a: the support for t in (-1, 1) lies in r <= 4c + 1 -/
theorem psiW_supp {c : ℝ} (hc : 0 < c) {t : ℝ} (ht : t ∈ Ioo (-1 : ℝ) 1) {y : Fin 3 → ℝ}
    (hy : y ∉ {y : Fin 3 → ℝ | sq3 y ≤ (4 * c + 1) ^ 2}) : psiW c (emb t y) = 0 := by
  simp only [Set.mem_setOf_eq, not_le] at hy
  have hs : 4 * c + 1 < sE 0 (emb t y) := by
    rw [sE0_eq, rsq_emb]
    calc 4 * c + 1 = Real.sqrt ((4 * c + 1) ^ 2) := (Real.sqrt_sq (by positivity)).symm
      _ < Real.sqrt (sq3 y) := Real.sqrt_lt_sqrt (by positivity) hy
  unfold psiW fW GW
  rw [phiW_zero_of_one_le (by rw [emb_zero]; nlinarith [ht.1]), zero_mul, mul_zero]

/-- V-a: the witness belongs to the window class at T = 0 -/
theorem witness_mem {A B : ℝ} (hA : 0 < A) (hB : 0 < B) :
    ContDiff ℝ 2 (psiW (Real.sqrt (B / A))) ∧
    (∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) ((0 : ℝ) + 1) →
      A * pdi (pdi (psiW (Real.sqrt (B / A))) 0) 0 z = B * slap (psiW (Real.sqrt (B / A))) z) ∧
    (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧
      ∀ t ∈ Ioo (-1) ((0 : ℝ) + 1), ∀ y, y ∉ Ks → psiW (Real.sqrt (B / A)) (emb t y) = 0) := by
  have hc : 0 < Real.sqrt (B / A) := Real.sqrt_pos.2 (div_pos hB hA)
  refine ⟨contDiff_psiW hc, fun z hz => psiW_wave hA hB (by simpa using hz.2), ?_⟩
  exact ⟨_, isCompact_sq3_le _, fun t ht y hy => psiW_supp hc (by simpa using ht) hy⟩

/-- a point in (0, 1/2) where phi' > 0 (mean value theorem) -/
theorem exists_phiW_deriv_pos : ∃ v ∈ Ioo (0 : ℝ) (1 / 2), 0 < deriv phiW v := by
  have hd : Differentiable ℝ phiW := contDiff_phiW (n := 1).differentiable one_ne_zero
  obtain ⟨v, hv, hv'⟩ := exists_hasDerivAt_eq_slope phiW (deriv phiW) (by norm_num : (0 : ℝ) < 1 / 2)
    hd.continuous.continuousOn (fun v _ => (hd v).hasDerivAt)
  refine ⟨v, hv, ?_⟩
  rw [hv', phiW_zero_of_nonpos le_rfl]
  have := phiW_half_pos
  apply div_pos <;> linarith

theorem G1_eq (c u : ℝ) : G1 c u = deriv phiW (u - 3 * c) := by
  have hd : Differentiable ℝ phiW := contDiff_phiW (n := 1).differentiable one_ne_zero
  have h := ((hd (u - 3 * c)).hasDerivAt).comp u ((hasDerivAt_id u).sub_const (3 * c))
  simp only [mul_one] at h
  exact h.deriv

/-- V-a: the witness is not the zero wave -/
theorem witness_ne_zero {A B : ℝ} (hA : 0 < A) (hB : 0 < B) : psiW (Real.sqrt (B / A)) ≠ 0 := by
  set c := Real.sqrt (B / A)
  have hc : 0 < c := Real.sqrt_pos.2 (div_pos hB hA)
  intro h0
  set z : Fin 4 → ℝ := emb 0 (fun i => if i = 0 then 3 * c + 1 / 2 else 0)
  have hr : sE 0 z = 3 * c + 1 / 2 := by
    rw [sE0_eq, rsq_emb]
    have : sq3 (fun i : Fin 3 => if i = 0 then 3 * c + 1 / 2 else 0) = (3 * c + 1 / 2) ^ 2 := by
      simp [sq3, Fin.sum_univ_three]
    rw [this, Real.sqrt_sq (by positivity)]
  have hval : psiW c z = phiW (1 / 2) * (3 * c + 1 / 2)⁻¹ := by
    unfold psiW fW GW
    rw [show z 0 = 0 from rfl, chiW_one (by norm_num), hr, one_mul]
    rw [show c * 0 + (3 * c + 1 / 2) - 3 * c = 1 / 2 by ring]
  have hpos : 0 < psiW c z := by rw [hval]; exact mul_pos phiW_half_pos (by positivity)
  rw [h0] at hpos
  exact lt_irrefl _ hpos

/-- V-b: the witness has positive energy -/
theorem witness_energy_pos {A B : ℝ} (hA : 0 < A) (hB : 0 < B) :
    0 < energy (fun _ => A) (fun i j _ => if i = j then B else 0) (psiW (Real.sqrt (B / A))) 0 := by
  set c := Real.sqrt (B / A)
  have hc : 0 < c := Real.sqrt_pos.2 (div_pos hB hA)
  obtain ⟨-, -, ⟨Ks, hKs, hz⟩⟩ := witness_mem hA hB
  have hψ := contDiff_psiW hc
  have hp : ∀ μ, Continuous (pdi (psiW c) μ) := fun μ => continuous_pdi (hψ.of_le (by norm_num)) μ
  have hI : IsOpen (Ioo (-1 : ℝ) (0 + 1)) := isOpen_Ioo
  have hS : SuppKI (Ioo (-1) (0 + 1)) Ks (psiW c) := suppKI_of_slices hz
  have h0I : (0 : ℝ) ∈ Ioo (-1 : ℝ) (0 + 1) := by norm_num
  set e : (Fin 3 → ℝ) → ℝ := fun y => eDen (fun _ => A) (fun i j _ => if i = j then B else 0) (psiW c) (emb 0 y)
  have he : ∀ y, e y = (1 / 2) * (A * pdi (psiW c) 0 (emb 0 y) ^ 2 + B * sgrad2 (psiW c) (emb 0 y)) :=
    fun y => eDen_km1 A B _ _
  have hec : Continuous e := by
    have : e = fun y => (1 / 2) * (A * pdi (psiW c) 0 (emb 0 y) ^ 2 + B * sgrad2 (psiW c) (emb 0 y)) := funext he
    rw [this]; unfold sgrad2
    exact continuous_const.mul ((continuous_const.mul ((continuous_slice (hp 0) 0).pow 2)).add
      (continuous_const.mul (continuous_finset_sum _ fun j _ => (continuous_slice (hp _) 0).pow 2)))
  have he0 : 0 ≤ e := fun y => by
    rw [he]; unfold sgrad2
    have := Finset.sum_nonneg fun j (_ : j ∈ (univ : Finset (Fin 3))) => sq_nonneg (pdi (psiW c) j.succ (emb 0 y))
    positivity
  have hei : Integrable e := integrable_of_zero_off hKs hec.continuousOn fun y hy => by
    simp only [e]; unfold eDen; simp [fun μ => (hS.pdi hI hKs μ) _ h0I (by rwa [tail_emb])]
  -- a point where psi_t != 0
  obtain ⟨v, hv, hv'⟩ := exists_phiW_deriv_pos
  set y0 : Fin 3 → ℝ := fun i => if i = 0 then 3 * c + v else 0
  have hr2 : rsq (emb 0 y0) = (3 * c + v) ^ 2 := by rw [rsq_emb]; simp [y0, sq3, Fin.sum_univ_three]
  have hpos : 0 < rsq (emb 0 y0) := by rw [hr2]; nlinarith [hv.1]
  have hs : sE 0 (emb 0 y0) = 3 * c + v := by
    rw [sE0_eq, hr2, Real.sqrt_sq (by linarith [hv.1])]
  have ht : pdi (psiW c) 0 (emb 0 y0) = c * deriv phiW v * (3 * c + v)⁻¹ := by
    have hev : psiW c =ᶠ[𝓝 (emb 0 y0)] fW c :=
      eventually_of_mem (isOpen_V.mem_nhds ⟨hpos, by rw [emb_zero]; norm_num⟩) fun y hy => psiW_eq_fW hy.2
    have hu : uW c (emb 0 y0) - 3 * c = v := by unfold uW; rw [hs, emb_zero]; ring
    rw [pdi_eventuallyEq hev, pdi_fW_zero c hpos, G1_eq, hu, hs]
  have hy0 : 0 < e y0 := by
    rw [he, ht]
    have h1 : 0 < c * deriv phiW v * (3 * c + v)⁻¹ := by
      have : 0 < 3 * c + v := by linarith [hv.1]
      positivity
    unfold sgrad2
    have := Finset.sum_nonneg fun j (_ : j ∈ (univ : Finset (Fin 3))) =>
      sq_nonneg (pdi (psiW c) j.succ (emb 0 y0))
    have := pow_pos h1 2
    nlinarith
  have hsupp : 0 < volume (Function.support e) := by
    have hopen : IsOpen (Function.support e) := isOpen_ne_fun hec continuous_const
    exact hopen.measure_pos volume ⟨y0, hy0.ne'⟩
  exact (integral_pos_iff_support_of_nonneg he0 hei).2 hsupp

/-- V-b: on the window class the bound fails with C = -1, so `MorawetzIntegrationW` is not trivially true -/
theorem morawetzW_not_neg {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) :
    ¬ ∀ (ψ : (Fin 4 → ℝ) → ℝ) (T : ℝ), ContDiff ℝ 2 ψ → 0 ≤ T →
      (∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) → A * pdi (pdi ψ 0) 0 z = B * slap ψ z) →
      (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t ∈ Ioo (-1) (T + 1), ∀ y, y ∉ Ks → ψ (emb t y) = 0) →
      ∫ t in (0 : ℝ)..T, ∫ y, bulk A B (aN R) (bN R) ψ (emb t y) ≤
        (-1) * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ 0 := by
  intro h
  obtain ⟨h1, h2, h3⟩ := witness_mem hA hB
  have := h _ 0 h1 le_rfl h2 h3
  rw [intervalIntegral.integral_same] at this
  linarith [witness_energy_pos hA hB]

end ELV1.D3
