import QW5EF_Ptwise

/-!
# QW5EF_Bound — the O(|x|) flux bound and the vanishing of the slice derivative's integral (F3, F6)

Lane QW5_ELV1_FINISH, wave 2026-12-12. Criteria: `FROZEN_CRITERIA.md`. Information only: this
adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The three interface facts F3 consumes (F6 of the criteria):

* `contDiffAt_ecur_gal` — the current `ecur GALift ψ j` is C^1 at every off-centre spacetime point
  (the medium is C² there, C-c ii; ψ is C²);
* `continuous_ecur_gal_slice`, `contDiffAt_ecur_gal_slice` — its slice `y ↦ ecur GALift ψ j (emb t y)`
  is continuous everywhere and C^1 off the spatial centre;
* `ecur_gal_slice_bound` — the current is O(|x|) at the centre with ONE constant over the window:
  `|ecur GALift ψ j (emb t y)| <= C sqrt (sq3 y)`, from the medium's O(|x|) bound C-c iii and
  compactness of the spacetime window Icc (-1) (T+1) x Ks.

Then F3 `energy_flux_integral_zero`: the integral over R^3 of the formal time derivative of the
energy density along the slice vanishes. It is QW4's excision lemma `flux_integral_zero` applied with
the current `c j = ecur GALift ψ j ∘ emb t0` and `g = dEdt A GALift ψ ∘ emb t0`; the a.e. divergence
identity is F2 (`pdi_eDen_eq_dEdt`) composed with the record's `local_conservation`, and the two
quantities `pdi GALift 0`, `pdi ψ 0` are handled exactly as the record does (`GalG` needs no
differentiability at the centre: the bound C-c iii is all the argument uses).
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF

open ELV1.D3

set_option linter.unusedVariables false

/-! ## F6: the interface facts -/

/-- the current is C^1 at every off-centre spacetime point -/
theorem contDiffAt_ecur_gal {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) {z : Fin 4 → ℝ} (hz : Fin.tail z ≠ 0)
    (j : Fin 3) : ContDiffAt ℝ 1 (ecur (QW4EC.GALift a0 k R0) ψ j) z := by
  have hp : ∀ μ : Fin 4, ContDiffAt ℝ 1 (pdi ψ μ) z := fun μ => (contDiff_pdi hψ μ).contDiffAt
  have hG : ∀ i j' : Fin 3, ContDiffAt ℝ 1 (QW4EC.GALift a0 k R0 i j') z := fun i j' =>
    (QW4EC.GALift_contDiffAt ha hk hR0 i j' hz).of_le (by norm_num)
  have hgf : ContDiffAt ℝ 1 (gflux (QW4EC.GALift a0 k R0) ψ j) z := by
    unfold gflux
    exact ContDiffAt.sum fun i _ => (hG j i).mul (hp i.succ)
  unfold ecur
  exact (hp 0).mul hgf

/-- the current's slice is C^1 off the spatial centre -/
theorem contDiffAt_ecur_gal_slice {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (t : ℝ) (j : Fin 3) {y : Fin 3 → ℝ}
    (hy : y ≠ 0) : ContDiffAt ℝ 1 (fun y => ecur (QW4EC.GALift a0 k R0) ψ j (emb t y)) y := by
  have hz : Fin.tail (emb t y) ≠ 0 := by simpa [emb] using hy
  exact ContDiffAt.comp y (contDiffAt_ecur_gal ha hk hR0 hψ hz j)
    ((contDiff_emb t).contDiffAt.of_le (by norm_num))

/-- the current's slice is continuous everywhere (the centre included) -/
theorem continuous_ecur_gal_slice {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (t : ℝ) (j : Fin 3) :
    Continuous (fun y => ecur (QW4EC.GALift a0 k R0) ψ j (emb t y)) := by
  have hp : ∀ μ : Fin 4, Continuous (pdi ψ μ) := fun μ => continuous_pdi (hψ.of_le (by norm_num)) μ
  have hG : ∀ i j' : Fin 3, Continuous (QW4EC.GALift a0 k R0 i j') := fun i j' =>
    QW4EC.continuous_GALift ha hR0 i j'
  have hgf : Continuous (gflux (QW4EC.GALift a0 k R0) ψ j) := by
    unfold gflux
    exact continuous_finsetSum _ fun i _ => (hG j i).mul (hp i.succ)
  have hec : Continuous (ecur (QW4EC.GALift a0 k R0) ψ j) := by
    unfold ecur
    exact (hp 0).mul hgf
  exact hec.comp (contDiff_emb t).continuous

/-- F6: THE O(|x|) FLUX BOUND, one constant over the whole window -/
theorem ecur_gal_slice_bound {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    {T : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks)
    (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ (t : ℝ), t ∈ Ioo (-1) (T + 1) → ∀ (j : Fin 3) (y : Fin 3 → ℝ),
      |ecur (QW4EC.GALift a0 k R0) ψ j (emb t y)| ≤ C * Real.sqrt (sq3 y) := by
  have hp1 : ∀ μ : Fin 4, ContDiff ℝ 1 (pdi ψ μ) := contDiff_pdi hψ
  have hpS : ∀ μ : Fin 4, SuppKI (Ioo (-1) (T + 1)) Ks (pdi ψ μ) := fun μ =>
    hS.pdi isOpen_Ioo hKs μ
  -- the compact spacetime window
  set Q : Set (Fin 4 → ℝ) :=
    (fun q : ℝ × (Fin 3 → ℝ) => emb q.1 q.2) '' (Set.Icc (-1) (T + 1) ×ˢ Ks) with hQ
  have hQc : IsCompact Q := (isCompact_Icc.prod hKs).image continuous_emb2
  have hQcont : ContinuousOn (fun z : Fin 4 → ℝ => ∑ μ : Fin 4, |pdi ψ μ z|) Q :=
    continuousOn_finset_sum _ fun μ _ => ((hp1 μ).continuous.abs).continuousOn
  obtain ⟨B0, hB0⟩ := hQc.exists_bound_of_continuousOn hQcont
  have hB : ∀ z ∈ Q, ∀ μ : Fin 4, |pdi ψ μ z| ≤ max B0 0 := by
    intro z hz μ
    have h1 : ‖∑ μ : Fin 4, |pdi ψ μ z|‖ ≤ B0 := hB0 z hz
    rw [Real.norm_eq_abs, abs_of_nonneg (Finset.sum_nonneg fun _ _ => abs_nonneg _)] at h1
    have h2 : |pdi ψ μ z| ≤ ∑ μ : Fin 4, |pdi ψ μ z| :=
      Finset.single_le_sum (f := fun μ => |pdi ψ μ z|) (fun _ _ => abs_nonneg _)
        (Finset.mem_univ μ)
    exact h2.trans (h1.trans (le_max_left _ _))
  have hmem : ∀ t ∈ Ioo (-1) (T + 1), ∀ y ∈ Ks, emb t y ∈ Q := fun t ht y hy =>
    ⟨(t, y), ⟨⟨le_of_lt ht.1, le_of_lt ht.2⟩, hy⟩, rfl⟩
  refine ⟨3 * (2 * k * max B0 0 * max B0 0 / (a0 * R0 ^ 2)), by positivity, ?_⟩
  intro t ht j y
  by_cases hy : y ∈ Ks
  · have hzmem := hmem t ht y hy
    have hBz : ∀ μ : Fin 4, |pdi ψ μ (emb t y)| ≤ max B0 0 := fun μ => hB _ hzmem μ
    have hG : ∀ i : Fin 3, |QW4EC.GALift a0 k R0 j i (emb t y)| ≤
        2 * k * Real.sqrt (sq3 y) / (a0 * R0 ^ 2) := fun i => by
      rw [QW4EC.GALift_emb]
      exact QW4EC.galG_bound ha hk hR0 j i y
    calc |ecur (QW4EC.GALift a0 k R0) ψ j (emb t y)|
        = |pdi ψ 0 (emb t y)| * |gflux (QW4EC.GALift a0 k R0) ψ j (emb t y)| := by
          unfold ecur
          rw [abs_mul]
      _ ≤ max B0 0 * ∑ i : Fin 3, (2 * k * Real.sqrt (sq3 y) / (a0 * R0 ^ 2)) * max B0 0 := by
          refine mul_le_mul (hBz 0) ?_ (abs_nonneg _) (by positivity)
          calc |gflux (QW4EC.GALift a0 k R0) ψ j (emb t y)|
              = |∑ i : Fin 3, QW4EC.GALift a0 k R0 j i (emb t y) * pdi ψ i.succ (emb t y)| := rfl
            _ ≤ ∑ i : Fin 3, |QW4EC.GALift a0 k R0 j i (emb t y) * pdi ψ i.succ (emb t y)| :=
                Finset.abs_sum_le_sum_abs _ _
            _ ≤ ∑ i : Fin 3, (2 * k * Real.sqrt (sq3 y) / (a0 * R0 ^ 2)) * max B0 0 :=
                Finset.sum_le_sum fun i _ => by
                  rw [abs_mul]
                  exact mul_le_mul (hG i) (hBz i.succ) (abs_nonneg _) (by positivity)
      _ = 3 * (2 * k * max B0 0 * max B0 0 / (a0 * R0 ^ 2)) * Real.sqrt (sq3 y) := by
          rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
          push_cast
          ring
  · have hzero : ecur (QW4EC.GALift a0 k R0) ψ j (emb t y) = 0 := by
      have h0 : pdi ψ 0 (emb t y) = 0 := (hpS 0).emb ht hy
      have hi : ∀ i : Fin 3, pdi ψ i.succ (emb t y) = 0 := fun i => (hpS i.succ).emb ht hy
      unfold ecur gflux
      simp [h0, hi]
    rw [hzero, abs_zero]
    exact mul_nonneg (by positivity) (Real.sqrt_nonneg _)

/-- the formal time derivative along a slice is supported where ψ is -/
theorem dEdt_gal_slice_zero {a0 k R0 : ℝ} (A : ℝ) {T : ℝ} {ψ : (Fin 4 → ℝ) → ℝ}
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    {t : ℝ} (ht : t ∈ Ioo (-1) (T + 1)) {y : Fin 3 → ℝ} (hy : y ∉ Ks) :
    QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t y) = 0 := by
  have hI : IsOpen (Ioo (-1) (T + 1)) := isOpen_Ioo
  have hpS : ∀ μ : Fin 4, SuppKI (Ioo (-1) (T + 1)) Ks (pdi ψ μ) := fun μ => hS.pdi hI hKs μ
  have h0 : pdi ψ 0 (emb t y) = 0 := (hpS 0).emb ht hy
  have hi : ∀ i : Fin 3, pdi ψ i.succ (emb t y) = 0 := fun i => (hpS i.succ).emb ht hy
  unfold QW4EC.dEdt
  simp [h0, hi]

/-- the formal time derivative along the slice is continuous -/
theorem continuous_dEdt_gal_slice {a0 k R0 : ℝ} (ha : 0 < a0) (hR0 : 0 < R0) (A : ℝ)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (t : ℝ) :
    Continuous (fun y => QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t y)) :=
  (QW4EC.continuous_dEdt (A := A) (G := QW4EC.GALift a0 k R0) (ψ := ψ) hψ
    (fun i j => QW4EC.continuous_GALift ha hR0 i j)).comp (contDiff_emb t).continuous

/-! ## F3: the slice derivative's integral vanishes -/

/-- F3: THE SLICE DERIVATIVE INTEGRATES TO ZERO. The current is O(|x|) at the centre (C-c iii), its
    divergence is the time derivative a.e. in y (F2 + `local_conservation`), and QW4's excision lemma
    `flux_integral_zero` kills the divergence integral. -/
theorem energy_flux_integral_zero {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (A : ℝ) {T : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) → Fin.tail z ≠ 0 →
      A * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux (QW4EC.GALift a0 k R0) ψ j) j.succ z)
    {t0 : ℝ} (ht0 : t0 ∈ Ioo (-1) (T + 1)) :
    ∫ y, QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t0 y) = 0 := by
  have hI : IsOpen (Ioo (-1) (T + 1)) := isOpen_Ioo
  have hpS : ∀ μ : Fin 4, SuppKI (Ioo (-1) (T + 1)) Ks (pdi ψ μ) := fun μ => hS.pdi hI hKs μ
  obtain ⟨C, hC0, hC⟩ := ecur_gal_slice_bound ha hk hR0 hψ hKs hS
  -- the current's slice
  have hc : ∀ j : Fin 3, Continuous (fun y => ecur (QW4EC.GALift a0 k R0) ψ j (emb t0 y)) :=
    fun j => continuous_ecur_gal_slice ha hk hR0 hψ t0 j
  have hc1 : ∀ j : Fin 3, ∀ y : Fin 3 → ℝ, y ≠ 0 →
      ContDiffAt ℝ 1 (fun y => ecur (QW4EC.GALift a0 k R0) ψ j (emb t0 y)) y :=
    fun j y hy => contDiffAt_ecur_gal_slice ha hk hR0 hψ t0 j hy
  have hcsupp : ∀ j : Fin 3, ∀ y, y ∉ Ks → ecur (QW4EC.GALift a0 k R0) ψ j (emb t0 y) = 0 := by
    intro j y hy
    have h0 : pdi ψ 0 (emb t0 y) = 0 := (hpS 0).emb ht0 hy
    have hi : ∀ i : Fin 3, pdi ψ i.succ (emb t0 y) = 0 := fun i => (hpS i.succ).emb ht0 hy
    unfold ecur gflux
    simp [h0, hi]
  -- the integrand g: continuity, support, bound
  have hg : Continuous (fun y => QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t0 y)) :=
    continuous_dEdt_gal_slice ha hR0 A hψ t0
  have hgsupp : ∀ y, y ∉ Ks → QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t0 y) = 0 :=
    fun y hy => dEdt_gal_slice_zero A hKs hS ht0 hy
  obtain ⟨Cg0, hCg0'⟩ := hKs.exists_bound_of_continuousOn hg.continuousOn
  -- the a.e. divergence identity
  have hdiv : ∀ y : Fin 3 → ℝ, y ≠ 0 →
      QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t0 y) =
        ∑ j : Fin 3, pdi (fun y => ecur (QW4EC.GALift a0 k R0) ψ j (emb t0 y)) j y := by
    intro y hy
    have hz : Fin.tail (emb t0 y) ≠ 0 := by simpa [emb] using hy
    have hz0 : emb t0 y 0 ∈ Ioo (-1) (T + 1) := by simpa [emb] using ht0
    rw [← pdi_eDen_eq_dEdt ha hk hR0 A hψ hz]
    have hloc := local_conservation (K := fun _ => A) (G := QW4EC.GALift a0 k R0) (ψ := ψ)
      (x := emb t0 y) hψ.contDiffAt (differentiableAt_const A)
      (fun i j => QW4EC.GALift_differentiableAt ha hk hR0 i j hz) (pdi_const A 0)
      (fun i j => QW4EC.GALift_pdi_zero ha hk hR0 i j hz)
      (fun i j => QW4EC.GALift_comm ha hk hR0 i j _)
      (by simpa using hwave (emb t0 y) hz0 hz)
    rw [hloc]
    exact Finset.sum_congr rfl fun j _ =>
      (pdi_slice ((contDiffAt_ecur_gal ha hk hR0 hψ hz j).differentiableAt (by norm_num)) j).symm
  have key : ∫ y, QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t0 y) = 0 := by
    refine QW4EC.flux_integral_zero (c := fun j y => ecur (QW4EC.GALift a0 k R0) ψ j (emb t0 y))
      (g := fun y => QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t0 y)) (C := C) (Cg := max Cg0 0)
      hKs hc hc1 hcsupp hC0 ?_ hg hgsupp (le_max_right _ _) ?_ hdiv
    · intro j y
      exact hC t0 ht0 j y
    · intro y
      by_cases hy : y ∈ Ks
      · have h1 : ‖QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t0 y)‖ ≤ Cg0 := hCg0' y hy
        rw [Real.norm_eq_abs] at h1
        exact h1.trans (le_max_left _ _)
      · rw [hgsupp y hy, abs_zero]
        exact le_max_right _ _
  exact key

end QW5EF
