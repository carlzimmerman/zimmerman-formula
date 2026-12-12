import ELV1.Witness6

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

theorem morawetzW_bound_control {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (ψ : (Fin 4 → ℝ) → ℝ) (T : ℝ)
    (hψ : ContDiff ℝ 2 ψ) (hT : 0 ≤ T)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) → A * pdi (pdi ψ 0) 0 z = B * slap ψ z)
    (hsupp : ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t ∈ Ioo (-1) (T + 1), ∀ y, y ∉ Ks → ψ (emb t y) = 0) :
    ∫ t in (0 : ℝ)..T, ∫ y, bulk A B (aN R) (bN R) ψ (emb t y) ≤
      2 * max 2 (5 * A / B) * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ 0 := by
  obtain ⟨Ks, hKs, hsl⟩ := hsupp
  set I : Set ℝ := Ioo (-1) (T + 1) with hIdef
  have hI : IsOpen I := isOpen_Ioo
  have hψS : SuppKI I Ks ψ := suppKI_of_slices hsl
  have hTI : Icc 0 T ⊆ I := fun t ht => ⟨by linarith [ht.1], by linarith [ht.2]⟩
  have h0I : (0 : ℝ) ∈ I := hTI ⟨le_rfl, hT⟩
  have hTI' : T ∈ I := hTI ⟨hT, le_rfl⟩
  have hIoc : Ioc 0 T ⊆ I := fun t ht => hTI ⟨ht.1.le, ht.2⟩
  set κ := max 2 (5 * A / B) with hκdef
  set E := energy (fun _ => A) (fun i j _ => if i = j then B else (0 : ℝ)) ψ with hEdef
  have hκ : 0 ≤ κ := le_trans (by norm_num) (le_max_left _ _)
  have hE0 : 0 ≤ E 0 := energy_nonneg (fun _ => hA.le) (km1_psd B hB.le) 0
  have hET : E T = E 0 := km1_energy_conservedW hψ hwave hKs hψS T hTI' 0 h0I
  set ε : ℕ → ℝ := fun n => 1 / ((n : ℝ) + 1) with hεdef
  have hεn : ∀ n, ε n ≠ 0 := fun n => by simp only [ε]; positivity
  -- Φ n: the slice integral over Ks (continuous in t everywhere; equal to the full integral on I)
  set Φ : ℕ → ℝ → ℝ := fun n t => ∫ y in Ks, bulk A B (aE R (ε n)) (bE R (ε n)) ψ (emb t y) with hΦdef
  have hbS : ∀ n, SuppKI I Ks (bulk A B (aE R (ε n)) (bE R (ε n)) ψ) := fun n => suppKI_bulk hI hKs hψS _ _
  have hΦeq : ∀ n, ∀ t ∈ I, Φ n t = ∫ y, bulk A B (aE R (ε n)) (bE R (ε n)) ψ (emb t y) := fun n t ht =>
    sliceInt_eq_K (hbS n) ht
  have hΦc : ∀ n, Continuous (Φ n) := fun n => continuous_sliceIntK hKs (continuous_bulkE hR (hεn n) hψ)
  have hΦnn : ∀ n t, 0 ≤ Φ n t := fun n t =>
    setIntegral_nonneg hKs.isClosed.measurableSet fun y _ => bulkE_nonneg hA hB hR ψ (qE_pos (hεn n) _)
  have hΦT : ∀ n, ∫ t in (0 : ℝ)..T, Φ n t ≤ 2 * κ * E 0 := by
    intro n
    have hcongr : ∫ t in (0 : ℝ)..T, Φ n t =
        ∫ t in (0 : ℝ)..T, ∫ y, bulk A B (aE R (ε n)) (bE R (ε n)) ψ (emb t y) :=
      intervalIntegral.integral_congr fun t ht => hΦeq n t (hTI (by rwa [uIcc_of_le hT] at ht))
    rw [hcongr, ftc_epsW A B hR (hεn n) hψ hI hwave hKs hψS hT hTI]
    have h0 := abs_le.1 (F_boundW hA hB hR (hεn n) hψ hI hKs hψS h0I)
    have h1 := abs_le.1 (F_boundW hA hB hR (hεn n) hψ hI hKs hψS hTI')
    rw [← hEdef, hET] at h1
    rw [← hEdef] at h0
    linarith [h0.2, h1.1]
  have hlin : ∀ n, ∫⁻ t in Ioc 0 T, ENNReal.ofReal (Φ n t) ≤ ENNReal.ofReal (2 * κ * E 0) := by
    intro n
    rw [← ofReal_integral_eq_lintegral_ofReal ((hΦc n).intervalIntegrable 0 T).1
      (ae_of_all _ (hΦnn n))]
    apply ENNReal.ofReal_le_ofReal
    rw [← intervalIntegral.integral_of_le hT]
    exact hΦT n
  have hb0 : ∀ t, ∀ᵐ y : Fin 3 → ℝ, 0 ≤ bulk A B (aN R) (bN R) ψ (emb t y) := fun t => by
    filter_upwards [ae_ne_zero3] with y hy
    have hpos : 0 < rsq (emb t y) + (0 : ℝ) ^ 2 := by rw [rsq_emb]; simpa using sq3_pos hy
    rw [← aE_zero, ← bE_zero]
    exact bulkE_nonneg hA hB hR ψ hpos
  set L : ℝ → ENNReal := fun t => ∫⁻ y, ENNReal.ofReal (bulk A B (aN R) (bN R) ψ (emb t y)) with hLdef
  have hinner : ∀ t ∈ I, L t ≤ liminf (fun n => ENNReal.ofReal (Φ n t)) atTop := by
    intro t ht
    have hae : ∀ᵐ y : Fin 3 → ℝ, ENNReal.ofReal (bulk A B (aN R) (bN R) ψ (emb t y)) =
        liminf (fun n => ENNReal.ofReal (bulk A B (aE R (ε n)) (bE R (ε n)) ψ (emb t y))) atTop := by
      filter_upwards [ae_ne_zero3] with y hy
      have hpos : 0 < rsq (emb t y) := by rw [rsq_emb]; exact sq3_pos hy
      exact (((ENNReal.continuous_ofReal.tendsto _).comp (tendsto_bulk A B hR ψ hpos)).liminf_eq).symm
    calc L t = ∫⁻ y, liminf (fun n => ENNReal.ofReal (bulk A B (aE R (ε n)) (bE R (ε n)) ψ (emb t y)))
          atTop := lintegral_congr_ae hae
      _ ≤ liminf (fun n => ∫⁻ y, ENNReal.ofReal (bulk A B (aE R (ε n)) (bE R (ε n)) ψ (emb t y))) atTop :=
          lintegral_liminf_le fun n => ENNReal.measurable_ofReal.comp
            (continuous_slice (continuous_bulkE hR (hεn n) hψ) t).measurable
      _ = liminf (fun n => ENNReal.ofReal (Φ n t)) atTop := by
          congr 1; funext n
          rw [hΦeq n t ht, ofReal_integral_eq_lintegral_ofReal
            (integrable_sliceI hKs (continuous_bulkE hR (hεn n) hψ) (hbS n) ht)
            (ae_of_all _ fun y => bulkE_nonneg hA hB hR ψ (qE_pos (hεn n) _))]
  have hL : ∫⁻ t in Ioc 0 T, L t ≤ ENNReal.ofReal (2 * κ * E 0) :=
    calc ∫⁻ t in Ioc 0 T, L t ≤ ∫⁻ t in Ioc 0 T, liminf (fun n => ENNReal.ofReal (Φ n t)) atTop :=
          setLIntegral_mono' measurableSet_Ioc fun t ht => hinner t (hIoc ht)
      _ ≤ liminf (fun n => ∫⁻ t in Ioc 0 T, ENNReal.ofReal (Φ n t)) atTop :=
          lintegral_liminf_le fun n => ENNReal.measurable_ofReal.comp (hΦc n).measurable
      _ ≤ ENNReal.ofReal (2 * κ * E 0) := liminf_le_of_frequently_le' (Frequently.of_forall hlin)
  set g : ℝ → ℝ := fun t => ∫ y, bulk A B (aN R) (bN R) ψ (emb t y) with hgdef
  have hgnn : ∀ t, 0 ≤ g t := fun t => integral_nonneg_of_ae (hb0 t)
  have hgL : ∀ t, g t ≤ (L t).toReal := by
    intro t
    by_cases hm : AEStronglyMeasurable (fun y => bulk A B (aN R) (bN R) ψ (emb t y)) volume
    · exact (integral_eq_lintegral_of_nonneg_ae (hb0 t) hm).le
    · rw [show g t = 0 from integral_undef fun hi => hm hi.aestronglyMeasurable]
      exact ENNReal.toReal_nonneg
  have hgoal : ∫ t in (0 : ℝ)..T, g t ≤ 2 * κ * E 0 := by
    rw [intervalIntegral.integral_of_le hT]
    by_cases hm : AEStronglyMeasurable g (volume.restrict (Ioc 0 T))
    · rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hgnn) hm]
      apply ENNReal.toReal_le_of_le_ofReal (by positivity)
      calc ∫⁻ t in Ioc 0 T, ENNReal.ofReal (g t) ≤ ∫⁻ t in Ioc 0 T, L t :=
            lintegral_mono fun t => (ENNReal.ofReal_le_ofReal (hgL t)).trans ENNReal.ofReal_toReal_le
        _ ≤ _ := hL
    · rw [integral_undef fun hi => hm hi.aestronglyMeasurable]
      positivity
  exact hgoal

end ELV1.D3
