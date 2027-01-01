import LCC25_CornersPush

/-! LCC25, part 12: the net push and the no-go for energies with corners. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped NNReal

namespace CornerFields
variable {Ψ : V → ℝ} {U : Set V} {y : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 h0 : V}

/-- the shift goes to nil, from one side -/
theorem one_sided (h : CornerFields Ψ U y P ρ P0 h0) {χ : V → ℝ} {C : ℝ≥0} (hχ : LipschitzWith C χ)
    (hs : HasCompactSupport χ) (h0χ : ∀ x, 0 ≤ χ x) (h1χ : ∀ x, χ x ≤ 1) (v : V) :
    0 ≤ (∫ x, lineDeriv ℝ χ x (-v) * en Ψ y P P0 h0 x)
      + ∫ x, lineDeriv ℝ (uu y h0) x v * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x) := by
  obtain ⟨R, hR0, hR⟩ := nil_outside hs
  obtain ⟨Cu, hCu⟩ := h.lip_uu
  obtain ⟨Bp, hBp0, hBp⟩ := h.bound_P
  obtain ⟨Be, hBe0, hBe⟩ := h.bound_push
  have iw : Integrable fun x => ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x := by
    refine (h.charge.mul_bdd (c := 1) hχ.continuous.aestronglyMeasurable (ae_of_all _ fun x => ?_)).add
      (h.source_beside hχ hs).1
    rw [Real.norm_eq_abs, abs_of_nonneg (h0χ x)]; exact h1χ x
  have be : ∀ᵐ x, |en Ψ y P P0 h0 x| ≤ 3 * (Be * Bp) := by
    filter_upwards [h.en_bounds] with x hx
    refine hx.trans ((sum_le_sum fun k _ => mul_le_mul (hBe x k) (hBp x k) (abs_nonneg _) hBe0).trans (le_of_eq ?_))
    simp
  -- the partner energy, cut to a ball in which everything happens
  set S : Set V := Metric.closedBall 0 (R + ‖v‖) with hS
  set e' : V → ℝ := S.indicator (en Ψ y P P0 h0) with he'
  have ie : Integrable e' := by
    refine integrable_of_ball (B := 3 * (Be * Bp)) (R := R + ‖v‖)
      (h.measurable_en.indicator Metric.isClosed_closedBall.measurableSet).aestronglyMeasurable ?_ fun x hx => ?_
    · filter_upwards [be] with x hx
      by_cases hxS : x ∈ S
      · rw [he', indicator_of_mem hxS]; exact hx
      · rw [he', indicator_of_notMem hxS, abs_zero]; positivity
    · rw [he', indicator_of_notMem]; simpa [hS] using hx
  have l1 := hχ.integral_inv_smul_sub_mul_tendsto_integral_lineDeriv_mul (μ := volume) ie (-v)
  have l2 := hCu.integral_inv_smul_sub_mul_tendsto_integral_lineDeriv_mul (μ := volume) iw v
  have e1 : ∫ x, lineDeriv ℝ χ x (-v) * en Ψ y P P0 h0 x = ∫ x, lineDeriv ℝ χ x (-v) * e' x := by
    refine integral_congr_ae ?_
    filter_upwards [hχ.ae_differentiableAt (μ := volume)] with x hx
    by_cases hxS : x ∈ S
    · simp only [he', indicator_of_mem hxS]
    · have h1 : R < ‖x‖ := by
        have : R + ‖v‖ < ‖x‖ := by simpa [hS] using hxS
        linarith [norm_nonneg v]
      have h2 : lineDeriv ℝ χ x (-v) = 0 := by
        rw [hx.lineDeriv_eq_fderiv, apply_eq_sum]
        exact sum_eq_zero fun k _ => by rw [show fderiv ℝ χ x (Pi.single k 1) = D k χ x from rfl, (hR x h1).2 k, mul_zero]
      simp only [h2, zero_mul]
  rw [e1]
  refine ge_of_tendsto (l1.add l2) ?_
  filter_upwards [Ioc_mem_nhdsGT (show (0 : ℝ) < 1 from one_pos)] with t ht
  have key := h.shifted_picture hχ hs h0χ h1χ (t • v)
  have e2 : ∫ x, t⁻¹ • (χ (x + t • -v) - χ x) * e' x = t⁻¹ * ∫ x, (χ (x - t • v) - χ x) * en Ψ y P P0 h0 x := by
    rw [← integral_const_mul]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    simp only [smul_neg, ← sub_eq_add_neg, smul_eq_mul]
    by_cases hxS : x ∈ S
    · rw [he', indicator_of_mem hxS]; ring
    · have h1 : R + ‖v‖ < ‖x‖ := by simpa [hS] using hxS
      have h2 : R < ‖x‖ := by linarith [norm_nonneg v]
      have h3 : R < ‖x - t • v‖ := by
        have a1 : ‖t • v‖ ≤ ‖v‖ := by
          rw [norm_smul, Real.norm_of_nonneg ht.1.le]
          calc t * ‖v‖ ≤ 1 * ‖v‖ := by gcongr; exact ht.2
            _ = ‖v‖ := one_mul _
        have a2 := norm_sub_norm_le x (t • v)
        linarith
      rw [(hR x h2).1, (hR _ h3).1]; ring
  have e3 : ∫ x, t⁻¹ • (uu y h0 (x + t • v) - uu y h0 x) * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x)
      = t⁻¹ * ∫ x, (uu y h0 (x + t • v) - uu y h0 x) * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x) := by
    rw [← integral_const_mul]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only [smul_eq_mul]; ring)
  rw [e2, e3, ← mul_add]
  exact mul_nonneg (inv_nonneg.2 ht.1.le) key

/-- **T1 for energies with corners:** the divergence of the stress is charge times push, tested with a
cut-off. -/
theorem stress_weak (h : CornerFields Ψ U y P ρ P0 h0) {χ : V → ℝ} {C : ℝ≥0} (hχ : LipschitzWith C χ)
    (hs : HasCompactSupport χ) (h0χ : ∀ x, 0 ≤ χ x) (h1χ : ∀ x, χ x ≤ 1) (i : Fin 3) :
    ∫ x, (D i y x - h0 i) * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x) = ∫ x, D i χ x * en Ψ y P P0 h0 x := by
  have a1 := h.one_sided hχ hs h0χ h1χ (Pi.single i 1)
  have a2 := h.one_sided hχ hs h0χ h1χ (-Pi.single i 1)
  have dχ : ∀ᵐ x, lineDeriv ℝ χ x (-Pi.single i 1) = -D i χ x ∧ lineDeriv ℝ χ x (Pi.single i 1) = D i χ x := by
    filter_upwards [hχ.ae_differentiableAt (μ := volume)] with x hx
    rw [hx.lineDeriv_eq_fderiv, hx.lineDeriv_eq_fderiv, map_neg]; exact ⟨rfl, rfl⟩
  have du : ∀ᵐ x, lineDeriv ℝ (uu y h0) x (-Pi.single i 1) = -(D i y x - h0 i) ∧
      lineDeriv ℝ (uu y h0) x (Pi.single i 1) = D i y x - h0 i := by
    filter_upwards [h.ae_diff] with x hx
    have hd : DifferentiableAt ℝ (uu y h0) x := (hx.hasFDerivAt.fun_sub (hasFDerivAt_linear h0 x)).differentiableAt
    rw [hd.lineDeriv_eq_fderiv, hd.lineDeriv_eq_fderiv, map_neg, ← D_uu hx h0 i]; exact ⟨rfl, rfl⟩
  have b1 : ∫ x, lineDeriv ℝ χ x (-Pi.single i 1) * en Ψ y P P0 h0 x = -∫ x, D i χ x * en Ψ y P P0 h0 x := by
    rw [← integral_neg]; exact integral_congr_ae (dχ.mono fun x hx => by simp only [hx.1]; ring)
  have b2 : ∫ x, lineDeriv ℝ χ x (- -Pi.single i 1) * en Ψ y P P0 h0 x = ∫ x, D i χ x * en Ψ y P P0 h0 x := by
    exact integral_congr_ae (dχ.mono fun x hx => by simp only [neg_neg, hx.2])
  have b3 : ∫ x, lineDeriv ℝ (uu y h0) x (Pi.single i 1) * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x)
      = ∫ x, (D i y x - h0 i) * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x) :=
    integral_congr_ae (du.mono fun x hx => by simp only [hx.2])
  have b4 : ∫ x, lineDeriv ℝ (uu y h0) x (-Pi.single i 1) * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x)
      = -∫ x, (D i y x - h0 i) * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x) := by
    rw [← integral_neg]; exact integral_congr_ae (du.mono fun x hx => by simp only [hx.1]; ring)
  rw [b1, b3] at a1
  rw [b2, b4] at a2
  linarith

theorem integrable_beside (h : CornerFields Ψ U y P ρ P0 h0) (i : Fin 3) :
    Integrable fun x => ρ x * (D i y x - h0 i) := by
  obtain ⟨Be, _, hBe⟩ := h.bound_push
  exact h.charge.mul_bdd (c := Be) ((measurable_D i y).sub_const _).aestronglyMeasurable
    (ae_of_all _ fun x => hBe x i)

theorem integrable_push (h : CornerFields Ψ U y P ρ P0 h0) (i : Fin 3) : Integrable fun x => ρ x * D i y x := by
  have := (h.integrable_beside i).add (h.charge.mul_const (h0 i))
  refine this.congr (ae_of_all _ fun x => ?_)
  simp only [Pi.add_apply]; ring

end CornerFields

namespace CornerSetting
variable {Ψ : V → ℝ} {U : Set V} {y : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 h0 : V} {K : ℝ}

theorem K_nonneg (h : CornerSetting Ψ U y P ρ P0 h0 K) : 0 ≤ K := by
  have h1 := (norm_nonneg _).trans (h.far (fun _ => 1) (by rw [pi_norm_const]; simp))
  have h2 : ‖(fun _ => 1 : V)‖ = 1 := by rw [pi_norm_const]; simp
  rw [h2] at h1; simpa using h1

/-- the push on the charge within about `L` is small once `L` is large -/
theorem cut_small (h : CornerSetting Ψ U y P ρ P0 h0 K) (i : Fin 3) {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ L : ℝ in atTop, |∫ x, ρ x * (D i y x - h0 i) * cut L x| ≤ 384 * (ε * K) := by
  obtain ⟨R, hR⟩ := h.far_push ε hε
  have hK := h.K_nonneg
  filter_upwards [eventually_ge_atTop (max R 1)] with L hLR
  have hL1 : 1 ≤ L := (le_max_right _ _).trans hLR
  have hL : 0 < L := by linarith
  have hχ := lipschitz_cut hL
  have hs := support_cut hL
  obtain ⟨Be, hBe0, hBe⟩ := h.bound_push
  have w := h.stress_weak hχ hs (cut_nonneg L) (cut_le_one L) i
  have i1 : Integrable fun x => ρ x * (D i y x - h0 i) * cut L x :=
    (h.integrable_beside i).mul_bdd (c := 1) hχ.continuous.aestronglyMeasurable (ae_of_all _ fun x => by
      rw [Real.norm_eq_abs, abs_of_nonneg (cut_nonneg L x)]; exact cut_le_one L x)
  have i2 : Integrable fun x => (D i y x - h0 i) * ∑ k, (P x k - P0 k) * D k (cut L) x :=
    (h.source_beside hχ hs).1.bdd_mul (c := Be) ((measurable_D i y).sub_const _).aestronglyMeasurable
      (ae_of_all _ fun x => hBe x i)
  have e : ∫ x, ρ x * (D i y x - h0 i) * cut L x
      = (∫ x, D i (cut L) x * en Ψ y P P0 h0 x) - ∫ x, (D i y x - h0 i) * ∑ k, (P x k - P0 k) * D k (cut L) x := by
    rw [← w, eq_sub_iff_add_eq, ← integral_add i1 i2]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
  -- the slopes of the cut-off are at most `1/L`, and nil but between `L` and `2L`
  have dc (k : Fin 3) (x : V) : |D k (cut L) x| ≤ L⁻¹ := abs_D_le hχ k x
  have vol : (volume : Measure V).real (Metric.closedBall 0 (2 * L)) = 64 * L ^ 3 := by
    rw [measureReal_def, Real.volume_pi_closedBall _ (by positivity), ENNReal.toReal_ofReal (by positivity)]
    simp; ring
  have pb {x : V} (hx : L ≤ ‖x‖) (k : Fin 3) : |P x k - P0 k| ≤ K / L ^ 2 := by
    refine (norm_le_pi_norm (P x - P0) k).trans ((h.far x (hL1.trans hx)).trans ?_)
    gcongr
  have small (f : V → ℝ) (hf : ∀ᵐ x, L ≤ ‖x‖ → |f x| ≤ 3 * (ε * (K / L ^ 2)) * L⁻¹)
      (hin : ∀ x, ‖x‖ < L → f x = 0) (hout : ∀ x, 2 * L < ‖x‖ → f x = 0) : |∫ x, f x| ≤ 192 * (ε * K) := by
    have h1 : ∫ x, f x = ∫ x in Metric.closedBall 0 (2 * L), f x := by
      refine (setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => hout x ?_).symm
      simpa using hx
    rw [h1, ← Real.norm_eq_abs]
    refine (norm_setIntegral_le_of_norm_le_const_ae (C := 3 * (ε * (K / L ^ 2)) * L⁻¹)
      (isCompact_closedBall _ _).measure_lt_top (ae_restrict_of_ae ?_)).trans (le_of_eq ?_)
    · filter_upwards [hf] with x hx
      rcases lt_or_ge ‖x‖ L with hl | hl
      · rw [hin x hl, norm_zero]; positivity
      · exact hx hl
    · rw [vol]; field_simp; ring
  have s1 : |∫ x, D i (cut L) x * en Ψ y P P0 h0 x| ≤ 192 * (ε * K) := by
    refine small _ ?_ (fun x hx => by rw [D_cut_in hL hx, zero_mul]) (fun x hx => by rw [D_cut_out hL hx, zero_mul])
    filter_upwards [hR, h.en_bounds] with x h1 h2 hx
    have h3 := h1 ((le_max_left _ _).trans (hLR.trans hx))
    have h4 : |en Ψ y P P0 h0 x| ≤ 3 * (ε * (K / L ^ 2)) := by
      refine h2.trans ((sum_le_sum fun k _ => mul_le_mul (h3 k) (pb hx k) (abs_nonneg _) hε.le).trans (le_of_eq ?_))
      simp
    rw [abs_mul, mul_comm]
    exact mul_le_mul h4 (dc i x) (abs_nonneg _) (by positivity)
  have s2 : |∫ x, (D i y x - h0 i) * ∑ k, (P x k - P0 k) * D k (cut L) x| ≤ 192 * (ε * K) := by
    refine small _ ?_ (fun x hx => by simp [D_cut_in hL hx]) (fun x hx => by simp [D_cut_out hL hx])
    filter_upwards [hR] with x h1 hx
    have h3 := h1 ((le_max_left _ _).trans (hLR.trans hx)) i
    have h4 : |∑ k, (P x k - P0 k) * D k (cut L) x| ≤ 3 * (K / L ^ 2 * L⁻¹) := by
      refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum (g := fun _ => K / L ^ 2 * L⁻¹) fun k _ => ?_).trans
        (le_of_eq (by rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num)))
      rw [abs_mul]; exact mul_le_mul (pb hx k) (dc k x) (abs_nonneg _) (by positivity)
    rw [abs_mul]
    calc _ ≤ ε * (3 * (K / L ^ 2 * L⁻¹)) := mul_le_mul h3 h4 (abs_nonneg _) hε.le
      _ = 3 * (ε * (K / L ^ 2)) * L⁻¹ := by ring
  rw [e]
  refine (abs_sub _ _).trans ((add_le_add s1 s2).trans (le_of_eq (by ring)))

end CornerSetting

/-- **T3 with corners (T8 b).** For every energy that lies above its planes, with corners and flat parts
as it likes, a push and a charge that may jump: the whole push on the satellite is its charge times the
host's push. -/
theorem net_push_corners {Ψ : V → ℝ} {U : Set V} {y : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 h0 : V} {K : ℝ}
    (h : CornerSetting Ψ U y P ρ P0 h0 K) (i : Fin 3) :
    ∫ x, ρ x * D i y x = h0 i * ∫ x, ρ x := by
  have hK := h.K_nonneg
  have lim : Tendsto (fun L : ℝ => ∫ x, ρ x * (D i y x - h0 i) * cut L x) atTop
      (𝓝 (∫ x, ρ x * (D i y x - h0 i))) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun x => |ρ x * (D i y x - h0 i)|) ?_ ?_
      (h.integrable_beside i).abs ?_
    · filter_upwards [eventually_gt_atTop 0] with L hL
      exact (h.integrable_beside i).aestronglyMeasurable.mul (lipschitz_cut hL).continuous.aestronglyMeasurable
    · refine Eventually.of_forall fun L => ae_of_all _ fun x => ?_
      rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (cut_nonneg L x)]
      exact mul_le_of_le_one_right (abs_nonneg _) (cut_le_one L x)
    · refine ae_of_all _ fun x => tendsto_const_nhds.congr' ?_
      filter_upwards [eventually_ge_atTop (max ‖x‖ 1)] with L hL
      rw [cut_in (by linarith [le_max_right ‖x‖ 1]) ((le_max_left _ _).trans hL), mul_one]
  have key : ∀ ε > 0, |∫ x, ρ x * (D i y x - h0 i)| ≤ 384 * (ε * K) := fun ε hε =>
    le_of_tendsto lim.abs (h.cut_small i hε)
  have z : ∫ x, ρ x * (D i y x - h0 i) = 0 := by
    by_contra hne
    have h1 := abs_pos.2 hne
    have h2 := key (|∫ x, ρ x * (D i y x - h0 i)| / (768 * (K + 1))) (by positivity)
    have h3 : 384 * (|∫ x, ρ x * (D i y x - h0 i)| / (768 * (K + 1)) * K)
        = |∫ x, ρ x * (D i y x - h0 i)| / 2 * (K / (K + 1)) := by field_simp; ring
    have h4 : K / (K + 1) ≤ 1 := (div_le_one (by linarith)).2 (by linarith)
    rw [h3] at h2
    nlinarith [mul_le_mul_of_nonneg_left h4 (show 0 ≤ |∫ x, ρ x * (D i y x - h0 i)| / 2 by positivity)]
  have h3 : ∫ x, ρ x * (D i y x - h0 i) = (∫ x, ρ x * D i y x) - ∫ x, ρ x * h0 i := by
    rw [← integral_sub (h.integrable_push i) (h.charge.mul_const _)]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
  rw [h3, integral_mul_const, sub_eq_zero] at z
  rw [z, mul_comm]

/-- **T4 with corners.** The same as `no_shared_push`, for EVERY energy that lies above its planes. -/
theorem no_shared_push_corners (g0 : V) :
    ∀ (Ψ : V → ℝ) (U : Set V) (y : V → ℝ) (P : V → V) (ρ : V → ℝ) (P0 h0 : V) (K : ℝ),
      CornerSetting Ψ U y P ρ P0 h0 K → 0 < ∫ x, ρ x → (∀ i, g0 i + h0 i = 0) →
      (∀ i, ∫ x, ρ x * (g0 i + D i y x) = 0) ∧
      ∀ (m : ℝ) (F : V), 0 < m →
        let q := ∫ x, ρ x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => ((∫ x, ρ x * (g0 i + D i y x)) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
        (len F / m < len g0 * (q / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (m / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = m * g0 i := by
  intro Ψ U y P ρ P0 h0 K h hq rest
  have nil (i : Fin 3) : ∫ x, ρ x * (g0 i + D i y x) = 0 := by
    have h1 : ∫ x, ρ x * (g0 i + D i y x) = (∫ x, ρ x * g0 i) + ∫ x, ρ x * D i y x := by
      rw [← integral_add (h.charge.mul_const _) (h.integrable_push i)]
      exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
    rw [h1, net_push_corners h i, integral_mul_const]
    linear_combination (∫ x, ρ x) * rest i
  exact ⟨nil, fun m F hm => falls (N := fun i => ∫ x, ρ x * (g0 i + D i y x)) hm hq F nil⟩

end LCC25
#print axioms LCC25.CornerFields.one_sided
#print axioms LCC25.CornerFields.stress_weak
#print axioms LCC25.CornerSetting.cut_small
#print axioms LCC25.net_push_corners
#print axioms LCC25.no_shared_push_corners
