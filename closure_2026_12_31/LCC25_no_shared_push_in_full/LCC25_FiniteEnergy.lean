import LCC25_CornersEnd

/-! LCC25, part 13: no fall-off has to be assumed. It is enough that the satellite's own field has finite
energy: its own push times its own flux can be added up over all space. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped NNReal

/-- **Beyond the plan: finite energy instead of a fall-off.** The satellite's own push (beside the host's)
times its own flux is integrable. Nothing else is asked about what happens far out. -/
theorem net_push_finite_energy {Ψ : V → ℝ} {U : Set V} {y : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 h0 : V}
    (h : CornerFields Ψ U y P ρ P0 h0)
    (own : Integrable fun x => ‖fun k => D k y x - h0 k‖ * ‖P x - P0‖) (i : Fin 3) :
    ∫ x, ρ x * D i y x = h0 i * ∫ x, ρ x := by
  set w : V → ℝ := fun x => ‖fun k => D k y x - h0 k‖ * ‖P x - P0‖ with hw
  set E : ℝ := ∫ x, w x with hE
  have w0 (x : V) : 0 ≤ w x := by positivity
  have hk (x : V) (k : Fin 3) : |D k y x - h0 k| ≤ ‖fun k => D k y x - h0 k‖ :=
    norm_le_pi_norm (fun k => D k y x - h0 k) k
  have pk (x : V) (k : Fin 3) : |P x k - P0 k| ≤ ‖P x - P0‖ := norm_le_pi_norm (P x - P0) k
  obtain ⟨Be, hBe0, hBe⟩ := h.bound_push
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
  have key : ∀ᶠ L : ℝ in atTop, |∫ x, ρ x * (D i y x - h0 i) * cut L x| ≤ 6 * E * L⁻¹ := by
    filter_upwards [eventually_gt_atTop 0] with L hL
    have hχ := lipschitz_cut hL
    have hs := support_cut hL
    have dc (k : Fin 3) (x : V) : |D k (cut L) x| ≤ L⁻¹ := abs_D_le hχ k x
    have e := h.stress_weak hχ hs (cut_nonneg L) (cut_le_one L) i
    have i1 : Integrable fun x => ρ x * (D i y x - h0 i) * cut L x :=
      (h.integrable_beside i).mul_bdd (c := 1) hχ.continuous.aestronglyMeasurable (ae_of_all _ fun x => by
        rw [Real.norm_eq_abs, abs_of_nonneg (cut_nonneg L x)]; exact cut_le_one L x)
    have i2 : Integrable fun x => (D i y x - h0 i) * ∑ k, (P x k - P0 k) * D k (cut L) x :=
      (h.source_beside hχ hs).1.bdd_mul (c := Be) ((measurable_D i y).sub_const _).aestronglyMeasurable
        (ae_of_all _ fun x => hBe x i)
    have e' : ∫ x, ρ x * (D i y x - h0 i) * cut L x
        = (∫ x, D i (cut L) x * en Ψ y P P0 h0 x) - ∫ x, (D i y x - h0 i) * ∑ k, (P x k - P0 k) * D k (cut L) x := by
      rw [← e, eq_sub_iff_add_eq, ← integral_add i1 i2]
      exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
    have iw : Integrable fun x => 3 * L⁻¹ * w x := own.const_mul _
    have s1 : |∫ x, D i (cut L) x * en Ψ y P P0 h0 x| ≤ 3 * L⁻¹ * E := by
      rw [← Real.norm_eq_abs, hE, ← integral_const_mul]
      refine norm_integral_le_of_norm_le iw ?_
      filter_upwards [h.en_bounds] with x hx
      have h4 : |en Ψ y P P0 h0 x| ≤ 3 * w x := by
        refine hx.trans ((sum_le_sum (g := fun _ => w x) fun k _ =>
          mul_le_mul (hk x k) (pk x k) (abs_nonneg _) (norm_nonneg _)).trans (le_of_eq ?_))
        rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num
      rw [Real.norm_eq_abs, abs_mul]
      calc _ ≤ L⁻¹ * (3 * w x) := mul_le_mul (dc i x) h4 (abs_nonneg _) (inv_pos.2 hL).le
        _ = 3 * L⁻¹ * w x := by ring
    have s2 : |∫ x, (D i y x - h0 i) * ∑ k, (P x k - P0 k) * D k (cut L) x| ≤ 3 * L⁻¹ * E := by
      rw [← Real.norm_eq_abs, hE, ← integral_const_mul]
      refine norm_integral_le_of_norm_le iw (ae_of_all _ fun x => ?_)
      have h4 : |∑ k, (P x k - P0 k) * D k (cut L) x| ≤ 3 * (‖P x - P0‖ * L⁻¹) := by
        refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum (g := fun _ => ‖P x - P0‖ * L⁻¹) fun k _ => ?_).trans
          (le_of_eq (by rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num)))
        rw [abs_mul]; exact mul_le_mul (pk x k) (dc k x) (abs_nonneg _) (norm_nonneg _)
      rw [Real.norm_eq_abs, abs_mul]
      calc _ ≤ ‖fun k => D k y x - h0 k‖ * (3 * (‖P x - P0‖ * L⁻¹)) :=
            mul_le_mul (hk x i) h4 (abs_nonneg _) (norm_nonneg _)
        _ = 3 * L⁻¹ * w x := by rw [hw]; ring
    rw [e']
    exact (abs_sub _ _).trans ((add_le_add s1 s2).trans (le_of_eq (by ring)))
  have z : ∫ x, ρ x * (D i y x - h0 i) = 0 := by
    have l0 : Tendsto (fun L : ℝ => 6 * E * L⁻¹) atTop (𝓝 0) := by
      simpa using tendsto_inv_atTop_zero.const_mul (6 * E)
    exact abs_nonpos_iff.1 (le_of_tendsto_of_tendsto lim.abs l0 key)
  have h3 : ∫ x, ρ x * (D i y x - h0 i) = (∫ x, ρ x * D i y x) - ∫ x, ρ x * h0 i := by
    rw [← integral_sub (h.integrable_push i) (h.charge.mul_const _)]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
  rw [h3, integral_mul_const, sub_eq_zero] at z
  rw [z, mul_comm]

/-- **No shared push, for every energy that lies above its planes, corners or not, and a satellite whose
own field has finite energy.** -/
theorem no_shared_push_finite_energy (g0 : V) :
    ∀ (Ψ : V → ℝ) (U : Set V) (y : V → ℝ) (P : V → V) (ρ : V → ℝ) (P0 h0 : V),
      CornerFields Ψ U y P ρ P0 h0 → (Integrable fun x => ‖fun k => D k y x - h0 k‖ * ‖P x - P0‖) →
      0 < ∫ x, ρ x → (∀ i, g0 i + h0 i = 0) →
      (∀ i, ∫ x, ρ x * (g0 i + D i y x) = 0) ∧
      ∀ (m : ℝ) (F : V), 0 < m →
        let q := ∫ x, ρ x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => ((∫ x, ρ x * (g0 i + D i y x)) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
        (len F / m < len g0 * (q / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (m / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = m * g0 i := by
  intro Ψ U y P ρ P0 h0 h own hq rest
  have nil (i : Fin 3) : ∫ x, ρ x * (g0 i + D i y x) = 0 := by
    have h1 : ∫ x, ρ x * (g0 i + D i y x) = (∫ x, ρ x * g0 i) + ∫ x, ρ x * D i y x := by
      rw [← integral_add (h.charge.mul_const _) (h.integrable_push i)]
      exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
    rw [h1, net_push_finite_energy h own i, integral_mul_const]
    linear_combination (∫ x, ρ x) * rest i
  exact ⟨nil, fun m F hm => falls (N := fun i => ∫ x, ρ x * (g0 i + D i y x)) hm hq F nil⟩

end LCC25
#print axioms LCC25.net_push_finite_energy
#print axioms LCC25.no_shared_push_finite_energy
