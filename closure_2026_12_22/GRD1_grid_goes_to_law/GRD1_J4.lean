import GRD1_J3

/-! GRD1, the join, file 4. Main theorems. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1
open PJ

theorem PJ.solver {K : SOB1.Coef} (hA : AbstractLimit K) (hD : Sampling) (hP : Poincare) (hW : WeightsL2 K) (hF : LatticeSolution K)
    (hN : SmoothState) (hI : SameWeakLimit) : SolverGoesToLawL2 K := by
  intro X Z hX hZ ρ hρ b hb
  obtain ⟨g0, e0, he0, hg0⟩ := exists_grids hX hZ
  obtain ⟨x, hx, hmin, huniq, hweak, -⟩ := limit_seq hA hD hP hW hN hI hX hZ hρ hb he0 hg0 fun n => exact_mass (g0 n) ρ (e0 n)
  set w0 := cl X Z hb.continuous
  set G0 := cl X Z (grad_continuous hb)
  have hAx : aqual K X Z ρ (w0 + x.1 : Lp ℝ 2 (mu X Z)) (G0 + x.2 : Lp (Ve 2) 2 (mu X Z)) = Ac K (hρ.toLp ρ) w0 G0 x :=
    aqual_eq K hρ (EventuallyEq.refl _ _) (EventuallyEq.refl _ _)
  refine ⟨(w0 + x.1 : Lp ℝ 2 (mu X Z)), (G0 + x.2 : Lp (Ve 2) 2 (mu X Z)),
    (potential_iff hb).2 ⟨x, hx, EventuallyEq.refl _ _, EventuallyEq.refl _ _⟩, fun w' G' h => ?_, fun w' G' h hle => ?_, fun φ hφ => ?_, fun ε hε => ?_⟩
  · obtain ⟨x', hx', h1, h2⟩ := (potential_iff hb).1 h
    rw [hAx, aqual_eq K hρ h1 h2]; exact hmin x' hx'
  · obtain ⟨x', hx', h1, h2⟩ := (potential_iff hb).1 h
    rw [hAx, aqual_eq K hρ h1 h2] at hle
    have := huniq x' hx' hle
    subst this
    exact ⟨h1, h2⟩
  · obtain ⟨h1, h2⟩ := hweak _ (T0_le (test_mem hφ))
    have hc : (fun t => inner ℝ (K.Df ((G0 + x.2 : Lp (Ve 2) 2 (mu X Z)) t)) (cl X Z (grad_continuous hφ.1) t)) =ᵐ[mu X Z]
        fun t => inner ℝ (K.Df ((G0 + x.2 : Lp (Ve 2) 2 (mu X Z)) t)) (grad φ t) := by
      filter_upwards [cl_ae (X := X) (Z := Z) (grad_continuous hφ.1)] with p hp
      rw [hp]
    refine ⟨(integrable_congr hc).1 h1, ?_⟩
    rw [← integral_congr_ae hc, ← inner_real_ae hρ.coeFn_toLp (cl_ae hφ.1.continuous)]
    exact eq_neg_of_add_eq_zero_left h2
  · by_contra H
    have H' : ∀ n : ℕ, ∃ g : Grid X Z, g.Fine (1 / ((n : ℝ) + 1)) ∧ ∃ M, g.MassL2 ρ M (1 / ((n : ℝ) + 1)) ∧ ∃ v,
        (∀ v', g.energy K b M v ≤ g.energy K b M v' + 1 / ((n : ℝ) + 1)) ∧
        ¬ (|g.energy K b M v - aqual K X Z ρ (w0 + x.1 : Lp ℝ 2 (mu X Z)) (G0 + x.2 : Lp (Ve 2) 2 (mu X Z))| ≤ ε ∧
          eLpNorm (fun p => g.pot v p - (w0 + x.1 : Lp ℝ 2 (mu X Z)) p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
          eLpNorm (fun p => g.fieldR b v p - (G0 + x.2 : Lp (Ve 2) 2 (mu X Z)) p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
          eLpNorm (fun p => g.fieldz b v p - (G0 + x.2 : Lp (Ve 2) 2 (mu X Z)) p) 2 (mu X Z) ≤ ENNReal.ofReal ε) := by
      intro n
      by_contra h
      exact H ⟨1 / ((n : ℝ) + 1), by positivity, fun g hg M hM => ⟨(hF X Z hX hZ g b M).1, (hF X Z hX hZ g b M).2, fun v hv =>
        by_contra fun h4 => h ⟨g, hg, M, hM, v, hv, h4⟩⟩⟩
    choose g hg M hM v hv hbad using H'
    have he : Tendsto (fun n : ℕ => 1 / ((n : ℝ) + 1)) atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
    obtain ⟨x', hx', hmin', -, -, hconv, -⟩ := limit_seq hA hD hP hW hN hI hX hZ hρ hb he hg hM
    have := huniq x' hx' (hmin' x hx)
    subst this
    obtain ⟨l1, l2, l3, l4⟩ := hconv v _ he (Eventually.of_forall hv)
    have near : ∀ {H : Type} [NormedAddCommGroup H] {q : ℕ → H} {c : H}, Tendsto q atTop (𝓝 c) → ∀ᶠ n in atTop, ‖q n - c‖ ≤ ε := by
      intro H _ q c hq
      filter_upwards [(Metric.tendsto_nhds.1 hq) ε hε] with n hn
      rw [dist_eq_norm] at hn; exact hn.le
    obtain ⟨n, a1, a2, a3, a4⟩ := ((near l1).and ((near l2).and ((near l3).and (near l4)))).exists
    refine hbad n ⟨?_, ?_, ?_, ?_⟩
    · rw [hAx]; exact a1
    · exact (eL_iff (sub_ae (cP_ae _ _) (EventuallyEq.refl _ _)).symm hε.le).2 a2
    · exact (eL_iff (sub_ae (cR_ae _ _ _) (EventuallyEq.refl _ _)).symm hε.le).2 a3
    · exact (eL_iff (sub_ae (cz_ae _ _ _) (EventuallyEq.refl _ _)).symm hε.le).2 a4

theorem PJ.gamma {K : SOB1.Coef} (hA : AbstractLimit K) (hD : Sampling) (hP : Poincare) (hW : WeightsL2 K)
    (hN : SmoothState) (hI : SameWeakLimit) : GammaToLawL2 K := by
  intro X Z hX hZ ρ hρ b hb g M e he hg hM
  obtain ⟨-, -, -, -, -, -, hlow, hup⟩ := limit_seq hA hD hP hW hN hI hX hZ hρ hb he hg hM
  refine ⟨fun w hw v hv c hc => ?_, fun w G h => ?_⟩
  · have h1 : ∀ n, eLpNorm (fun p => (g n).pot (v n) p - w p) 2 (mu X Z) = ENNReal.ofReal ‖cP (g n) (v n) - hw.toLp w‖ := fun n =>
      eL_eq (sub_ae (cP_ae _ _) hw.coeFn_toLp).symm
    have h2 : Tendsto (fun n => cP (g n) (v n)) atTop (𝓝 (hw.toLp w)) := by
      rw [tendsto_iff_norm_sub_tendsto_zero]
      have h3 := (ENNReal.tendsto_toReal ENNReal.zero_ne_top).comp hv
      refine (h3.congr fun n => ?_)
      simp only [Function.comp_apply, h1, ENNReal.toReal_ofReal (norm_nonneg _)]
    obtain ⟨x, hx, e1, e2⟩ := hlow _ v h2 c hc
    have h4 : w =ᵐ[mu X Z] (cl X Z hb.continuous + x.1 : Lp ℝ 2 (mu X Z)) := by rw [e1]; exact hw.coeFn_toLp.symm
    refine ⟨(cl X Z (grad_continuous hb) + x.2 : Lp (Ve 2) 2 (mu X Z)), (potential_iff hb).2 ⟨x, hx, h4, EventuallyEq.refl _ _⟩, ?_⟩
    rw [aqual_eq K hρ h4 (EventuallyEq.refl _ _)]; exact e2
  · obtain ⟨x, hx, h1, h2⟩ := (potential_iff hb).1 h
    obtain ⟨v, l1, l2⟩ := hup x hx
    refine ⟨v, ?_, ?_⟩
    · have h3 := ENNReal.tendsto_ofReal (tendsto_iff_norm_sub_tendsto_zero.1 l1)
      rw [ENNReal.ofReal_zero] at h3
      exact h3.congr fun n => (eL_eq (sub_ae (cP_ae _ _) h1.symm).symm).symm
    · rw [aqual_eq K hρ h1 h2]; exact l2

/-- the join: targets 1 and 1b for every square integrable density, from the parts -/
theorem solverL2_of_parts (K : SOB1.Coef) (hA : AbstractLimit K) (hD : Sampling) (hP : Poincare) (hW : WeightsL2 K) (hF : LatticeSolution K)
    (hN : SmoothState) (hI : SameWeakLimit) : SolverGoesToLawL2 K ∧ GammaToLawL2 K :=
  ⟨PJ.solver hA hD hP hW hF hN hI, PJ.gamma hA hD hP hW hN hI⟩

/-! ## The frozen targets -/
theorem PJ.sum_vol {X Z : ℝ} (g : Grid X Z) : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.d j = X ^ 2 / 2 * Z := by
  simp_rw [← Finset.mul_sum, g.z.sum_d]
  rw [← Finset.sum_mul]
  congr 1
  unfold Grid.ring
  rw [← Finset.sum_div, Finset.sum_range_sub (fun i => g.R.f i ^ 2), g.R.zero, g.R.last]; ring
/-- masses right to e times the volume are right in the mean square -/
theorem PJ.mass_L2 {X Z : ℝ} (hZ : 0 < Z) (g : Grid X Z) {ρ : ℝ × ℝ → ℝ} {M : ℕ → ℕ → ℝ} {e : ℝ} (h : g.Mass ρ M e) :
    g.MassL2 ρ M (max 1 √(X ^ 2 / 2 * Z) * e) := by
  unfold Grid.MassL2
  have h1 : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (M i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) ^ 2 / (g.ring i * g.z.d j)
      ≤ ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, e ^ 2 * (g.ring i * g.z.d j) := by
    refine Finset.sum_le_sum fun i hi => Finset.sum_le_sum fun j hj => ?_
    have hV : 0 < g.ring i * g.z.d j := mul_pos (g.ring_pos (Finset.mem_range.1 hi)) (g.z.d_pos (Finset.mem_range.1 hj))
    have h2 := pow_le_pow_left₀ (abs_nonneg _) (h i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj)) 2
    rw [sq_abs] at h2
    rw [div_le_iff₀ hV]
    exact h2.trans (le_of_eq (by ring))
  refine h1.trans ?_
  simp_rw [← Finset.mul_sum]
  have h3 : ∑ i ∈ Finset.range g.R.N, g.ring i * ∑ j ∈ Finset.range g.z.N, g.z.d j = X ^ 2 / 2 * Z := by
    rw [← PJ.sum_vol g]; exact Finset.sum_congr rfl fun i _ => Finset.mul_sum _ _ _
  rw [h3, mul_pow, mul_comm]
  refine mul_le_mul_of_nonneg_right ?_ (sq_nonneg e)
  calc X ^ 2 / 2 * Z = √(X ^ 2 / 2 * Z) ^ 2 := (Real.sq_sqrt (by positivity)).symm
    _ ≤ _ := pow_le_pow_left₀ (Real.sqrt_nonneg _) (le_max_right _ _) 2

/-- targets 1 and 1b as frozen, for continuous densities -/
theorem solver_of_L2 (K : SOB1.Coef) (h : SolverGoesToLawL2 K ∧ GammaToLawL2 K) : SolverGoesToLaw K ∧ GammaToLaw K := by
  refine ⟨fun X Z hX hZ ρ hρ b hb => ?_, fun X Z hX hZ ρ hρ b hb g M e he hg hM => ?_⟩
  · obtain ⟨w, G, h1, h2, h3, h4, h5⟩ := h.1 X Z hX hZ ρ (memLp_mu hρ 2) b hb
    refine ⟨w, G, h1, h2, h3, h4, fun ε hε => ?_⟩
    obtain ⟨e, he, H⟩ := h5 ε hε
    have hk : 1 ≤ max 1 √(X ^ 2 / 2 * Z) := le_max_left _ _
    have hk0 : 0 < max 1 √(X ^ 2 / 2 * Z) := one_pos.trans_le hk
    have hle : e / max 1 √(X ^ 2 / 2 * Z) ≤ e := div_le_self he.le hk
    refine ⟨e / max 1 √(X ^ 2 / 2 * Z), by positivity, fun g hg M hM => ?_⟩
    have hM2 := PJ.mass_L2 hZ g hM
    rw [mul_div_cancel₀ e hk0.ne'] at hM2
    obtain ⟨a1, a2, a3⟩ := H g ⟨hg.1.mono hle, hg.2.mono hle⟩ M hM2
    exact ⟨a1, a2, fun v hv => a3 v fun v' => (hv v').trans (by linarith)⟩
  · have hk : 1 ≤ max 1 √(X ^ 2 / 2 * Z) := le_max_left _ _
    have hle : ∀ n, e n ≤ max 1 √(X ^ 2 / 2 * Z) * e n := fun n => le_mul_of_one_le_left (hg n).1.pos.le hk
    exact h.2 X Z hX hZ ρ (memLp_mu hρ 2) b hb g M (fun n => max 1 √(X ^ 2 / 2 * Z) * e n) (by simpa using he.const_mul (max 1 √(X ^ 2 / 2 * Z)))
      (fun n => ⟨(hg n).1.mono (hle n), (hg n).2.mono (hle n)⟩) fun n => PJ.mass_L2 hZ (g n) (hM n)
end GRD1
#print axioms GRD1.solverL2_of_parts
#print axioms GRD1.solver_of_L2
