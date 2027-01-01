import LCC25_FiniteEnergy

/-! LCC25, part 20: laws whose push has kinks and need not rise, as a push with a wall in it. Flux and push
need only be Lipschitz: they may have kinks, and the charge may jump. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped NNReal

/-- **The setting with kinks.** As `Setting`, but the fields need no slope at every place. The energy has
one continuous slope; it need not rise, nor lie above its planes. -/
structure KinkSetting (Ψ : V → ℝ) (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ) : Prop where
  energy : ContDiff ℝ 1 Ψ
  flux : ∃ C : ℝ≥0, LipschitzWith C P
  pushes : ∃ C : ℝ≥0, LipschitzWith C (push Ψ P)
  source : ∀ᵐ x, ∑ j, D j (fun z => P z j) x = ρ x
  no_curl : ∀ᵐ x, ∀ i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x
  far : ∀ x, 1 ≤ ‖x‖ → ‖P x - P0‖ ≤ K / ‖x‖ ^ 2
  charge : Integrable ρ

/-- what is nil but in the shell between `L` and `2L`, and small there, adds up to little -/
theorem integral_shell {f : V → ℝ} {L a : ℝ} (hL : 0 < L) (ha : 0 ≤ a) (hf : ∀ᵐ x, L ≤ ‖x‖ → |f x| ≤ a)
    (hin : ∀ x, ‖x‖ < L → f x = 0) (hout : ∀ x, 2 * L < ‖x‖ → f x = 0) : |∫ x, f x| ≤ a * (64 * L ^ 3) := by
  have vol : (volume : Measure V).real (Metric.closedBall 0 (2 * L)) = 64 * L ^ 3 := by
    rw [measureReal_def, Real.volume_pi_closedBall _ (by positivity), ENNReal.toReal_ofReal (by positivity)]
    simp; ring
  have h1 : ∫ x, f x = ∫ x in Metric.closedBall 0 (2 * L), f x := by
    refine (setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => hout x ?_).symm
    simpa using hx
  rw [h1, ← Real.norm_eq_abs, ← vol]
  refine norm_setIntegral_le_of_norm_le_const_ae (isCompact_closedBall _ _).measure_lt_top (ae_restrict_of_ae ?_)
  filter_upwards [hf] with x hx
  rcases lt_or_ge ‖x‖ L with hl | hl
  · rw [hin x hl, norm_zero]; exact ha
  · exact hx hl

/-- the cut-off takes in everything in the end -/
theorem tendsto_cut {f : V → ℝ} (hf : Integrable f) :
    Tendsto (fun L : ℝ => ∫ x, f x * cut L x) atTop (𝓝 (∫ x, f x)) := by
  refine tendsto_integral_filter_of_dominated_convergence (fun x => |f x|) ?_ ?_ hf.abs ?_
  · filter_upwards [eventually_gt_atTop 0] with L hL
    exact hf.aestronglyMeasurable.mul (lipschitz_cut hL).continuous.aestronglyMeasurable
  · refine Eventually.of_forall fun L => ae_of_all _ fun x => ?_
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (cut_nonneg L x)]
    exact mul_le_of_le_one_right (abs_nonneg _) (cut_le_one L x)
  · refine ae_of_all _ fun x => tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_ge_atTop (max ‖x‖ 1)] with L hL
    rw [cut_in (by linarith [le_max_right ‖x‖ 1]) ((le_max_left _ _).trans hL), mul_one]

namespace KinkSetting
variable {Ψ : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 : V} {K : ℝ}

theorem flux_bound (h : KinkSetting Ψ P ρ P0 K) : ∃ B : ℝ≥0, ∀ x, ‖P x - P0‖ ≤ B := by
  obtain ⟨C, hC⟩ := h.flux
  obtain ⟨B, hB⟩ := (isCompact_closedBall (0 : V) 1).exists_bound_of_continuousOn
    (f := fun x => P x - P0) (hC.continuous.sub continuous_const).continuousOn
  refine ⟨⟨max B |K|, (abs_nonneg K).trans (le_max_right _ _)⟩, fun x => ?_⟩
  rcases le_total ‖x‖ 1 with hx | hx
  · exact (hB x (by simpa using hx)).trans (le_max_left _ _)
  · refine (h.far x hx).trans (le_trans ?_ (le_max_right _ _))
    rw [div_le_iff₀ (by positivity)]
    have h1 : 1 ≤ ‖x‖ ^ 2 := one_le_pow₀ hx
    nlinarith [le_abs_self K, abs_nonneg K]

/-- near the values of the flux the energy is Lipschitz, and the push is bounded -/
theorem energy_bound (h : KinkSetting Ψ P ρ P0 K) (B : ℝ≥0) :
    ∃ M : ℝ≥0, LipschitzOnWith M Ψ (Metric.closedBall P0 B) ∧
      ∀ v ∈ Metric.closedBall P0 (B : ℝ), ∀ k, |D k Ψ v - D k Ψ P0| ≤ 2 * M := by
  have hc : Continuous (fderiv ℝ Ψ) := h.energy.continuous_fderiv (by simp)
  obtain ⟨M, hM⟩ := (isCompact_closedBall P0 (B : ℝ)).exists_bound_of_continuousOn hc.continuousOn
  have hP0 : P0 ∈ Metric.closedBall P0 (B : ℝ) := Metric.mem_closedBall_self B.2
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM P0 hP0)
  refine ⟨⟨M, M0⟩, (convex_closedBall P0 (B : ℝ)).lipschitzOnWith_of_nnnorm_fderiv_le
    (fun v _ => h.energy.differentiable (by simp) v) (fun v hv => by exact_mod_cast hM v hv), fun v hv k => ?_⟩
  refine (abs_sub _ _).trans ?_
  have h1 := (abs_apply_single_le (fderiv ℝ Ψ v) k).trans (hM v hv)
  have h2 := (abs_apply_single_le (fderiv ℝ Ψ P0) k).trans (hM P0 hP0)
  calc |D k Ψ v| + |D k Ψ P0| ≤ M + M := add_le_add h1 h2
    _ = 2 * M := by ring

/-- the stress beside the host's -/
noncomputable def tt (Ψ : V → ℝ) (P : V → V) (P0 : V) (i j : Fin 3) (x : V) : ℝ :=
  (push Ψ P x i - D i Ψ P0) * (P x j - P0 j) - if i = j then beside Ψ P P0 x else 0

theorem tt_eq_rest (h : KinkSetting Ψ P ρ P0 K) (i j : Fin 3) (x : V) : tt Ψ P P0 i j x = rest Ψ P0 (P x) i j := by
  rw [← fam_beside (h.energy.differentiable (by simp) (P x)) i j]
  simp [tt, fam]

/-- it is Lipschitz and bounded -/
theorem tt_lipschitz (h : KinkSetting Ψ P ρ P0 K) (i j : Fin 3) :
    ∃ C A : ℝ≥0, LipschitzWith C (tt Ψ P P0 i j) ∧ ∀ x, |tt Ψ P P0 i j x| ≤ A := by
  obtain ⟨Cp, hCp⟩ := h.flux
  obtain ⟨Ch, hCh⟩ := h.pushes
  obtain ⟨B, hB⟩ := h.flux_bound
  obtain ⟨M, hM1, hM2⟩ := h.energy_bound B
  have mem (x : V) : P x ∈ Metric.closedBall P0 (B : ℝ) := by rw [Metric.mem_closedBall, dist_eq_norm]; exact hB x
  have comp (F : V → V) {C : ℝ≥0} (hF : LipschitzWith C F) (k : Fin 3) (a : ℝ) : LipschitzWith C fun x => F x k - a :=
    LipschitzWith.of_dist_le_mul fun x z => by
      have h1 := hF.dist_le_mul x z
      have h2 := dist_le_pi_dist (F x) (F z) k
      rw [Real.dist_eq] at h2 ⊢
      rw [sub_sub_sub_cancel_right]; exact h2.trans h1
  have bη (x : V) (k : Fin 3) : |push Ψ P x k - D k Ψ P0| ≤ (2 * M : ℝ≥0) := hM2 (P x) (mem x) k
  have bp (x : V) (k : Fin 3) : |P x k - P0 k| ≤ B := (norm_le_pi_norm (P x - P0) k).trans (hB x)
  have lprod (k l : Fin 3) : LipschitzWith (2 * M * Cp + B * Ch) fun x => (push Ψ P x k - D k Ψ P0) * (P x l - P0 l) :=
    lipschitz_mul (comp (push Ψ P) hCh k _) (comp P hCp l _) (fun x => bη x k) (fun x => bp x l)
  have bprod (x : V) (k l : Fin 3) : |(push Ψ P x k - D k Ψ P0) * (P x l - P0 l)| ≤ 2 * M * B := by
    rw [abs_mul]; exact mul_le_mul (bη x k) (bp x l) (abs_nonneg _) (by positivity)
  have lΨ : LipschitzWith (M * Cp) fun x => Ψ (P x) := by
    rw [← lipschitzOnWith_univ]
    exact hM1.comp hCp.lipschitzOnWith fun x _ => mem x
  have lA : LipschitzWith (‖fderiv ℝ Ψ P0‖₊ * Cp) fun x => fderiv ℝ Ψ P0 (P x - P0) := by
    have h1 : LipschitzWith Cp fun x => P x - P0 := LipschitzWith.of_dist_le_mul fun x z => by
      rw [dist_sub_right]; exact hCp.dist_le_mul x z
    exact (fderiv ℝ Ψ P0).lipschitzWith.comp h1
  have e1 : beside Ψ P P0 = fun x => ((push Ψ P x 0 - D 0 Ψ P0) * (P x 0 - P0 0)
      + (push Ψ P x 1 - D 1 Ψ P0) * (P x 1 - P0 1) + (push Ψ P x 2 - D 2 Ψ P0) * (P x 2 - P0 2))
      - ((Ψ (P x) - Ψ P0) - fderiv ℝ Ψ P0 (P x - P0)) := by
    funext x; simp only [beside, shifted, add_sub_cancel, Fin.sum_univ_three]
  obtain ⟨Ce, le⟩ : ∃ Ce : ℝ≥0, LipschitzWith Ce (beside Ψ P P0) := by
    rw [e1]
    exact ⟨_, (((lprod 0 0).add (lprod 1 1)).add (lprod 2 2)).sub
      ((lΨ.sub (LipschitzWith.const (Ψ P0))).sub lA)⟩
  have be (x : V) : |beside Ψ P P0 x| ≤ 3 * (2 * M * B) + (M * B + ‖fderiv ℝ Ψ P0‖ * B) := by
    have h1 : |Ψ (P x) - Ψ P0| ≤ M * B := by
      have h2 := hM1.dist_le_mul (P x) (mem x) P0 (Metric.mem_closedBall_self B.2)
      rw [Real.dist_eq, dist_eq_norm] at h2
      exact h2.trans (by gcongr; exact hB x)
    have h3 : |fderiv ℝ Ψ P0 (P x - P0)| ≤ ‖fderiv ℝ Ψ P0‖ * B :=
      ((fderiv ℝ Ψ P0).le_opNorm _).trans (by gcongr; exact hB x)
    rw [e1]
    have b0 := abs_le.1 (bprod x 0 0)
    have b1 := abs_le.1 (bprod x 1 1)
    have b2 := abs_le.1 (bprod x 2 2)
    have c1 := abs_le.1 h1
    have c3 := abs_le.1 h3
    rw [abs_le]
    constructor <;> simp only [] <;> linarith [b0.1, b0.2, b1.1, b1.2, b2.1, b2.2, c1.1, c1.2, c3.1, c3.2]
  have lI : LipschitzWith Ce fun x => if i = j then beside Ψ P P0 x else 0 := by
    by_cases hij : i = j
    · simp only [hij, ite_true]; exact le
    · simp only [hij, ite_false]; exact (LipschitzWith.const (0 : ℝ)).weaken zero_le
  refine ⟨_, 2 * M * B + (3 * (2 * M * B) + (M * B + ‖fderiv ℝ Ψ P0‖₊ * B)), (lprod i j).sub lI, fun x => ?_⟩
  unfold tt
  refine (abs_sub _ _).trans ?_
  push_cast
  refine add_le_add (bprod x i j) ?_
  split_ifs
  · exact be x
  · rw [abs_zero]; positivity

/-- **T1 with kinks:** tested with a cut-off, the divergence of the stress is charge times push -/
theorem stress_weak (h : KinkSetting Ψ P ρ P0 K) {χ : V → ℝ} {C : ℝ≥0} (hχ : LipschitzWith C χ)
    (hs : HasCompactSupport χ) (h1χ : ∀ x, |χ x| ≤ 1) (i : Fin 3) :
    ∫ x, (ρ x * (push Ψ P x i - D i Ψ P0) * χ x + ∑ j, tt Ψ P P0 i j x * D j χ x) = 0 := by
  obtain ⟨Cp, hCp⟩ := h.flux
  obtain ⟨Ch, hCh⟩ := h.pushes
  have lip (j : Fin 3) : ∃ C' : ℝ≥0, LipschitzWith C' fun x => tt Ψ P P0 i j x * χ x := by
    obtain ⟨Ct, A, h1, h2⟩ := h.tt_lipschitz i j
    exact ⟨_, lipschitz_mul (B := 1) h1 hχ h2 (fun x => by simpa using h1χ x)⟩
  have supp (j : Fin 3) : HasCompactSupport fun x => tt Ψ P P0 i j x * χ x := hs.mul_left
  have z (j : Fin 3) : ∫ x, D j (fun z => tt Ψ P P0 i j z * χ z) x = 0 := by
    obtain ⟨C', h1⟩ := lip j
    exact integral_D_eq_zero h1 (supp j) j
  have int (j : Fin 3) : Integrable fun x => D j (fun z => tt Ψ P P0 i j z * χ z) x := by
    obtain ⟨C', h1⟩ := lip j
    obtain ⟨R, _, hR⟩ := nil_outside (supp j)
    exact integrable_of_ball (B := C') (R := R) (measurable_D j _).aestronglyMeasurable
      (ae_of_all _ fun x => abs_D_le h1 j x) (fun x hx => (hR x hx).2 j)
  have total : ∫ x, ∑ j, D j (fun z => tt Ψ P P0 i j z * χ z) x = 0 := by
    rw [integral_finsetSum _ fun j _ => int j]; simp [z]
  rw [← total]
  refine integral_congr_ae ?_
  filter_upwards [hCp.ae_differentiableAt (μ := volume), hCh.ae_differentiableAt (μ := volume), h.source, h.no_curl,
    hχ.ae_differentiableAt (μ := volume)] with x d1 d2 s c d3
  have hΨ := h.energy.differentiable (by simp) (P x)
  have hp : ∀ _ : Unit, DifferentiableAt ℝ (fun z => P z - P0) x := fun _ => d1.sub_const P0
  have hη : ∀ _ : Unit, DifferentiableAt ℝ (fun z k => push Ψ P z k - D k Ψ P0) x := fun _ =>
    differentiableAt_pi.2 fun k => (differentiableAt_pi.1 d2 k).sub_const _
  have he : HasFDerivAt (beside Ψ P P0) (∑ _ : Unit, ∑ l, (P x - P0) l • fderiv ℝ (fun z => push Ψ P z l - D l Ψ P0) x) x := by
    simpa using hasFDerivAt_beside P0 hΨ d1 d2
  have e (j : Fin 3) : (fun z => tt Ψ P P0 i j z)
      = fun z => fam (fun _ : Unit => fun z => P z - P0) (fun _ => fun z k => push Ψ P z k - D k Ψ P0) (beside Ψ P P0) z i j := by
    funext z; simp [tt, fam]
  have dt (j : Fin 3) : DifferentiableAt ℝ (fun z => tt Ψ P P0 i j z) x := by
    rw [e j]; exact (hasFDerivAt_fam hp hη he i j).differentiableAt
  have dv := div_fam hp hη he i
  have pr (j : Fin 3) : D j (fun z => tt Ψ P P0 i j z * χ z) x
      = D j (fun z => tt Ψ P P0 i j z) x * χ x + tt Ψ P P0 i j x * D j χ x := by
    unfold D
    rw [((dt j).hasFDerivAt.fun_mul d3.hasFDerivAt).fderiv]
    simp; ring
  have dv' : ∑ j, D j (fun z => tt Ψ P P0 i j z) x = ρ x * (push Ψ P x i - D i Ψ P0) := by
    simp only [e, dv, Finset.univ_unique, sum_singleton]
    have h1 : ∑ j, D j (fun z => (P z - P0) j) x = ρ x := by
      rw [← s]; exact sum_congr rfl fun j _ => by simp [D, fderiv_sub_const]
    have h2 (j : Fin 3) : D j (fun z => push Ψ P z i - D i Ψ P0) x - D i (fun z => push Ψ P z j - D j Ψ P0) x = 0 := by
      have := c i j
      simp only [D, fderiv_sub_const] at this ⊢
      rw [this, sub_self]
    rw [h1]; simp [h2]
  simp only [pr, sum_add_distrib, ← sum_mul, dv']

end KinkSetting

/-- **T3 with kinks.** For every energy with one continuous slope, rising or not, and fields that are
Lipschitz: the whole push on the satellite is its charge times the host's push. -/
theorem net_push_kinks {Ψ : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 : V} {K : ℝ} (h : KinkSetting Ψ P ρ P0 K)
    (i : Fin 3) : (Integrable fun x => ρ x * push Ψ P x i) ∧ ∫ x, ρ x * push Ψ P x i = D i Ψ P0 * ∫ x, ρ x := by
  obtain ⟨Ch, hCh⟩ := h.pushes
  obtain ⟨B, hB⟩ := h.flux_bound
  obtain ⟨M, _, hM2⟩ := h.energy_bound B
  have bη (x : V) : |push Ψ P x i - D i Ψ P0| ≤ 2 * M :=
    hM2 (P x) (by rw [Metric.mem_closedBall, dist_eq_norm]; exact hB x) i
  have cη : Continuous fun x => push Ψ P x i - D i Ψ P0 :=
    ((continuous_apply i).comp hCh.continuous).sub continuous_const
  have i1 : Integrable fun x => ρ x * (push Ψ P x i - D i Ψ P0) :=
    h.charge.mul_bdd (c := 2 * M) cη.aestronglyMeasurable (ae_of_all _ bη)
  have i2 : Integrable fun x => ρ x * push Ψ P x i := by
    refine (i1.add (h.charge.mul_const (D i Ψ P0))).congr (ae_of_all _ fun x => ?_)
    simp only [Pi.add_apply]; ring
  have lim := tendsto_cut i1
  have key : ∀ ε > 0, |∫ x, ρ x * (push Ψ P x i - D i Ψ P0)| ≤ 192 * (ε * |K|) := by
    intro ε hε
    obtain ⟨δ, hδ, hs⟩ := remainder_small (Ψ := Ψ) (P0 := P0)
      (Eventually.of_forall fun v => h.energy.differentiable (by simp) v)
      (h.energy.continuous_fderiv (by simp)).continuousAt hε
    obtain ⟨R, hR1, hR⟩ := far_small K hδ
    refine le_of_tendsto lim.abs ?_
    filter_upwards [eventually_ge_atTop R] with L hLR
    have hL1 : 1 ≤ L := hR1.trans hLR
    have hL : 0 < L := by linarith
    have hχ := lipschitz_cut hL
    have hsχ := support_cut hL
    have dc (k : Fin 3) (x : V) : |D k (cut L) x| ≤ L⁻¹ := abs_D_le hχ k x
    have bχ (x : V) : |cut L x| ≤ 1 := by rw [abs_of_nonneg (cut_nonneg L x)]; exact cut_le_one L x
    have w := h.stress_weak hχ hsχ bχ i
    have i3 : Integrable fun x => ρ x * (push Ψ P x i - D i Ψ P0) * cut L x :=
      i1.mul_bdd (c := 1) hχ.continuous.aestronglyMeasurable (ae_of_all _ bχ)
    have i4 : Integrable fun x => ∑ j, KinkSetting.tt Ψ P P0 i j x * D j (cut L) x := by
      refine integrable_finsetSum _ fun j _ => ?_
      obtain ⟨Ct, A, h1, h2⟩ := h.tt_lipschitz i j
      obtain ⟨R', _, hR'⟩ := nil_outside hsχ
      refine (integrable_of_ball (B := L⁻¹) (R := R') (measurable_D j _).aestronglyMeasurable
        (ae_of_all _ fun x => dc j x) (fun x hx => (hR' x hx).2 j)).bdd_mul (c := A)
        h1.continuous.aestronglyMeasurable (ae_of_all _ h2)
    rw [integral_add i3 i4] at w
    have e : ∫ x, ρ x * (push Ψ P x i - D i Ψ P0) * cut L x = -∫ x, ∑ j, KinkSetting.tt Ψ P P0 i j x * D j (cut L) x := by
      linarith
    rw [e, abs_neg]
    refine (integral_shell (a := 3 * (ε * (|K| / L ^ 2) * L⁻¹)) hL (by positivity) (ae_of_all _ fun x hx => ?_)
      (fun x hx => by simp [D_cut_in hL hx]) (fun x hx => by simp [D_cut_out hL hx])).trans (le_of_eq ?_)
    · have hx1 : 1 ≤ ‖x‖ := hL1.trans hx
      have hf := h.far x hx1
      have h3 : ‖P x - P0‖ ≤ |K| / L ^ 2 := by
        refine hf.trans ?_
        calc K / ‖x‖ ^ 2 ≤ |K| / ‖x‖ ^ 2 := by gcongr; exact le_abs_self K
          _ ≤ |K| / L ^ 2 := by gcongr
      refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum (g := fun _ => ε * (|K| / L ^ 2) * L⁻¹) fun j _ => ?_).trans
        (le_of_eq (by rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num)))
      rw [abs_mul, h.tt_eq_rest]
      refine mul_le_mul ?_ (dc j x) (abs_nonneg _) (by positivity)
      exact (hs (P x) (hf.trans (hR _ (hLR.trans hx))) i j).trans (by gcongr)
    · field_simp; ring
  have z : ∫ x, ρ x * (push Ψ P x i - D i Ψ P0) = 0 := by
    by_contra hne
    have h1 := abs_pos.2 hne
    have h2 := key (|∫ x, ρ x * (push Ψ P x i - D i Ψ P0)| / (384 * (|K| + 1))) (by positivity)
    have h3 : 192 * (|∫ x, ρ x * (push Ψ P x i - D i Ψ P0)| / (384 * (|K| + 1)) * |K|)
        = |∫ x, ρ x * (push Ψ P x i - D i Ψ P0)| / 2 * (|K| / (|K| + 1)) := by field_simp; ring
    have h4 : |K| / (|K| + 1) ≤ 1 := (div_le_one (by positivity)).2 (by linarith)
    rw [h3] at h2
    nlinarith [mul_le_mul_of_nonneg_left h4 (show 0 ≤ |∫ x, ρ x * (push Ψ P x i - D i Ψ P0)| / 2 by positivity)]
  have h3 : ∫ x, ρ x * (push Ψ P x i - D i Ψ P0) = (∫ x, ρ x * push Ψ P x i) - ∫ x, ρ x * D i Ψ P0 := by
    rw [← integral_sub i2 (h.charge.mul_const _)]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
  rw [h3, integral_mul_const, sub_eq_zero] at z
  exact ⟨i2, by rw [z, mul_comm]⟩

/-- **T4 with kinks:** as `no_shared_push`, for every energy with one continuous slope and Lipschitz
fields. -/
theorem no_shared_push_kinks (g0 : V) :
    ∀ (Ψ : V → ℝ) (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ),
      KinkSetting Ψ P ρ P0 K → 0 < ∫ x, ρ x → (∀ i, g0 i + D i Ψ P0 = 0) →
      (∀ i, ∫ x, ρ x * (g0 i + push Ψ P x i) = 0) ∧
      ∀ (m : ℝ) (F : V), 0 < m →
        let q := ∫ x, ρ x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => ((∫ x, ρ x * (g0 i + push Ψ P x i)) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
        (len F / m < len g0 * (q / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (m / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = m * g0 i := by
  intro Ψ P ρ P0 K h hq rest
  have nil (i : Fin 3) : ∫ x, ρ x * (g0 i + push Ψ P x i) = 0 := by
    obtain ⟨n1, n2⟩ := net_push_kinks h i
    have h1 : ∫ x, ρ x * (g0 i + push Ψ P x i) = (∫ x, ρ x * g0 i) + ∫ x, ρ x * push Ψ P x i := by
      rw [← integral_add (h.charge.mul_const _) n1]
      exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
    rw [h1, n2, integral_mul_const]
    linear_combination (∫ x, ρ x) * rest i
  exact ⟨nil, fun m F hm => falls (N := fun i => ∫ x, ρ x * (g0 i + push Ψ P x i)) hm hq F nil⟩

end LCC25
#print axioms LCC25.integral_shell
#print axioms LCC25.tendsto_cut
#print axioms LCC25.KinkSetting.tt_lipschitz
#print axioms LCC25.KinkSetting.stress_weak
#print axioms LCC25.net_push_kinks
#print axioms LCC25.no_shared_push_kinks
