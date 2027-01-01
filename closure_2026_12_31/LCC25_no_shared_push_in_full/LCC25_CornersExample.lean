import LCC25_FiniteEnergy
import LCC25_Example

/-! LCC25, part 14: the setting with corners is not empty. An explicit satellite around which the flux
crosses the corner of the energy twice, so that the push jumps from nil to a finite value and back. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped NNReal

/-- a linear map whose three slopes are at most `B` has norm at most `3B` -/
theorem opNorm_le_of_slopes (A : V →L[ℝ] ℝ) {B : ℝ} (hB : 0 ≤ B) (h : ∀ k, |A (Pi.single k 1)| ≤ B) :
    ‖A‖ ≤ 3 * B := by
  refine A.opNorm_le_bound (by positivity) fun v => ?_
  rw [apply_eq_sum, Real.norm_eq_abs]
  refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum (g := fun _ => ‖v‖ * B) fun k _ => ?_).trans (le_of_eq ?_))
  · rw [abs_mul]; exact mul_le_mul (norm_le_pi_norm v k) (h k) (abs_nonneg _) (norm_nonneg _)
  · rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]; push_cast; ring

theorem lipschitz_of_slopes {f : V → ℝ} {B : ℝ≥0} (hd : Differentiable ℝ f) (h : ∀ x k, |D k f x| ≤ B) :
    LipschitzWith (3 * B) f :=
  lipschitzWith_of_nnnorm_fderiv_le hd fun x => by
    have := opNorm_le_of_slopes (fderiv ℝ f x) B.2 (h x)
    exact_mod_cast this

/-- Gauss's law in the tested form follows from the plain one, for a bounded Lipschitz flux -/
theorem tested_source {P : V → V} {ρ : V → ℝ} {C : ℝ≥0} {B : ℝ} (hP : ∀ j, LipschitzWith C fun x => P x j)
    (hB : ∀ x j, |P x j| ≤ B) (source : ∀ x, ∑ j, D j (fun z => P z j) x = ρ x) {f : V → ℝ} {E : ℝ≥0}
    (hf : LipschitzWith E f) (hs : HasCompactSupport f) : ∫ x, ∑ j, P x j * D j f x = -∫ x, ρ x * f x := by
  obtain ⟨R, _, hR⟩ := nil_outside hs
  have i1 (j : Fin 3) : Integrable fun x => P x j * D j f x :=
    (integrable_of_ball (B := E) (R := R) (measurable_D j f).aestronglyMeasurable
      (ae_of_all _ fun x => abs_D_le hf j x) (fun x hx => (hR x hx).2 j)).bdd_mul (c := B)
      (hP j).continuous.aestronglyMeasurable (ae_of_all _ fun x => hB x j)
  have i2 (j : Fin 3) : Integrable fun x => D j (fun z => P z j) x * f x :=
    (hf.continuous.integrable_of_hasCompactSupport hs).bdd_mul (c := C)
      (measurable_D j _).aestronglyMeasurable (ae_of_all _ fun x => abs_D_le (hP j) j x)
  have e (j : Fin 3) : ∫ x, P x j * D j f x = -∫ x, D j (fun z => P z j) x * f x := by
    have h := (hP j).integral_lineDeriv_mul_eq (μ := volume) hf hs (Pi.single j 1)
    have h1 : ∫ x, lineDeriv ℝ (fun z => P z j) x (Pi.single j 1) * f x = ∫ x, D j (fun z => P z j) x * f x := by
      refine integral_congr_ae ?_
      filter_upwards [(hP j).ae_differentiableAt (μ := volume)] with x hx
      rw [hx.lineDeriv_eq_fderiv]; rfl
    have h2 : ∫ x, lineDeriv ℝ f x (-Pi.single j 1) * P x j = -∫ x, P x j * D j f x := by
      rw [← integral_neg]
      refine integral_congr_ae ?_
      filter_upwards [hf.ae_differentiableAt (μ := volume)] with x hx
      rw [hx.lineDeriv_eq_fderiv, map_neg]; unfold D; ring
    rw [h1, h2] at h
    rw [h, neg_neg]
  rw [integral_finsetSum _ fun j _ => i1 j, sum_congr rfl fun j _ => e j, sum_neg_distrib,
    ← integral_finsetSum _ fun j _ => i2 j]
  congr 1
  exact integral_congr_ae (ae_of_all _ fun x => by simp only []; rw [← sum_mul, source])

/-! ### the example -/

/-- `1/√(1 + |x|²)` -/
noncomputable def ww (x : V) : ℝ := s1 x ^ (-(1 / 2) : ℝ)

theorem ww_pos (x : V) : 0 < ww x := Real.rpow_pos_of_pos (s1_pos x) _

theorem ww_sq (x : V) : ww x ^ 2 * s1 x = 1 := by
  unfold ww
  rw [← Real.rpow_natCast, ← Real.rpow_mul (s1_pos x).le]
  rw [show (-(1 / 2) * ((2 : ℕ) : ℝ) : ℝ) = -1 by norm_num, Real.rpow_neg_one, inv_mul_cancel₀ (s1_pos x).ne']

theorem ww_three (x : V) : s1 x ^ (-3 / 2 : ℝ) = ww x ^ 3 := by
  unfold ww
  rw [← Real.rpow_natCast, ← Real.rpow_mul (s1_pos x).le]; norm_num

theorem ww_five (x : V) : s1 x ^ (-5 / 2 : ℝ) = ww x ^ 5 := by
  unfold ww
  rw [← Real.rpow_natCast, ← Real.rpow_mul (s1_pos x).le]; norm_num

theorem one_le_s1 (x : V) : 1 ≤ s1 x := by
  unfold s1; simp only [Fin.sum_univ_three]; nlinarith [sq_nonneg (x 0), sq_nonneg (x 1), sq_nonneg (x 2)]

theorem ww_le_one (x : V) : ww x ≤ 1 := by
  have h1 := ww_sq x
  have h2 := one_le_s1 x
  have h3 := ww_pos x
  by_contra h
  nlinarith

theorem abs_mul_ww (x : V) (k : Fin 3) : |x k| * ww x ≤ 1 := by
  have h1 := ww_sq x
  have h2 : x k ^ 2 ≤ s1 x := by
    unfold s1; linarith [single_le_sum (f := fun k => x k ^ 2) (fun k _ => sq_nonneg _) (mem_univ k)]
  have h3 := (ww_pos x).le
  refine abs_le_of_sq_le_sq' ?_ zero_le_one |>.2
  rw [mul_pow, sq_abs]
  nlinarith [mul_le_mul_of_nonneg_left h2 (sq_nonneg (ww x))]

/-- the well of the round satellite -/
noncomputable def well (Q : ℝ) (x : V) : ℝ := -(Q * ww x)

theorem hasFDerivAt_well (Q : ℝ) (x : V) : HasFDerivAt (well Q)
    (-(Q • ((-(1 / 2) * s1 x ^ (-(1 / 2) - 1 : ℝ)) • ∑ k, (2 * x k) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)))) x :=
  ((hasFDerivAt_s1_rpow (-(1 / 2)) x).const_mul Q).fun_neg

theorem D_well (Q : ℝ) (k : Fin 3) (x : V) : D k (well Q) x = Q * (ww x ^ 3 * x k) := by
  unfold D
  rw [(hasFDerivAt_well Q x).fderiv, ← ww_three]
  simp only [smul_apply, neg_apply, sum_proj_single (fun k => 2 * x k), smul_eq_mul]
  rw [show (-(1 / 2) - 1 : ℝ) = -3 / 2 by norm_num]; ring

/-- the energy: flat near the host's flux but for the host's push, then a corner, then rising -/
noncomputable def cornerEnergy (Q : ℝ) (h0 P0 v : V) : ℝ :=
  (∑ k, h0 k * v k) + max 0 (E2 (v - P0) - 18 * Q ^ 2 / 343)

/-- the potential of the push: the well, cut off at the two places where the flux crosses the corner -/
noncomputable def cornerPotential (Q : ℝ) (h0 x : V) : ℝ :=
  (∑ k, h0 k * x k) + max (-(Q * √(6 / 7))) (min (well Q x) (-(Q * √(3 / 7))))

theorem uu_cornerPotential (Q : ℝ) (h0 : V) :
    uu (cornerPotential Q h0) h0 = fun x => max (-(Q * √(6 / 7))) (min (well Q x) (-(Q * √(3 / 7)))) := by
  funext x; unfold uu cornerPotential; ring

theorem E2_round (Q : ℝ) (P0 x : V) :
    E2 (roundFlux Q P0 x - P0) = Q ^ 2 * ww x ^ 6 * (s1 x - 1) / 2 := by
  have h (i : Fin 3) : roundFlux Q P0 x i - P0 i = Q * (ww x ^ 3 * x i) := by
    unfold roundFlux; rw [ww_three]; ring
  simp only [E2, Pi.sub_apply, h, s1, Fin.sum_univ_three]; ring

/-- inside the first crossing and outside the second the flux is below the corner and the push is the
host's; in between it is above the corner and the push is the flux -/
theorem two_zones {Q : ℝ} (hQ : 0 < Q) (h0 P0 x : V) :
    ((∀ k, D k (uu (cornerPotential Q h0) h0) x = 0) ∧ E2 (roundFlux Q P0 x - P0) ≤ 18 * Q ^ 2 / 343) ∨
    ((∀ k, D k (uu (cornerPotential Q h0) h0) x = roundFlux Q P0 x k - P0 k) ∧
      18 * Q ^ 2 / 343 < E2 (roundFlux Q P0 x - P0) ∧ s1 x < 7 / 3) := by
  have hw := ww_pos x
  have hs := s1_pos x
  have h1 := ww_sq x
  have s1x := one_le_s1 x
  have wsq : ww x ^ 2 = 1 / s1 x := by field_simp; exact h1
  have e6 : ww x ^ 6 = 1 / s1 x ^ 3 := by
    rw [show ww x ^ 6 = (ww x ^ 2) ^ 3 by ring, wsq]; ring
  have hab : -(Q * √(6 / 7)) ≤ -(Q * √(3 / 7)) := by
    have : √(3 / 7) ≤ √(6 / 7) := Real.sqrt_le_sqrt (by norm_num)
    nlinarith
  rw [uu_cornerPotential, E2_round, e6]
  rcases le_or_gt (s1 x) (7 / 6) with hl | hl
  · left
    have h2 : √(6 / 7) ≤ ww x := by
      refine Real.sqrt_le_iff.2 ⟨hw.le, ?_⟩
      rw [wsq, le_div_iff₀ hs]; linarith
    have h3 : well Q x ≤ -(Q * √(6 / 7)) := by unfold well; nlinarith
    constructor
    · intro k
      have : IsLocalMin (fun x => max (-(Q * √(6 / 7))) (min (well Q x) (-(Q * √(3 / 7))))) x :=
        Eventually.of_forall fun z => by
          simp only [max_eq_left ((min_le_left _ _).trans h3)]; exact le_max_left _ _
      unfold D; rw [this.fderiv_eq_zero]; rfl
    · rw [div_le_div_iff₀ (by norm_num) (by norm_num)]
      rw [mul_one_div, div_mul_eq_mul_div, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
      have : 343 * (s1 x - 1) ≤ 36 * s1 x ^ 3 := by nlinarith [mul_nonneg (sub_nonneg.2 s1x) (sub_nonneg.2 hl), sq_nonneg (s1 x - 7/6)]
      nlinarith [mul_le_mul_of_nonneg_left this (sq_nonneg Q)]
  · rcases le_or_gt (7 / 3) (s1 x) with hr | hr
    · left
      have h2 : ww x ≤ √(3 / 7) := by
        refine Real.le_sqrt_of_sq_le ?_
        rw [wsq, div_le_iff₀ hs]; linarith
      have h3 : -(Q * √(3 / 7)) ≤ well Q x := by unfold well; nlinarith
      constructor
      · intro k
        have : IsLocalMax (fun x => max (-(Q * √(6 / 7))) (min (well Q x) (-(Q * √(3 / 7))))) x :=
          Eventually.of_forall fun z => by
            simp only [min_eq_right h3, max_eq_right hab]; exact max_le hab (min_le_right _ _)
        unfold D; rw [this.fderiv_eq_zero]; rfl
      · rw [div_le_div_iff₀ (by norm_num) (by norm_num)]
        rw [mul_one_div, div_mul_eq_mul_div, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
        have : 343 * (s1 x - 1) ≤ 36 * s1 x ^ 3 := by
          nlinarith [mul_nonneg (sub_nonneg.2 hr) (sub_nonneg.2 s1x), sq_nonneg (s1 x - 7/3), mul_nonneg (sub_nonneg.2 hr) (sq_nonneg (s1 x))]
        nlinarith [mul_le_mul_of_nonneg_left this (sq_nonneg Q)]
    · right
      refine ⟨fun k => ?_, ?_, hr⟩
      · have h2 : ww x < √(6 / 7) := by
          refine Real.lt_sqrt_of_sq_lt ?_
          rw [wsq, div_lt_iff₀ hs]; linarith
        have h3 : √(3 / 7) < ww x := by
          refine (Real.sqrt_lt' hw).2 ?_
          rw [wsq, lt_div_iff₀ hs]; linarith
        have h4 : -(Q * √(6 / 7)) < well Q x := by unfold well; nlinarith
        have h5 : well Q x < -(Q * √(3 / 7)) := by unfold well; nlinarith
        have cw : ContinuousAt (well Q) x := (hasFDerivAt_well Q x).continuousAt
        have : (fun x => max (-(Q * √(6 / 7))) (min (well Q x) (-(Q * √(3 / 7))))) =ᶠ[𝓝 x] well Q := by
          filter_upwards [Filter.Tendsto.eventually_const_lt h4 cw, Filter.Tendsto.eventually_lt_const h5 cw] with z z1 z2
          rw [min_eq_left z2.le, max_eq_right z1.le]
        have e := D_well Q k x
        unfold D at e ⊢
        rw [this.fderiv_eq, e]
        simp [roundFlux, ww_three]
      · rw [div_lt_div_iff₀ (by norm_num) (by norm_num)]
        rw [mul_one_div, div_mul_eq_mul_div, div_mul_eq_mul_div, lt_div_iff₀ (by positivity)]
        have : 36 * s1 x ^ 3 < 343 * (s1 x - 1) := by
          nlinarith [mul_pos (sub_pos.2 hl) (sub_pos.2 hr), mul_pos (mul_pos (sub_pos.2 hl) (sub_pos.2 hr)) hs]
        nlinarith [mul_lt_mul_of_pos_left this (pow_pos hQ 2)]

theorem far_zone {x : V} (h : 2 ≤ ‖x‖) : 7 / 3 ≤ s1 x := by
  have h1 := norm_sq_le_sumsq x
  unfold s1; nlinarith

theorem abs_roundFlux_sub (Q : ℝ) (P0 x : V) (k : Fin 3) : |roundFlux Q P0 x k - P0 k| ≤ |Q| := by
  have h1 : roundFlux Q P0 x k - P0 k = Q * (ww x ^ 2 * (x k * ww x)) := by
    unfold roundFlux; rw [ww_three]; ring
  have h2 : |x k * ww x| ≤ 1 := by rw [abs_mul, abs_of_pos (ww_pos x)]; exact abs_mul_ww x k
  have h3 : ww x ^ 2 ≤ 1 := pow_le_one₀ (ww_pos x).le (ww_le_one x)
  rw [h1, abs_mul, abs_mul, abs_of_nonneg (sq_nonneg (ww x))]
  calc |Q| * (ww x ^ 2 * |x k * ww x|) ≤ |Q| * (1 * 1) := by gcongr
    _ = |Q| := by ring

theorem abs_D_roundFlux (Q : ℝ) (P0 x : V) (i j : Fin 3) : |D j (fun z => roundFlux Q P0 z i) x| ≤ 4 * |Q| := by
  rw [D_roundFlux, ww_three, ww_five, abs_mul, mul_comm]
  refine mul_le_mul_of_nonneg_right ?_ (abs_nonneg Q)
  have h1 : |x i * ww x| ≤ 1 := by rw [abs_mul, abs_of_pos (ww_pos x)]; exact abs_mul_ww x i
  have h2 : |x j * ww x| ≤ 1 := by rw [abs_mul, abs_of_pos (ww_pos x)]; exact abs_mul_ww x j
  have h3 : ww x ^ 3 ≤ 1 := pow_le_one₀ (ww_pos x).le (ww_le_one x)
  have h4 := pow_pos (ww_pos x) 3
  have h5 : |3 * (x i * x j) * ww x ^ 5| ≤ 3 := by
    rw [show 3 * (x i * x j) * ww x ^ 5 = 3 * (ww x ^ 3 * ((x i * ww x) * (x j * ww x))) by ring]
    rw [abs_mul, abs_mul, abs_mul, abs_of_pos h4, abs_of_pos (show (0 : ℝ) < 3 by norm_num)]
    calc 3 * (ww x ^ 3 * (|x i * ww x| * |x j * ww x|)) ≤ 3 * (1 * (1 * 1)) := by gcongr
      _ = 3 := by norm_num
  refine (abs_sub _ _).trans ?_
  have h6 : |if i = j then ww x ^ 3 else 0| ≤ 1 := by
    split_ifs
    · rw [abs_of_pos h4]; exact h3
    · simp
  linarith

theorem continuous_roundFlux (Q : ℝ) (P0 : V) : Continuous (roundFlux Q P0) :=
  continuous_pi fun i =>
    Differentiable.continuous (𝕜 := ℝ) fun x => (hasFDerivAt_roundFlux Q P0 i x).differentiableAt

theorem continuous_cornerEnergy (Q : ℝ) (h0 P0 : V) : Continuous (cornerEnergy Q h0 P0) := by
  have : Continuous E2 := contDiff_E2.continuous
  unfold cornerEnergy
  fun_prop

/-- **The setting with corners is not empty:** any host's push `h0`, any host's flux `P0`, any `Q > 0`. -/
theorem setting_corner {Q : ℝ} (hQ : 0 < Q) (h0 P0 : V) :
    CornerSetting (cornerEnergy Q h0 P0) univ (cornerPotential Q h0) (roundFlux Q P0) (roundCharge Q) P0 h0 |Q| := by
  have lip : ∃ C : ℝ≥0, LipschitzWith C (cornerPotential Q h0) := by
    obtain ⟨C, hC⟩ := lipschitz_linear h0
    have hw : LipschitzWith (3 * ⟨Q, hQ.le⟩) (well Q) :=
      lipschitz_of_slopes (fun x => (hasFDerivAt_well Q x).differentiableAt) fun x k => by
        rw [D_well]
        have h2 : |x k * ww x| ≤ 1 := by rw [abs_mul, abs_of_pos (ww_pos x)]; exact abs_mul_ww x k
        have h3 : ww x ^ 2 ≤ 1 := pow_le_one₀ (ww_pos x).le (ww_le_one x)
        rw [show Q * (ww x ^ 3 * x k) = Q * (ww x ^ 2 * (x k * ww x)) by ring, abs_mul, abs_mul,
          abs_of_nonneg (sq_nonneg (ww x)), abs_of_pos hQ]
        calc Q * (ww x ^ 2 * |x k * ww x|) ≤ Q * (1 * 1) := by gcongr
          _ = Q := by ring
    exact ⟨_, hC.add ((hw.min_const _).const_max _)⟩
  have cP := continuous_roundFlux Q P0
  have bP (x : V) (j : Fin 3) : |roundFlux Q P0 x j| ≤ |Q| + ‖P0‖ := by
    have h1 := abs_roundFlux_sub Q P0 x j
    have h2 : |P0 j| ≤ ‖P0‖ := norm_le_pi_norm P0 j
    have h3 := abs_add_le (roundFlux Q P0 x j - P0 j) (P0 j)
    rw [sub_add_cancel] at h3
    linarith
  have lP (j : Fin 3) : LipschitzWith (3 * ⟨4 * |Q|, by positivity⟩) fun x => roundFlux Q P0 x j :=
    lipschitz_of_slopes (fun x => (hasFDerivAt_roundFlux Q P0 j x).differentiableAt) fun x k =>
      abs_D_roundFlux Q P0 x j k
  have round := setting_round Q P0
  obtain ⟨Cy, hCy⟩ := lip
  refine
    { potential := ⟨Cy, hCy⟩
      flux_measurable := cP.measurable
      energy_measurable := ((continuous_cornerEnergy Q h0 P0).comp cP).measurable
      flux_bounded := ⟨|Q| + ‖P0‖, fun x => (pi_norm_le_iff_of_nonneg (by positivity)).2 fun j => bP x j⟩
      values := fun _ => trivial
      value0 := trivial
      law := ?_
      host := ?_
      source := fun f ⟨E, hf⟩ hs => tested_source lP bP round.source hf hs
      charge := round.charge
      far := round.far
      far_push := ?_ }
  · filter_upwards [hCy.ae_differentiableAt (μ := volume)] with x hx v _
    have e (k : Fin 3) : D k (cornerPotential Q h0) x = h0 k + D k (uu (cornerPotential Q h0) h0) x := by
      rw [D_uu hx]; ring
    simp only [e]
    unfold cornerEnergy
    rcases two_zones hQ h0 P0 x with ⟨z1, z2⟩ | ⟨z1, z2, _⟩
    · rw [max_eq_left (sub_nonpos.2 z2)]
      have := le_max_left 0 (E2 (v - P0) - 18 * Q ^ 2 / 343)
      simp only [z1, Fin.sum_univ_three]; linarith
    · rw [max_eq_right (sub_pos.2 z2).le]
      have h1 := le_max_right 0 (E2 (v - P0) - 18 * Q ^ 2 / 343)
      refine le_trans ?_ (add_le_add_right h1 _)
      simp only [z1, E2, Pi.sub_apply, Fin.sum_univ_three]
      nlinarith [sq_nonneg (roundFlux Q P0 x 0 - v 0), sq_nonneg (roundFlux Q P0 x 1 - v 1),
        sq_nonneg (roundFlux Q P0 x 2 - v 2)]
  · intro v _
    unfold cornerEnergy
    have h1 : E2 (P0 - P0) = 0 := by simp [E2]
    rw [h1, max_eq_left (by have := sq_nonneg Q; linarith)]
    have := le_max_left 0 (E2 (v - P0) - 18 * Q ^ 2 / 343)
    simp only [Fin.sum_univ_three]; linarith
  · intro ε hε
    refine ⟨2, ?_⟩
    filter_upwards [hCy.ae_differentiableAt (μ := volume)] with x hx h2 k
    rw [← D_uu hx h0 k]
    rcases two_zones hQ h0 P0 x with ⟨z1, _⟩ | ⟨_, _, z3⟩
    · rw [z1 k, abs_zero]; exact hε.le
    · exact absurd z3 (not_lt.2 (far_zone h2))

/-- the own field of this satellite has finite energy: its own push is nil beyond distance 2 -/
theorem corner_finite_energy {Q : ℝ} (hQ : 0 < Q) (h0 P0 : V) :
    Integrable fun x => ‖fun k => D k (cornerPotential Q h0) x - h0 k‖ * ‖roundFlux Q P0 x - P0‖ := by
  have h := setting_corner hQ h0 P0
  have hp (x : V) : ‖roundFlux Q P0 x - P0‖ ≤ |Q| :=
    (pi_norm_le_iff_of_nonneg (abs_nonneg Q)).2 fun k => abs_roundFlux_sub Q P0 x k
  have z : ∀ᵐ x, ‖fun k => D k (cornerPotential Q h0) x - h0 k‖ ≤ |Q| ∧
      (2 < ‖x‖ → ‖fun k => D k (cornerPotential Q h0) x - h0 k‖ = 0) := by
    filter_upwards [h.ae_diff] with x hx
    have e : (fun k => D k (cornerPotential Q h0) x - h0 k) = fun k => D k (uu (cornerPotential Q h0) h0) x := by
      funext k; rw [D_uu hx]
    rw [e]
    rcases two_zones hQ h0 P0 x with ⟨z1, _⟩ | ⟨z1, _, z3⟩
    · have : (fun k => D k (uu (cornerPotential Q h0) h0) x) = 0 := funext z1
      rw [this, norm_zero]; exact ⟨abs_nonneg Q, fun _ => rfl⟩
    · have : (fun k => D k (uu (cornerPotential Q h0) h0) x) = roundFlux Q P0 x - P0 := funext z1
      rw [this]; exact ⟨hp x, fun h2 => absurd z3 (not_lt.2 (far_zone h2.le))⟩
  have m1 : Measurable fun x => ‖fun k => D k (cornerPotential Q h0) x - h0 k‖ * ‖roundFlux Q P0 x - P0‖ :=
    (measurable_pi_lambda _ fun k => (measurable_D k _).sub_const _).norm.mul
      (h.flux_measurable.sub_const _).norm
  -- outside the ball of radius 2 it is nil at almost every place
  have b1 : Integrable fun x => (Metric.closedBall (0 : V) 2).indicator
      (fun x => ‖fun k => D k (cornerPotential Q h0) x - h0 k‖ * ‖roundFlux Q P0 x - P0‖) x := by
    refine integrable_of_ball (B := |Q| * |Q|) (R := 2)
      (m1.indicator Metric.isClosed_closedBall.measurableSet).aestronglyMeasurable ?_ fun x hx => ?_
    · filter_upwards [z] with x hx
      by_cases hS : x ∈ Metric.closedBall (0 : V) 2
      · rw [indicator_of_mem hS, abs_of_nonneg (by positivity)]
        exact mul_le_mul hx.1 (hp x) (norm_nonneg _) (abs_nonneg _)
      · rw [indicator_of_notMem hS, abs_zero]; positivity
    · rw [indicator_of_notMem]; simpa using hx
  refine b1.congr ?_
  filter_upwards [z] with x hx
  by_cases hS : x ∈ Metric.closedBall (0 : V) 2
  · rw [indicator_of_mem hS]
  · rw [indicator_of_notMem hS, hx.2 (by simpa using hS), zero_mul]

/-- a function that is flat and then rises has no slope at the corner -/
theorem no_slope_at_corner {c : ℝ} (hc : 0 < c) : ¬ DifferentiableAt ℝ (fun t : ℝ => max 0 (c * (2 * t + t ^ 2))) 0 := by
  intro h
  have h1 := h.hasDerivAt
  have r : HasDerivWithinAt (fun t : ℝ => max 0 (c * (2 * t + t ^ 2))) (2 * c) (Ici 0) 0 := by
    have d : HasDerivAt (fun t : ℝ => c * (2 * t + t ^ 2)) (2 * c) 0 := by
      have := (((hasDerivAt_id (0 : ℝ)).const_mul 2).fun_add ((hasDerivAt_id (0 : ℝ)).fun_pow 2)).const_mul c
      refine (this.congr_deriv ?_)
      simp; ring
    refine d.hasDerivWithinAt.congr (fun t ht => max_eq_right ?_) (by simp)
    have : (0 : ℝ) ≤ t := ht
    positivity
  have l : HasDerivWithinAt (fun t : ℝ => max 0 (c * (2 * t + t ^ 2))) 0 (Icc (-1) 0) 0 := by
    refine (hasDerivWithinAt_const (0 : ℝ) (Icc (-1 : ℝ) 0) (0 : ℝ)).congr (fun t ht => max_eq_left ?_) (by simp)
    have h2 : 2 * t + t ^ 2 ≤ 0 := by nlinarith [ht.1, ht.2]
    nlinarith
  have e1 := (uniqueDiffWithinAt_Ici (0 : ℝ)).eq_deriv _ h1.hasDerivWithinAt r
  have e2 := ((uniqueDiffOn_Icc (show (-1 : ℝ) < 0 by norm_num)) 0 ⟨by norm_num, le_rfl⟩).eq_deriv _
    h1.hasDerivWithinAt l
  linarith

/-- **The flux does pass through a corner:** at distance `1/√6` the energy has no slope at the flux, so that
T3 and T4 for smooth energies say nothing about this satellite. -/
theorem corner_is_met {Q : ℝ} (hQ : 0 < Q) (h0 P0 : V) :
    ¬ DifferentiableAt ℝ (cornerEnergy Q h0 P0) (roundFlux Q P0 (Pi.single 0 √(1 / 6))) := by
  intro h
  set x : V := Pi.single 0 √(1 / 6) with hx
  set p : V := roundFlux Q P0 x - P0 with hp
  have sx : s1 x = 7 / 6 := by
    have : √(1 / 6) ^ 2 = (1 / 6 : ℝ) := Real.sq_sqrt (by norm_num)
    simp only [s1, hx, Fin.sum_univ_three, Pi.single_apply]
    simp only [this, Fin.isValue, ite_true, show (1 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 0 by decide, ite_false]
    norm_num
  have e2 : E2 p = 18 * Q ^ 2 / 343 := by
    have h1 := ww_sq x
    rw [sx] at h1
    have h2 : ww x ^ 2 = 6 / 7 := by linarith
    rw [hp, E2_round, sx, show ww x ^ 6 = (ww x ^ 2) ^ 3 by ring, h2]; ring
  have line : HasDerivAt (fun t : ℝ => roundFlux Q P0 x + t • p) p 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const p).const_add (roundFlux Q P0 x)
  have h1 : DifferentiableAt ℝ (fun t : ℝ => cornerEnergy Q h0 P0 (roundFlux Q P0 x + t • p)) 0 := by
    have h' : DifferentiableAt ℝ (cornerEnergy Q h0 P0) (roundFlux Q P0 x + (0 : ℝ) • p) := by
      rw [zero_smul, add_zero]; exact h
    exact h'.comp (0 : ℝ) line.differentiableAt
  have h2 : DifferentiableAt ℝ (fun t : ℝ => ∑ k, h0 k * (roundFlux Q P0 x + t • p) k) 0 :=
    ((hasFDerivAt_linear h0 _).differentiableAt).comp (0 : ℝ) line.differentiableAt
  have h3 := h1.fun_sub h2
  refine no_slope_at_corner (c := 18 * Q ^ 2 / 343) (by positivity) (h3.congr_of_eventuallyEq
    (Eventually.of_forall fun t => ?_))
  have e3 : roundFlux Q P0 x + t • p - P0 = (1 + t) • p := by rw [hp]; module
  have e4 : E2 ((1 + t) • p) = (1 + t) ^ 2 * E2 p := by
    simp only [E2, Pi.smul_apply, smul_eq_mul, Fin.sum_univ_three]; ring
  simp only [cornerEnergy, e3, e4, e2, add_sub_cancel_left]
  congr 1; ring

/-- **T8 (b) is not empty:** for every host's pull `g0` and flux `P0` there are an energy with a corner, a
flux that passes it and a satellite of positive smooth charge that meet all hypotheses of
`no_shared_push_corners` and of `no_shared_push_finite_energy`. -/
theorem no_shared_push_corners_not_empty (g0 P0 : V) :
    ∃ (Ψ : V → ℝ) (y : V → ℝ) (P : V → V) (ρ : V → ℝ) (h0 : V) (K : ℝ),
      CornerSetting Ψ univ y P ρ P0 h0 K ∧ (Integrable fun x => ‖fun k => D k y x - h0 k‖ * ‖P x - P0‖) ∧
        (0 < ∫ x, ρ x) ∧ (∀ i, g0 i + h0 i = 0) ∧ (∀ x, 0 < ρ x) ∧ ∃ x, ¬ DifferentiableAt ℝ Ψ (P x) :=
  ⟨_, _, _, _, -g0, _, setting_corner one_pos (-g0) P0, corner_finite_energy one_pos (-g0) P0,
    integral_pos_of_pos (setting_round 1 P0).charge (roundCharge_pos one_pos), fun i => by simp,
    roundCharge_pos one_pos, _, corner_is_met one_pos (-g0) P0⟩

end LCC25
#print axioms LCC25.tested_source
#print axioms LCC25.two_zones
#print axioms LCC25.setting_corner
#print axioms LCC25.corner_finite_energy
#print axioms LCC25.corner_is_met
#print axioms LCC25.no_shared_push_corners_not_empty
