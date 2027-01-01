import LCC25_StretchedField

/-! LCC25, part 16: the setting is not empty for ANY energy that is smooth and stiff at the host's flux.
Given the energy, a push is chosen, the law is solved for the flux near the host's, and the charge is read
off. Nothing is said about the charge being the one of a given satellite. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped ContDiff

/-- the push as a function of the flux -/
noncomputable def grad (Ψ : V → ℝ) (v : V) : V := fun i => D i Ψ v

/-- the second slopes of the energy at one flux, as a linear map -/
noncomputable def second (Ψ : V → ℝ) (P0 : V) : V →L[ℝ] V :=
  ContinuousLinearMap.pi fun i => (ContinuousLinearMap.apply ℝ ℝ (Pi.single i 1 : V)).comp (fderiv ℝ (fderiv ℝ Ψ) P0)

theorem dot_second (Ψ : V → ℝ) (P0 v w : V) : dot (second Ψ P0 v) w = fderiv ℝ (fderiv ℝ Ψ) P0 v w := by
  rw [apply_eq_sum (fderiv ℝ (fderiv ℝ Ψ) P0 v) w]
  exact sum_congr rfl fun i _ => mul_comm _ _

theorem contDiffAt_grad {Ψ : V → ℝ} {P0 : V} (h : ContDiffAt ℝ 3 Ψ P0) : ContDiffAt ℝ 2 (grad Ψ) P0 :=
  contDiffAt_pi.2 fun _ => (h.fderiv_right (m := 2) (by norm_num)).clm_apply contDiffAt_const

theorem hasFDerivAt_grad {Ψ : V → ℝ} {P0 : V} (h : ContDiffAt ℝ 3 Ψ P0) : HasFDerivAt (grad Ψ) (second Ψ P0) P0 := by
  have h1 : HasFDerivAt (fderiv ℝ Ψ) (fderiv ℝ (fderiv ℝ Ψ) P0) P0 :=
    ((h.fderiv_right (m := 2) (by norm_num)).differentiableAt (by norm_num)).hasFDerivAt
  refine hasFDerivAt_pi.2 fun i => ?_
  exact ((ContinuousLinearMap.apply ℝ ℝ (Pi.single i 1 : V)).hasFDerivAt).comp P0 h1

theorem stiff_second {Ψ : V → ℝ} {P0 : V} (h : ContDiffAt ℝ 3 Ψ P0) {m : ℝ} (hm : 0 < m)
    (stiff : ∀ v, m * ‖v‖ ^ 2 ≤ fderiv ℝ (fderiv ℝ Ψ) P0 v v) : Stiff (second Ψ P0) m where
  pos := hm
  symm v w := by
    rw [dot_second, dot_second]
    exact h.isSymmSndFDerivAt (by simp; norm_num) v w
  coercive v := by rw [dot_second]; exact stiff v

/-- **The law can be solved for the flux near the host's,** and the solution is as smooth as is needed. -/
theorem local_law {Ψ : V → ℝ} {P0 : V} (hΨ : ContDiffAt ℝ 3 Ψ P0) {m : ℝ} (hm : 0 < m)
    (stiff : ∀ v, m * ‖v‖ ^ 2 ≤ fderiv ℝ (fderiv ℝ Ψ) P0 v v) {U : Set V} (hU : U ∈ 𝓝 P0) :
    ∃ (g : V → V) (A : V →L[ℝ] V) (C r : ℝ), 0 < C ∧ 0 < r ∧ (∀ v, A (second Ψ P0 v) = v) ∧
      ∀ y, ‖y - grad Ψ P0‖ < r → grad Ψ (g y) = y ∧ DifferentiableAt ℝ g y ∧ g y ∈ U ∧
        ‖fderiv ℝ g y - A‖ ≤ C * ‖y - grad Ψ P0‖ ∧ ‖g y - P0‖ ≤ C * ‖y - grad Ψ P0‖ := by
  have hB := stiff_second hΨ hm stiff
  have inj : Function.Injective (second Ψ P0 : V →ₗ[ℝ] V) := by
    refine (injective_iff_map_eq_zero _).2 fun v hv => ?_
    have h1 := hB.coercive v
    have h2 : second Ψ P0 v = 0 := hv
    have h3 : dot (0 : V) v = 0 := by simp [dot]
    rw [h2, h3] at h1
    have h4 : ‖v‖ ^ 2 ≤ 0 := by
      by_contra h
      nlinarith [mul_pos hm (not_le.1 h)]
    exact norm_eq_zero.1 (pow_eq_zero_iff (two_ne_zero)|>.1 (le_antisymm h4 (sq_nonneg _)))
  let Be : V ≃L[ℝ] V := (LinearEquiv.ofInjectiveEndo (second Ψ P0 : V →ₗ[ℝ] V) inj).toContinuousLinearEquiv
  have hBe : (Be : V →L[ℝ] V) = second Ψ P0 := by
    apply ContinuousLinearMap.ext; intro v; rfl
  have hG := contDiffAt_grad hΨ
  have hG' : HasFDerivAt (grad Ψ) (Be : V →L[ℝ] V) P0 := by rw [hBe]; exact hasFDerivAt_grad hΨ
  set g := hG.localInverse hG' two_ne_zero with hg
  have g2 : ContDiffAt ℝ 2 g (grad Ψ P0) := hG.to_localInverse hG' two_ne_zero
  have g0 : g (grad Ψ P0) = P0 := hG.localInverse_apply_image hG' two_ne_zero
  have st := hG.hasStrictFDerivAt' hG' two_ne_zero
  have gD : HasFDerivAt g (Be.symm : V →L[ℝ] V) (grad Ψ P0) := (st.to_localInverse).hasFDerivAt
  have right : ∀ᶠ y in 𝓝 (grad Ψ P0), grad Ψ (g y) = y := st.eventually_right_inverse
  have dg : ∀ᶠ y in 𝓝 (grad Ψ P0), DifferentiableAt ℝ g y :=
    (g2.eventually (by simp)).mono fun y hy => hy.differentiableAt (by norm_num)
  have inU : ∀ᶠ y in 𝓝 (grad Ψ P0), g y ∈ U := g2.continuousAt.eventually_mem (by rw [g0]; exact hU)
  obtain ⟨C1, hC1, b1⟩ := (((g2.fderiv_right (m := 1) (by norm_num)).differentiableAt
    (by norm_num)).hasFDerivAt.isBigO_sub).exists_pos
  obtain ⟨C2, hC2, b2⟩ := (gD.isBigO_sub).exists_pos
  obtain ⟨r, hr, hN⟩ := Metric.eventually_nhds_iff.1 (right.and (dg.and (inU.and (b1.bound.and b2.bound))))
  refine ⟨g, Be.symm, C1 + C2, r, by positivity, hr, fun v => ?_, fun y hy => ?_⟩
  · have : second Ψ P0 v = Be v := rfl
    rw [this]; exact Be.symm_apply_apply v
  · obtain ⟨n1, n2, n3, n4, n5⟩ := hN (by rwa [dist_eq_norm])
    rw [gD.fderiv] at n4
    rw [g0] at n5
    have hn := norm_nonneg (y - grad Ψ P0)
    exact ⟨n1, n2, n3, n4.trans (by gcongr; linarith), n5.trans (by gcongr; linarith)⟩

/-- **What is known of the satellite built here.** `w` falls off like `1/|x|`; the satellite's own flux and
push fall off like `w²`, its charge is positive. -/
structure Satellite (Ψ : V → ℝ) (P0 : V) (U : Set V) (y : V → ℝ) (P : V → V) (ρ w : V → ℝ) (K : ℝ) : Prop where
  values : ∀ x, P x ∈ U
  flux : Differentiable ℝ P
  pushes : Differentiable ℝ fun x => grad Ψ (P x)
  potential : ∀ x, HasFDerivAt y (dotL (grad Ψ (P x))) x
  no_curl : ∀ x i j, D j (fun z => grad Ψ (P z) i) x = D i (fun z => grad Ψ (P z) j) x
  source : ∀ x, ∑ j, D j (fun z => P z j) x = ρ x
  positive : ∀ x, 0 < ρ x
  charge : Integrable ρ
  w_range : ∀ x, 0 < w x ∧ w x ≤ 1
  w_far : ∀ x, (‖x‖ * w x) ^ 2 ≤ K
  w_four : Integrable fun x => w x ^ 4
  near_flux : ∀ x, ‖P x - P0‖ ≤ K * w x ^ 2
  near_push : ∀ x, ‖grad Ψ (P x) - grad Ψ P0‖ ≤ K * w x ^ 2
  slopes : ∀ x i j, |D j (fun z => P z i) x| ≤ K
  push_slopes : ∀ x i j, |D j (fun z => grad Ψ (P z) i) x| ≤ K

/-- **T5, for every energy.** Let the energy be three times continuously differentiable near the host's
flux `P0`, with positive second slope there in every direction. Then there is such a satellite, with its
flux as near `P0` as one likes. -/
theorem satellite_for_every_energy {Ψ : V → ℝ} {P0 : V} (hΨ : ContDiffAt ℝ 3 Ψ P0) {m : ℝ} (hm : 0 < m)
    (stiff : ∀ v, m * ‖v‖ ^ 2 ≤ fderiv ℝ (fderiv ℝ Ψ) P0 v v) {U : Set V} (hU : U ∈ 𝓝 P0) :
    ∃ (y : V → ℝ) (P : V → V) (ρ w : V → ℝ) (K : ℝ), Satellite Ψ P0 U y P ρ w K := by
  have hB := stiff_second hΨ hm stiff
  obtain ⟨g, A, C, r, hC, hr, hA, hg⟩ := local_law hΨ hm stiff hU
  set B := second Ψ P0 with hBdef
  set h0 := grad Ψ P0 with hh0
  set b : ℝ := ‖B‖ * (1 / m + 1) with hb
  set d : ℝ := ‖B‖ + 9 * ‖B‖ ^ 2 * (1 / m + 1) ^ 2 with hd
  have b0 : 0 ≤ b := by positivity
  have d0 : 0 ≤ d := by positivity
  set M : ℝ := 3 * C * b * d with hM
  have M0 : 0 ≤ M := by positivity
  set ε : ℝ := min r 1 / (2 * (b + M + 1)) with hεd
  have hε : 0 < ε := by positivity
  have e1 : ε * (b + M + 1) = min r 1 / 2 := by rw [hεd]; field_simp
  have e2 : ε * b < r := by
    have h1 : min r 1 ≤ r := min_le_left _ _
    nlinarith [mul_nonneg hε.le M0]
  have e3 : ε * M ≤ 1 := by
    have h1 : min r 1 ≤ 1 := min_le_right _ _
    nlinarith [mul_nonneg hε.le b0]
  set H : V → V := field B h0 ε with hH
  have near (x : V) : ‖H x - h0‖ < r := by
    obtain ⟨w0, w1, _, _, h1, _⟩ := field_bounds hB hε.le h0 x
    have : wB B x ^ 2 ≤ 1 := pow_le_one₀ w0.le w1
    calc ‖H x - h0‖ ≤ ε * b * wB B x ^ 2 := h1
      _ ≤ ε * b * 1 := by gcongr
      _ < r := by rw [mul_one]; exact e2
  have hP (x : V) : HasFDerivAt (fun z => g (H z)) ((fderiv ℝ g (H x)).comp (fieldD B ε x)) x :=
    (hg (H x) (near x)).2.1.hasFDerivAt.comp x (hasFDerivAt_field hB h0 ε x)
  have slope (x : V) (i j : Fin 3) :
      D j (fun z => g (H z) i) x = fderiv ℝ g (H x) (fieldD B ε x (Pi.single j 1)) i := by
    unfold D
    rw [(hasFDerivAt_pi'.1 (hP x) i).fderiv]; rfl
  set ρ : V → ℝ := fun x => ∑ j, D j (fun z => g (H z) j) x with hρ
  -- the charge lies between twice and four times the same round charge
  have bounds (x : V) : |ρ x - 3 * ε * sB B x ^ (-5 / 2 : ℝ)| ≤ ε * sB B x ^ (-5 / 2 : ℝ) := by
    obtain ⟨w0, w1, _, w5, h1, h2, h3⟩ := field_bounds hB hε.le h0 x
    have h4 := (hg (H x) (near x)).2.2.2.1
    rw [w5, ← h3 A hA, hρ]
    simp only [slope]
    rw [← sum_sub_distrib]
    have h5 (j : Fin 3) : |fderiv ℝ g (H x) (fieldD B ε x (Pi.single j 1)) j - A (fieldD B ε x (Pi.single j 1)) j|
        ≤ C * (ε * b * wB B x ^ 2) * (ε * d * wB B x ^ 3) := by
      have h6 : fderiv ℝ g (H x) (fieldD B ε x (Pi.single j 1)) j - A (fieldD B ε x (Pi.single j 1)) j
          = ((fderiv ℝ g (H x) - A) (fieldD B ε x (Pi.single j 1))) j := by simp
      have h7 := h2 (Pi.single j 1)
      rw [Pi.norm_single, norm_one, mul_one] at h7
      rw [h6]
      refine (norm_le_pi_norm ((fderiv ℝ g (H x) - A) (fieldD B ε x (Pi.single j 1))) j).trans
        (((fderiv ℝ g (H x) - A).le_opNorm _).trans ?_)
      refine mul_le_mul (h4.trans ?_) h7 (norm_nonneg _) (by positivity)
      gcongr
    refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum fun j _ => h5 j).trans ?_)
    rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
    calc ((3 : ℕ) : ℝ) * (C * (ε * b * wB B x ^ 2) * (ε * d * wB B x ^ 3)) = (ε * M) * (ε * wB B x ^ 5) := by
          rw [hM]; push_cast; ring
      _ ≤ 1 * (ε * wB B x ^ 5) := by gcongr
      _ = ε * wB B x ^ 5 := one_mul _
  have spos (x : V) : 0 < sB B x ^ (-5 / 2 : ℝ) := Real.rpow_pos_of_pos (sB_pos hB x) _
  have pos (x : V) : 0 < ρ x := by
    have h1 := (abs_le.1 (bounds x)).1
    nlinarith [mul_pos hε (spos x)]
  have int : Integrable ρ := by
    refine ((integrable_sB hB (r := 5) (by norm_num)).const_mul (4 * ε)).mono' ?_ (ae_of_all _ fun x => ?_)
    · exact (Finset.measurable_fun_sum _ fun j _ => measurable_fderiv_apply_const ℝ _ _).aestronglyMeasurable
    · rw [Real.norm_of_nonneg (pos x).le]
      have h1 := (abs_le.1 (bounds x)).2
      linarith
  have push_eq (x : V) : grad Ψ (g (H x)) = H x := (hg (H x) (near x)).1
  have nA : 0 ≤ ‖A‖ := norm_nonneg A
  -- one constant for all
  set K : ℝ := C * (ε * b) + ε * b + 1 / m + (‖A‖ + C * r) * (ε * d) + ε * d with hK
  have k1 : 0 ≤ C * (ε * b) := by positivity
  have k2 : 0 ≤ ε * b := by positivity
  have k3 : 0 ≤ 1 / m := by positivity
  have k4 : 0 ≤ (‖A‖ + C * r) * (ε * d) := by positivity
  have k5 : 0 ≤ ε * d := by positivity
  refine ⟨fun z => dotL h0 z - ε * wB B z, fun z => g (H z), ρ, wB B, K, ?_⟩
  exact
    { values := fun x => (hg (H x) (near x)).2.2.1
      flux := fun x => (hP x).differentiableAt
      pushes := by simp only [push_eq]; exact fun x => (hasFDerivAt_field hB h0 ε x).differentiableAt
      potential := fun x => by rw [push_eq]; exact hasFDerivAt_wellB hB h0 ε x
      no_curl := fun x i j => by simp only [push_eq]; exact no_curl_field hB h0 ε x i j
      source := fun _ => rfl
      positive := pos
      charge := int
      w_range := fun x => ⟨(field_bounds hB hε.le h0 x).1, (field_bounds hB hε.le h0 x).2.1⟩
      w_far := fun x => by
        have h1 := (field_bounds hB hε.le h0 x).2.2.1
        have h2 : (‖x‖ * wB B x) ^ 2 ≤ 1 / m := by rw [le_div_iff₀ hm]; linarith
        linarith
      w_four := by
        have h1 := integrable_sB hB (r := 4) (by norm_num)
        refine h1.congr (ae_of_all _ fun x => ?_)
        have h2 : 1 ≤ sB B x := by
          have := one_le_sB hB x
          nlinarith [mul_nonneg hm.le (sq_nonneg ‖x‖)]
        exact (root_facts h2).2.2.2.2.2
      near_flux := fun x => by
        obtain ⟨_, _, _, _, h1, _⟩ := field_bounds hB hε.le h0 x
        calc ‖g (H x) - P0‖ ≤ C * ‖H x - h0‖ := (hg (H x) (near x)).2.2.2.2
          _ ≤ C * (ε * b * wB B x ^ 2) := by gcongr
          _ = C * (ε * b) * wB B x ^ 2 := by ring
          _ ≤ K * wB B x ^ 2 := by gcongr; linarith
      near_push := fun x => by
        obtain ⟨_, _, _, _, h1, _⟩ := field_bounds hB hε.le h0 x
        rw [push_eq]
        calc ‖H x - h0‖ ≤ ε * b * wB B x ^ 2 := h1
          _ ≤ K * wB B x ^ 2 := by gcongr; linarith
      slopes := fun x i j => by
        obtain ⟨w0, w1, _, _, _, h2, _⟩ := field_bounds hB hε.le h0 x
        have h7 := h2 (Pi.single j 1)
        rw [Pi.norm_single, norm_one, mul_one] at h7
        have h8 : wB B x ^ 3 ≤ 1 := pow_le_one₀ w0.le w1
        have h9 : ‖fderiv ℝ g (H x)‖ ≤ ‖A‖ + C * r := by
          have h3 := (hg (H x) (near x)).2.2.2.1
          have h4 := norm_add_le (fderiv ℝ g (H x) - A) A
          rw [sub_add_cancel] at h4
          have h5 : C * ‖H x - h0‖ ≤ C * r := by gcongr; exact (near x).le
          linarith
        rw [slope]
        refine (norm_le_pi_norm (fderiv ℝ g (H x) (fieldD B ε x (Pi.single j 1))) i).trans
          (((fderiv ℝ g (H x)).le_opNorm _).trans ?_)
        calc ‖fderiv ℝ g (H x)‖ * ‖fieldD B ε x (Pi.single j 1)‖ ≤ (‖A‖ + C * r) * (ε * d * wB B x ^ 3) := by
              gcongr
          _ ≤ (‖A‖ + C * r) * (ε * d * 1) := by gcongr
          _ ≤ K := by rw [mul_one]; linarith
      push_slopes := fun x i j => by
        obtain ⟨w0, w1, _, _, _, h2, _⟩ := field_bounds hB hε.le h0 x
        have h7 := h2 (Pi.single j 1)
        rw [Pi.norm_single, norm_one, mul_one] at h7
        have h8 : wB B x ^ 3 ≤ 1 := pow_le_one₀ w0.le w1
        have e : D j (fun z => H z i) x = fieldD B ε x (Pi.single j 1) i := by
          unfold D
          rw [(hasFDerivAt_pi'.1 (hasFDerivAt_field hB h0 ε x) i).fderiv]; rfl
        simp only [push_eq]
        rw [e]
        calc |fieldD B ε x (Pi.single j 1) i| ≤ ‖fieldD B ε x (Pi.single j 1)‖ :=
              norm_le_pi_norm (fieldD B ε x (Pi.single j 1)) i
          _ ≤ ε * d * wB B x ^ 3 := h7
          _ ≤ ε * d * 1 := by gcongr
          _ ≤ K := by rw [mul_one]; linarith }

/-- such a satellite meets every line of `Setting` -/
theorem Satellite.setting {Ψ : V → ℝ} {P0 : V} {U : Set V} {y : V → ℝ} {P : V → V} {ρ w : V → ℝ} {K : ℝ}
    (h : Satellite Ψ P0 U y P ρ w K) (oU : IsOpen U) (hU : P0 ∈ U) (hΨ : ContDiffOn ℝ 1 Ψ U) :
    Setting Ψ U P ρ P0 (K * K) where
  open_U := oU
  energy := hΨ
  values := h.values
  value0 := hU
  flux := h.flux
  pushes := h.pushes
  source := h.source
  no_curl := h.no_curl
  far x hx := by
    have hx0 : 0 < ‖x‖ := by linarith
    have h1 := h.near_flux x
    have h2 := h.w_far x
    have h3 : w x ^ 2 ≤ K / ‖x‖ ^ 2 := by
      rw [le_div_iff₀ (by positivity)]; linarith [show w x ^ 2 * ‖x‖ ^ 2 = (‖x‖ * w x) ^ 2 by ring]
    have hK : 0 ≤ K := (sq_nonneg _).trans h2
    calc ‖P x - P0‖ ≤ K * w x ^ 2 := h1
      _ ≤ K * (K / ‖x‖ ^ 2) := by gcongr
      _ = K * K / ‖x‖ ^ 2 := by ring
  charge := h.charge

theorem setting_for_every_energy {Ψ : V → ℝ} {P0 : V} (hΨ : ContDiffAt ℝ 3 Ψ P0) {m : ℝ} (hm : 0 < m)
    (stiff : ∀ v, m * ‖v‖ ^ 2 ≤ fderiv ℝ (fderiv ℝ Ψ) P0 v v) :
    ∃ (U : Set V) (P : V → V) (ρ : V → ℝ) (K : ℝ), Setting Ψ U P ρ P0 K ∧ (∀ x, 0 < ρ x) ∧ 0 < ∫ x, ρ x := by
  obtain ⟨U, hU1, hU2, hU3⟩ := eventually_nhds_iff.1 (hΨ.eventually (by simp))
  obtain ⟨y, P, ρ, w, K, h⟩ := satellite_for_every_energy hΨ hm stiff (hU2.mem_nhds hU3)
  exact ⟨U, P, ρ, K * K, h.setting hU2 hU3 fun x hx => ((hU1 x hx).of_le (by norm_num)).contDiffWithinAt,
    h.positive, integral_pos_of_pos h.charge h.positive⟩

/-- **T4 is not empty for any such energy:** with the host's pull `g0 = -grad Ψ(P0)` a satellite exists
that meets all hypotheses of `no_shared_push`. -/
theorem no_shared_push_not_empty_for {Ψ : V → ℝ} {P0 : V} (hΨ : ContDiffAt ℝ 3 Ψ P0) {m : ℝ} (hm : 0 < m)
    (stiff : ∀ v, m * ‖v‖ ^ 2 ≤ fderiv ℝ (fderiv ℝ Ψ) P0 v v) :
    ∃ (g0 : V) (U : Set V) (P : V → V) (ρ : V → ℝ) (K : ℝ),
      Setting Ψ U P ρ P0 K ∧ (0 < ∫ x, ρ x) ∧ (∀ i, g0 i + D i Ψ P0 = 0) ∧ (∀ x, 0 < ρ x) ∧ g0 = -grad Ψ P0 := by
  obtain ⟨U, P, ρ, K, h1, h2, h3⟩ := setting_for_every_energy hΨ hm stiff
  exact ⟨-grad Ψ P0, U, P, ρ, K, h1, h3, fun i => by simp [grad], h2, rfl⟩

end LCC25
#print axioms LCC25.hasFDerivAt_grad
#print axioms LCC25.stiff_second
#print axioms LCC25.local_law
#print axioms LCC25.satellite_for_every_energy
#print axioms LCC25.Satellite.setting
#print axioms LCC25.setting_for_every_energy
#print axioms LCC25.no_shared_push_not_empty_for
