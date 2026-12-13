import QW5EF_Bound

/-!
# QW5EF_Energy — the weak-form energy identity for the galaxy medium and the discharged bound (F4, F5, W1)

Lane QW5_ELV1_FINISH, wave 2026-12-12. Criteria: `FROZEN_CRITERIA.md`. Information only: this
adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

* F4 `T4_energy_conserved_galaxy_weak` — the frozen C-d of QW4_ELV1_CENTER, now PROVED: for the
  record's galaxy medium `galG`, A > 0, ψ C² compactly supported on the window, and the wave equation
  asked ONLY off the centre worldline, the energy `energy A GALift ψ` is constant on the window. The
  proof is QW4's frozen route completed: differentiate the slice integral under the integral sign
  (F1 supplies the pointwise derivative at every point, the centre included), identify the integral
  of the derivative as the flux integral (F2 + `local_conservation`, a.e.), and kill it by the
  excision lemma (F3). Then the monotonicity argument of the record's `energy_conservedW`.
* F5 `T5_growth_bound_galaxy_discharged` — A6's `growth_bound` (Grow7 D-a) with `hcons` DISCHARGED
  by F4. Delivered in two forms: the general continuous-slot `K` version with the conservation slot
  as an explicit hypothesis (`T5_growth_bound_galaxy_slot`, exactly D33's class), and the discharged
  version at `K = fun _ => A`, `k0 = A` — the constant-K case QW4's C-e freezes. A general
  CONTINUOUS K has no slice derivative, so F4 cannot discharge the slot there; that limitation is
  reported, not hidden.
* W1 — the hypothesis set is non-vacuous at k = 0: `galG a0 0 R0 = 0` identically, so an explicit
  non-zero C² time-independent compactly supported profile satisfies the off-centre wave equation and
  F4 applies to it.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF

open ELV1.D3

set_option linter.unusedVariables false

/-! ## support and continuity of the two slice integrands -/

theorem suppKI_eDen_gal (A : ℝ) {a0 k R0 : ℝ} {I : Set ℝ} (hI : IsOpen I)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {ψ : (Fin 4 → ℝ) → ℝ} (hS : SuppKI I Ks ψ) :
    SuppKI I Ks (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) := fun z hz hz' => by
  have hp : ∀ μ : Fin 4, pdi ψ μ z = 0 := fun μ => (hS.pdi hI hKs μ) z hz hz'
  simp [eDen, hp]

theorem suppKI_dEdt_gal (A : ℝ) {a0 k R0 : ℝ} {I : Set ℝ} (hI : IsOpen I)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) {ψ : (Fin 4 → ℝ) → ℝ} (hS : SuppKI I Ks ψ) :
    SuppKI I Ks (QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ) := fun z hz hz' => by
  have hp : ∀ μ : Fin 4, pdi ψ μ z = 0 := fun μ => (hS.pdi hI hKs μ) z hz hz'
  have hpp : ∀ μ ν : Fin 4, pdi (pdi ψ μ) ν z = 0 := fun μ ν =>
    ((hS.pdi hI hKs μ).pdi hI hKs ν) z hz hz'
  unfold QW4EC.dEdt
  simp [hp, hpp]

theorem continuous_eDen_gal {a0 k R0 : ℝ} (ha : 0 < a0) (hR0 : 0 < R0) (A : ℝ)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) :
    Continuous (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) := by
  have hp : ∀ μ : Fin 4, Continuous (pdi ψ μ) := fun μ => continuous_pdi (hψ.of_le (by norm_num)) μ
  have hG : ∀ i j : Fin 3, Continuous (QW4EC.GALift a0 k R0 i j) := fun i j =>
    QW4EC.continuous_GALift ha hR0 i j
  unfold eDen
  refine continuous_const.mul (Continuous.add (continuous_const.mul ((hp 0).pow 2)) ?_)
  exact continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ =>
    ((hG i j).mul (hp i.succ)).mul (hp j.succ)

/-! ## F4: the weak-form energy identity for the galaxy medium -/

/-- F4 (= QW4's frozen C-d): ENERGY IS CONSERVED for the record's galaxy medium `galG` in weak form,
    with the wave equation asked only OFF the centre worldline. -/
theorem T4_energy_conserved_galaxy_weak {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (A : ℝ) (hA : 0 < A) {T : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) → Fin.tail z ≠ 0 →
      A * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux (QW4EC.GALift a0 k R0) ψ j) j.succ z) :
    ∀ t ∈ Ioo (-1) (T + 1), ∀ s ∈ Ioo (-1) (T + 1),
      energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ t = energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ s := by
  have hI : IsOpen (Ioo (-1) (T + 1)) := isOpen_Ioo
  have heC : Continuous (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) :=
    continuous_eDen_gal ha hR0 A hψ
  have hdC : Continuous (QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ) :=
    QW4EC.continuous_dEdt (A := A) (G := QW4EC.GALift a0 k R0) (ψ := ψ) hψ
      (fun i j => QW4EC.continuous_GALift ha hR0 i j)
  have hSe : SuppKI (Ioo (-1) (T + 1)) Ks (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) :=
    suppKI_eDen_gal A hI hKs hS
  have hSd : SuppKI (Ioo (-1) (T + 1)) Ks (QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ) :=
    suppKI_dEdt_gal A hI hKs hS
  have hderiv : ∀ t0 ∈ Ioo (-1) (T + 1),
      HasDerivAt (energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ) 0 t0 := by
    intro t0 ht0
    have hInt := QW4EC.hasDerivAt_sliceIntI_cont (I := Ioo (-1) (T + 1)) (Ks := Ks)
      (f := eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ)
      (f' := QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ) hI hKs heC hdC hSe hSd ht0
      (fun t ht y => hasDerivAt_eDen_gal ha hk hR0 A hψ t y)
    rw [energy_flux_integral_zero ha hk hR0 A hψ hKs hS hwave ht0] at hInt
    exact hInt
  intro t ht s hs
  have hmono : ∀ u ∈ Ioo (-1) (T + 1), ∀ v ∈ Ioo (-1) (T + 1), u ≤ v →
      energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ u = energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ v := by
    intro u hu v hv huv
    have hsub : Icc u v ⊆ Ioo (-1) (T + 1) := fun w hw =>
      ⟨lt_of_lt_of_le hu.1 hw.1, lt_of_le_of_lt hw.2 hv.2⟩
    have hc : ContinuousOn (energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ) (Icc u v) := fun w hw =>
      (hderiv w (hsub hw)).continuousAt.continuousWithinAt
    rcases eq_or_lt_of_le huv with h | h
    · rw [h]
    · obtain ⟨w, hw, hw'⟩ := exists_hasDerivAt_eq_slope (energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ)
        (fun _ => (0 : ℝ)) h hc (fun w hw => hderiv w (hsub (Ioo_subset_Icc_self hw)))
      have hne : v - u ≠ 0 := sub_ne_zero.2 h.ne'
      rw [eq_div_iff hne, zero_mul] at hw'
      linarith
  rcases le_total t s with h | h
  · exact hmono t ht s hs h
  · exact (hmono s hs t ht h).symm

/-! ## F5: A6's growth bound with the conservation slot -/

/-- the positivity of the galaxy quadratic form (galG_lower, as in `growth_bound_galaxy`) -/
theorem galG_psd {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (z : Fin 4 → ℝ)
    (v : Fin 3 → ℝ) :
    0 ≤ ∑ i : Fin 3, ∑ j : Fin 3, QW4EC.GALift a0 k R0 i j z * v i * v j := by
  have hw : 0 ≤ wGal a0 k R0 (Fin.tail z) := by
    unfold wGal
    have := gGal_nonneg (R0 := R0) hk (Fin.tail z)
    positivity
  exact (mul_nonneg hw (Finset.sum_nonneg fun _ _ => sq_nonneg _)).trans
    (galG_lower ha hk hR0 _ v)

/-- F5, general slot: A6's growth bound for the galaxy medium with the conservation slot `hcons`
    carried as an explicit hypothesis (exactly D33's class, no longer undischarged in the record's
    sense: the slot is now a named parameter of a proved theorem) -/
theorem T5_growth_bound_galaxy_slot {a0 k R0 k0 ε T : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (hk0 : 0 < k0) (hε : 0 < ε) (hT : 0 ≤ T) {K : (Fin 4 → ℝ) → ℝ} {ψ : (Fin 4 → ℝ) → ℝ}
    (hψ : ContDiff ℝ 2 ψ) (hKc : Continuous K) (hK : ∀ z, k0 ≤ K z)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    (hcons : ∀ t ∈ Ioo (-1) (T + 1),
      energy K (QW4EC.GALift a0 k R0) ψ t = energy K (QW4EC.GALift a0 k R0) ψ 0) :
    ∀ t ∈ Icc 0 T, l2s ψ t ≤
      (l2s ψ 0 + 2 * energy K (QW4EC.GALift a0 k R0) ψ 0 / (k0 * ε ^ 2)) * Real.exp (ε * t) :=
  growth_bound hk0 hε hT hψ hKc (fun i j => QW4EC.continuous_GALift ha hR0 i j) hK
    (fun z v => galG_psd ha hk hR0 z v) hKs hS hcons

/-- F5, DISCHARGED: at the constant slot `K = fun _ => A` (and `k0 = A > 0`) the conservation slot
    is supplied by F4, so A6's growth bound holds for the galaxy medium with nothing assumed beyond
    the off-centre wave equation -/
theorem T5_growth_bound_galaxy_discharged {a0 k R0 A ε T : ℝ} (ha : 0 < a0) (hk : 0 ≤ k)
    (hR0 : 0 < R0) (hA : 0 < A) (hε : 0 < ε) (hT : 0 ≤ T) {ψ : (Fin 4 → ℝ) → ℝ}
    (hψ : ContDiff ℝ 2 ψ) {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks)
    (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) → Fin.tail z ≠ 0 →
      A * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux (QW4EC.GALift a0 k R0) ψ j) j.succ z) :
    ∀ t ∈ Icc 0 T, l2s ψ t ≤
      (l2s ψ 0 + 2 * energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ 0 / (A * ε ^ 2)) *
        Real.exp (ε * t) := by
  have h0 : (0 : ℝ) ∈ Ioo (-1) (T + 1) := ⟨by norm_num, by linarith⟩
  have hcons : ∀ t ∈ Ioo (-1) (T + 1),
      energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ t = energy (fun _ => A) (QW4EC.GALift a0 k R0) ψ 0 :=
    fun t ht => T4_energy_conserved_galaxy_weak ha hk hR0 A hA hψ hKs hS hwave t ht 0 h0
  exact T5_growth_bound_galaxy_slot ha hk hR0 hA hε hT hψ continuous_const
    (fun z => le_rfl) hKs hS hcons

/-! ## W1: the k = 0 witness -/

/-- at k = 0 the medium vanishes identically -/
theorem galG_zero_k {a0 R0 : ℝ} (ha : 0 < a0) (i j : Fin 3) (x : Fin 3 → ℝ) :
    galG a0 0 R0 i j x = 0 := by
  have hv : vGal 0 R0 x = 0 := by
    ext m
    simp [vGal]
  rw [QW4EC.galG_apply, hv, (Jv_hasFDerivAt_zero (n := 2) ha).fderiv]
  simp

/-- the lifted medium at k = 0 vanishes -/
theorem GALift_zero_k {a0 R0 : ℝ} (ha : 0 < a0) (i j : Fin 3) (z : Fin 4 → ℝ) :
    QW4EC.GALift a0 0 R0 i j z = 0 :=
  galG_zero_k ha i j (Fin.tail z)

/-- the witness profile: a smooth bump in the spatial variable, independent of time -/
noncomputable def psiWit : (Fin 4 → ℝ) → ℝ := fun z => Real.smoothTransition (1 - sq3 (Fin.tail z))

theorem contDiff_psiWit : ContDiff ℝ 2 psiWit := by
  have htail : ContDiff ℝ 2 (fun z : Fin 4 → ℝ => (Fin.tail z : Fin 3 → ℝ)) := by
    have e : (fun z : Fin 4 → ℝ => (Fin.tail z : Fin 3 → ℝ)) = QW4EC.tailCLM :=
      funext fun z => (QW4EC.tailCLM_apply z).symm
    rw [e]
    exact QW4EC.tailCLM.contDiff
  have hsq : ContDiff ℝ 2 (fun z : Fin 4 → ℝ => sq3 (Fin.tail z)) :=
    QW4EC.contDiff_sq3_fin3.comp htail
  unfold psiWit
  exact Real.smoothTransition.contDiff.comp (contDiff_const.sub hsq)

theorem pdi_psiWit_zero (z : Fin 4 → ℝ) : pdi psiWit 0 z = 0 := by
  have hz : emb (z 0) (Fin.tail z) = z := Fin.cons_self_tail z
  have hd : DifferentiableAt ℝ psiWit (emb (z 0) (Fin.tail z)) := by
    rw [hz]
    exact contDiff_psiWit.differentiable (by norm_num) z
  have h1 : HasDerivAt (fun s => psiWit (emb s (Fin.tail z)))
      (pdi psiWit 0 (emb (z 0) (Fin.tail z))) (z 0) := hasDerivAt_time hd
  have h2 : HasDerivAt (fun s => psiWit (emb s (Fin.tail z))) 0 (z 0) := by
    have hc : (fun s => psiWit (emb s (Fin.tail z))) =
        fun _ => psiWit (emb (z 0) (Fin.tail z)) := by
      funext s
      simp only [psiWit, tail_emb]
    rw [hc]
    exact hasDerivAt_const (z 0) (psiWit (emb (z 0) (Fin.tail z)))
  have huniq := h1.unique h2
  rwa [hz] at huniq

theorem psiWit_ne_zero : psiWit ≠ 0 := by
  intro h
  have h1 : psiWit (emb 0 0) = 0 := by
    have hc := congrFun h (emb 0 0)
    simpa using hc
  have h2 : psiWit (emb 0 0) = 1 := by
    have h3 : sq3 (0 : Fin 3 → ℝ) = 0 := by simp [sq3]
    simp only [psiWit, tail_emb, h3, sub_zero]
    exact Real.smoothTransition.one_of_one_le le_rfl
  rw [h2] at h1
  exact one_ne_zero h1

theorem suppKI_psiWit {T : ℝ} :
    SuppKI (Ioo (-1) (T + 1)) {y : Fin 3 → ℝ | sq3 y ≤ 2} psiWit := by
  intro z _ hz'
  have hz2 : ¬ (sq3 (Fin.tail z) ≤ 2) := by simpa using hz'
  have h1 : 1 - sq3 (Fin.tail z) < 0 := by
    have := not_le.mp hz2
    linarith
  exact Real.smoothTransition.zero_of_nonpos h1.le

theorem isCompact_Ks_wit : IsCompact {y : Fin 3 → ℝ | sq3 y ≤ 2} := isCompact_sq3_le 2

/-- W1: the off-centre wave equation holds trivially for the witness at k = 0 -/
theorem psiWit_wave {a0 R0 : ℝ} (ha : 0 < a0) (A T : ℝ) :
    ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) → Fin.tail z ≠ 0 →
      A * pdi (pdi psiWit 0) 0 z = ∑ j : Fin 3, pdi (gflux (QW4EC.GALift a0 0 R0) psiWit j) j.succ z := by
  intro z _ _
  have h0 : pdi psiWit 0 = fun _ => (0 : ℝ) := funext pdi_psiWit_zero
  have hg : ∀ j : Fin 3, gflux (QW4EC.GALift a0 0 R0) psiWit j = fun _ => (0 : ℝ) := by
    intro j
    funext w
    unfold gflux
    simp [GALift_zero_k ha, h0]
  have hL : A * pdi (pdi psiWit 0) 0 z = 0 := by
    rw [h0]
    simp [pdi_const]
  have hR : ∑ j : Fin 3, pdi (gflux (QW4EC.GALift a0 0 R0) psiWit j) j.succ z = 0 := by
    simp only [hg]
    simp [pdi_const]
  rw [hL, hR]

/-- W1: THE HYPOTHESIS SET IS NON-VACUOUS AT k = 0. A non-zero C² time-independent compactly
    supported profile satisfies F4's off-centre wave equation and F4's conclusion holds for it. -/
theorem witness_k0 {a0 R0 A : ℝ} (ha : 0 < a0) (hR0 : 0 < R0) (hA : 0 < A) {T : ℝ} (hT : 0 ≤ T) :
    psiWit ≠ 0 ∧ ContDiff ℝ 2 psiWit ∧
      (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ SuppKI (Ioo (-1) (T + 1)) Ks psiWit) ∧
      (∀ t ∈ Ioo (-1) (T + 1), ∀ s ∈ Ioo (-1) (T + 1),
        energy (fun _ => A) (QW4EC.GALift a0 0 R0) psiWit t =
          energy (fun _ => A) (QW4EC.GALift a0 0 R0) psiWit s) := by
  refine ⟨psiWit_ne_zero, contDiff_psiWit, ⟨_, isCompact_Ks_wit, suppKI_psiWit⟩, ?_⟩
  exact T4_energy_conserved_galaxy_weak ha le_rfl hR0 A hA contDiff_psiWit isCompact_Ks_wit
    suppKI_psiWit (psiWit_wave ha A T)

/-- W1b: F5's hypothesis set is non-vacuous at k = 0 as well — the same witness satisfies the
    discharged growth bound with `K = fun _ => A`, `k0 = A`. -/
theorem witness_k0_growth {a0 R0 A : ℝ} (ha : 0 < a0) (hR0 : 0 < R0) (hA : 0 < A) {T ε : ℝ}
    (hε : 0 < ε) (hT : 0 ≤ T) :
    ∀ t ∈ Icc 0 T, l2s psiWit t ≤
      (l2s psiWit 0 + 2 * energy (fun _ => A) (QW4EC.GALift a0 0 R0) psiWit 0 / (A * ε ^ 2)) *
        Real.exp (ε * t) :=
  T5_growth_bound_galaxy_discharged ha le_rfl hR0 hA hε hT contDiff_psiWit isCompact_Ks_wit
    suppKI_psiWit (psiWit_wave ha A T)

end QW5EF
