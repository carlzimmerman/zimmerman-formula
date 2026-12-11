import ELV1.Hardy3

/-!
# ELV1.Energy4 — conserved positive energy for the reduced scalar sector on R^3 (addendum A3, statement E)

Lane ELV1, addendum A3 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A3.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

Spacetime R^4 = Fin 4 -> R, a point (t, y) is `Fin.cons t y` with y in R^3 = Fin 3 -> R. For
K psi_tt = sum_j d_j (sum_i G_ji d_i psi) with K, G time-independent, C^1, G symmetric, and a C^2 solution whose
spatial support is locally uniformly compact in t:

* `energy_conserved` (E2): E(t) = integral over R^3 of e(t, y) dy is constant, e = (1/2)(K psi_t^2 + G grad psi . grad psi).
  The time derivative passes under the integral (dominated, compact support); the pointwise identity E1 turns
  d_t e into a spatial divergence, and the integral of each spatial partial of a C^1 compactly supported function
  is zero (Mathlib's whole-space integration by parts).
* `energy_nonneg`, `energy_coercive` (E3): E >= 0 for K >= 0 and G positive semidefinite;
  E >= (K0/2) int psi_t^2 + (c0/2) int |grad psi|^2 for K >= K0 and G >= c0 I.

Finite propagation speed is not proved: compact spatial support is a hypothesis.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- the embedding y -> (t, y) -/
def emb (t : ℝ) (y : Fin 3 → ℝ) : Fin 4 → ℝ := Fin.cons t y

/-- its linear part v -> (0, v) -/
noncomputable def embL : (Fin 3 → ℝ) →L[ℝ] (Fin 4 → ℝ) :=
  LinearMap.toContinuousLinearMap
    { toFun := fun v => (Fin.cons (0 : ℝ) v : Fin 4 → ℝ)
      map_add' := fun u v => by
        funext k; refine Fin.cases ?_ (fun j => ?_) k <;> simp
      map_smul' := fun c v => by
        funext k; refine Fin.cases ?_ (fun j => ?_) k <;> simp }

theorem embL_apply (v : Fin 3 → ℝ) : embL v = (Fin.cons (0 : ℝ) v : Fin 4 → ℝ) := rfl

theorem emb_eq (t : ℝ) : emb t = fun y => (Fin.cons t 0 : Fin 4 → ℝ) + embL y := by
  funext y k; refine Fin.cases ?_ (fun j => ?_) k <;> simp [emb, embL_apply]

theorem hasFDerivAt_emb (t : ℝ) (y : Fin 3 → ℝ) : HasFDerivAt (emb t) embL y := by
  rw [emb_eq]; exact embL.hasFDerivAt.const_add _

theorem contDiff_emb (t : ℝ) : ContDiff ℝ 2 (emb t) := by
  rw [emb_eq]; exact contDiff_const.add embL.contDiff

theorem embL_single (j : Fin 3) : embL (Pi.single j 1) = (Pi.single j.succ 1 : Fin 4 → ℝ) := by
  funext k; refine Fin.cases ?_ (fun i => ?_) k
  · simp [embL_apply, Fin.succ_ne_zero]
  · simp [embL_apply, Pi.single_apply, Fin.succ_inj]

/-- the spatial partial of a slice is the spacetime partial at j.succ -/
theorem pdi_slice {f : (Fin 4 → ℝ) → ℝ} {t : ℝ} {y : Fin 3 → ℝ} (hf : DifferentiableAt ℝ f (emb t y))
    (j : Fin 3) : pdi (fun y => f (emb t y)) j y = pdi f j.succ (emb t y) := by
  have h := hf.hasFDerivAt.comp y (hasFDerivAt_emb t y)
  unfold pdi
  rw [show (fun y => f (emb t y)) = f ∘ emb t from rfl, h.fderiv]
  simp [embL_single]

/-- the time derivative along t -> (t, y) -/
theorem hasDerivAt_time {f : (Fin 4 → ℝ) → ℝ} {t : ℝ} {y : Fin 3 → ℝ}
    (hf : DifferentiableAt ℝ f (emb t y)) : HasDerivAt (fun s => f (emb s y)) (pdi f 0 (emb t y)) t := by
  have hl : HasDerivAt (fun s => emb s y) (Pi.single 0 1 : Fin 4 → ℝ) t := by
    rw [hasDerivAt_pi]
    intro k
    refine Fin.cases ?_ (fun j => ?_) k
    · simpa [emb] using hasDerivAt_id' t
    · simpa [emb, Pi.single_apply, Fin.succ_ne_zero] using hasDerivAt_const t (y j)
  exact hf.hasFDerivAt.comp_hasDerivAt t hl

theorem continuous_emb2 : Continuous fun q : ℝ × (Fin 3 → ℝ) => emb q.1 q.2 := by
  refine continuous_pi fun k => Fin.cases ?_ (fun j => ?_) k
  · simpa [emb] using (by fun_prop : Continuous fun q : ℝ × (Fin 3 → ℝ) => q.1)
  · simpa [emb] using (by fun_prop : Continuous fun q : ℝ × (Fin 3 → ℝ) => q.2 j)

/-- a partial derivative vanishes on an open set where the function vanishes -/
theorem pdi_zero_on {n : ℕ} {f : (Fin (n + 1) → ℝ) → ℝ} {W : Set (Fin (n + 1) → ℝ)} (hW : IsOpen W)
    (h0 : ∀ z ∈ W, f z = 0) (μ : Fin (n + 1)) : ∀ z ∈ W, pdi f μ z = 0 := by
  intro z hz
  have : f =ᶠ[𝓝 z] fun _ => 0 := eventually_of_mem (hW.mem_nhds hz) h0
  rw [pdi_eventuallyEq this, pdi_const]

/-- the integral over R^3 of a spatial partial of a C^1 compactly supported function is zero -/
theorem integral_pdi_zero {F : (Fin 3 → ℝ) → ℝ} (hF : ContDiff ℝ 1 F) {K : Set (Fin 3 → ℝ)}
    (hK : IsCompact K) (hz : ∀ y, y ∉ K → F y = 0) (j : Fin 3) : ∫ y, pdi F j y = 0 := by
  have hFc := hF.continuous
  have hW : IsOpen Kᶜ := hK.isClosed.isOpen_compl
  have hz' : ∀ y, y ∉ K → pdi F j y = 0 := fun y hy => pdi_zero_on hW (fun z hzK => hz z hzK) j y hy
  have i1 : Integrable fun y => fderiv ℝ F y (Pi.single j 1) * (fun _ => (1 : ℝ)) y :=
    (integrable_of_zero_off hK (continuous_pdi hF j).continuousOn hz').congr
      (Eventually.of_forall fun y => by simp [pdi])
  have hc0 : ∀ y, fderiv ℝ (fun _ : Fin 3 → ℝ => (1 : ℝ)) y = 0 := fun y => fderiv_const_apply 1
  have i2 : Integrable fun y => F y * fderiv ℝ (fun _ => (1 : ℝ)) y (Pi.single j 1) := by
    simp only [hc0, zero_apply, mul_zero]
    exact integrable_zero _ _ _
  have i3 : Integrable fun y => F y * (fun _ => (1 : ℝ)) y := by
    simpa using integrable_of_zero_off hK hFc.continuousOn hz
  have h := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable i1 i2 i3
    (fun y _ => (hF.differentiable one_ne_zero) y) (fun y _ => differentiableAt_const _)
  simp only [hc0, zero_apply, mul_zero, mul_one, integral_zero] at h
  have : ∫ y, pdi F j y = ∫ y, fderiv ℝ F y (Pi.single j 1) := rfl
  rw [this]; linarith

/-- the energy E(t) = integral over R^3 of e(t, y) -/
noncomputable def energy (K : (Fin 4 → ℝ) → ℝ) (G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ)
    (ψ : (Fin 4 → ℝ) → ℝ) (t : ℝ) : ℝ :=
  ∫ y, eDen K G ψ (emb t y)

/-- E2: ENERGY CONSERVATION for K psi_tt = div(G grad psi) on R^3 (time-independent C^1 media, G symmetric),
    for a C^2 solution whose spatial support is locally uniformly compact in t -/
theorem energy_conserved {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ}
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (hK : ContDiff ℝ 1 K) (hG : ∀ i j, ContDiff ℝ 1 (G i j))
    (hK0 : ∀ z, pdi K 0 z = 0) (hG0 : ∀ i j z, pdi (G i j) 0 z = 0) (hsym : ∀ i j z, G i j z = G j i z)
    (hwave : ∀ z, K z * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux G ψ j) j.succ z)
    (hsupp : ∀ t0 : ℝ, ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧
      ∀ t ∈ Metric.ball t0 1, ∀ y, y ∉ Ks → ψ (emb t y) = 0) :
    ∀ t s, energy K G ψ t = energy K G ψ s := by
  have hp : ∀ μ, ContDiff ℝ 1 (pdi ψ μ) := contDiff_pdi hψ
  have hGd : ∀ i j, Differentiable ℝ (G i j) := fun i j => (hG i j).differentiable one_ne_zero
  have heC : ContDiff ℝ 1 (eDen K G ψ) := by unfold eDen; fun_prop
  have hcC : ∀ j, ContDiff ℝ 1 (ecur G ψ j) := by intro j; unfold ecur gflux; fun_prop
  have heD := heC.differentiable one_ne_zero
  have hdec : Continuous (pdi (eDen K G ψ) 0) := continuous_pdi heC 0
  have hderiv : ∀ t0, HasDerivAt (energy K G ψ) 0 t0 := by
    intro t0
    obtain ⟨Ks, hKs, hz⟩ := hsupp t0
    set W : Set (Fin 4 → ℝ) := {z | z 0 ∈ Metric.ball t0 1 ∧ Fin.tail z ∉ Ks}
    have hW : IsOpen W := by
      have hct : Continuous fun z : Fin 4 → ℝ => (Fin.tail z : Fin 3 → ℝ) :=
        continuous_pi fun j => continuous_apply _
      exact (Metric.isOpen_ball.preimage (continuous_apply 0)).inter
        (hKs.isClosed.isOpen_compl.preimage hct)
    have hembW : ∀ t ∈ Metric.ball t0 1, ∀ y, y ∉ Ks → emb t y ∈ W := fun t ht y hy =>
      ⟨by simpa [emb] using ht, by simpa [emb, Fin.tail] using hy⟩
    have hψW : ∀ z ∈ W, ψ z = 0 := by
      intro z hz'
      have := hz (z 0) hz'.1 (Fin.tail z) hz'.2
      rwa [show emb (z 0) (Fin.tail z) = z from Fin.cons_self_tail z] at this
    have hpW : ∀ μ, ∀ z ∈ W, pdi ψ μ z = 0 := fun μ => pdi_zero_on hW hψW μ
    have heW : ∀ z ∈ W, eDen K G ψ z = 0 := by
      intro z hz'; simp [eDen, hpW _ z hz']
    have hcW : ∀ j, ∀ z ∈ W, ecur G ψ j z = 0 := by
      intro j z hz'; simp [ecur, hpW _ z hz']
    have hdeW : ∀ z ∈ W, pdi (eDen K G ψ) 0 z = 0 := pdi_zero_on hW heW 0
    -- domination
    set Q : Set (ℝ × (Fin 3 → ℝ)) := Metric.closedBall t0 1 ×ˢ Ks
    have hQ : IsCompact Q := (isCompact_closedBall _ _).prod hKs
    obtain ⟨C, hC⟩ := hQ.exists_bound_of_continuousOn
      ((hdec.comp continuous_emb2).continuousOn (s := Q))
    have hFt : ∀ t ∈ Metric.ball t0 1, Integrable fun y => eDen K G ψ (emb t y) := fun t ht =>
      integrable_of_zero_off hKs (heC.continuous.comp (continuous_emb2.comp
        (Continuous.prodMk continuous_const continuous_id))).continuousOn
        (fun y hy => heW _ (hembW t ht y hy))
    have hbound : Integrable (Ks.indicator fun _ => C) :=
      (integrableOn_const (hKs.measure_lt_top.ne)).integrable_indicator hKs.isClosed.measurableSet
    have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume) (x₀ := t0)
      (s := Metric.ball t0 1) (bound := Ks.indicator fun _ => C)
      (F := fun t y => eDen K G ψ (emb t y)) (F' := fun t y => pdi (eDen K G ψ) 0 (emb t y))
      (Metric.ball_mem_nhds t0 one_pos)
      (eventually_of_mem (Metric.ball_mem_nhds t0 one_pos) fun t ht => (hFt t ht).aestronglyMeasurable)
      (hFt t0 (Metric.mem_ball_self one_pos))
      ((hdec.comp (continuous_emb2.comp (Continuous.prodMk continuous_const continuous_id))).aestronglyMeasurable)
      (Eventually.of_forall fun y t ht => by
        by_cases hy : y ∈ Ks
        · rw [indicator_of_mem hy]
          exact hC (t, y) ⟨Metric.ball_subset_closedBall ht, hy⟩
        · rw [indicator_of_notMem hy, hdeW _ (hembW t ht y hy), norm_zero])
      hbound
      (Eventually.of_forall fun y t _ => hasDerivAt_time (heD _))
    have hzero : ∫ y, pdi (eDen K G ψ) 0 (emb t0 y) = 0 := by
      have hloc : ∀ y, pdi (eDen K G ψ) 0 (emb t0 y) =
          ∑ j : Fin 3, pdi (fun y => ecur G ψ j (emb t0 y)) j y := by
        intro y
        rw [local_conservation (hψ.contDiffAt) (hK.differentiable one_ne_zero _)
          (fun i j => hGd i j _) (hK0 _) (fun i j => hG0 i j _) (fun i j => hsym i j _) (hwave _)]
        exact Finset.sum_congr rfl fun j _ =>
          (pdi_slice (((hcC j).differentiable one_ne_zero) _) j).symm
      simp only [hloc]
      have hsl : ∀ j, ContDiff ℝ 1 fun y => ecur G ψ j (emb t0 y) := fun j =>
        (hcC j).comp ((contDiff_emb t0).of_le (by norm_num))
      rw [integral_finsetSum _ (fun j _ => integrable_of_zero_off hKs
        (continuous_pdi (hsl j) j).continuousOn
        (fun y hy => pdi_zero_on hKs.isClosed.isOpen_compl
          (fun z hz' => hcW j _ (hembW t0 (Metric.mem_ball_self one_pos) z hz')) j y hy))]
      exact Finset.sum_eq_zero fun j _ => integral_pdi_zero (hsl j) hKs
        (fun y hy => hcW j _ (hembW t0 (Metric.mem_ball_self one_pos) y hy)) j
    have := key.2
    rw [hzero] at this
    exact this
  intro t s
  have hc := is_const_of_deriv_eq_zero (fun t => (hderiv t).differentiableAt)
    (fun t => (hderiv t).deriv)
  exact hc t s

/-- E3: the energy is nonnegative for K >= 0 and G positive semidefinite -/
theorem energy_nonneg {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ}
    {ψ : (Fin 4 → ℝ) → ℝ} (hK : ∀ z, 0 ≤ K z)
    (hG : ∀ z (v : Fin 3 → ℝ), 0 ≤ ∑ i, ∑ j, G i j z * v i * v j) (t : ℝ) : 0 ≤ energy K G ψ t := by
  refine integral_nonneg fun y => ?_
  unfold eDen
  have h1 := mul_nonneg (hK (emb t y)) (sq_nonneg (pdi ψ 0 (emb t y)))
  have h2 : 0 ≤ ∑ i : Fin 3, ∑ j : Fin 3, G i j (emb t y) * pdi ψ i.succ (emb t y) *
      pdi ψ j.succ (emb t y) := hG (emb t y) (fun i => pdi ψ i.succ (emb t y))
  exact mul_nonneg (by norm_num) (add_nonneg h1 h2)

/-- E3: coercivity. For K >= K0 and G >= c0 I, with the slice integrands integrable:
    E(t) >= (K0/2) int psi_t^2 + (c0/2) int |grad psi|^2 -/
theorem energy_coercive {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ}
    {ψ : (Fin 4 → ℝ) → ℝ} {K0 c0 : ℝ} (hK : ∀ z, K0 ≤ K z)
    (hG : ∀ z (v : Fin 3 → ℝ), c0 * ∑ i, v i ^ 2 ≤ ∑ i, ∑ j, G i j z * v i * v j) (t : ℝ)
    (i1 : Integrable fun y => K0 / 2 * pdi ψ 0 (emb t y) ^ 2 + c0 / 2 * ∑ i : Fin 3, pdi ψ i.succ (emb t y) ^ 2)
    (i2 : Integrable fun y => eDen K G ψ (emb t y)) :
    ∫ y, (K0 / 2 * pdi ψ 0 (emb t y) ^ 2 + c0 / 2 * ∑ i : Fin 3, pdi ψ i.succ (emb t y) ^ 2) ≤
      energy K G ψ t := by
  refine integral_mono i1 i2 fun y => ?_
  have h1 := mul_le_mul_of_nonneg_right (hK (emb t y)) (sq_nonneg (pdi ψ 0 (emb t y)))
  have h2 : c0 * ∑ i : Fin 3, pdi ψ i.succ (emb t y) ^ 2 ≤ ∑ i : Fin 3, ∑ j : Fin 3,
      G i j (emb t y) * pdi ψ i.succ (emb t y) * pdi ψ j.succ (emb t y) :=
    hG (emb t y) (fun i => pdi ψ i.succ (emb t y))
  unfold eDen
  nlinarith [h1, h2]

end ELV1.D3
