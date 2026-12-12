import ELV1.Witness6

/-!
# ELV1.Grow7 — no growing mode from conservation and coercivity (addendum A6, item 1: D-a to D-w)

Lane ELV1, addendum A6 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A6.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

m(t) = int psi(t, y)^2 dy (`l2s`), E(t) the record's energy.
* D-a `growth_bound`: K >= k0 > 0, G >= 0, both continuous, compact support on the window (-1, T+1) and E constant
  there give m(t) <= (m(0) + 2 E(0)/(k0 eps^2)) exp(eps t) on [0, T] for every eps > 0. G need not be differentiable.
* D-b `growth_bound_wave`: the same for C^1 media from the wave equation (A5's `energy_conservedW`).
* D-c `growth_time_bound`: if c exp(lambda t) <= m(t) on [0, T], then T <= 2 M/(c lambda),
  M = m(0) + 8 E(0)/(k0 lambda^2).
* D-w `shift_mem`, `shift_ne_zero`: A5's wave shifted in time is a non-zero member of D-b's class for every T.
* `growth_bound_galaxy` (departure D33): D-a for the record's galaxy medium `galG`, given energy conservation.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- m(t) = int psi(t, y)^2 dy -/
noncomputable def l2s (ψ : (Fin 4 → ℝ) → ℝ) (t : ℝ) : ℝ := ∫ y, ψ (emb t y) ^ 2

section Grow

variable {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ} {ψ : (Fin 4 → ℝ) → ℝ}

/-- int psi_t^2 <= (2/k0) E(t) -/
theorem kin_le_energy {k0 a b : ℝ} (hk0 : 0 < k0) (hψ : ContDiff ℝ 2 ψ) (hKc : Continuous K)
    (hGc : ∀ i j, Continuous (G i j)) (hK : ∀ z, k0 ≤ K z)
    (hG : ∀ z (v : Fin 3 → ℝ), 0 ≤ ∑ i, ∑ j, G i j z * v i * v j)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo a b) Ks ψ) {t : ℝ} (ht : t ∈ Ioo a b) :
    ∫ y, pdi ψ 0 (emb t y) ^ 2 ≤ 2 / k0 * energy K G ψ t := by
  have hI : IsOpen (Ioo a b) := isOpen_Ioo
  have hp1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  have hpc : ∀ μ, Continuous (pdi ψ μ) := fun μ => continuous_pdi hp1 μ
  have hpS : ∀ μ, SuppKI (Ioo a b) Ks (pdi ψ μ) := fun μ => hS.pdi hI hKs μ
  have heC : Continuous (eDen K G ψ) := by
    unfold eDen
    refine continuous_const.mul ((hKc.mul ((hpc 0).pow 2)).add ?_)
    exact continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ =>
      ((hGc i j).mul (hpc _)).mul (hpc _)
  have heS : SuppKI (Ioo a b) Ks (eDen K G ψ) := fun z hz hz' => by
    simp [eDen, fun μ => hpS μ z hz hz']
  have i1 : Integrable fun y => pdi ψ 0 (emb t y) ^ 2 :=
    integrable_sliceI (f := fun z => pdi ψ 0 z ^ 2) hKs ((hpc 0).pow 2)
      (fun z hz hz' => by simp [hpS 0 z hz hz']) ht
  have i2 : Integrable fun y => eDen K G ψ (emb t y) := integrable_sliceI hKs heC heS ht
  have hpt : ∀ y, k0 / 2 * pdi ψ 0 (emb t y) ^ 2 ≤ eDen K G ψ (emb t y) := by
    intro y
    unfold eDen
    have h1 := mul_le_mul_of_nonneg_right (hK (emb t y)) (sq_nonneg (pdi ψ 0 (emb t y)))
    have h2 := hG (emb t y) (fun i => pdi ψ i.succ (emb t y))
    linarith
  have hm := integral_mono (i1.const_mul (k0 / 2)) i2 hpt
  rw [integral_const_mul] at hm
  have e : ∫ y, pdi ψ 0 (emb t y) ^ 2 = 2 / k0 * (k0 / 2 * ∫ y, pdi ψ 0 (emb t y) ^ 2) := by
    field_simp
  rw [e]
  exact mul_le_mul_of_nonneg_left hm (by positivity)

/-- the derivative of m -/
theorem l2s_hasDeriv {a b : ℝ} (hψ : ContDiff ℝ 2 ψ) {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks)
    (hS : SuppKI (Ioo a b) Ks ψ) {t : ℝ} (ht : t ∈ Ioo a b) :
    HasDerivAt (l2s ψ) (∫ y, 2 * ψ (emb t y) * pdi ψ 0 (emb t y)) t := by
  have hp1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  have hfS : SuppKI (Ioo a b) Ks (fun z => ψ z ^ 2) := fun z hz hz' => by simp [hS z hz hz']
  have h := hasDerivAt_sliceIntI isOpen_Ioo hKs (hp1.pow 2) hfS ht
  have e : ∀ y, pdi (fun z => ψ z ^ 2) 0 (emb t y) = 2 * ψ (emb t y) * pdi ψ 0 (emb t y) := fun y =>
    pdi_pow2 ((hp1.differentiable one_ne_zero) _) 0
  simp only [e] at h
  exact h

/-- the derivative of m is at most eps m + (2/(k0 eps)) E(t) -/
theorem l2s_deriv_le {k0 ε a b : ℝ} (hk0 : 0 < k0) (hε : 0 < ε) (hψ : ContDiff ℝ 2 ψ) (hKc : Continuous K)
    (hGc : ∀ i j, Continuous (G i j)) (hK : ∀ z, k0 ≤ K z)
    (hG : ∀ z (v : Fin 3 → ℝ), 0 ≤ ∑ i, ∑ j, G i j z * v i * v j)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo a b) Ks ψ) {t : ℝ} (ht : t ∈ Ioo a b) :
    ∫ y, 2 * ψ (emb t y) * pdi ψ 0 (emb t y) ≤ ε * l2s ψ t + 2 / (k0 * ε) * energy K G ψ t := by
  have hI : IsOpen (Ioo a b) := isOpen_Ioo
  have hp1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  have hpc : Continuous (pdi ψ 0) := continuous_pdi hp1 0
  have hpS : SuppKI (Ioo a b) Ks (pdi ψ 0) := hS.pdi hI hKs 0
  have i0 : Integrable fun y => 2 * ψ (emb t y) * pdi ψ 0 (emb t y) :=
    integrable_sliceI (f := fun z => 2 * ψ z * pdi ψ 0 z) hKs
      ((continuous_const.mul hp1.continuous).mul hpc) (fun z hz hz' => by simp [hS z hz hz']) ht
  have i1 : Integrable fun y => ψ (emb t y) ^ 2 :=
    integrable_sliceI (f := fun z => ψ z ^ 2) hKs (hp1.continuous.pow 2)
      (fun z hz hz' => by simp [hS z hz hz']) ht
  have i2 : Integrable fun y => pdi ψ 0 (emb t y) ^ 2 :=
    integrable_sliceI (f := fun z => pdi ψ 0 z ^ 2) hKs (hpc.pow 2)
      (fun z hz hz' => by simp [hpS z hz hz']) ht
  have hpt : ∀ y, 2 * ψ (emb t y) * pdi ψ 0 (emb t y) ≤
      ε * ψ (emb t y) ^ 2 + 1 / ε * pdi ψ 0 (emb t y) ^ 2 := by
    intro y
    set p := ψ (emb t y)
    set q := pdi ψ 0 (emb t y)
    have e : ε * p ^ 2 + 1 / ε * q ^ 2 - 2 * p * q = 1 / ε * (ε * p - q) ^ 2 := by
      field_simp; ring
    have : 0 ≤ 1 / ε * (ε * p - q) ^ 2 := by positivity
    linarith
  have hm := integral_mono i0 ((i1.const_mul ε).add (i2.const_mul (1 / ε))) hpt
  simp only [Pi.add_apply] at hm
  rw [integral_add (i1.const_mul ε) (i2.const_mul (1 / ε)), integral_const_mul, integral_const_mul] at hm
  have hk := kin_le_energy hk0 hψ hKc hGc hK hG hKs hS ht
  have e : 2 / (k0 * ε) * energy K G ψ t = 1 / ε * (2 / k0 * energy K G ψ t) := by
    field_simp
  rw [e]
  unfold l2s
  have := mul_le_mul_of_nonneg_left hk (by positivity : (0 : ℝ) ≤ 1 / ε)
  linarith

/-- D-a: THE GROWTH BOUND from conservation and coercivity -/
theorem growth_bound {k0 ε T : ℝ} (hk0 : 0 < k0) (hε : 0 < ε) (_hT : 0 ≤ T) (hψ : ContDiff ℝ 2 ψ)
    (hKc : Continuous K) (hGc : ∀ i j, Continuous (G i j)) (hK : ∀ z, k0 ≤ K z)
    (hG : ∀ z (v : Fin 3 → ℝ), 0 ≤ ∑ i, ∑ j, G i j z * v i * v j)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    (hcons : ∀ t ∈ Ioo (-1) (T + 1), energy K G ψ t = energy K G ψ 0) :
    ∀ t ∈ Icc 0 T, l2s ψ t ≤ (l2s ψ 0 + 2 * energy K G ψ 0 / (k0 * ε ^ 2)) * Real.exp (ε * t) := by
  set E0 := energy K G ψ 0
  set c := 2 * E0 / (k0 * ε ^ 2) with hc
  have hE0 : 0 ≤ E0 := energy_nonneg (fun z => hk0.le.trans (hK z)) hG 0
  have hc0 : 0 ≤ c := by positivity
  set D : ℝ → ℝ := fun t => ∫ y, 2 * ψ (emb t y) * pdi ψ 0 (emb t y)
  set h : ℝ → ℝ := fun t => (l2s ψ t + c) * Real.exp (-(ε * t))
  set h' : ℝ → ℝ := fun t => D t * Real.exp (-(ε * t)) + (l2s ψ t + c) * (Real.exp (-(ε * t)) * -(ε * 1))
  have hhd : ∀ t ∈ Ioo (-1) (T + 1), HasDerivAt h (h' t) t := fun t ht =>
    ((l2s_hasDeriv hψ hKs hS ht).add_const c).mul (((hasDerivAt_id t).const_mul ε).neg.exp)
  have hneg : ∀ t ∈ Ioo (-1) (T + 1), h' t ≤ 0 := by
    intro t ht
    have hd := l2s_deriv_le hk0 hε hψ hKc hGc hK hG hKs hS ht
    rw [hcons t ht] at hd
    have e1 : 2 / (k0 * ε) * E0 = ε * c := by rw [hc]; field_simp
    rw [e1] at hd
    have e2 : h' t = Real.exp (-(ε * t)) * (D t - ε * l2s ψ t - ε * c) := by simp only [h']; ring
    rw [e2]
    exact mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le (by simp only [D]; linarith)
  intro t ht
  have hle : h t ≤ h 0 := by
    rcases eq_or_lt_of_le ht.1 with h0 | hpos
    · rw [← h0]
    · have hsub : Icc 0 t ⊆ Ioo (-1) (T + 1) := fun w hw =>
        ⟨by linarith [hw.1], by linarith [hw.2, ht.2]⟩
      have hcont : ContinuousOn h (Icc 0 t) := fun w hw =>
        (hhd w (hsub hw)).continuousAt.continuousWithinAt
      obtain ⟨w, hw, hw'⟩ := exists_hasDerivAt_eq_slope h h' hpos hcont
        (fun w hw => hhd w (hsub (Ioo_subset_Icc_self hw)))
      have := hneg w (hsub (Ioo_subset_Icc_self hw))
      rw [hw', div_nonpos_iff] at this
      rcases this with ⟨_, h2⟩ | ⟨h1, _⟩
      · linarith
      · linarith
  simp only [h, mul_zero, neg_zero, Real.exp_zero, mul_one] at hle
  have hx : Real.exp (-(ε * t)) * Real.exp (ε * t) = 1 := by
    rw [← Real.exp_add]; simp
  have := mul_le_mul_of_nonneg_right hle (Real.exp_pos (ε * t)).le
  rw [mul_assoc, hx, mul_one] at this
  linarith

/-- D-b: THE GROWTH BOUND for C^1 media, from the wave equation on the window -/
theorem growth_bound_wave {k0 ε T : ℝ} (hk0 : 0 < k0) (hε : 0 < ε) (hT : 0 ≤ T) (hψ : ContDiff ℝ 2 ψ)
    (hK1 : ContDiff ℝ 1 K) (hG1 : ∀ i j, ContDiff ℝ 1 (G i j)) (hK0 : ∀ z, pdi K 0 z = 0)
    (hG0 : ∀ i j z, pdi (G i j) 0 z = 0) (hsym : ∀ i j z, G i j z = G j i z) (hK : ∀ z, k0 ≤ K z)
    (hG : ∀ z (v : Fin 3 → ℝ), 0 ≤ ∑ i, ∑ j, G i j z * v i * v j)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) →
      K z * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux G ψ j) j.succ z)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ) :
    ∀ t ∈ Icc 0 T, l2s ψ t ≤ (l2s ψ 0 + 2 * energy K G ψ 0 / (k0 * ε ^ 2)) * Real.exp (ε * t) := by
  have h0 : (0 : ℝ) ∈ Ioo (-1) (T + 1) := ⟨by norm_num, by linarith⟩
  have hc := energy_conservedW hψ hK1 hG1 hK0 hG0 hsym hwave hKs hS
  exact growth_bound hk0 hε hT hψ hK1.continuous (fun i j => (hG1 i j).continuous) hK hG hKs hS
    (fun t ht => hc t ht 0 h0)

/-- D-c: NO EXPONENTIAL GROWTH. Growth at rate lambda can last only a time fixed by the data -/
theorem growth_time_bound {k0 lam c T : ℝ} (hk0 : 0 < k0) (hlam : 0 < lam) (hc : 0 < c) (hT : 0 ≤ T)
    (hψ : ContDiff ℝ 2 ψ)
    (hK1 : ContDiff ℝ 1 K) (hG1 : ∀ i j, ContDiff ℝ 1 (G i j)) (hK0 : ∀ z, pdi K 0 z = 0)
    (hG0 : ∀ i j z, pdi (G i j) 0 z = 0) (hsym : ∀ i j z, G i j z = G j i z) (hK : ∀ z, k0 ≤ K z)
    (hG : ∀ z (v : Fin 3 → ℝ), 0 ≤ ∑ i, ∑ j, G i j z * v i * v j)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) →
      K z * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux G ψ j) j.succ z)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    (hgrow : ∀ t ∈ Icc 0 T, c * Real.exp (lam * t) ≤ l2s ψ t) :
    T ≤ 2 * (l2s ψ 0 + 8 * energy K G ψ 0 / (k0 * lam ^ 2)) / (c * lam) := by
  set M := l2s ψ 0 + 8 * energy K G ψ 0 / (k0 * lam ^ 2)
  have hb := growth_bound_wave hk0 (half_pos hlam) hT hψ hK1 hG1 hK0 hG0 hsym hK hG hwave hKs hS T
    ⟨hT, le_rfl⟩
  have e1 : 2 * energy K G ψ 0 / (k0 * (lam / 2) ^ 2) = 8 * energy K G ψ 0 / (k0 * lam ^ 2) := by
    field_simp; ring
  rw [e1] at hb
  have hg := hgrow T ⟨hT, le_rfl⟩
  have hsplit : Real.exp (lam * T) = Real.exp (lam / 2 * T) * Real.exp (lam / 2 * T) := by
    rw [← Real.exp_add]; ring_nf
  have hpos : 0 < Real.exp (lam / 2 * T) := Real.exp_pos _
  have h1 : c * Real.exp (lam / 2 * T) * Real.exp (lam / 2 * T) ≤ M * Real.exp (lam / 2 * T) := by
    rw [mul_assoc, ← hsplit]; linarith
  have h2 : c * Real.exp (lam / 2 * T) ≤ M := le_of_mul_le_mul_right h1 hpos
  have h3 : lam / 2 * T + 1 ≤ Real.exp (lam / 2 * T) := Real.add_one_le_exp _
  have h4 : c * (lam / 2 * T + 1) ≤ M := (mul_le_mul_of_nonneg_left h3 hc.le).trans h2
  rw [le_div_iff₀ (mul_pos hc hlam)]
  nlinarith

end Grow

/-- D-a for the record's galaxy medium (departure D33): galG lifted to spacetime is continuous and positive
    semidefinite, so the growth bound holds whenever the energy is conserved -/
theorem growth_bound_galaxy {a0 k R0 k0 ε T : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (hk0 : 0 < k0)
    (hε : 0 < ε) (hT : 0 ≤ T) {K : (Fin 4 → ℝ) → ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    (hKc : Continuous K) (hK : ∀ z, k0 ≤ K z)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    (hcons : ∀ t ∈ Ioo (-1) (T + 1), energy K (fun i j z => galG a0 k R0 i j (Fin.tail z)) ψ t =
      energy K (fun i j z => galG a0 k R0 i j (Fin.tail z)) ψ 0) :
    ∀ t ∈ Icc 0 T, l2s ψ t ≤ (l2s ψ 0 + 2 * energy K (fun i j z => galG a0 k R0 i j (Fin.tail z)) ψ 0 /
      (k0 * ε ^ 2)) * Real.exp (ε * t) := by
  have hct : Continuous fun z : Fin 4 → ℝ => (Fin.tail z : Fin 3 → ℝ) :=
    continuous_pi fun j => continuous_apply _
  refine growth_bound hk0 hε hT hψ hKc (fun i j => (continuous_galG ha hR0 i j).comp hct) hK ?_ hKs hS hcons
  intro z v
  have hw : 0 ≤ wGal a0 k R0 (Fin.tail z) := by
    unfold wGal
    have := gGal_nonneg (R0 := R0) hk (Fin.tail z)
    positivity
  exact (mul_nonneg hw (Finset.sum_nonneg fun _ _ => sq_nonneg _)).trans (galG_lower ha hk hR0 _ v)

/-! ## D-w: A5's wave shifted in time -/

/-- psi_s(t, x) = psiW(t - s, x) -/
noncomputable def psiS (c s : ℝ) (z : Fin 4 → ℝ) : ℝ := psiW c (z + Pi.single 0 (-s))

theorem pdi_translate {f : (Fin 4 → ℝ) → ℝ} (v : Fin 4 → ℝ) (μ : Fin 4) (z : Fin 4 → ℝ) :
    pdi (fun w => f (w + v)) μ z = pdi f μ (z + v) := by
  unfold pdi; rw [fderiv_comp_add_right]

theorem pdi2_translate {f : (Fin 4 → ℝ) → ℝ} (v : Fin 4 → ℝ) (μ ν : Fin 4) (z : Fin 4 → ℝ) :
    pdi (pdi (fun w => f (w + v)) μ) ν z = pdi (pdi f μ) ν (z + v) := by
  have e : pdi (fun w => f (w + v)) μ = fun w => pdi f μ (w + v) := funext fun w => pdi_translate v μ w
  rw [e, pdi_translate]

theorem emb_shift (t s : ℝ) (y : Fin 3 → ℝ) : emb t y + Pi.single 0 (-s) = emb (t - s) y := by
  ext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp [emb, sub_eq_add_neg]
  · simp [emb]

/-- A5's support lemma on a longer window: for t in (-S, 1), psiW vanishes for r > 4c + 1 + c S -/
theorem psiW_suppS {c S : ℝ} (hc : 0 < c) (hS0 : 0 ≤ S) {t : ℝ} (ht : t ∈ Ioo (-S) 1) {y : Fin 3 → ℝ}
    (hy : y ∉ {y : Fin 3 → ℝ | sq3 y ≤ (4 * c + 1 + c * S) ^ 2}) : psiW c (emb t y) = 0 := by
  simp only [Set.mem_ofPred_eq, not_le] at hy
  have hs : 4 * c + 1 + c * S < sE 0 (emb t y) := by
    rw [sE0_eq, rsq_emb]
    calc 4 * c + 1 + c * S = Real.sqrt ((4 * c + 1 + c * S) ^ 2) := (Real.sqrt_sq (by positivity)).symm
      _ < Real.sqrt (sq3 y) := Real.sqrt_lt_sqrt (by positivity) hy
  have hct : -(c * S) < c * t := by nlinarith [ht.1]
  unfold psiW fW GW
  rw [phiW_zero_of_one_le (by rw [emb_zero]; linarith), zero_mul, mul_zero]

theorem contDiff_psiS {c : ℝ} (hc : 0 < c) (s : ℝ) : ContDiff ℝ 2 (psiS c s) :=
  (contDiff_psiW hc).comp (contDiff_id.add contDiff_const)

/-- D-w: the shifted wave is in D-b's class on (-1, T+1) for the Minkowski medium K = A, G = B I -/
theorem shift_mem {A B T : ℝ} (hA : 0 < A) (hB : 0 < B) (hT : 0 ≤ T) :
    ContDiff ℝ 2 (psiS (Real.sqrt (B / A)) T) ∧
    (∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) →
      (fun _ => A) z * pdi (pdi (psiS (Real.sqrt (B / A)) T) 0) 0 z =
        ∑ j : Fin 3, pdi (gflux (fun i j _ => if i = j then B else 0) (psiS (Real.sqrt (B / A)) T) j)
          j.succ z) ∧
    (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ SuppKI (Ioo (-1) (T + 1)) Ks (psiS (Real.sqrt (B / A)) T)) := by
  set c := Real.sqrt (B / A)
  have hc : 0 < c := Real.sqrt_pos.2 (div_pos hB hA)
  have hψ := contDiff_psiS hc T
  have hp : ∀ μ, ContDiff ℝ 1 (pdi (psiS c T) μ) := contDiff_pdi hψ
  refine ⟨hψ, fun z hz => ?_, ⟨_, isCompact_sq3_le ((4 * c + 1 + c * (T + 1)) ^ 2), ?_⟩⟩
  · have e : ∀ j : Fin 3, gflux (fun i j _ => if i = j then B else 0) (psiS c T) j =
        fun y => B * pdi (psiS c T) j.succ y := fun j => funext (gflux_km1 B _ j)
    simp only [e]
    have hw := psiW_wave hA hB (z := z + Pi.single 0 (-T)) (by simp; linarith [hz.2])
    have e2 : pdi (pdi (psiS c T) 0) 0 z = pdi (pdi (psiW c) 0) 0 (z + Pi.single 0 (-T)) :=
      pdi2_translate (f := psiW c) _ 0 0 z
    rw [e2, hw]
    unfold slap
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [pdi_const_mul _ (((hp _).differentiable one_ne_zero) z)]
    congr 1
    exact (pdi2_translate (f := psiW c) _ _ _ z).symm
  · refine suppKI_of_slices fun t ht y hy => ?_
    unfold psiS
    rw [emb_shift]
    exact psiW_suppS hc (by linarith : (0 : ℝ) ≤ T + 1) ⟨by linarith [ht.1], by linarith [ht.2]⟩ hy

/-- D-w: the shifted wave is not 0 -/
theorem shift_ne_zero {A B : ℝ} (hA : 0 < A) (hB : 0 < B) (T : ℝ) : psiS (Real.sqrt (B / A)) T ≠ 0 := by
  intro h
  apply witness_ne_zero hA hB
  funext w
  have := congrFun h (w + Pi.single 0 T)
  simp only [psiS, Pi.zero_apply] at this
  have e : w + Pi.single 0 T + Pi.single 0 (-T) = w := by
    rw [add_assoc, ← Pi.single_add, add_neg_cancel, Pi.single_zero, add_zero]
  rw [e] at this
  simpa using this

end ELV1.D3
