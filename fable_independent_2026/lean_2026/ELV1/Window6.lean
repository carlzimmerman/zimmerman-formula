import ELV1.Slice6
import ELV1.Integrate5

/-!
# ELV1.Window6 — the Morawetz integration step on a class with content (addendum A5, W-c, W-d)

Lane ELV1, addendum A5 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A5.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

A3's Prop `MorawetzIntegration` asks one compact set for the spatial support at every t in R; NVA1 proved that class
is {0} for A, B > 0, so A4's `morawetzIntegration_proved` says nothing about a non-zero wave. Here:
* `MorawetzIntegrationW A B R`: the wave equation and a compact spatial support are asked only for t in the open
  window (-1, T+1); the compact set depends on T (what finite propagation speed supplies).
* `morawetzIntegrationW_proved` (W-c): it holds with C = 2 max(2, 5A/B).
* `morawetz_locallyUniform` (W-d): the same bound for A3's locally uniform class (the class of
  `km1_energy_conserved`), by a finite cover of [-1, T+1].
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- the restated integration step: support and equation on the window (-1, T+1) only -/
def MorawetzIntegrationW (A B R : ℝ) : Prop :=
  ∃ C : ℝ, ∀ (ψ : (Fin 4 → ℝ) → ℝ) (T : ℝ), ContDiff ℝ 2 ψ → 0 ≤ T →
    (∀ z : Fin 4 → ℝ, z 0 ∈ Ioo (-1) (T + 1) → A * pdi (pdi ψ 0) 0 z = B * slap ψ z) →
    (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t ∈ Ioo (-1) (T + 1), ∀ y, y ∉ Ks → ψ (emb t y) = 0) →
    ∫ t in (0 : ℝ)..T, ∫ y, bulk A B (aN R) (bN R) ψ (emb t y) ≤
      C * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ 0

section
variable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)} {I : Set ℝ}

theorem suppKI_mden (hI : IsOpen I) (hKs : IsCompact Ks) (hψS : SuppKI I Ks ψ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ)
    (b : (Fin 4 → ℝ) → ℝ) : SuppKI I Ks (mden A a b ψ) := fun z hz hz' => by
  have h := fun μ => hψS.pdi hI hKs μ z hz hz'
  simp [mden, h]

theorem suppKI_mcur (hI : IsOpen I) (hKs : IsCompact Ks) (hψS : SuppKI I Ks ψ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ)
    (b : (Fin 4 → ℝ) → ℝ) (j : Fin 3) : SuppKI I Ks (mcur A B a b ψ j) := fun z hz hz' => by
  have h := fun μ => hψS.pdi hI hKs μ z hz hz'
  simp [mcur, mult, sgrad2, h, hψS z hz hz']

theorem suppKI_bulk (hI : IsOpen I) (hKs : IsCompact Ks) (hψS : SuppKI I Ks ψ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ)
    (b : (Fin 4 → ℝ) → ℝ) : SuppKI I Ks (bulk A B a b ψ) := fun z hz hz' => by
  have h := fun μ => hψS.pdi hI hKs μ z hz hz'
  simp [bulk, sgrad2, h, hψS z hz hz']

/-- M1 with the wave equation at one point -/
theorem mden_dt_at (A B : ℝ) (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ) {z : Fin 4 → ℝ}
    (hwz : A * pdi (pdi ψ 0) 0 z = B * slap ψ z) :
    pdi (mden A (aE R ε) (bE R ε) ψ) 0 z =
      -(∑ j : Fin 3, pdi (mcur A B (aE R ε) (bE R ε) ψ j) j.succ z) - bulk A B (aE R ε) (bE R ε) ψ z := by
  have h := morawetz_identity A B hψ.contDiffAt
    (fun j => ((contDiff_aE (n := 1) hR hε j).differentiable one_ne_zero) z) (contDiff_bE hR hε).contDiffAt
    (fun j => pdi_aE_zero hR (qE_pos hε z) j) (pdi_bE_zero hR (qE_pos hε z))
  rw [hwz, sub_self, zero_mul] at h
  linarith

/-- W-c, FTC on the window -/
theorem ftc_epsW (A B : ℝ) (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ) (hI : IsOpen I)
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ I → A * pdi (pdi ψ 0) 0 z = B * slap ψ z)
    (hKs : IsCompact Ks) (hψS : SuppKI I Ks ψ) {T : ℝ} (hT : 0 ≤ T) (hTI : Icc 0 T ⊆ I) :
    ∫ t in (0 : ℝ)..T, (∫ y, bulk A B (aE R ε) (bE R ε) ψ (emb t y)) =
      (∫ y, mden A (aE R ε) (bE R ε) ψ (emb 0 y)) - ∫ y, mden A (aE R ε) (bE R ε) ψ (emb T y) := by
  have hmC := contDiff_mden (A := A) hR hε hψ
  have hmS := suppKI_mden (A := A) hI hKs hψS (aE R ε) (bE R ε)
  have hcC := fun j => contDiff_mcur (A := A) (B := B) hR hε hψ j
  have hcS := fun j => suppKI_mcur (A := A) (B := B) hI hKs hψS (aE R ε) (bE R ε) j
  have hbC := continuous_bulkE (A := A) (B := B) hR hε hψ
  have hbS := suppKI_bulk (A := A) (B := B) hI hKs hψS (aE R ε) (bE R ε)
  have hder : ∀ t ∈ I, HasDerivAt (fun t => -∫ y, mden A (aE R ε) (bE R ε) ψ (emb t y))
      (∫ y, bulk A B (aE R ε) (bE R ε) ψ (emb t y)) t := by
    intro t ht
    have h1 := hasDerivAt_sliceIntI hI hKs hmC hmS ht
    have h2 : ∫ y, pdi (mden A (aE R ε) (bE R ε) ψ) 0 (emb t y) =
        -∫ y, bulk A B (aE R ε) (bE R ε) ψ (emb t y) := by
      have hpt : ∀ y, pdi (mden A (aE R ε) (bE R ε) ψ) 0 (emb t y) =
          -(∑ j : Fin 3, pdi (mcur A B (aE R ε) (bE R ε) ψ j) j.succ (emb t y)) -
            bulk A B (aE R ε) (bE R ε) ψ (emb t y) := fun y =>
        mden_dt_at A B hR hε hψ (hwave _ (by rw [emb_zero]; exact ht))
      simp only [hpt]
      have hi : ∀ j : Fin 3, Integrable fun y => pdi (mcur A B (aE R ε) (bE R ε) ψ j) j.succ (emb t y) :=
        fun j => integrable_sliceI hKs (continuous_pdi (hcC j) _) ((hcS j).pdi hI hKs _) ht
      have hs : Integrable (fun y => -∑ j : Fin 3, pdi (mcur A B (aE R ε) (bE R ε) ψ j) j.succ (emb t y)) :=
        (integrable_finset_sum _ fun j _ => hi j).neg
      rw [integral_sub hs (integrable_sliceI hKs hbC hbS ht), integral_neg, integral_finsetSum _ fun j _ => hi j]
      simp [sliceInt_pdi_succI hKs (hcC _) (hcS _) ht]
    rw [h2] at h1
    have h3 := h1.neg
    rw [neg_neg] at h3
    exact h3
  have huI : uIcc 0 T ⊆ I := by rw [uIcc_of_le hT]; exact hTI
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t ht => hder t (huI ht))
    ((continuousOn_sliceIntI hKs hbC hbS).mono huI).intervalIntegrable]
  ring

/-- W-c, the time-boundary bound at a time in the window -/
theorem F_boundW (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ) (hI : IsOpen I)
    (hKs : IsCompact Ks) (hψS : SuppKI I Ks ψ) {t : ℝ} (ht : t ∈ I) :
    |∫ y, mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤
      max 2 (5 * A / B) * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ t := by
  have hp : ∀ μ, Continuous (pdi ψ μ) := fun μ => continuous_pdi (hψ.of_le (by norm_num)) μ
  have hψc := hψ.continuous
  set f1 : (Fin 3 → ℝ) → ℝ := fun y => pdi ψ 0 (emb t y) ^ 2
  set f2 : (Fin 3 → ℝ) → ℝ := fun y => sgrad2 ψ (emb t y)
  set f3 : (Fin 3 → ℝ) → ℝ := fun y => ψ (emb t y) ^ 2 / (sq3 y + ε ^ 2)
  have hε2 : 0 < ε ^ 2 := by positivity
  have hS1 : SuppKI I Ks fun z => pdi ψ 0 z ^ 2 := fun z hz hz' => by simp [hψS.pdi hI hKs 0 z hz hz']
  have hS2 : SuppKI I Ks (sgrad2 ψ) := fun z hz hz' => by
    simp [sgrad2, fun μ => hψS.pdi hI hKs μ z hz hz']
  have i1 : Integrable f1 := integrable_sliceI hKs (by fun_prop) hS1 ht
  have i2 : Integrable f2 := integrable_sliceI hKs (by unfold sgrad2; fun_prop) hS2 ht
  have i3 : Integrable f3 := by
    have hc : Continuous f3 := by
      have : ∀ y, sq3 y + ε ^ 2 ≠ 0 := fun y => by have := sq3_nonneg y; positivity
      exact ((continuous_slice hψc t).pow 2).div (continuous_sq3.add continuous_const) this
    exact integrable_of_zero_off hKs hc.continuousOn fun y hy => by simp [f3, hψS.emb ht hy]
  have im : Integrable fun y => mden A (aE R ε) (bE R ε) ψ (emb t y) :=
    integrable_sliceI hKs (contDiff_mden hR hε hψ).continuous (suppKI_mden hI hKs hψS _ _) ht
  have hpt : ∀ y, |mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤ A * f1 y + (A / 2) * f2 y + (A / 2) * f3 y := by
    intro y
    have := mden_bound hA hR hε ψ (emb t y)
    rwa [rsq_emb] at this
  have hI' : |∫ y, mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤
      A * (∫ y, f1 y) + (A / 2) * (∫ y, f2 y) + (A / 2) * (∫ y, f3 y) := by
    have e : ∫ y, (A * f1 y + (A / 2) * f2 y + (A / 2) * f3 y) =
        A * (∫ y, f1 y) + (A / 2) * (∫ y, f2 y) + (A / 2) * (∫ y, f3 y) := by
      have j12 : Integrable (fun y => A * f1 y + (A / 2) * f2 y) := (i1.const_mul A).add (i2.const_mul (A / 2))
      rw [integral_add j12 (i3.const_mul _), integral_add (i1.const_mul _) (i2.const_mul _), integral_const_mul,
        integral_const_mul, integral_const_mul]
    rw [← e]
    exact (abs_integral_le_integral_abs).trans
      (integral_mono im.abs (((i1.const_mul _).add (i2.const_mul _)).add (i3.const_mul _)) hpt)
  have hsl1 : ContDiff ℝ 1 fun y => ψ (emb t y) := hψ.of_le (by norm_num) |>.comp ((contDiff_emb t).of_le (by norm_num))
  have hcs : HasCompactSupport fun y => ψ (emb t y) :=
    HasCompactSupport.intro hKs fun y hy => hψS.emb ht hy
  have hH := hardy_eps hsl1 hcs hε2
  have hg : ∀ y, gsq (fun y => ψ (emb t y)) y = f2 y := by
    intro y
    simp only [gsq, f2, sgrad2]
    exact Finset.sum_congr rfl fun i _ => by rw [pdi_slice ((hψ.differentiable (by norm_num)) _) i]
  simp only [hg] at hH
  have hH' : (∫ y, f3 y) ≤ 4 * (∫ y, f2 y) := hH
  have hE : energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ t =
      (A / 2) * (∫ y, f1 y) + (B / 2) * (∫ y, f2 y) := by
    unfold energy
    simp only [eDen_km1]
    have e : ∀ y, (1 / 2 : ℝ) * (A * pdi ψ 0 (emb t y) ^ 2 + B * sgrad2 ψ (emb t y)) =
        (A / 2) * f1 y + (B / 2) * f2 y := fun y => by simp only [f1, f2]; ring
    simp only [e]
    rw [integral_add (i1.const_mul _) (i2.const_mul _), integral_const_mul, integral_const_mul]
  rw [hE]
  have n1 : 0 ≤ ∫ y, f1 y := integral_nonneg fun y => sq_nonneg _
  have n2 : 0 ≤ ∫ y, f2 y := integral_nonneg fun y => Finset.sum_nonneg fun _ _ => sq_nonneg _
  have k1 : 2 ≤ max 2 (5 * A / B) := le_max_left _ _
  have k2 : 5 * A ≤ max 2 (5 * A / B) * B := by
    have := le_max_right 2 (5 * A / B)
    rw [div_le_iff₀ hB] at this; linarith
  have p1 := mul_le_mul_of_nonneg_right k1 (mul_nonneg hA.le n1)
  have p2 := mul_le_mul_of_nonneg_right k2 n2
  nlinarith [hI', hH', p1, p2]

/-- the KM1 medium's energy on a window -/
theorem km1_energy_conservedW {A B : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) {a b : ℝ}
    (hwave : ∀ z : Fin 4 → ℝ, z 0 ∈ Ioo a b → A * pdi (pdi ψ 0) 0 z = B * slap ψ z)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo a b) Ks ψ) :
    ∀ t ∈ Ioo a b, ∀ s ∈ Ioo a b, energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ t =
      energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ s := by
  have hp : ∀ μ, ContDiff ℝ 1 (pdi ψ μ) := contDiff_pdi hψ
  refine energy_conservedW hψ contDiff_const (fun i j => contDiff_const) (fun z => pdi_const _ _)
    (fun i j z => pdi_const _ _) (fun i j z => by by_cases h : i = j <;> simp [h, Ne.symm]) ?_ hKs hS
  intro z hz
  have e : ∀ j : Fin 3, gflux (fun i j _ => if i = j then B else 0) ψ j = fun y => B * pdi ψ j.succ y :=
    fun j => funext (gflux_km1 B ψ j)
  simp only [e]
  rw [hwave z hz]
  unfold slap
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [pdi_const_mul _ (((hp _).differentiable one_ne_zero) z)]

end

/-- W-c, the bound with its explicit constant -/
theorem morawetzW_bound {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (ψ : (Fin 4 → ℝ) → ℝ) (T : ℝ)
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

/-- W-c: THE MORAWETZ INTEGRATION STEP ON THE WINDOW CLASS, PROVED, C = 2 max(2, 5A/B) -/
theorem morawetzIntegrationW_proved {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) :
    MorawetzIntegrationW A B R :=
  ⟨2 * max 2 (5 * A / B), morawetzW_bound hA hB hR⟩

/-- W-d: the same bound for A3's locally uniform class (the class of `km1_energy_conserved`) -/
theorem morawetz_locallyUniform {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) {ψ : (Fin 4 → ℝ) → ℝ}
    (hψ : ContDiff ℝ 2 ψ) (hwave : ∀ z, A * pdi (pdi ψ 0) 0 z = B * slap ψ z)
    (hsupp : ∀ t0 : ℝ, ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧
      ∀ t ∈ Metric.ball t0 1, ∀ y, y ∉ Ks → ψ (emb t y) = 0) {T : ℝ} (hT : 0 ≤ T) :
    ∫ t in (0 : ℝ)..T, ∫ y, bulk A B (aN R) (bN R) ψ (emb t y) ≤
      2 * max 2 (5 * A / B) * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ 0 := by
  choose Kf hKf hzf using hsupp
  obtain ⟨s, hs⟩ := (isCompact_Icc (a := (-1 : ℝ)) (b := T + 1)).elim_finite_subcover
    (fun t0 : ℝ => Metric.ball t0 1) (fun _ => Metric.isOpen_ball)
    (fun t _ => mem_iUnion.2 ⟨t, Metric.mem_ball_self one_pos⟩)
  set Ks : Set (Fin 3 → ℝ) := ⋃ t0 ∈ s, Kf t0
  have hKs : IsCompact Ks := s.isCompact_biUnion fun t0 _ => hKf t0
  refine morawetzW_bound hA hB hR ψ T hψ hT (fun z _ => hwave z) ⟨Ks, hKs, fun t ht y hy => ?_⟩
  obtain ⟨t0, ht0s, ht0⟩ := mem_iUnion₂.1 (hs (Ioo_subset_Icc_self ht))
  exact hzf t0 t ht0 y fun hy' => hy (mem_biUnion ht0s hy')

end ELV1.D3
