import ELV1.Smooth5

/-!
# ELV1.Integrate5 — the Morawetz integration step M3 proved (addendum A4, item 1)

Lane ELV1, addendum A4 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A4.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

For A psi_tt = B Laplacian psi (A, B > 0), psi C^2 with compact spatial support uniform in t, and R > 0:
* `ftc_eps` (M3-b): int_0^T int bulk(a_eps, b_eps) = F_eps(0) - F_eps(T), F_eps(t) = int A psi_t M_eps (eps != 0).
* `F_bound` (M3-c): |F_eps(t)| <= max(2, 5A/B) E(t) (uses A3's `hardy_eps`).
* `tendsto_bulk`: bulk(a_eps, b_eps) -> bulk(aN, bN) as eps = 1/(n+1) -> 0, at every x != 0.
* `morawetzIntegration_proved` (M3-d): A3's named Prop `MorawetzIntegration A B R` holds, C = 2 max(2, 5A/B).
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

theorem rsq_emb (t : ℝ) (y : Fin 3 → ℝ) : rsq (emb t y) = sq3 y := by
  simp [rsq, sq3, emb]

theorem sq3_pos {y : Fin 3 → ℝ} (hy : y ≠ 0) : 0 < sq3 y := by
  obtain ⟨k, hk⟩ := Function.ne_iff.1 hy
  have h1 : 0 < y k ^ 2 := lt_of_le_of_ne (sq_nonneg _) (Ne.symm (pow_ne_zero 2 hk))
  exact lt_of_lt_of_le h1 (Finset.single_le_sum (f := fun k => y k ^ 2) (fun _ _ => sq_nonneg _)
    (Finset.mem_univ k))

theorem ae_ne_zero3 : ∀ᵐ y : Fin 3 → ℝ, y ≠ 0 := by
  rw [ae_iff]
  have : volume ({0} : Set (Fin 3 → ℝ)) = 0 := measure_singleton 0
  simpa [Set.setOf_eq_eq_singleton] using this

theorem eDen_km1 (A B : ℝ) (ψ : (Fin 4 → ℝ) → ℝ) (z : Fin 4 → ℝ) :
    eDen (fun _ => A) (fun i j _ => if i = j then B else 0) ψ z = (1 / 2) * (A * pdi ψ 0 z ^ 2 + B * sgrad2 ψ z) := by
  unfold eDen sgrad2
  simp [Fin.sum_univ_three]
  ring

theorem km1_psd (B : ℝ) (hB : 0 ≤ B) (z : Fin 4 → ℝ) (v : Fin 3 → ℝ) :
    0 ≤ ∑ i, ∑ j, (fun i j (_ : Fin 4 → ℝ) => if i = j then B else (0 : ℝ)) i j z * v i * v j := by
  simp [Fin.sum_univ_three]
  nlinarith [mul_nonneg hB (sq_nonneg (v 0)), mul_nonneg hB (sq_nonneg (v 1)), mul_nonneg hB (sq_nonneg (v 2))]

section
variable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}

theorem suppK_mden (hKs : IsCompact Ks) (hψS : SuppK Ks ψ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ)
    (b : (Fin 4 → ℝ) → ℝ) : SuppK Ks (mden A a b ψ) := fun z hz => by
  have h := fun μ => hψS.pdi hKs μ z hz
  simp [mden, h]

theorem suppK_mcur (hKs : IsCompact Ks) (hψS : SuppK Ks ψ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ)
    (b : (Fin 4 → ℝ) → ℝ) (j : Fin 3) : SuppK Ks (mcur A B a b ψ j) := fun z hz => by
  have h := fun μ => hψS.pdi hKs μ z hz
  simp [mcur, mult, sgrad2, h, hψS z hz]

theorem suppK_bulk (hKs : IsCompact Ks) (hψS : SuppK Ks ψ) (a : Fin 3 → (Fin 4 → ℝ) → ℝ)
    (b : (Fin 4 → ℝ) → ℝ) : SuppK Ks (bulk A B a b ψ) := fun z hz => by
  have h := fun μ => hψS.pdi hKs μ z hz
  simp [bulk, sgrad2, h, hψS z hz]

theorem contDiff_mden (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ) :
    ContDiff ℝ 1 (mden A (aE R ε) (bE R ε) ψ) := by
  have hp : ∀ μ, ContDiff ℝ 1 (pdi ψ μ) := contDiff_pdi hψ
  have ha : ∀ j, ContDiff ℝ 1 (aE R ε j) := fun j => contDiff_aE hR hε j
  have hb : ContDiff ℝ 1 (bE R ε) := contDiff_bE hR hε
  have hψ1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  unfold mden mult; fun_prop

theorem contDiff_mcur (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ) (j : Fin 3) :
    ContDiff ℝ 1 (mcur A B (aE R ε) (bE R ε) ψ j) := by
  have hp : ∀ μ, ContDiff ℝ 1 (pdi ψ μ) := contDiff_pdi hψ
  have ha : ∀ j, ContDiff ℝ 1 (aE R ε j) := fun j => contDiff_aE hR hε j
  have hb : ContDiff ℝ 1 (bE R ε) := contDiff_bE hR hε
  have hbp : ∀ μ, ContDiff ℝ 1 (pdi (bE R ε) μ) := contDiff_pdi (contDiff_bE hR hε)
  have hψ1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  unfold mcur mult sgrad2; fun_prop

theorem continuous_bulkE (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ) :
    Continuous (bulk A B (aE R ε) (bE R ε) ψ) := by
  have hp : ∀ μ, Continuous (pdi ψ μ) := fun μ => continuous_pdi (hψ.of_le (by norm_num)) μ
  have ha : ∀ j, Continuous (aE R ε j) := fun j => (contDiff_aE (n := 1) hR hε j).continuous
  have hap : ∀ j μ, Continuous (pdi (aE R ε j) μ) := fun j μ => continuous_pdi (contDiff_aE hR hε j) μ
  have hb : Continuous (bE R ε) := (contDiff_bE (n := 1) hR hε).continuous
  have hbpp : ∀ μ ν, Continuous (pdi (pdi (bE R ε) μ) ν) := fun μ ν =>
    continuous_pdi (contDiff_pdi (contDiff_bE hR hε) μ) ν
  have hψc : Continuous ψ := hψ.continuous
  unfold bulk sdiv slap sgrad2; fun_prop

/-- M1 with the wave equation: d_t(A psi_t M) = -div P - bulk, at every point (eps != 0) -/
theorem mden_dt (A B : ℝ) (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ)
    (hwave : ∀ z, A * pdi (pdi ψ 0) 0 z = B * slap ψ z) (z : Fin 4 → ℝ) :
    pdi (mden A (aE R ε) (bE R ε) ψ) 0 z =
      -(∑ j : Fin 3, pdi (mcur A B (aE R ε) (bE R ε) ψ j) j.succ z) - bulk A B (aE R ε) (bE R ε) ψ z := by
  have h := morawetz_identity A B hψ.contDiffAt
    (fun j => ((contDiff_aE (n := 1) hR hε j).differentiable one_ne_zero) z) (contDiff_bE hR hε).contDiffAt
    (fun j => pdi_aE_zero hR (qE_pos hε z) j) (pdi_bE_zero hR (qE_pos hε z))
  rw [hwave z, sub_self, zero_mul] at h
  linarith

/-- M3-b: the slice fundamental theorem of calculus for the smoothed multiplier -/
theorem ftc_eps (A B : ℝ) (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ)
    (hwave : ∀ z, A * pdi (pdi ψ 0) 0 z = B * slap ψ z) (hKs : IsCompact Ks) (hψS : SuppK Ks ψ) (T : ℝ) :
    ∫ t in (0 : ℝ)..T, (∫ y, bulk A B (aE R ε) (bE R ε) ψ (emb t y)) =
      (∫ y, mden A (aE R ε) (bE R ε) ψ (emb 0 y)) - ∫ y, mden A (aE R ε) (bE R ε) ψ (emb T y) := by
  have hmC := contDiff_mden (A := A) hR hε hψ
  have hmS := suppK_mden (A := A) hKs hψS (aE R ε) (bE R ε)
  have hcC := fun j => contDiff_mcur (A := A) (B := B) hR hε hψ j
  have hcS := fun j => suppK_mcur (A := A) (B := B) hKs hψS (aE R ε) (bE R ε) j
  have hbC := continuous_bulkE (A := A) (B := B) hR hε hψ
  have hbS := suppK_bulk (A := A) (B := B) hKs hψS (aE R ε) (bE R ε)
  have hder : ∀ t, HasDerivAt (fun t => -∫ y, mden A (aE R ε) (bE R ε) ψ (emb t y))
      (∫ y, bulk A B (aE R ε) (bE R ε) ψ (emb t y)) t := by
    intro t
    have h1 := hasDerivAt_sliceInt hKs hmC hmS t
    have h2 : ∫ y, pdi (mden A (aE R ε) (bE R ε) ψ) 0 (emb t y) =
        -∫ y, bulk A B (aE R ε) (bE R ε) ψ (emb t y) := by
      simp only [mden_dt A B hR hε hψ hwave]
      have hi : ∀ j : Fin 3, Integrable fun y => pdi (mcur A B (aE R ε) (bE R ε) ψ j) j.succ (emb t y) :=
        fun j => integrable_slice hKs (continuous_pdi (hcC j) _) ((hcS j).pdi hKs _) t
      have hs : Integrable (fun y => -∑ j : Fin 3, pdi (mcur A B (aE R ε) (bE R ε) ψ j) j.succ (emb t y)) :=
        (integrable_finset_sum _ fun j _ => hi j).neg
      rw [integral_sub hs (integrable_slice hKs hbC hbS t), integral_neg, integral_finsetSum _ fun j _ => hi j]
      simp [sliceInt_pdi_succ hKs (hcC _) (hcS _) t]
    rw [h2] at h1
    have h3 := h1.neg
    rw [neg_neg] at h3
    exact h3
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hder t)
    ((continuous_sliceInt hKs hbC hbS).intervalIntegrable 0 T)]
  ring

/-- the pointwise bound on A psi_t M_eps -/
theorem mden_bound (hA : 0 < A) (hR : 0 < R) (hε : ε ≠ 0) (ψ : (Fin 4 → ℝ) → ℝ) (z : Fin 4 → ℝ) :
    |mden A (aE R ε) (bE R ε) ψ z| ≤
      A * pdi ψ 0 z ^ 2 + (A / 2) * sgrad2 ψ z + (A / 2) * (ψ z ^ 2 / (rsq z + ε ^ 2)) := by
  have hq := qE_pos hε z
  have hs := sE_pos hq
  have hs2 := sE_sq ε z
  have hp : 0 < sE ε z + R := by linarith
  have hr := rsq_nonneg z
  have hqs : rsq z + ε ^ 2 ≤ (sE ε z + R) ^ 2 := by rw [← hs2]; nlinarith
  set u := pdi ψ 0 z
  set X := ∑ j : Fin 3, aE R ε j z * pdi ψ j.succ z
  set Y := bE R ε z * ψ z
  have hX : X ^ 2 ≤ sgrad2 ψ z := by
    have hcs := cs3 (fun j => aE R ε j z) (fun j => pdi ψ j.succ z)
    have ha2 : ∑ j : Fin 3, aE R ε j z ^ 2 ≤ 1 := by
      have : ∑ j : Fin 3, aE R ε j z ^ 2 = rsq z / (sE ε z + R) ^ 2 := by
        simp only [aE, mul_pow, inv_pow, ← Finset.sum_mul]; rfl
      rw [this, div_le_one (by positivity)]; nlinarith
    have hV : 0 ≤ sgrad2 ψ z := Finset.sum_nonneg fun _ _ => sq_nonneg _
    calc X ^ 2 ≤ (∑ j : Fin 3, aE R ε j z ^ 2) * sgrad2 ψ z := hcs
      _ ≤ 1 * sgrad2 ψ z := mul_le_mul_of_nonneg_right ha2 hV
      _ = sgrad2 ψ z := one_mul _
  have hY : Y ^ 2 ≤ ψ z ^ 2 / (rsq z + ε ^ 2) := by
    have : Y ^ 2 = ψ z ^ 2 / (sE ε z + R) ^ 2 := by simp only [Y, bE]; field_simp
    rw [this]; exact div_le_div_of_nonneg_left (sq_nonneg _) hq hqs
  have h1 : |u * X| ≤ (u ^ 2 + X ^ 2) / 2 :=
    abs_le.2 ⟨by nlinarith [sq_nonneg (u + X)], by nlinarith [sq_nonneg (u - X)]⟩
  have h2 : |u * Y| ≤ (u ^ 2 + Y ^ 2) / 2 :=
    abs_le.2 ⟨by nlinarith [sq_nonneg (u + Y)], by nlinarith [sq_nonneg (u - Y)]⟩
  have e : mden A (aE R ε) (bE R ε) ψ z = A * (u * X + u * Y) := by
    simp only [mden, mult]; ring
  rw [e, abs_mul, abs_of_pos hA]
  have h3 := abs_add_le (u * X) (u * Y)
  have h4 : |u * X + u * Y| ≤ u ^ 2 + sgrad2 ψ z / 2 + ψ z ^ 2 / (rsq z + ε ^ 2) / 2 := by linarith
  nlinarith [mul_le_mul_of_nonneg_left h4 hA.le]

/-- M3-c: |F_eps(t)| <= max(2, 5A/B) E(t) -/
theorem F_bound (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ)
    (hKs : IsCompact Ks) (hψS : SuppK Ks ψ) (t : ℝ) :
    |∫ y, mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤
      max 2 (5 * A / B) * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ t := by
  have hp : ∀ μ, Continuous (pdi ψ μ) := fun μ => continuous_pdi (hψ.of_le (by norm_num)) μ
  have hψc := hψ.continuous
  set f1 : (Fin 3 → ℝ) → ℝ := fun y => pdi ψ 0 (emb t y) ^ 2
  set f2 : (Fin 3 → ℝ) → ℝ := fun y => sgrad2 ψ (emb t y)
  set f3 : (Fin 3 → ℝ) → ℝ := fun y => ψ (emb t y) ^ 2 / (sq3 y + ε ^ 2)
  have hε2 : 0 < ε ^ 2 := by positivity
  have hS1 : SuppK Ks fun z => pdi ψ 0 z ^ 2 := fun z hz => by simp [hψS.pdi hKs 0 z hz]
  have hS2 : SuppK Ks (sgrad2 ψ) := fun z hz => by
    simp [sgrad2, fun μ => hψS.pdi hKs μ z hz]
  have i1 : Integrable f1 := integrable_slice hKs (by fun_prop) hS1 t
  have i2 : Integrable f2 := integrable_slice hKs (by unfold sgrad2; fun_prop) hS2 t
  have i3 : Integrable f3 := by
    have hc : Continuous f3 := by
      have : ∀ y, sq3 y + ε ^ 2 ≠ 0 := fun y => by have := sq3_nonneg y; positivity
      exact ((continuous_slice hψc t).pow 2).div (continuous_sq3.add continuous_const) this
    exact integrable_of_zero_off hKs hc.continuousOn fun y hy => by simp [f3, hψS.emb t hy]
  have im : Integrable fun y => mden A (aE R ε) (bE R ε) ψ (emb t y) :=
    integrable_slice hKs (contDiff_mden hR hε hψ).continuous (suppK_mden hKs hψS _ _) t
  -- pointwise to integral
  have hpt : ∀ y, |mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤ A * f1 y + (A / 2) * f2 y + (A / 2) * f3 y := by
    intro y
    have := mden_bound hA hR hε ψ (emb t y)
    rwa [rsq_emb] at this
  have hI : |∫ y, mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤
      A * (∫ y, f1 y) + (A / 2) * (∫ y, f2 y) + (A / 2) * (∫ y, f3 y) := by
    have e : ∫ y, (A * f1 y + (A / 2) * f2 y + (A / 2) * f3 y) =
        A * (∫ y, f1 y) + (A / 2) * (∫ y, f2 y) + (A / 2) * (∫ y, f3 y) := by
      have j12 : Integrable (fun y => A * f1 y + (A / 2) * f2 y) := (i1.const_mul A).add (i2.const_mul (A / 2))
      rw [integral_add j12 (i3.const_mul _), integral_add (i1.const_mul _) (i2.const_mul _), integral_const_mul,
        integral_const_mul, integral_const_mul]
    rw [← e]
    exact (abs_integral_le_integral_abs).trans
      (integral_mono im.abs (((i1.const_mul _).add (i2.const_mul _)).add (i3.const_mul _)) hpt)
  -- Hardy on the slice
  have hsl1 : ContDiff ℝ 1 fun y => ψ (emb t y) := hψ.of_le (by norm_num) |>.comp ((contDiff_emb t).of_le (by norm_num))
  have hcs : HasCompactSupport fun y => ψ (emb t y) :=
    HasCompactSupport.intro hKs fun y hy => hψS.emb t hy
  have hH := hardy_eps hsl1 hcs hε2
  have hg : ∀ y, gsq (fun y => ψ (emb t y)) y = f2 y := by
    intro y
    simp only [gsq, f2, sgrad2]
    exact Finset.sum_congr rfl fun i _ => by rw [pdi_slice ((hψ.differentiable (by norm_num)) _) i]
  simp only [hg] at hH
  have hH' : (∫ y, f3 y) ≤ 4 * (∫ y, f2 y) := hH
  -- the energy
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
  nlinarith [hI, hH', p1, p2]

theorem continuousAt_bulkF (A B : ℝ) {R s0 : ℝ} (q pt V2 D p0 : ℝ) (hR : 0 < R) (hs : 0 < s0) :
    ContinuousAt (fun s => bulkF A B R q s pt V2 D p0) s0 := by
  have h1 : s0 + R ≠ 0 := by positivity
  have h2 : s0 * (s0 + R) ^ 2 ≠ 0 := by positivity
  have h3 : s0 ≠ 0 := hs.ne'
  have h4 : (s0 * (s0 + R) ^ 2) ^ 2 ≠ 0 := by positivity
  unfold bulkF hD
  fun_prop (disch := assumption)

/-- bulk(a_eps, b_eps) -> bulk(aN, bN) at every point with x != 0 -/
theorem tendsto_bulk (A B : ℝ) (hR : 0 < R) (ψ : (Fin 4 → ℝ) → ℝ) {z : Fin 4 → ℝ} (hz : 0 < rsq z) :
    Tendsto (fun n : ℕ => bulk A B (aE R (1 / ((n : ℝ) + 1))) (bE R (1 / ((n : ℝ) + 1))) ψ z) atTop
      (𝓝 (bulk A B (aN R) (bN R) ψ z)) := by
  have hq : ∀ e : ℝ, 0 < rsq z + e ^ 2 := fun e => by positivity
  have e : ∀ e : ℝ, bulk A B (aE R e) (bE R e) ψ z = bulkF A B R (rsq z) (sE e z) (pdi ψ 0 z) (sgrad2 ψ z)
      (∑ i : Fin 3, z i.succ * pdi ψ i.succ z) (ψ z) := fun e => bulk_closed A B hR ψ (hq e)
  rw [← aE_zero, ← bE_zero]
  simp only [e]
  have hc := continuousAt_bulkF A B (rsq z) (pdi ψ 0 z) (sgrad2 ψ z) (∑ i : Fin 3, z i.succ * pdi ψ i.succ z)
    (ψ z) hR (sE_pos (hq 0))
  have hcont : Continuous fun e : ℝ => sE e z := by unfold sE; fun_prop
  exact hc.tendsto.comp ((hcont.tendsto 0).comp tendsto_one_div_add_atTop_nhds_zero_nat)

end

/-- M3-d: THE MORAWETZ INTEGRATION STEP, PROVED. A3's named Prop holds for A, B, R > 0, with
    C = 2 max(2, 5A/B) -/
theorem morawetzIntegration_proved {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) :
    MorawetzIntegration A B R := by
  refine ⟨2 * max 2 (5 * A / B), ?_⟩
  intro ψ T hψ hT hwave hsupp
  obtain ⟨Ks, hKs, hsl⟩ := hsupp
  have hψS : SuppK Ks ψ := suppK_of_slices hsl
  set κ := max 2 (5 * A / B) with hκdef
  set E := energy (fun _ => A) (fun i j _ => if i = j then B else (0 : ℝ)) ψ with hEdef
  have hκ : 0 ≤ κ := le_trans (by norm_num) (le_max_left _ _)
  have hE0 : 0 ≤ E 0 := energy_nonneg (fun _ => hA.le) (km1_psd B hB.le) 0
  have hET : E T = E 0 :=
    km1_energy_conserved hψ hwave (fun t0 => ⟨Ks, hKs, fun t _ y hy => hsl t y hy⟩) T 0
  set ε : ℕ → ℝ := fun n => 1 / ((n : ℝ) + 1) with hεdef
  have hεn : ∀ n, ε n ≠ 0 := fun n => by simp only [ε]; positivity
  set Φ : ℕ → ℝ → ℝ := fun n t => ∫ y, bulk A B (aE R (ε n)) (bE R (ε n)) ψ (emb t y) with hΦdef
  have hΦc : ∀ n, Continuous (Φ n) := fun n =>
    continuous_sliceInt hKs (continuous_bulkE hR (hεn n) hψ) (suppK_bulk hKs hψS _ _)
  have hΦnn : ∀ n t, 0 ≤ Φ n t := fun n t =>
    integral_nonneg fun y => bulkE_nonneg hA hB hR ψ (qE_pos (hεn n) _)
  have hΦT : ∀ n, ∫ t in (0 : ℝ)..T, Φ n t ≤ 2 * κ * E 0 := by
    intro n
    simp only [Φ]
    rw [ftc_eps A B hR (hεn n) hψ hwave hKs hψS T]
    have h0 := abs_le.1 (F_bound hA hB hR (hεn n) hψ hKs hψS 0)
    have h1 := abs_le.1 (F_bound hA hB hR (hεn n) hψ hKs hψS T)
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
  -- the limit integrand
  have hb0 : ∀ t, ∀ᵐ y : Fin 3 → ℝ, 0 ≤ bulk A B (aN R) (bN R) ψ (emb t y) := fun t => by
    filter_upwards [ae_ne_zero3] with y hy
    have hpos : 0 < rsq (emb t y) + (0 : ℝ) ^ 2 := by rw [rsq_emb]; simpa using sq3_pos hy
    rw [← aE_zero, ← bE_zero]
    exact bulkE_nonneg hA hB hR ψ hpos
  set L : ℝ → ENNReal := fun t => ∫⁻ y, ENNReal.ofReal (bulk A B (aN R) (bN R) ψ (emb t y)) with hLdef
  have hinner : ∀ t, L t ≤ liminf (fun n => ENNReal.ofReal (Φ n t)) atTop := by
    intro t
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
          rw [ofReal_integral_eq_lintegral_ofReal
            (integrable_slice hKs (continuous_bulkE hR (hεn n) hψ) (suppK_bulk hKs hψS _ _) t)
            (ae_of_all _ fun y => bulkE_nonneg hA hB hR ψ (qE_pos (hεn n) _))]
  have hL : ∫⁻ t in Ioc 0 T, L t ≤ ENNReal.ofReal (2 * κ * E 0) :=
    calc ∫⁻ t in Ioc 0 T, L t ≤ ∫⁻ t in Ioc 0 T, liminf (fun n => ENNReal.ofReal (Φ n t)) atTop :=
          lintegral_mono hinner
      _ ≤ liminf (fun n => ∫⁻ t in Ioc 0 T, ENNReal.ofReal (Φ n t)) atTop :=
          lintegral_liminf_le fun n => ENNReal.measurable_ofReal.comp (hΦc n).measurable
      _ ≤ ENNReal.ofReal (2 * κ * E 0) := liminf_le_of_frequently_le' (Frequently.of_forall hlin)
  -- back to the Bochner integrals of the Prop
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

end ELV1.D3
