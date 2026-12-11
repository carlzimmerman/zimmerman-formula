import ELV1.Slice5

/-!
# ELV1.Smooth5 — Neon's multiplier smoothed at the origin (addendum A4, item 1, M3-a)

Lane ELV1, addendum A4 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A4.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

s_eps = sqrt(r^2 + eps^2), a_eps = x/(s_eps + R), b_eps = 1/(s_eps + R). At eps = 0 these are A3's aN, bN.
Wherever r^2 + eps^2 > 0 (everywhere for eps != 0):
* `pdi_aE`, `sdiv_aE`, `slap_bE`, `quad_aE`: closed forms;
* `bulk_closed`: the Morawetz bulk equals `bulkF` (an explicit function of s_eps and the field data);
* `bulkF_nonneg` / `bulkE_nonneg` (M3-a): it is >= 0, at the origin too when eps != 0;
* `contDiff_aE`, `contDiff_bE`: smooth for eps != 0.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

noncomputable def sE (ε : ℝ) (y : Fin 4 → ℝ) : ℝ := Real.sqrt (rsq y + ε ^ 2)

noncomputable def aE (R ε : ℝ) (j : Fin 3) (y : Fin 4 → ℝ) : ℝ := y j.succ * (sE ε y + R)⁻¹

noncomputable def bE (R ε : ℝ) (y : Fin 4 → ℝ) : ℝ := (sE ε y + R)⁻¹

theorem aE_zero (R : ℝ) : aE R 0 = aN R := by
  funext j y; simp [aE, aN, sE, rad]

theorem bE_zero (R : ℝ) : bE R 0 = bN R := by
  funext y; simp [bE, bN, sE, rad]

theorem contDiff_rsq' {n : WithTop ℕ∞} : ContDiff ℝ n rsq := by unfold rsq; fun_prop

theorem qE_pos {ε : ℝ} (hε : ε ≠ 0) (y : Fin 4 → ℝ) : 0 < rsq y + ε ^ 2 := by
  have := rsq_nonneg y; have := pow_pos (abs_pos.2 hε) 2; rw [sq_abs] at this; linarith

theorem contDiff_sE {ε : ℝ} (hε : ε ≠ 0) {n : WithTop ℕ∞} : ContDiff ℝ n (sE ε) :=
  (contDiff_rsq'.add contDiff_const).sqrt fun y => (qE_pos hε y).ne'

theorem sE_pos {ε : ℝ} {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) : 0 < sE ε y := Real.sqrt_pos.2 hy

theorem sE_sq (ε : ℝ) (y : Fin 4 → ℝ) : sE ε y ^ 2 = rsq y + ε ^ 2 :=
  Real.sq_sqrt (by have := rsq_nonneg y; positivity)

theorem contDiff_bE {R ε : ℝ} (hR : 0 < R) (hε : ε ≠ 0) {n : WithTop ℕ∞} : ContDiff ℝ n (bE R ε) := by
  unfold bE
  exact ((contDiff_sE hε).add contDiff_const).inv fun y => by
    have := sE_pos (qE_pos hε y); positivity

theorem contDiff_aE {R ε : ℝ} (hR : 0 < R) (hε : ε ≠ 0) {n : WithTop ℕ∞} (j : Fin 3) :
    ContDiff ℝ n (aE R ε j) := by
  have e : aE R ε j = fun z => z j.succ * bE R ε z := rfl
  rw [e]; exact (contDiff_apply ℝ ℝ j.succ).mul (contDiff_bE hR hε)

theorem sE_hasDeriv {ε : ℝ} {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) :
    HasDerivAt Real.sqrt (1 / (2 * sE ε y)) (rsq y + ε ^ 2) := Real.hasDerivAt_sqrt hy.ne'

theorem qE_diff (ε : ℝ) (y : Fin 4 → ℝ) : DifferentiableAt ℝ (fun z => rsq z + ε ^ 2) y :=
  ((contDiff_rsq'.add contDiff_const).differentiable (n := 1) (by norm_num)) y

theorem pdi_qE (ε : ℝ) (y : Fin 4 → ℝ) (μ : Fin 4) : pdi (fun z => rsq z + ε ^ 2) μ y = pdi rsq μ y := by
  rw [pdi_add ((contDiff_rsq.differentiable (by norm_num)) y) (differentiableAt_const _), pdi_const, add_zero]

theorem sE_diff {ε : ℝ} {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) : DifferentiableAt ℝ (sE ε) y :=
  ((sE_hasDeriv hy).comp_hasFDerivAt y (qE_diff ε y).hasFDerivAt).differentiableAt

theorem pdi_sE {ε : ℝ} {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) (μ : Fin 4) :
    pdi (sE ε) μ y = 1 / (2 * sE ε y) * pdi rsq μ y := by
  have := pdi_comp (sE_hasDeriv hy) (qE_diff ε y) μ
  rw [show (fun z => Real.sqrt (rsq z + ε ^ 2)) = sE ε from rfl] at this
  rw [this, pdi_qE]

theorem pdi_sE_succ {ε : ℝ} {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) (i : Fin 3) :
    pdi (sE ε) i.succ y = y i.succ / sE ε y := by
  rw [pdi_sE hy, pdi_rsq_succ]
  have := sE_pos hy
  field_simp

theorem pdi_sE_zero {ε : ℝ} {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) : pdi (sE ε) 0 y = 0 := by
  rw [pdi_sE hy, pdi_rsq_zero, mul_zero]

theorem bE_diff {R ε : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) :
    DifferentiableAt ℝ (bE R ε) y := by
  have hp : 0 < sE ε y + R := by have := sE_pos hy; linarith
  unfold bE
  exact ((sE_diff hy).add_const R).inv hp.ne'

theorem pdi_bE {R ε : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) (μ : Fin 4) :
    pdi (bE R ε) μ y = -((sE ε y + R) ^ 2)⁻¹ * pdi (sE ε) μ y := by
  have hp : 0 < sE ε y + R := by have := sE_pos hy; linarith
  exact pdi_comp (g := fun s => (s + R)⁻¹) (inv_hasDeriv hp) (sE_diff hy) μ

theorem pdi_bE_succ {R ε : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) (i : Fin 3) :
    pdi (bE R ε) i.succ y = y i.succ * (-(sE ε y * (sE ε y + R) ^ 2)⁻¹) := by
  rw [pdi_bE hR hy, pdi_sE_succ hy]
  have := sE_pos hy
  have hp : 0 < sE ε y + R := by linarith
  field_simp

theorem pdi_bE_zero {R ε : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) :
    pdi (bE R ε) 0 y = 0 := by
  rw [pdi_bE hR hy, pdi_sE_zero hy, mul_zero]

theorem pdi_aE {R ε : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) (i j : Fin 3) :
    pdi (aE R ε j) i.succ y =
      (if i = j then (sE ε y + R)⁻¹ else 0) - y i.succ * y j.succ * (sE ε y * (sE ε y + R) ^ 2)⁻¹ := by
  have e : aE R ε j = fun z => z j.succ * bE R ε z := rfl
  rw [e, pdi_mul (differentiableAt_apply _ _) (bE_diff hR hy), pdi_coord, pdi_bE_succ hR hy]
  by_cases h : i = j
  · subst h; simp [bE]; ring
  · have : (Pi.single i.succ (1 : ℝ) : Fin 4 → ℝ) j.succ = 0 := by
      simp [Pi.single_apply, Fin.succ_inj, Ne.symm h]
    rw [this, if_neg h]; simp only [bE]; ring

theorem pdi_aE_zero {R ε : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) (j : Fin 3) :
    pdi (aE R ε j) 0 y = 0 := by
  have e : aE R ε j = fun z => z j.succ * bE R ε z := rfl
  rw [e, pdi_mul (differentiableAt_apply _ _) (bE_diff hR hy), pdi_coord, pdi_bE_zero hR hy]
  simp [Fin.succ_ne_zero]

theorem sdiv_aE {R ε : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y + ε ^ 2) :
    sdiv (aE R ε) y = 3 / (sE ε y + R) - rsq y / (sE ε y * (sE ε y + R) ^ 2) := by
  unfold sdiv
  simp only [pdi_aE hR hy, if_true]
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul]
  simp only [← sq, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  rw [show (∑ i : Fin 3, y i.succ ^ 2) = rsq y from rfl]
  have := sE_pos hy
  have hp : 0 < sE ε y + R := by linarith
  field_simp
  push_cast; ring

/-- the derivative of s -> -1/(s (s+R)^2) -/
noncomputable def hD (R s : ℝ) : ℝ := ((s + R) ^ 2 + s * (2 * (s + R))) / (s * (s + R) ^ 2) ^ 2

theorem slap_bE {R ε : ℝ} (hR : 0 < R) {x : Fin 4 → ℝ} (hx : 0 < rsq x + ε ^ 2) :
    slap (bE R ε) x = 3 * (-(sE ε x * (sE ε x + R) ^ 2)⁻¹) + rsq x * (hD R (sE ε x) / sE ε x) := by
  have hr := sE_pos hx
  have hO : IsOpen {y : Fin 4 → ℝ | 0 < rsq y + ε ^ 2} :=
    isOpen_lt continuous_const (contDiff_rsq.continuous.add continuous_const)
  have hhd : ∀ y, 0 < rsq y + ε ^ 2 →
      DifferentiableAt ℝ (fun z => -(sE ε z * (sE ε z + R) ^ 2)⁻¹) y := by
    intro y hy
    have := sE_pos hy
    exact ((hN_hasDeriv hR this).comp_hasFDerivAt y (sE_diff hy).hasFDerivAt).differentiableAt
  have hterm : ∀ i : Fin 3, pdi (pdi (bE R ε) i.succ) i.succ x =
      -(sE ε x * (sE ε x + R) ^ 2)⁻¹ + x i.succ * (hD R (sE ε x) * (x i.succ / sE ε x)) := by
    intro i
    have hev : pdi (bE R ε) i.succ =ᶠ[𝓝 x] fun y => y i.succ * (-(sE ε y * (sE ε y + R) ^ 2)⁻¹) :=
      eventually_of_mem (hO.mem_nhds hx) fun y hy => pdi_bE_succ hR hy i
    rw [pdi_eventuallyEq hev, pdi_mul (differentiableAt_apply _ _) (hhd x hx), pdi_coord]
    have hc := pdi_comp (g := fun s => -(s * (s + R) ^ 2)⁻¹) (hN_hasDeriv hR hr) (sE_diff hx) i.succ
    rw [hc, pdi_sE_succ hx]
    simp [hD]
  unfold slap
  simp only [hterm]
  rw [Finset.sum_add_distrib]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  have hs : (∑ i : Fin 3, x i.succ * (hD R (sE ε x) * (x i.succ / sE ε x))) =
      rsq x * (hD R (sE ε x) / sE ε x) := by
    unfold rsq; rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    field_simp
  rw [hs]
  push_cast; ring

theorem quad_aE {R ε : ℝ} (hR : 0 < R) {x : Fin 4 → ℝ} (hx : 0 < rsq x + ε ^ 2) (v : Fin 3 → ℝ) :
    ∑ i : Fin 3, ∑ j : Fin 3, pdi (aE R ε j) i.succ x * v i * v j =
      (∑ i : Fin 3, v i ^ 2) * (sE ε x + R)⁻¹ -
        (∑ i : Fin 3, x i.succ * v i) ^ 2 * (sE ε x * (sE ε x + R) ^ 2)⁻¹ := by
  simp only [pdi_aE hR hx]
  simp only [Fin.sum_univ_three]
  simp
  ring

/-- the bulk as an explicit function of s, r^2 and the field data (pt = psi_t, V2 = |grad psi|^2,
    D = x . grad psi, p0 = psi) -/
noncomputable def bulkF (A B R q s pt V2 D p0 : ℝ) : ℝ :=
  A * ((3 / (s + R) - q / (s * (s + R) ^ 2)) / 2 - (s + R)⁻¹) * pt ^ 2 +
    B * (V2 * (s + R)⁻¹ - D ^ 2 * (s * (s + R) ^ 2)⁻¹) +
    B * ((s + R)⁻¹ - (3 / (s + R) - q / (s * (s + R) ^ 2)) / 2) * V2 -
    (B / 2) * (3 * (-(s * (s + R) ^ 2)⁻¹) + q * (hD R s / s)) * p0 ^ 2

theorem bulk_closed (A B : ℝ) {R ε : ℝ} (hR : 0 < R) (ψ : (Fin 4 → ℝ) → ℝ) {x : Fin 4 → ℝ}
    (hx : 0 < rsq x + ε ^ 2) :
    bulk A B (aE R ε) (bE R ε) ψ x = bulkF A B R (rsq x) (sE ε x) (pdi ψ 0 x) (sgrad2 ψ x)
      (∑ i : Fin 3, x i.succ * pdi ψ i.succ x) (ψ x) := by
  have hq := quad_aE hR hx (fun i => pdi ψ i.succ x)
  have hb : bulk A B (aE R ε) (bE R ε) ψ x =
      A * (sdiv (aE R ε) x / 2 - bE R ε x) * pdi ψ 0 x ^ 2 +
        B * ((∑ i : Fin 3, (fun i => pdi ψ i.succ x) i ^ 2) * (sE ε x + R)⁻¹ -
          (∑ i : Fin 3, x i.succ * (fun i => pdi ψ i.succ x) i) ^ 2 * (sE ε x * (sE ε x + R) ^ 2)⁻¹) +
        B * (bE R ε x - sdiv (aE R ε) x / 2) * sgrad2 ψ x - (B / 2) * slap (bE R ε) x * ψ x ^ 2 := by
    unfold bulk
    rw [← hq]
  rw [hb, sdiv_aE hR hx, slap_bE hR hx]
  unfold bulkF
  simp only [bE, sgrad2]

/-- M3-a: the smoothed bulk is nonnegative (q = s^2 - eps^2 >= 0, D^2 <= q V2) -/
theorem bulkF_nonneg {A B R q s ε pt V2 D p0 : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (hs : 0 < s)
    (hq : 0 ≤ q) (hsq : s ^ 2 = q + ε ^ 2) (hV : 0 ≤ V2) (hDq0 : D ^ 2 ≤ q * V2) :
    0 ≤ bulkF A B R q s pt V2 D p0 := by
  have hp : 0 < s + R := by linarith
  have e1 : (3 / (s + R) - q / (s * (s + R) ^ 2)) / 2 - (s + R)⁻¹ =
      (ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2) := by
    have : q = s ^ 2 - ε ^ 2 := by linarith
    subst this; field_simp; ring
  have e2 : (s + R)⁻¹ - (3 / (s + R) - q / (s * (s + R) ^ 2)) / 2 =
      -((ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2)) := by linarith
  have e3 : 3 * (-(s * (s + R) ^ 2)⁻¹) + q * (hD R s / s) =
      -((2 * s ^ 2 * R + 3 * ε ^ 2 * s + ε ^ 2 * R) / (s ^ 3 * (s + R) ^ 3)) := by
    have : q = s ^ 2 - ε ^ 2 := by linarith
    subst this; unfold hD; field_simp; ring
  unfold bulkF
  rw [e1, e2, e3]
  have t1 : 0 ≤ A * ((ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2)) * pt ^ 2 := by positivity
  have t4 : 0 ≤ (B / 2) * ((2 * s ^ 2 * R + 3 * ε ^ 2 * s + ε ^ 2 * R) / (s ^ 3 * (s + R) ^ 3)) * p0 ^ 2 := by
    positivity
  -- gradient part: V2/(s+R) - D^2/(s(s+R)^2) - (eps^2 + sR)/(2s(s+R)^2) V2 >= 0
  have hDq : D ^ 2 * (s * (s + R) ^ 2)⁻¹ ≤ q * V2 * (s * (s + R) ^ 2)⁻¹ :=
    mul_le_mul_of_nonneg_right hDq0 (by positivity)
  have hg : 0 ≤ V2 * (s + R)⁻¹ - q * V2 * (s * (s + R) ^ 2)⁻¹ -
      (ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2) * V2 := by
    have : V2 * (s + R)⁻¹ - q * V2 * (s * (s + R) ^ 2)⁻¹ - (ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2) * V2 =
        V2 * ((s * R + ε ^ 2) / (2 * s * (s + R) ^ 2)) := by
      have : q = s ^ 2 - ε ^ 2 := by linarith
      subst this; field_simp; ring
    rw [this]; positivity
  have hBg := mul_nonneg hB.le hg
  nlinarith [t1, t4, hBg, mul_le_mul_of_nonneg_left hDq hB.le]

theorem cs3 (x v : Fin 3 → ℝ) : (∑ i, x i * v i) ^ 2 ≤ (∑ i, x i ^ 2) * ∑ i, v i ^ 2 :=
  Finset.sum_mul_sq_le_sq_mul_sq univ x v

/-- M3-a at a point: the bulk of (a_eps, b_eps) is >= 0 wherever r^2 + eps^2 > 0 -/
theorem bulkE_nonneg {A B R ε : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (ψ : (Fin 4 → ℝ) → ℝ)
    {x : Fin 4 → ℝ} (hx : 0 < rsq x + ε ^ 2) : 0 ≤ bulk A B (aE R ε) (bE R ε) ψ x := by
  rw [bulk_closed A B hR ψ hx]
  exact bulkF_nonneg hA hB hR (sE_pos hx) (rsq_nonneg x) (sE_sq ε x)
    (Finset.sum_nonneg fun _ _ => sq_nonneg _) (cs3 (fun i => x i.succ) (fun i => pdi ψ i.succ x))

end ELV1.D3
