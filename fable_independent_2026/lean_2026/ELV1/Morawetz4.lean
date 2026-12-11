import ELV1.Energy4

/-!
# ELV1.Morawetz4 — Neon's Morawetz multiplier for the constant medium (addendum A3, statement M)

Lane ELV1, addendum A3 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A3.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

Neon's multiplier f(r) d_r psi + (f/r) psi with f = r/(r+R) is M = a . grad psi + b psi with a = x/(r+R),
b = 1/(r+R), r = |x| (spatial), R > 0. At every spacetime point with x != 0:

* `pdi_aN`, `sdiv_aN`, `slap_bN`: d_i a_j = delta_ij/(r+R) - x_i x_j/(r (r+R)^2); div a = 3/(r+R) - r/(r+R)^2;
  Laplacian b = -2R/(r (r+R)^3).
* `morawetz_neon_identity` (M1 applied): (A psi_tt - B Laplacian psi) M = d_t(A psi_t M) + div P + bulk.
* `morawetz_neon_bulk` (M2): bulk >= (R/(2(r+R)^2)) (A psi_t^2 + B |grad psi|^2) + B R psi^2/(r (r+R)^3) >= 0 for
  A, B, R > 0 (Cauchy-Schwarz on the d_i a_j term).
* `MorawetzIntegration`: the spacetime integration step, carried as a named Prop (never an axiom).
* `km1_energy_conserved`: KM1's Minkowski sector A psi_tt = B Laplacian psi as an instance of E2.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- r^2 = |x|^2 for the spatial part of a spacetime point -/
noncomputable def rsq (y : Fin 4 → ℝ) : ℝ := ∑ k : Fin 3, y k.succ ^ 2

/-- r = |x| -/
noncomputable def rad (y : Fin 4 → ℝ) : ℝ := Real.sqrt (rsq y)

/-- Neon's a = x/(r+R) -/
noncomputable def aN (R : ℝ) (j : Fin 3) (y : Fin 4 → ℝ) : ℝ := y j.succ * (rad y + R)⁻¹

/-- Neon's b = f/r = 1/(r+R) -/
noncomputable def bN (R : ℝ) (y : Fin 4 → ℝ) : ℝ := (rad y + R)⁻¹

theorem rsq_nonneg (y : Fin 4 → ℝ) : 0 ≤ rsq y := Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem rad_sq (y : Fin 4 → ℝ) : rad y ^ 2 = rsq y := Real.sq_sqrt (rsq_nonneg y)

theorem contDiff_rsq : ContDiff ℝ 2 rsq := by unfold rsq; fun_prop

theorem pdi_comp {g : ℝ → ℝ} {g' : ℝ} {f : (Fin 4 → ℝ) → ℝ} {y : Fin 4 → ℝ}
    (hg : HasDerivAt g g' (f y)) (hf : DifferentiableAt ℝ f y) (μ : Fin 4) :
    pdi (fun z => g (f z)) μ y = g' * pdi f μ y := by
  have h := hg.comp_hasFDerivAt y hf.hasFDerivAt
  unfold pdi
  rw [show (fun z => g (f z)) = g ∘ f from rfl, h.fderiv]
  simp

theorem pdi_rsq_succ (y : Fin 4 → ℝ) (i : Fin 3) : pdi rsq i.succ y = 2 * y i.succ := by
  unfold rsq
  rw [pdi_sum _ (fun k _ => by fun_prop)]
  simp only [pdi_pow2 (differentiableAt_apply _ _), pdi_coord]
  rw [Finset.sum_eq_single i]
  · simp
  · intro k _ hk; simp [Pi.single_apply, Fin.succ_inj, hk]
  · simp

theorem pdi_rsq_zero (y : Fin 4 → ℝ) : pdi rsq 0 y = 0 := by
  unfold rsq
  rw [pdi_sum _ (fun k _ => by fun_prop)]
  simp only [pdi_pow2 (differentiableAt_apply _ _), pdi_coord]
  simp [Pi.single_apply, Fin.succ_ne_zero]

theorem rad_hasDeriv {y : Fin 4 → ℝ} (hy : 0 < rsq y) :
    HasDerivAt Real.sqrt (1 / (2 * rad y)) (rsq y) := Real.hasDerivAt_sqrt hy.ne'

theorem rad_diff {y : Fin 4 → ℝ} (hy : 0 < rsq y) : DifferentiableAt ℝ rad y :=
  ((rad_hasDeriv hy).comp_hasFDerivAt y
    ((contDiff_rsq.differentiable (by norm_num)) y).hasFDerivAt).differentiableAt

theorem rad_pos {y : Fin 4 → ℝ} (hy : 0 < rsq y) : 0 < rad y := Real.sqrt_pos.2 hy

theorem pdi_rad_succ {y : Fin 4 → ℝ} (hy : 0 < rsq y) (i : Fin 3) : pdi rad i.succ y = y i.succ / rad y := by
  have := pdi_comp (rad_hasDeriv hy) ((contDiff_rsq.differentiable (by norm_num)) y) i.succ
  rw [show (fun z => Real.sqrt (rsq z)) = rad from rfl] at this
  rw [this, pdi_rsq_succ]
  have := rad_pos hy
  field_simp

theorem pdi_rad_zero {y : Fin 4 → ℝ} (hy : 0 < rsq y) : pdi rad 0 y = 0 := by
  have := pdi_comp (rad_hasDeriv hy) ((contDiff_rsq.differentiable (by norm_num)) y) 0
  rw [show (fun z => Real.sqrt (rsq z)) = rad from rfl] at this
  rw [this, pdi_rsq_zero, mul_zero]

theorem inv_hasDeriv {R r : ℝ} (h : 0 < r + R) : HasDerivAt (fun s => (s + R)⁻¹) (-((r + R) ^ 2)⁻¹) r := by
  have h1 : HasDerivAt (fun s : ℝ => s + R) 1 r := (hasDerivAt_id' r).add_const R
  have h2 := (hasDerivAt_inv h.ne').comp r h1
  rw [mul_one] at h2
  exact h2

theorem bN_diff {R : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y) : DifferentiableAt ℝ (bN R) y := by
  have hp : 0 < rad y + R := by have := rad_pos hy; linarith
  unfold bN
  exact ((rad_diff hy).add_const R).inv hp.ne'

theorem pdi_bN {R : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y) (μ : Fin 4) :
    pdi (bN R) μ y = -((rad y + R) ^ 2)⁻¹ * pdi rad μ y := by
  have hp : 0 < rad y + R := by have := rad_pos hy; linarith
  exact pdi_comp (g := fun s => (s + R)⁻¹) (inv_hasDeriv hp) (rad_diff hy) μ

theorem pdi_bN_succ {R : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y) (i : Fin 3) :
    pdi (bN R) i.succ y = y i.succ * (-(rad y * (rad y + R) ^ 2)⁻¹) := by
  rw [pdi_bN hR hy, pdi_rad_succ hy]
  have := rad_pos hy
  have hp : 0 < rad y + R := by linarith
  field_simp

theorem pdi_aN {R : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y) (i j : Fin 3) :
    pdi (aN R j) i.succ y =
      (if i = j then (rad y + R)⁻¹ else 0) - y i.succ * y j.succ * (rad y * (rad y + R) ^ 2)⁻¹ := by
  have e : aN R j = fun z => z j.succ * bN R z := rfl
  rw [e, pdi_mul (differentiableAt_apply _ _) (bN_diff hR hy), pdi_coord, pdi_bN_succ hR hy]
  by_cases h : i = j
  · subst h; simp [bN]; ring
  · have : (Pi.single i.succ (1 : ℝ) : Fin 4 → ℝ) j.succ = 0 := by
      simp [Pi.single_apply, Fin.succ_inj, Ne.symm h]
    rw [this, if_neg h]; simp only [bN]; ring

theorem pdi_aN_zero {R : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y) (j : Fin 3) :
    pdi (aN R j) 0 y = 0 := by
  have e : aN R j = fun z => z j.succ * bN R z := rfl
  rw [e, pdi_mul (differentiableAt_apply _ _) (bN_diff hR hy), pdi_coord, pdi_bN hR hy, pdi_rad_zero hy]
  simp [Pi.single_apply, Fin.succ_ne_zero]

theorem sdiv_aN {R : ℝ} (hR : 0 < R) {y : Fin 4 → ℝ} (hy : 0 < rsq y) :
    sdiv (aN R) y = 3 / (rad y + R) - rad y / (rad y + R) ^ 2 := by
  unfold sdiv
  simp only [pdi_aN hR hy, eq_self_iff_true, if_true]
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul]
  simp only [← sq, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  rw [show (∑ i : Fin 3, y i.succ ^ 2) = rsq y from rfl, ← rad_sq]
  have := rad_pos hy
  have hp : 0 < rad y + R := by linarith
  field_simp
  ring

/-- the inverse-cube kernel h(r) = -1/(r (r+R)^2) and its derivative -/
theorem hN_hasDeriv {R r : ℝ} (hR : 0 < R) (hr : 0 < r) :
    HasDerivAt (fun s => -(s * (s + R) ^ 2)⁻¹)
      (((r + R) ^ 2 + r * (2 * (r + R))) / (r * (r + R) ^ 2) ^ 2) r := by
  have hu : HasDerivAt (fun s => s * (s + R) ^ 2) ((r + R) ^ 2 + r * (2 * (r + R))) r := by
    have h1 : HasDerivAt (fun s => (s + R) ^ 2) (2 * (r + R)) r := by
      have := ((hasDerivAt_id' r).add_const R).pow 2
      exact this.congr_deriv (by norm_num)
    have := (hasDerivAt_id' r).mul h1
    exact this.congr_deriv (by ring)
  have hne : r * (r + R) ^ 2 ≠ 0 := by positivity
  have := (hu.inv hne).neg
  refine this.congr_deriv ?_
  field_simp

theorem slap_bN {R : ℝ} (hR : 0 < R) {x : Fin 4 → ℝ} (hx : 0 < rsq x) :
    slap (bN R) x = -(2 * R) / (rad x * (rad x + R) ^ 3) := by
  have hr := rad_pos hx
  have hO : IsOpen {y : Fin 4 → ℝ | 0 < rsq y} := isOpen_lt continuous_const contDiff_rsq.continuous
  have hhd : ∀ y, 0 < rsq y → DifferentiableAt ℝ (fun z => -(rad z * (rad z + R) ^ 2)⁻¹) y := by
    intro y hy
    have := rad_pos hy
    exact ((hN_hasDeriv hR this).comp_hasFDerivAt y (rad_diff hy).hasFDerivAt).differentiableAt
  have hterm : ∀ i : Fin 3, pdi (pdi (bN R) i.succ) i.succ x =
      -(rad x * (rad x + R) ^ 2)⁻¹ + x i.succ * (((rad x + R) ^ 2 + rad x * (2 * (rad x + R))) /
        (rad x * (rad x + R) ^ 2) ^ 2 * (x i.succ / rad x)) := by
    intro i
    have hev : pdi (bN R) i.succ =ᶠ[𝓝 x] fun y => y i.succ * (-(rad y * (rad y + R) ^ 2)⁻¹) :=
      eventually_of_mem (hO.mem_nhds hx) fun y hy => pdi_bN_succ hR hy i
    rw [pdi_eventuallyEq hev, pdi_mul (differentiableAt_apply _ _) (hhd x hx), pdi_coord]
    have hc := pdi_comp (g := fun s => -(s * (s + R) ^ 2)⁻¹) (hN_hasDeriv hR hr) (rad_diff hx) i.succ
    rw [hc, pdi_rad_succ hx]
    simp
  unfold slap
  simp only [hterm]
  rw [Finset.sum_add_distrib]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  have hs : (∑ i : Fin 3, x i.succ * (((rad x + R) ^ 2 + rad x * (2 * (rad x + R))) /
      (rad x * (rad x + R) ^ 2) ^ 2 * (x i.succ / rad x))) =
      rsq x * (((rad x + R) ^ 2 + rad x * (2 * (rad x + R))) / (rad x * (rad x + R) ^ 2) ^ 2 / rad x) := by
    unfold rsq; rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    field_simp
  rw [hs, ← rad_sq]
  field_simp
  ring

/-- the d_i a_j quadratic form of Neon's a -/
theorem quad_aN {R : ℝ} (hR : 0 < R) {x : Fin 4 → ℝ} (hx : 0 < rsq x) (v : Fin 3 → ℝ) :
    ∑ i : Fin 3, ∑ j : Fin 3, pdi (aN R j) i.succ x * v i * v j =
      (∑ i : Fin 3, v i ^ 2) * (rad x + R)⁻¹ -
        (∑ i : Fin 3, x i.succ * v i) ^ 2 * (rad x * (rad x + R) ^ 2)⁻¹ := by
  simp only [pdi_aN hR hx]
  simp only [Fin.sum_univ_three]
  simp
  ring

/-- M2: POSITIVITY OF THE MORAWETZ BULK for Neon's multiplier (f = r/(r+R)), at every point with x != 0 -/
theorem morawetz_neon_bulk {A B R : ℝ} (_hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (ψ : (Fin 4 → ℝ) → ℝ)
    {x : Fin 4 → ℝ} (hx : 0 < rsq x) :
    R / (2 * (rad x + R) ^ 2) * (A * pdi ψ 0 x ^ 2 + B * sgrad2 ψ x) +
        B * R * ψ x ^ 2 / (rad x * (rad x + R) ^ 3) ≤ bulk A B (aN R) (bN R) ψ x := by
  have hr := rad_pos hx
  have hp : 0 < rad x + R := by linarith
  set r := rad x
  set v : Fin 3 → ℝ := fun i => pdi ψ i.succ x
  set V2 := ∑ i : Fin 3, v i ^ 2
  set D := ∑ i : Fin 3, x i.succ * v i
  have hV2 : 0 ≤ V2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hCS : D ^ 2 ≤ r ^ 2 * V2 := by
    have := Finset.sum_mul_sq_le_sq_mul_sq univ (fun i : Fin 3 => x i.succ) v
    rw [rad_sq]; exact this
  have hq := quad_aN hR hx v
  have hbulk : bulk A B (aN R) (bN R) ψ x =
      A * (sdiv (aN R) x / 2 - bN R x) * pdi ψ 0 x ^ 2 +
        B * (V2 * (r + R)⁻¹ - D ^ 2 * (r * (r + R) ^ 2)⁻¹) +
        B * (bN R x - sdiv (aN R) x / 2) * V2 - (B / 2) * slap (bN R) x * ψ x ^ 2 := by
    unfold bulk
    rw [← hq]
    rfl
  rw [hbulk, sdiv_aN hR hx, slap_bN hR hx]
  simp only [bN]
  -- the d_i a_j term: D^2/(r (r+R)^2) <= r V2/(r+R)^2
  have hD : D ^ 2 * (r * (r + R) ^ 2)⁻¹ ≤ r * V2 / (r + R) ^ 2 := by
    rw [← div_eq_mul_inv, div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [hCS, pow_pos hp 2, mul_pos hr (pow_pos hp 2)]
  have e1 : (3 / (r + R) - r / (r + R) ^ 2) / 2 - (r + R)⁻¹ = R / (2 * (r + R) ^ 2) := by
    field_simp; ring
  have e2 : V2 * (r + R)⁻¹ - r * V2 / (r + R) ^ 2 = R * V2 / (r + R) ^ 2 := by
    field_simp; ring
  have e3 : (r + R)⁻¹ - (3 / (r + R) - r / (r + R) ^ 2) / 2 = -(R / (2 * (r + R) ^ 2)) := by
    linarith [e1]
  rw [e1, e3]
  have e4 : -(B / 2) * (-(2 * R) / (r * (r + R) ^ 3)) * ψ x ^ 2 = B * R * ψ x ^ 2 / (r * (r + R) ^ 3) := by
    field_simp
  have hsg : sgrad2 ψ x = V2 := rfl
  rw [hsg]
  have hkey : B * (R * V2 / (r + R) ^ 2) ≤ B * (V2 * (r + R)⁻¹ - D ^ 2 * (r * (r + R) ^ 2)⁻¹) := by
    rw [← e2]; exact mul_le_mul_of_nonneg_left (by linarith) hB.le
  have e5 : R / (2 * (r + R) ^ 2) * (A * pdi ψ 0 x ^ 2 + B * V2) =
      A * (R / (2 * (r + R) ^ 2)) * pdi ψ 0 x ^ 2 + B * (R * V2 / (r + R) ^ 2) +
        B * -(R / (2 * (r + R) ^ 2)) * V2 := by
    field_simp; ring
  have e6 : (B / 2) * (-(2 * R) / (r * (r + R) ^ 3)) * ψ x ^ 2 =
      -(B * R * ψ x ^ 2 / (r * (r + R) ^ 3)) := by
    field_simp
  rw [e5, e6]
  linarith [hkey]

/-- Neon's multiplier is admissible for M1 at every point with x != 0, so the identity holds there -/
theorem morawetz_neon_identity (A B : ℝ) {R : ℝ} (hR : 0 < R) {ψ : (Fin 4 → ℝ) → ℝ} {x : Fin 4 → ℝ}
    (hψ : ContDiffAt ℝ 2 ψ x) (hx : 0 < rsq x) :
    (A * pdi (pdi ψ 0) 0 x - B * slap ψ x) * mult (aN R) (bN R) ψ x =
      pdi (mden A (aN R) (bN R) ψ) 0 x + ∑ j : Fin 3, pdi (mcur A B (aN R) (bN R) ψ j) j.succ x +
        bulk A B (aN R) (bN R) ψ x := by
  have hr := rad_pos hx
  have hp : 0 < rad x + R := by linarith
  have hradC : ContDiffAt ℝ 2 rad x := contDiff_rsq.contDiffAt.sqrt hx.ne'
  have hbC : ContDiffAt ℝ 2 (bN R) x := (hradC.add contDiffAt_const).inv hp.ne'
  have haD : ∀ j, DifferentiableAt ℝ (aN R j) x := fun j =>
    (differentiableAt_apply _ _).mul (bN_diff hR hx)
  exact morawetz_identity A B hψ haD hbC (fun j => pdi_aN_zero hR hx j) (by rw [pdi_bN hR hx, pdi_rad_zero hx, mul_zero])

/-- M3, NAMED (not proved, never an axiom): the spacetime integration step. For the constant medium, a C^2
    solution with compact spatial support on [0, T], the integral over [0, T] x R^3 of Neon's bulk is bounded by
    C(R) times the initial energy. Proving it needs the integration of M1 over [0, T] x R^3 with b = 1/(r+R) not C^2
    at x = 0 (its Laplacian ~ 1/r is integrable there) and the bound of the time-boundary terms by the energy
    (via Hardy, `hardy3`). -/
def MorawetzIntegration (A B R : ℝ) : Prop :=
  ∃ C : ℝ, ∀ (ψ : (Fin 4 → ℝ) → ℝ) (T : ℝ), ContDiff ℝ 2 ψ → 0 ≤ T →
    (∀ z, A * pdi (pdi ψ 0) 0 z = B * slap ψ z) →
    (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t y, y ∉ Ks → ψ (emb t y) = 0) →
    ∫ t in (0 : ℝ)..T, ∫ y, bulk A B (aN R) (bN R) ψ (emb t y) ≤
      C * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ 0

/-- KM1's Minkowski sector A psi_tt = B Laplacian psi is the medium K = A, G = B delta: its flux is B grad psi -/
theorem gflux_km1 (B : ℝ) (ψ : (Fin 4 → ℝ) → ℝ) (j : Fin 3) (y : Fin 4 → ℝ) :
    gflux (fun i j _ => if i = j then B else 0) ψ j y = B * pdi ψ j.succ y := by
  unfold gflux
  rw [Finset.sum_eq_single j]
  · simp
  · intro i _ hi; simp [Ne.symm hi]
  · simp

/-- E2 for KM1's Minkowski scalar sector (DRV1 S14b (A2)): A psi_tt = B Laplacian psi conserves
    E = (1/2) int (A psi_t^2 + B |grad psi|^2) -/
theorem km1_energy_conserved {A B : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    (hwave : ∀ z, A * pdi (pdi ψ 0) 0 z = B * slap ψ z)
    (hsupp : ∀ t0 : ℝ, ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧
      ∀ t ∈ Metric.ball t0 1, ∀ y, y ∉ Ks → ψ (emb t y) = 0) :
    ∀ t s, energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ t =
      energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ s := by
  have hp : ∀ μ, ContDiff ℝ 1 (pdi ψ μ) := contDiff_pdi hψ
  refine energy_conserved hψ contDiff_const (fun i j => contDiff_const) (fun z => pdi_const _ _)
    (fun i j z => pdi_const _ _) (fun i j z => by by_cases h : i = j <;> simp [h, Ne.symm]) ?_ hsupp
  intro z
  have e : ∀ j : Fin 3, gflux (fun i j _ => if i = j then B else 0) ψ j = fun y => B * pdi ψ j.succ y :=
    fun j => funext (gflux_km1 B ψ j)
  simp only [e]
  rw [hwave z]
  unfold slap
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [pdi_const_mul _ (((hp _).differentiable one_ne_zero) z)]

end ELV1.D3
