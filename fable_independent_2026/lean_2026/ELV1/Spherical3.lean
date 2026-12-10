import ELV1.FormB3

/-!
# ELV1.Spherical3 — the 3-D field equation reduces to DRV1's spherical S2b for a radial potential (addendum A1f)

Lane ELV1, addendum A1. Carl's decision (2026-12-10). Information only; kappa = 1/2 and 5.41 FITTED.

In R^3 = `Fin 3 → ℝ` with r = |x| (`Nrm`), take a radial potential phi(x) = Phi(|x|) with Phi' = g > 0 on (0, inf).
At any x != 0:
* `pdi_radial`: d_i phi = g(r) x_i / r, and `gsq_radial`: |grad phi|^2 = g(r)^2;
* `div_radial`: div( mu(|grad phi|/a0) grad phi )(x) = q'(r) + 2 q(r)/r with q = mu(g/a0) g;
* `spherical_consistency`: so div( mu grad phi )(x) = 4 pi G rho(r) iff d/dr[ r^2 mu(g/a0) g ] = 4 pi G r^2 rho(r),
  which is DRV1's P-EL (`StaticSphere.EL`) and ELV1's spherical S2b at r = |x|.
-/

open Set Filter Topology Finset

namespace ELV1.D3

open DRV1

/-- r = |x| on R^3 -/
noncomputable def Nrm (y : Fin 3 → ℝ) : ℝ := Real.sqrt (∑ j, y j * y j)

theorem Nrm_mul_self (y : Fin 3 → ℝ) : Nrm y * Nrm y = ∑ j, y j * y j :=
  Real.mul_self_sqrt (Finset.sum_nonneg fun j _ => mul_self_nonneg _)

theorem Nrm_continuous : Continuous Nrm := by unfold Nrm; fun_prop

theorem Nrm_hasFDeriv {x : Fin 3 → ℝ} (hx : 0 < Nrm x) :
    ∃ D : (Fin 3 → ℝ) →L[ℝ] ℝ, HasFDerivAt Nrm D x ∧ ∀ i, D (Pi.single i 1) = x i / Nrm x := by
  have hp : ∀ j : Fin 3, HasFDerivAt (fun y : Fin 3 → ℝ => y j)
      (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j) x :=
    fun j => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j).hasFDerivAt
  have hS : HasFDerivAt (fun y : Fin 3 → ℝ => ∑ j, y j * y j)
      (∑ j, (x j • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j +
        x j • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j)) x :=
    HasFDerivAt.fun_sum (fun j _ => (hp j).mul (hp j))
  have hS0 : (∑ j, x j * x j) ≠ 0 := by
    intro h; unfold Nrm at hx; rw [h, Real.sqrt_zero] at hx; exact lt_irrefl _ hx
  refine ⟨_, hS.sqrt hS0, fun i => ?_⟩
  simp only [ContinuousLinearMap.smul_apply, ContinuousLinearMap.coe_sum', Finset.sum_apply,
    ContinuousLinearMap.add_apply, ContinuousLinearMap.proj_apply, smul_eq_mul, Pi.single_apply]
  simp only [mul_ite, mul_one, mul_zero, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ,
    if_true]
  unfold Nrm
  have hq : 0 < Real.sqrt (∑ j, x j * x j) := hx
  field_simp
  ring

/-- d_i phi for phi = Phi(|x|): g(r) x_i / r -/
theorem pdi_radial {Φ g : ℝ → ℝ} (hΦ : ∀ s, 0 < s → HasDerivAt Φ (g s) s) {y : Fin 3 → ℝ}
    (hy : 0 < Nrm y) (i : Fin 3) : pdi (fun z => Φ (Nrm z)) i y = g (Nrm y) * (y i / Nrm y) := by
  obtain ⟨D, hD, hDi⟩ := Nrm_hasFDeriv hy
  have h : HasFDerivAt (fun z => Φ (Nrm z)) (g (Nrm y) • D) y := (hΦ _ hy).comp_hasFDerivAt y hD
  unfold pdi
  rw [h.fderiv]
  simp [hDi]

/-- |grad phi|^2 = g(r)^2 -/
theorem gsq_radial {Φ g : ℝ → ℝ} (hΦ : ∀ s, 0 < s → HasDerivAt Φ (g s) s) {y : Fin 3 → ℝ}
    (hy : 0 < Nrm y) : gsq (fun z => Φ (Nrm z)) y = g (Nrm y) ^ 2 := by
  have : (fun i : Fin 3 => pdi (fun z => Φ (Nrm z)) i y ^ 2) =
      fun i => g (Nrm y) ^ 2 * (y i * y i) / (Nrm y * Nrm y) := by
    funext i; rw [pdi_radial hΦ hy]; field_simp
  unfold gsq
  rw [this, ← Finset.sum_div, ← Finset.mul_sum, ← Nrm_mul_self]
  field_simp

/-- A1f: the divergence of mu(|grad phi|/a0) grad phi for a radial phi is q'(r) + 2 q(r)/r, q = mu(g/a0) g -/
theorem div_radial {a0 : ℝ} {Φ g : ℝ → ℝ} (hΦ : ∀ s, 0 < s → HasDerivAt Φ (g s) s)
    (hg : ∀ s, 0 < s → 0 < g s) {x : Fin 3 → ℝ} (hx : 0 < Nrm x) {dq : ℝ}
    (hq : HasDerivAt (fun s => muB (g s / a0) * g s) dq (Nrm x)) :
    divV (fun i y => muB (Real.sqrt (gsq (fun z => Φ (Nrm z)) y) / a0) * pdi (fun z => Φ (Nrm z)) i y) x =
      dq + 2 * (muB (g (Nrm x) / a0) * g (Nrm x)) / Nrm x := by
  set r := Nrm x with hr
  set q : ℝ → ℝ := fun s => muB (g s / a0) * g s with hqdef
  -- k(s) = q(s)/s, and the field is k(|y|) y_i near x
  have hk : HasDerivAt (fun s => q s / s) ((dq * r - q r * 1) / r ^ 2) r :=
    hq.div (hasDerivAt_id r) hx.ne'
  have hU : {y : Fin 3 → ℝ | 0 < Nrm y} ∈ 𝓝 x := (isOpen_lt continuous_const Nrm_continuous).mem_nhds hx
  have hev : ∀ i, (fun y => muB (Real.sqrt (gsq (fun z => Φ (Nrm z)) y) / a0) *
      pdi (fun z => Φ (Nrm z)) i y) =ᶠ[𝓝 x] fun y => q (Nrm y) / Nrm y * y i := by
    intro i
    filter_upwards [hU] with y hy
    rw [gsq_radial hΦ hy, Real.sqrt_sq (hg _ hy).le, pdi_radial hΦ hy]
    simp only [hqdef]
    field_simp
  obtain ⟨D, hD, hDi⟩ := Nrm_hasFDeriv hx
  have hcomp0 := hk.comp_hasFDerivAt x hD
  have hcomp : HasFDerivAt (fun y => q (Nrm y) / Nrm y) (((dq * r - q r * 1) / r ^ 2) • D) x := hcomp0
  have hfield : ∀ i, HasFDerivAt (fun y : Fin 3 → ℝ => q (Nrm y) / Nrm y * y i)
      ((q (Nrm x) / Nrm x) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i +
        x i • (((dq * r - q r * 1) / r ^ 2) • D)) x :=
    fun i => hcomp.mul (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt
  unfold divV
  have : ∀ i : Fin 3, fderiv ℝ (fun y => muB (Real.sqrt (gsq (fun z => Φ (Nrm z)) y) / a0) *
      pdi (fun z => Φ (Nrm z)) i y) x (Pi.single i 1) =
      q r / r + x i * ((dq * r - q r * 1) / r ^ 2) * (x i / r) := by
    intro i
    rw [(hev i).fderiv_eq, (hfield i).fderiv]
    simp [hDi, ← hr]
    ring
  rw [Finset.sum_congr rfl (fun i _ => this i)]
  have hsum : (∑ i : Fin (2 + 1), x i * x i) = r * r := (Nrm_mul_self x).symm
  have hr0 : r ≠ 0 := hx.ne'
  have key : (∑ i : Fin (2 + 1), (q r / r + x i * ((dq * r - q r * 1) / r ^ 2) * (x i / r))) =
      3 * (q r / r) + (dq * r - q r * 1) / r ^ 2 / r * ∑ i : Fin (2 + 1), x i * x i := by
    rw [Finset.sum_add_distrib, Finset.mul_sum]
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    congr 1
    exact Finset.sum_congr rfl (fun i _ => by ring)
  rw [key, hsum]
  simp only [hqdef]
  field_simp
  ring

/-- A1f: SPHERICAL CONSISTENCY. For a radial phi, the 3-D form-B field equation at x != 0 holds iff DRV1's
    spherical P-EL, d/dr[ r^2 mu(g/a0) g ] = 4 pi G r^2 rho, holds at r = |x| -/
theorem spherical_consistency {G a0 : ℝ} {Φ g ρr : ℝ → ℝ} (hΦ : ∀ s, 0 < s → HasDerivAt Φ (g s) s)
    (hg : ∀ s, 0 < s → 0 < g s) {x : Fin 3 → ℝ} (hx : 0 < Nrm x) {dq : ℝ}
    (hq : HasDerivAt (fun s => muB (g s / a0) * g s) dq (Nrm x)) :
    divV (fun i y => muB (Real.sqrt (gsq (fun z => Φ (Nrm z)) y) / a0) * pdi (fun z => Φ (Nrm z)) i y) x =
        4 * Real.pi * G * ρr (Nrm x) ↔
      HasDerivAt (fun s => s ^ 2 * (muB (g s / a0) * g s))
        (G * (4 * Real.pi * Nrm x ^ 2 * ρr (Nrm x))) (Nrm x) := by
  rw [div_radial hΦ hg hx hq]
  set r := Nrm x
  have hflux : HasDerivAt (fun s => s ^ 2 * (muB (g s / a0) * g s))
      (2 * r * (muB (g r / a0) * g r) + r ^ 2 * dq) r := by
    have := (hasDerivAt_pow 2 r).mul hq
    refine this.congr_deriv ?_
    push_cast; ring
  have hr0 : r ≠ 0 := hx.ne'
  constructor
  · intro h
    refine hflux.congr_deriv ?_
    have : dq = 4 * Real.pi * G * ρr r - 2 * (muB (g r / a0) * g r) / r := by linarith
    rw [this]; field_simp; ring
  · intro h
    have hu := hflux.unique h
    have hr2 : r ^ 2 ≠ 0 := pow_ne_zero 2 hr0
    have hdq : dq = (G * (4 * Real.pi * r ^ 2 * ρr r) - 2 * r * (muB (g r / a0) * g r)) / r ^ 2 := by
      rw [eq_div_iff hr2]; linarith
    rw [hdq]
    field_simp
    ring
end ELV1.D3
