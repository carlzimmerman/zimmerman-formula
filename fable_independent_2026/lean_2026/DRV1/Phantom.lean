import DRV1.Scale

/-!
# DRV1.Phantom — the phantom mass and density, and their positivity (step S10)

Lane DRV1. The law's phantom (the mass a Newtonian reading of g would infer beyond the baryons):

* `phantom_point`: for a point mass (or at any radius, with M = M(<r)), M_ph = (nu(y) - 1) M = M (sqrt(1/4 + 1/y) - 1/2)
  with y = G M / (r^2 a0) (PD1's `Mph`), and M_ph >= 0 (`phantom_point_nonneg`).
* `phantom_density`: in spherical symmetry, with M' = 4 pi r^2 rho (P-matter), the phantom mass M_ph(r) = (nu(y(r)) - 1)
  M(r) has derivative 4 pi r^2 rho_ph with
      rho_ph = rho ((y nu)'(y) - 1) + a0 y (nu(y) - (y nu)'(y)) / (2 pi G r).
* `phantom_density_nonneg`: rho >= 0 => rho_ph >= 0, because (y nu)' > 1 (DRV1.Law `ynu_deriv_gt_one`) and
  nu > (y nu)' (`nuB_gt_ynuDeriv`). So form B's spherical phantom density is never negative where the baryon density is
  not. (In discs, off spherical symmetry, the QUMOND phantom density can be negative; that is not claimed here.)
-/

open Filter Topology Real

namespace DRV1

/-- the reduced phantom function: h(t) = t nu(t) - t = sqrt(t^2/4 + t) - t/2 -/
noncomputable def hPh (t : ℝ) : ℝ := t / 2 + Real.sqrt (t ^ 2 / 4 + t) - t

theorem hPh_eq {t : ℝ} (ht : 0 < t) : hPh t = t * nuB t - t := by
  unfold hPh; rw [ynu_eq ht]

/-- S10, point form (PD1's `Mph`): (nu(y) - 1) M = M (sqrt(1/4 + 1/y) - 1/2) -/
theorem phantom_point {y M : ℝ} : (nuB y - 1) * M = M * (Real.sqrt (1 / 4 + 1 / y) - 1 / 2) := by
  unfold nuB; ring

theorem phantom_point_nonneg {y M : ℝ} (hy : 0 < y) (hM : 0 ≤ M) : 0 ≤ (nuB y - 1) * M :=
  mul_nonneg (by linarith [nuB_ge_one hy]) hM

/-- nu(y) > (y nu)'(y) for y > 0 -/
theorem nuB_gt_ynuDeriv {y : ℝ} (hy : 0 < y) : ynuDeriv y < nuB y := by
  unfold ynuDeriv nuB
  set s := Real.sqrt (1 / 4 + 1 / y) with hs
  have hs0 : 0 < s := sqrt_quarter_pos hy
  have hs2 : s ^ 2 = 1 / 4 + 1 / y := sq_sqrt_quarter hy
  have hq : Real.sqrt (y ^ 2 / 4 + y) = y * s := by
    rw [hs, show y ^ 2 / 4 + y = y ^ 2 * (1 / 4 + 1 / y) by field_simp, Real.sqrt_mul (by positivity),
      Real.sqrt_sq hy.le]
  rw [hq]
  have hys : 0 < y * s := mul_pos hy hs0
  have hyy : y * (1 / y) = 1 := by field_simp
  rw [add_lt_add_iff_left, div_lt_iff₀ (by positivity)]
  nlinarith [hs2, hyy]

/-- the spherical phantom density (the formula) -/
noncomputable def rhoPh (G a0 r ρ y : ℝ) : ℝ :=
  ρ * (ynuDeriv y - 1) + a0 * y * (nuB y - ynuDeriv y) / (2 * π * G * r)

/-- S10: the phantom mass (nu(y(r)) - 1) M(r) has radial derivative 4 pi r^2 rho_ph -/
theorem phantom_density {G a0 r ρ : ℝ} {M : ℝ → ℝ} (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : HasDerivAt M (4 * π * r ^ 2 * ρ) r) (hMr : 0 < M r) :
    HasDerivAt (fun s => (nuB (G * M s / (s ^ 2 * a0)) - 1) * M s)
      (4 * π * r ^ 2 * rhoPh G a0 r ρ (G * M r / (r ^ 2 * a0))) r := by
  have hpi := Real.pi_pos
  set Y := G * M r / (r ^ 2 * a0) with hYdef
  have hY : 0 < Y := by positivity
  -- y(s) and its derivative
  have hden : HasDerivAt (fun s : ℝ => s ^ 2 * a0) (2 * r * a0) r := by
    have := (hasDerivAt_pow 2 r).mul_const a0
    refine this.congr_deriv ?_; norm_num
  have hyd : HasDerivAt (fun s => G * M s / (s ^ 2 * a0))
      ((G * (4 * π * r ^ 2 * ρ) * (r ^ 2 * a0) - G * M r * (2 * r * a0)) / (r ^ 2 * a0) ^ 2) r :=
    (hM.const_mul G).div hden (by positivity)
  -- h(y(s))
  have hh : HasDerivAt (fun t => hPh t) (ynuDeriv Y - 1) Y := by
    have := (ynu_hasDeriv hY).sub (hasDerivAt_id' Y)
    exact this
  have hcomp := hh.comp r hyd
  -- Q(s) = (a0/G) * (s^2 * h(y(s)))
  have hQ := (((hasDerivAt_pow 2 r).mul hcomp).const_mul (a0 / G))
  -- eventual equality with the phantom mass
  have hev : (fun s => (nuB (G * M s / (s ^ 2 * a0)) - 1) * M s) =ᶠ[𝓝 r]
      fun s => a0 / G * (s ^ 2 * hPh (G * M s / (s ^ 2 * a0))) := by
    have h1 : ∀ᶠ s in 𝓝 r, 0 < M s := hM.continuousAt.eventually (lt_mem_nhds hMr)
    have h2 : ∀ᶠ s in 𝓝 r, 0 < s := lt_mem_nhds hr
    filter_upwards [h1, h2] with s hs1 hs2
    have hys : 0 < G * M s / (s ^ 2 * a0) := by positivity
    rw [hPh_eq hys]
    field_simp
  refine (hQ.congr_of_eventuallyEq hev).congr_deriv ?_
  -- algebra: replace the square root inside h(Y) by Y nu(Y) - Y/2
  simp only [Function.comp]
  have hsq : Real.sqrt (Y ^ 2 / 4 + Y) = Y * nuB Y - Y / 2 := by rw [ynu_eq hY]; ring
  unfold hPh rhoPh
  rw [← hYdef, hsq]
  have hMY : M r = Y * r ^ 2 * a0 / G := by rw [hYdef]; field_simp
  rw [hMY]
  norm_num
  field_simp
  ring

/-- S10: the spherical phantom density is non-negative wherever the baryon density is -/
theorem phantom_density_nonneg {G a0 r ρ y : ℝ} (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r) (hy : 0 < y)
    (hρ : 0 ≤ ρ) : 0 ≤ rhoPh G a0 r ρ y := by
  unfold rhoPh
  have h1 : 0 < ynuDeriv y - 1 := by linarith [ynu_deriv_gt_one hy]
  have h2 : 0 < nuB y - ynuDeriv y := by linarith [nuB_gt_ynuDeriv hy]
  have hpi := Real.pi_pos
  have : 0 ≤ a0 * y * (nuB y - ynuDeriv y) / (2 * π * G * r) := by positivity
  nlinarith [mul_nonneg hρ h1.le]

end DRV1
