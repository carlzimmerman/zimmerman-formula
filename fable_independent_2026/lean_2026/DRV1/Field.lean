import DRV1.Law

/-!
# DRV1.Field — the field equation in spherical symmetry (step S2)

Lane DRV1. Re-proved from ChainCert (`ChainCert/Gauss.lean` `gauss_flux_deriv`, `ChainCert/Action.lean` `gauss_form`,
`spherical_kernel`) in the DRV1 namespace, specialised to form B's mu.

PREMISES (named; each is a hypothesis of the theorem that uses it):
* P-EL: the reduced Euler-Lagrange equation of the radial action, d/dr [r^2 mu(g/a0) g] = 4 pi G r^2 rho. The variation
  itself (calculus of variations on fields) is NOT FORMALIZED: Mathlib has no usable field-theory variational calculus.
  What IS proved (DRV1.Law `flux_from_F`) is that the bracketed flux is the g-derivative of the action's density.
* P-matter: the Newtonian field of the baryons, g_N = G M / r^2 with M' = 4 pi r^2 rho (matter couples to the metric
  only, so the baryons source the Newtonian potential by Poisson's equation).
* P-regularity: r^2 (mu(g/a0) g - g_N) -> 0 as r -> 0+.

CONCLUSIONS: `gauss_form` (mu(g/a0) g = g_N at every r > 0), `spherical_law` (g = nu(g_N/a0) g_N, the law, at every
r > 0) and `spherical_law_rule4` (g^2 / (a0 + g) = g_N).
-/

open Filter Topology

namespace DRV1

/-- the Newtonian flux derivative: d/dr (r^2 g_N) = 4 pi G r^2 rho (ChainCert.Gauss `gauss_flux_deriv`) -/
theorem gauss_flux_deriv {G ρ r₀ : ℝ} {M gN : ℝ → ℝ} (hr₀ : r₀ ≠ 0)
    (hN : ∀ r, r ≠ 0 → gN r = G * M r / r ^ 2)
    (hM : HasDerivAt M (4 * Real.pi * r₀ ^ 2 * ρ) r₀) :
    HasDerivAt (fun r => r ^ 2 * gN r) (G * (4 * Real.pi * r₀ ^ 2 * ρ)) r₀ := by
  have hev : (fun r => r ^ 2 * gN r) =ᶠ[𝓝 r₀] fun r => G * M r := by
    filter_upwards [isOpen_ne.mem_nhds hr₀] with r hr
    rw [hN r hr]
    field_simp
  exact (hM.const_mul G).congr_of_eventuallyEq hev

/-- THE SPHERICAL GAUSS STEP (ChainCert.Action `gauss_form`, specialised to form B's mu) -/
theorem gauss_form {g gN M ρ : ℝ → ℝ} {G a0 : ℝ}
    (hEL : ∀ r, 0 < r →
      HasDerivAt (fun s => s ^ 2 * (muB (g s / a0) * g s)) (G * (4 * Real.pi * r ^ 2 * ρ r)) r)
    (hN : ∀ r, r ≠ 0 → gN r = G * M r / r ^ 2)
    (hM : ∀ r, 0 < r → HasDerivAt M (4 * Real.pi * r ^ 2 * ρ r) r)
    (hreg : Tendsto (fun r => r ^ 2 * (muB (g r / a0) * g r - gN r)) (𝓝[>] 0) (𝓝 0)) :
    ∀ r, 0 < r → muB (g r / a0) * g r = gN r := by
  have hfun : (fun r => r ^ 2 * (muB (g r / a0) * g r - gN r)) =
      fun s => s ^ 2 * (muB (g s / a0) * g s) - s ^ 2 * gN s := by
    funext s; ring
  have hd : ∀ r, 0 < r → HasDerivAt (fun r => r ^ 2 * (muB (g r / a0) * g r - gN r)) 0 r := by
    intro r hr
    have hNd := gauss_flux_deriv (ρ := ρ r) hr.ne' hN (hM r hr)
    have h3 : HasDerivAt (fun s => s ^ 2 * (muB (g s / a0) * g s) - s ^ 2 * gN s)
        (G * (4 * Real.pi * r ^ 2 * ρ r) - G * (4 * Real.pi * r ^ 2 * ρ r)) r := (hEL r hr).sub hNd
    rw [sub_self] at h3
    rw [hfun]
    exact h3
  obtain ⟨C, hC⟩ := isOpen_Ioi.exists_is_const_of_deriv_eq_zero
    (f := fun r => r ^ 2 * (muB (g r / a0) * g r - gN r)) isPreconnected_Ioi
    (fun r hr => (hd r hr).differentiableAt.differentiableWithinAt)
    (fun r hr => by simpa using (hd r hr).deriv)
  have hlim : Tendsto (fun r => r ^ 2 * (muB (g r / a0) * g r - gN r)) (𝓝[>] 0) (𝓝 C) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    exact (hC r hr).symm
  have hC0 : C = 0 := tendsto_nhds_unique hlim hreg
  intro r hr
  have h0 := hC r hr
  rw [hC0] at h0
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have := (mul_eq_zero.mp h0).resolve_left hr2
  linarith

/-- S2 + S4: ACTION => LAW in spherical symmetry. Under P-EL, P-matter and P-regularity, a positive field g with
    positive Newtonian field obeys g = nu(g_N/a0) g_N at every r > 0 -/
theorem spherical_law {g gN M ρ : ℝ → ℝ} {G a0 : ℝ} (ha : 0 < a0)
    (hEL : ∀ r, 0 < r →
      HasDerivAt (fun s => s ^ 2 * (muB (g s / a0) * g s)) (G * (4 * Real.pi * r ^ 2 * ρ r)) r)
    (hN : ∀ r, r ≠ 0 → gN r = G * M r / r ^ 2)
    (hM : ∀ r, 0 < r → HasDerivAt M (4 * Real.pi * r ^ 2 * ρ r) r)
    (hreg : Tendsto (fun r => r ^ 2 * (muB (g r / a0) * g r - gN r)) (𝓝[>] 0) (𝓝 0))
    (hg : ∀ r, 0 < r → 0 < g r) (hgN : ∀ r, 0 < r → 0 < gN r) :
    ∀ r, 0 < r → g r = nuB (gN r / a0) * gN r := by
  intro r hr
  have h := gauss_form hEL hN hM hreg r hr
  exact (law_iff_nu ha (hg r hr) (hgN r hr)).mp ((gauss_iff_law ha (hg r hr)).mp h)

/-- the same conclusion in rule 4's words: g^2/(a0 + g) = g_N -/
theorem spherical_law_rule4 {g gN M ρ : ℝ → ℝ} {G a0 : ℝ} (ha : 0 < a0)
    (hEL : ∀ r, 0 < r →
      HasDerivAt (fun s => s ^ 2 * (muB (g s / a0) * g s)) (G * (4 * Real.pi * r ^ 2 * ρ r)) r)
    (hN : ∀ r, r ≠ 0 → gN r = G * M r / r ^ 2)
    (hM : ∀ r, 0 < r → HasDerivAt M (4 * Real.pi * r ^ 2 * ρ r) r)
    (hreg : Tendsto (fun r => r ^ 2 * (muB (g r / a0) * g r - gN r)) (𝓝[>] 0) (𝓝 0))
    (hg : ∀ r, 0 < r → 0 < g r) :
    ∀ r, 0 < r → g r ^ 2 / (a0 + g r) = gN r := fun r hr =>
  (gauss_iff_law ha (hg r hr)).mp (gauss_form hEL hN hM hreg r hr)

end DRV1
