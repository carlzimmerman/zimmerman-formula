import DRV1.Field

/-!
# DRV1 addendum A9: the radial lattice is the spherical continuum at its faces

Lane DRV1, addendum A9 (criteria FROZEN_CRITERIA_A9.md, origin caee3c3eb9). On a radial face lattice (faces
r_0 = 0 < r_1 < ... ), the EL row of cell c is J_(c+1) - J_c = 4 pi G M_c, with J_f = 4 pi r_f^2 mu(g_f/a0) g_f the
flux through face f and no flux through the centre (J_0 = 0).
* `radial_lattice_flux`: the rows telescope: J_f = sum_(j < f) 4 pi G M_j (the discrete Gauss law).
* `radial_lattice_law`: at every face with g_f > 0, g_f^2/(a0 + g_f) = G M_enc(r_f)/r_f^2, i.e. the law with the
  enclosed lattice mass: no discretization error at the faces.
-/

namespace DRV1.CL

open DRV1

theorem radial_lattice_flux {J S : ℕ → ℝ} (h0 : J 0 = 0) (hrow : ∀ c, J (c + 1) - J c = S c) :
    ∀ f, J f = ∑ j ∈ Finset.range f, S j := by
  intro f
  induction f with
  | zero => simp [h0]
  | succ f ih => rw [Finset.sum_range_succ, ← ih]; linarith [hrow f]

theorem radial_lattice_law {G a0 : ℝ} (ha : 0 < a0) {r g M : ℕ → ℝ}
    (h0 : 4 * Real.pi * r 0 ^ 2 * (muB (g 0 / a0) * g 0) = 0)
    (hrow : ∀ c, 4 * Real.pi * r (c + 1) ^ 2 * (muB (g (c + 1) / a0) * g (c + 1))
      - 4 * Real.pi * r c ^ 2 * (muB (g c / a0) * g c) = 4 * Real.pi * G * M c)
    {f : ℕ} (hr : 0 < r f) (hg : 0 < g f) :
    g f ^ 2 / (a0 + g f) = G * (∑ j ∈ Finset.range f, M j) / r f ^ 2 := by
  have hJ := radial_lattice_flux (J := fun f => 4 * Real.pi * r f ^ 2 * (muB (g f / a0) * g f))
    (S := fun c => 4 * Real.pi * G * M c) h0 hrow f
  rw [← Finset.mul_sum] at hJ
  refine (gauss_iff_law ha hg).mp ?_
  have hpi : 0 < 4 * Real.pi * r f ^ 2 := by have := Real.pi_pos; positivity
  field_simp
  nlinarith [hJ, hpi]

end DRV1.CL
