import DRV1.Lattice

/-!
# DRV1 addendum A10: the variational solver's lattice is A8's lattice

Lane DRV1, addendum A10 (criteria FROZEN_CRITERIA_A10.md, origin 4db953bd9c). The solver minimises A8's `latE fB`
with face fields g_f = (n_f, t_f) in `Vn 2` (normal difference, interpolated transverse component). Poinc is checked
on the normal rows alone (each cell joined by normal differences to a Dirichlet face); `poinc_of_comp` transfers it
to the full face field, and `variational_lattice_existsUnique` is then A8's theorem for that lattice.
-/

namespace DRV1.VAR

open DRV1.LAT

variable {K N d d' : ℕ}

/-- if the face fields composed with a fixed linear map (e.g. the projection on the normal component) already
have no common null vector, the face fields themselves have none -/
theorem poinc_of_comp (P : Vn d →L[ℝ] Vn d') {Gm : Fin K → Vn N →L[ℝ] Vn d}
    (hP : Poinc (fun k => P.comp (Gm k))) : Poinc Gm := by
  intro u hu
  exact hP u (fun k => by simp [hu k])

theorem variational_lattice_existsUnique {w : Fin K → ℝ} (hw : ∀ k, 0 < w k) (P : Vn d →L[ℝ] Vn d')
    {Gm : Fin K → Vn N →L[ℝ] Vn d} (hP : Poinc (fun k => P.comp (Gm k))) (g : Fin K → Vn d) (c : Vn N) :
    ∃! u, ∀ z, latE fB w Gm g c u ≤ latE fB w Gm g c z :=
  formB_lattice_existsUnique hw (poinc_of_comp P hP) g c

end DRV1.VAR
