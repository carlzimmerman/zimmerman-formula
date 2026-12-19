import Mathlib

/-!
# CONE1: the subluminal window algebra (A33-covariant khronon + P)

Scalar front speed squared (round-2): `(γ/η) * (1 + 4 η u² / K)`; transverse `γF/η`.
Health (C5/round-2): `β > 2 η u² / K`. Information only; frozen v3s κ = 1/2 FITTED.
-/

namespace CONE1

/-- Inside the window the scalar front speed is at most light speed. -/
theorem scalar_subluminal (γ η u K : ℝ) (hγ : 0 < γ) (hK : 0 < K) (hη : 0 < η)
    (hu : 4 * γ * u ^ 2 < K) (hw : γ / (1 - 4 * γ * u ^ 2 / K) ≤ η) :
    (γ / η) * (1 + 4 * η * u ^ 2 / K) ≤ 1 := by
  have hd : 0 < 1 - 4 * γ * u ^ 2 / K := by
    have : 4 * γ * u ^ 2 / K < 1 := by rw [div_lt_one hK]; linarith
    linarith
  have h1 : γ ≤ η * (1 - 4 * γ * u ^ 2 / K) := by
    rwa [div_le_iff₀ hd] at hw
  have e : (γ / η) * (1 + 4 * η * u ^ 2 / K) = γ / η + 4 * γ * u ^ 2 / K := by
    field_simp
  rw [e]
  have h2 : γ / η ≤ 1 - 4 * γ * u ^ 2 / K := by
    rw [div_le_iff₀ hη]; linarith
  linarith

/-- The transverse front speed is at most light speed when γF ≤ η. -/
theorem transverse_subluminal (γF η : ℝ) (hη : 0 < η) (h : γF ≤ η) : γF / η ≤ 1 := by
  rw [div_le_one hη]; exact h

/-- The window is never empty: for any admissible γ, u, K there are β, η meeting health and both speed bounds. -/
theorem window_nonempty (γ u K : ℝ) (hγ : 0 < γ) (hK : 0 < K) (hu : 4 * γ * u ^ 2 < K) :
    ∃ β η : ℝ, 0 < η ∧ γ ≤ η ∧ 2 * η * u ^ 2 / K < β ∧
      (γ / η) * (1 + 4 * η * u ^ 2 / K) ≤ 1 := by
  have hd : 0 < 1 - 4 * γ * u ^ 2 / K := by
    have : 4 * γ * u ^ 2 / K < 1 := by rw [div_lt_one hK]; linarith
    linarith
  have hle : 1 - 4 * γ * u ^ 2 / K ≤ 1 := by
    have : 0 ≤ 4 * γ * u ^ 2 / K := by positivity
    linarith
  set η := γ / (1 - 4 * γ * u ^ 2 / K) with hηdef
  have hη : 0 < η := div_pos hγ hd
  have hγη : γ ≤ η := by rw [hηdef, le_div_iff₀ hd]; nlinarith
  refine ⟨2 * η * u ^ 2 / K + 1, η, hη, hγη, by linarith, ?_⟩
  exact scalar_subluminal γ η u K hγ hK hη hu le_rfl

/-- Outside the window (η < γ) the transverse mode is superluminal: the bound is sharp. -/
theorem transverse_superluminal_below (γ η : ℝ) (hη : 0 < η) (h : η < γ) : 1 < γ / η := by
  rw [one_lt_div hη]; exact h

end CONE1

#print axioms CONE1.scalar_subluminal
#print axioms CONE1.transverse_subluminal
#print axioms CONE1.window_nonempty
#print axioms CONE1.transverse_superluminal_below
