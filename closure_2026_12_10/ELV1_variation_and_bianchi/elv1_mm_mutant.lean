import ELV1.Morawetz4

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

theorem morawetz_neon_bulk_mutant {A B R : ℝ} (_hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (ψ : (Fin 4 → ℝ) → ℝ)
    {x : Fin 4 → ℝ} (hx : 0 < rsq x) :
    R / (2 * (rad x + R) ^ 2) * (A * pdi ψ 0 x ^ 2 + B * sgrad2 ψ x) +
        B * R * ψ x ^ 2 / (rad x * (rad x + R) ^ 3) ≤ bulk A B (aN R) (fun y => 2 * bN R y) ψ x := by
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

end ELV1.D3
