import FPC1_A13

/-!
FPC1 addendum A13, MUTATE twin I-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the temp directory by `build_a13.sh`).
Planted error: the I4 witness with the WRONG EXPONENT, a^3 = (M/rho) sinh(beta (t - tb)) (sinh, not sinh^2), is
claimed to satisfy Einstein's equation in ELV1's form on (tb, inf). Derivatives are proved, not assumed; the claim
fails at the 00 component (Friedmann).
-/

open Set Real

namespace FPC1A13

noncomputable def aM (G X ρ m t : ℝ) : ℝ := (Mw X m / ρ * Sw G X ρ m t) ^ (1 / 3 : ℝ)
noncomputable def aM' (G X ρ m t : ℝ) : ℝ := 1 / 3 * βw G ρ * aM G X ρ m t * Kw G X ρ m t / Sw G X ρ m t
noncomputable def aM'' (G X ρ m t : ℝ) : ℝ := deriv (aM' G X ρ m) t

theorem wrong_exponent_M3 {G X ρ m : ℝ} (hG : 0 < G) (hX : 0 ≤ X) (hρ : 0 < ρ) (hm : 0 < m) :
    ∀ y : ELV1.FRW.Pt, y 0 ∈ Ioi (tbw G X ρ m) → ∀ μ ν, ELV1.FRW.Gup (aM G X ρ m) y μ ν =
      (8 * π * G) * ELV1.FRW.TT (aM G X ρ m) (fun t => ρ + (m / aM G X ρ m t ^ 3 + X * (m / aM G X ρ m t ^ 3)))
        (fun _ => -ρ + 0) (y 0) μ ν := by
  have hM := Mw_pos hX hm
  have hpos : ∀ t ∈ Ioi (tbw G X ρ m), 0 < aM G X ρ m t := fun t ht => by
    have := Sw_pos hG hρ ht; unfold aM; positivity
  have hcube : ∀ t ∈ Ioi (tbw G X ρ m), aM G X ρ m t ^ 3 = Mw X m / ρ * Sw G X ρ m t := fun t ht => by
    have := Sw_pos hG hρ ht
    unfold aM; rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]; norm_num
  have hd : ∀ t ∈ Ioi (tbw G X ρ m), HasDerivAt (aM G X ρ m) (aM' G X ρ m t) t := fun t ht => by
    have hS := Sw_pos hG hρ ht
    have hf := (hasDerivAt_Sw (G := G) (X := X) (ρ := ρ) (m := m) t).const_mul (Mw X m / ρ)
    have hne : Mw X m / ρ * Sw G X ρ m t ≠ 0 := by positivity
    have h := hf.rpow_const (p := (1 / 3 : ℝ)) (Or.inl hne)
    rw [Real.rpow_sub_one hne] at h
    refine h.congr_deriv ?_
    unfold aM' aM; field_simp
  have hd' : ∀ t ∈ Ioi (tbw G X ρ m), HasDerivAt (aM' G X ρ m) (aM'' G X ρ m t) t := fun t ht => by
    have hS := Sw_pos hG hρ ht
    have h := (((hd t ht).const_mul (1 / 3 * βw G ρ)).mul
      (hasDerivAt_Kw (G := G) (X := X) (ρ := ρ) (m := m) t)).div
      (hasDerivAt_Sw (G := G) (X := X) (ρ := ρ) (m := m) t) hS.ne'
    exact h.differentiableAt.hasDerivAt
  intro y hy μ ν
  rw [einstein_on isOpen_Ioi hpos hd hd' hy]
  -- the planted claim, 00 component: 3 (a'/a)^2 = 8 pi G (rho + (1 + X) m / a^3) for a^3 proportional to sinh
  have h00 : 3 * (aM' G X ρ m (y 0) * aM' G X ρ m (y 0)) / (aM G X ρ m (y 0) * aM G X ρ m (y 0))
      = 8 * π * G * (ρ + (m / aM G X ρ m (y 0) ^ 3 + X * (m / aM G X ρ m (y 0) ^ 3))) := by
    have hS := Sw_pos hG hρ hy
    have ha := hpos _ hy
    have hK := Kw_sq (G := G) (X := X) (ρ := ρ) (m := m) (y 0)
    have hb := βw_sq hG hρ
    unfold aM'
    rw [hcube _ hy]
    unfold Mw
    have h1 : 0 < 1 + X := by linarith
    field_simp
    linear_combination (24 * π * G * ρ) * hK + (4 * Kw G X ρ m (y 0) ^ 2) * hb
  fin_cases μ <;> fin_cases ν <;> simp [ELV1.FRW.GT, ELV1.FRW.TT, ELV1.FRW.u, ELV1.FRW.giT]
  · rw [h00]; ring

end FPC1A13
