import ELV1.Integrate5
import ELV1.IdentityG5
import ELV1.NoGo5

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {A B R ε : ℝ} {ψ : (Fin 4 → ℝ) → ℝ} {Ks : Set (Fin 3 → ℝ)}

theorem F_bound_control (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (hε : ε ≠ 0) (hψ : ContDiff ℝ 2 ψ)
    (hKs : IsCompact Ks) (hψS : SuppK Ks ψ) (t : ℝ) :
    |∫ y, mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤
      max 2 (5 * A / B) * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ t := by
  have hp : ∀ μ, Continuous (pdi ψ μ) := fun μ => continuous_pdi (hψ.of_le (by norm_num)) μ
  have hψc := hψ.continuous
  set f1 : (Fin 3 → ℝ) → ℝ := fun y => pdi ψ 0 (emb t y) ^ 2
  set f2 : (Fin 3 → ℝ) → ℝ := fun y => sgrad2 ψ (emb t y)
  set f3 : (Fin 3 → ℝ) → ℝ := fun y => ψ (emb t y) ^ 2 / (sq3 y + ε ^ 2)
  have hε2 : 0 < ε ^ 2 := by positivity
  have hS1 : SuppK Ks fun z => pdi ψ 0 z ^ 2 := fun z hz => by simp [hψS.pdi hKs 0 z hz]
  have hS2 : SuppK Ks (sgrad2 ψ) := fun z hz => by
    simp [sgrad2, fun μ => hψS.pdi hKs μ z hz]
  have i1 : Integrable f1 := integrable_slice hKs (by fun_prop) hS1 t
  have i2 : Integrable f2 := integrable_slice hKs (by unfold sgrad2; fun_prop) hS2 t
  have i3 : Integrable f3 := by
    have hc : Continuous f3 := by
      have : ∀ y, sq3 y + ε ^ 2 ≠ 0 := fun y => by have := sq3_nonneg y; positivity
      exact ((continuous_slice hψc t).pow 2).div (continuous_sq3.add continuous_const) this
    exact integrable_of_zero_off hKs hc.continuousOn fun y hy => by simp [f3, hψS.emb t hy]
  have im : Integrable fun y => mden A (aE R ε) (bE R ε) ψ (emb t y) :=
    integrable_slice hKs (contDiff_mden hR hε hψ).continuous (suppK_mden hKs hψS _ _) t
  -- pointwise to integral
  have hpt : ∀ y, |mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤ A * f1 y + (A / 2) * f2 y + (A / 2) * f3 y := by
    intro y
    have := mden_bound hA hR hε ψ (emb t y)
    rwa [rsq_emb] at this
  have hI : |∫ y, mden A (aE R ε) (bE R ε) ψ (emb t y)| ≤
      A * (∫ y, f1 y) + (A / 2) * (∫ y, f2 y) + (A / 2) * (∫ y, f3 y) := by
    have e : ∫ y, (A * f1 y + (A / 2) * f2 y + (A / 2) * f3 y) =
        A * (∫ y, f1 y) + (A / 2) * (∫ y, f2 y) + (A / 2) * (∫ y, f3 y) := by
      have j12 : Integrable (fun y => A * f1 y + (A / 2) * f2 y) := (i1.const_mul A).add (i2.const_mul (A / 2))
      rw [integral_add j12 (i3.const_mul _), integral_add (i1.const_mul _) (i2.const_mul _), integral_const_mul,
        integral_const_mul, integral_const_mul]
    rw [← e]
    exact (abs_integral_le_integral_abs).trans
      (integral_mono im.abs (((i1.const_mul _).add (i2.const_mul _)).add (i3.const_mul _)) hpt)
  -- Hardy on the slice
  have hsl1 : ContDiff ℝ 1 fun y => ψ (emb t y) := hψ.of_le (by norm_num) |>.comp ((contDiff_emb t).of_le (by norm_num))
  have hcs : HasCompactSupport fun y => ψ (emb t y) :=
    HasCompactSupport.intro hKs fun y hy => hψS.emb t hy
  have hH := hardy_eps hsl1 hcs hε2
  have hg : ∀ y, gsq (fun y => ψ (emb t y)) y = f2 y := by
    intro y
    simp only [gsq, f2, sgrad2]
    exact Finset.sum_congr rfl fun i _ => by rw [pdi_slice ((hψ.differentiable (by norm_num)) _) i]
  simp only [hg] at hH
  have hH' : (∫ y, f3 y) ≤ 4 * (∫ y, f2 y) := hH
  -- the energy
  have hE : energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ t =
      (A / 2) * (∫ y, f1 y) + (B / 2) * (∫ y, f2 y) := by
    unfold energy
    simp only [eDen_km1]
    have e : ∀ y, (1 / 2 : ℝ) * (A * pdi ψ 0 (emb t y) ^ 2 + B * sgrad2 ψ (emb t y)) =
        (A / 2) * f1 y + (B / 2) * f2 y := fun y => by simp only [f1, f2]; ring
    simp only [e]
    rw [integral_add (i1.const_mul _) (i2.const_mul _), integral_const_mul, integral_const_mul]
  rw [hE]
  have n1 : 0 ≤ ∫ y, f1 y := integral_nonneg fun y => sq_nonneg _
  have n2 : 0 ≤ ∫ y, f2 y := integral_nonneg fun y => Finset.sum_nonneg fun _ _ => sq_nonneg _
  have k1 : 2 ≤ max 2 (5 * A / B) := le_max_left _ _
  have k2 : 5 * A ≤ max 2 (5 * A / B) * B := by
    have := le_max_right 2 (5 * A / B)
    rw [div_le_iff₀ hB] at this; linarith
  have p1 := mul_le_mul_of_nonneg_right k1 (mul_nonneg hA.le n1)
  have p2 := mul_le_mul_of_nonneg_right k2 n2
  nlinarith [hI, hH', p1, p2]

end ELV1.D3
