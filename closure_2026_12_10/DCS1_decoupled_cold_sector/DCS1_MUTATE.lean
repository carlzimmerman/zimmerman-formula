/-
DCS1 MUTATE twin: two false claims, each attempted with the real proof's tactics; this file must fail (exit 1).
M1: some mu_K > 0 keeps DRV1 A13's window open on every cube (negates T1b).
M2: the law is not increasing: f a0 1 <= f a0 0 for some a0 > 0 (negates T2).
-/
import Mathlib

namespace DCS1M
open Real

def Window (μK μ : ℝ) {d : ℕ} (L : Fin d → ℝ) : Prop :=
  μK ^ 2 < μ * π ^ 2 * ∑ i, 1 / (L i) ^ 2

theorem M1_window_all_cubes (μ : ℝ) (hμ : 0 < μ) :
    ∃ μK : ℝ, 0 < μK ∧ ∀ L : ℝ, 0 < L → Window μK μ (fun _ : Fin 3 => L) := by
  refine ⟨1, one_pos, ?_⟩
  intro L hL
  unfold Window
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  have : 0 < μ * π ^ 2 * ((3 : ℕ) * (1 / L ^ 2)) := by positivity
  nlinarith

noncomputable def f (a0 g : ℝ) : ℝ := g / 2 + Real.sqrt (g ^ 2 / 4 + a0 * g)

theorem M2_law_not_increasing : ∃ a0 : ℝ, 0 < a0 ∧ f a0 1 ≤ f a0 0 := by
  refine ⟨1, one_pos, ?_⟩
  unfold f
  have h2 : Real.sqrt ((0:ℝ) ^ 2 / 4 + 1 * 0) < Real.sqrt ((1:ℝ) ^ 2 / 4 + 1 * 1) :=
    Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  linarith

end DCS1M
