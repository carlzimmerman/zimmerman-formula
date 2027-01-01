import LCC26_EnergyAlone

/-!
# LCC26, part 9 (T2): where the factor of the push comes from, and the rule in the words of the page

`|v - u|²/2 + σ H < P`, with `σ = 1` for a bit that feels the push of the halo and `σ = 0` for one that
does not. `LCC26_Motion.lean` has the two kept energies (`halo_energy_kept`); here demand (A) is put to
the two kinds of bit, and it is shown that every other factor fails.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

section general
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- **T2 in the words of the page.** A halo moves with the steady velocity `u`. `P` is the climb out of its
gravity (`P = -φ`) and `H` the height of its push, both any functions in space with slopes. A bit that
feels its gravity alone keeps `|v - u|²/2 - P`; one that feels both keeps `|v - u|²/2 - P + H`. -/
theorem the_two_kept_energies {P H : E → ℝ} (hP : Differentiable ℝ P) (hH : Differentiable ℝ H) (u : E)
    {x v : ℝ → E} (hx : ∀ t, HasDerivAt x (v t) t) :
    ((∀ t, HasDerivAt v (∇ P (x t - t • u)) t) → ∀ t t',
      ‖v t - u‖ ^ 2 / 2 - P (x t - t • u) = ‖v t' - u‖ ^ 2 / 2 - P (x t' - t' • u)) ∧
    ((∀ t, HasDerivAt v (∇ P (x t - t • u) - ∇ H (x t - t • u)) t) → ∀ t t',
      ‖v t - u‖ ^ 2 / 2 - P (x t - t • u) + H (x t - t • u) =
        ‖v t' - u‖ ^ 2 / 2 - P (x t' - t' • u) + H (x t' - t' • u)) := by
  have hφ : ∀ y, HasGradientAt (fun y => -P y) (-(∇ P y)) y := fun y => by
    have := (hP y).hasGradientAt.hasFDerivAt.fun_neg
    rw [hasGradientAt_iff_hasFDerivAt, map_neg]; exact this
  have hφ' : ∀ y, ∇ (fun y => -P y) y = -(∇ P y) := fun y => (hφ y).gradient
  constructor
  · intro hv t t'
    have := halo_energy_kept (φ := fun y => -P y) (H := H) 0 u (fun t => (hφ _).differentiableAt)
      (fun t => hH _) hx (fun t => by rw [hφ', neg_neg, zero_smul, sub_zero]; exact hv t) t t'
    linarith
  · intro hv t t'
    have := halo_energy_kept (φ := fun y => -P y) (H := H) 1 u (fun t => (hφ _).differentiableAt)
      (fun t => hH _) hx (fun t => by rw [hφ', neg_neg, one_smul]; exact hv t) t t'
    linarith

/-- Seen from the halo a bit near a halo in steady motion is a bit in a steady field. So demand (A), put
to halos at rest, speaks of all halos in steady motion, with the speed `|v - u|` AGAINST THE HALO. -/
theorem seen_from_the_halo {W : E → ℝ} (u : E) {x v : ℝ → E} (hx : ∀ t, HasDerivAt x (v t) t)
    (hv : ∀ t, HasDerivAt v (-(∇ W (x t - t • u))) t) :
    Motion W (fun t => x t - t • u) (fun t => v t - u) where
  vel t := by
    have := (hx t).fun_sub ((hasDerivAt_id' t).smul_const u)
    rwa [one_smul] at this
  acc t := (hv t).sub_const u

/-- If the rule is written with the factor `c` and the bit feels `σ` times the push, the number that the
rule looks at changes by `(c - σ) grad H · (v - u)`: it is kept only where the push is level along the way. -/
theorem wrong_factor_rate {φ H : E → ℝ} (σ c : ℝ) (u : E) {x v : ℝ → E}
    (hφ : ∀ t, DifferentiableAt ℝ φ (x t - t • u)) (hH : ∀ t, DifferentiableAt ℝ H (x t - t • u))
    (hx : ∀ t, HasDerivAt x (v t) t)
    (hv : ∀ t, HasDerivAt v (-(∇ φ (x t - t • u)) - σ • ∇ H (x t - t • u)) t) (t : ℝ) :
    HasDerivAt (fun t => ‖v t - u‖ ^ 2 / 2 + φ (x t - t • u) + c * H (x t - t • u))
      ((c - σ) * inner ℝ (∇ H (x t - t • u)) (v t - u)) t := by
  have := halo_energy_rate c u (a := fun t => (c - σ) • ∇ H (x t - t • u)) hφ hH hx (fun t => by
    refine (hv t).congr_deriv ?_
    rw [sub_smul]; abel) t
  rwa [real_inner_smul_left] at this

end general

/-- **T2: the rule with its factor.** One test for all bits; each bit brings what it feels: `W = -P + σ H`,
`σ = 1` with the push and `σ = 0` without. (A) is put to both kinds at once, since a halo whose push is nil
is in the class. Then the test is the rule of the page. -/
theorem the_rule_with_its_factor {T : Test} (hA : SameAlongFalls pushedBalls T)
    (hB : NoSpecialEnergy univ T) (hC1 : ∃ g, 0 < g ∧ T 0 (-1) g) (hC2 : ∃ g, 0 ≤ g ∧ ¬ T 1 0 g)
    (v u : Space) (P H σ g : ℝ) (hg : 0 < g) (he : ‖v - u‖ ^ 2 / 2 + σ * H ≠ P) :
    T ‖v - u‖ (-P + σ * H) g ↔ ‖v - u‖ ^ 2 / 2 + σ * H < P := by
  rw [one_rule_with_push hA hB hC1 hC2 (norm_nonneg _) hg.le (Or.inr hg) (fun h => he (by linarith))]
  constructor <;> intro h <;> linarith

/-- The same put to a real halo: an even ball of cold charge with its gravity and its push, each with its
outside, that moves with the velocity `u`; a bit at `x` with the velocity `v` that feels `σ` times the push. -/
theorem the_rule_in_a_real_halo {T : Test} (hA : SameAlongFalls pushedBalls T)
    (hB : NoSpecialEnergy univ T) (hC1 : ∃ g, 0 < g ∧ T 0 (-1) g) (hC2 : ∃ g, 0 ≤ g ∧ ¬ T 1 0 g)
    (P H : Space → ℝ) (σ : ℝ) (x v u : Space)
    (hlive : 0 < ‖v - u‖ ∨ 0 < ‖∇ (fun y => -P y + σ * H y) x‖) (he : ‖v - u‖ ^ 2 / 2 + σ * H x ≠ P x) :
    T.says (fun y => -P y + σ * H y) x (v - u) ↔ ‖v - u‖ ^ 2 / 2 + σ * H x < P x := by
  unfold Test.says
  rw [one_rule_with_push hA hB hC1 hC2 (norm_nonneg _) (norm_nonneg _) hlive (fun h => he (by linarith))]
  constructor <;> intro h <;> linarith

/-- **The factor is forced.** A bit feels `σ` times the push. Write the rule with any other factor `c`:
then there is a real round halo, an even ball of charge with gravity and push, and a fall in it on which
the rule says "held" at one time and "not held" at another. So (A) fails for every `c ≠ σ`. -/
theorem wrong_factor_fails {σ c : ℝ} (hc : c ≠ σ) : ∃ μ' : ℝ, 0 < μ' ∧ ∃ x v : ℝ → Space,
    (∀ t, HasDerivAt x (v t) t) ∧
    (∀ t, HasDerivAt v (∇ (fun y => -evenBall 1 1 y) (x t) - σ • ∇ (fun y => -evenBall μ' 1 y) (x t)) t) ∧
    (∃ t, ‖v t‖ ^ 2 / 2 + c * -evenBall μ' 1 (x t) < -evenBall 1 1 (x t)) ∧
    ∃ t, ¬ ‖v t‖ ^ 2 / 2 + c * -evenBall μ' 1 (x t) < -evenBall 1 1 (x t) := by
  -- a weak push, so that the bit falls and has a speed
  set ε : ℝ := 1 / (2 * (1 + |σ| + 2 * |c - σ|)) with hε
  have hD : 0 < 1 + |σ| + 2 * |c - σ| := by positivity
  have hε0 : 0 < ε := by positivity
  have hεD : ε * (1 + |σ| + 2 * |c - σ|) = 1 / 2 := by rw [hε]; field_simp
  have b1 : σ * ε ≤ |σ| * ε := mul_le_mul_of_nonneg_right (le_abs_self _) hε0.le
  have b2 : (c - σ) * ε ≤ |c - σ| * ε := mul_le_mul_of_nonneg_right (le_abs_self _) hε0.le
  have b3 : 0 ≤ |σ| * ε := by positivity
  have b4 : 0 ≤ |c - σ| * ε := by positivity
  have b5 : |σ| * ε + 2 * (|c - σ| * ε) ≤ 1 / 2 := by nlinarith
  have hm0 : 0 < 1 - σ * ε := by linarith
  have h := ball_halo hm0 one_pos
  -- the start: on the surface, inward, with the speed half way between held and not held
  set q : ℝ := 2 * (1 - σ * ε) - 5 / 2 * ((c - σ) * ε) with hq
  have hq0 : 0 ≤ q := by rw [hq]; nlinarith
  obtain ⟨n, x, v, t, hn, hm, _, h0, h1, ht, hv⟩ := h.fall_to_middle (E := Space) (r := 1) (s := √q) one_pos
    (Real.sqrt_nonneg _) (fun y hy _ => h.pulls y hy)
  have lin : ∀ y : Space, evenBall (1 - σ * ε) 1 y = evenBall 1 1 y - σ * evenBall ε 1 y := by
    intro y
    rcases le_total ‖y‖ 1 with hy | hy
    · rw [evenBall_in hy, evenBall_in hy, evenBall_in hy]; ring
    · rw [evenBall_out one_pos hy, evenBall_out one_pos hy, evenBall_out one_pos hy]; ring
  have grad : ∀ (μ : ℝ), 0 ≤ μ → ∀ y : Space, ∇ (fun y => -evenBall μ 1 y) y = -((ballF μ 1 ‖y‖ / ‖y‖) • y) := by
    intro μ hμ y
    have := ((ball_round hμ one_pos).hasGradientAt y).hasFDerivAt.fun_neg
    refine HasGradientAt.gradient ?_
    rw [hasGradientAt_iff_hasFDerivAt, map_neg]; exact this
  refine ⟨ε, hε0, x, v, hm.vel, fun t => ?_, ?_⟩
  · refine (hm.acc t).congr_deriv ?_
    rw [grad 1 zero_le_one, grad ε hε0.le]
    have h2 : ∇ (pot (ballW (1 - σ * ε) 1)) (x t) = (ballF (1 - σ * ε) 1 ‖x t‖ / ‖x t‖) • x t :=
      (h.hasGradientAt (x t)).gradient
    have h3 : ballF (1 - σ * ε) 1 ‖x t‖ = ballF 1 1 ‖x t‖ - σ * ballF ε 1 ‖x t‖ := by unfold ballF; ring
    rw [h2, h3, sub_div, sub_smul, smul_neg, smul_smul, mul_div_assoc]
    abel
  -- what the rule with `c` looks at, at the start and at the middle
  have s0 : ‖v 0‖ ^ 2 / 2 + c * -evenBall ε 1 (x 0) - -evenBall 1 1 (x 0) = -(c - σ) * ε / 4 := by
    have hx0 : ‖x 0‖ = 1 := by rw [h0, norm_smul, hn]; norm_num
    rw [evenBall_out one_pos hx0.ge, evenBall_out one_pos hx0.ge, hx0, h1, norm_smul, hn, mul_one, norm_neg,
      Real.norm_eq_abs, sq_abs, Real.sq_sqrt hq0, hq]
    ring
  have s1 : ‖v t‖ ^ 2 / 2 + c * -evenBall ε 1 (x t) - -evenBall 1 1 (x t) = (c - σ) * ε / 4 := by
    have hxt : ‖x t‖ = 0 := by rw [ht, norm_zero]
    have w1 : ballW (1 - σ * ε) 1 1 = -(1 - σ * ε) := by
      rw [ballW_out one_pos (by norm_num)]; norm_num
    have w0 : ballW (1 - σ * ε) 1 0 = -(3 / 2) * (1 - σ * ε) := by
      rw [ballW_in (by norm_num)]; ring
    have hnn : 0 ≤ √q ^ 2 + 2 * (ballW (1 - σ * ε) 1 1 - ballW (1 - σ * ε) 1 0) := by
      rw [w1, w0]; nlinarith [sq_nonneg √q]
    rw [evenBall_in (by rw [hxt]; norm_num), evenBall_in (by rw [hxt]; norm_num), hxt, hv, Real.sq_sqrt hnn,
      Real.sq_sqrt hq0, w1, w0, hq]
    ring
  rcases lt_or_gt_of_ne hc with hlt | hgt
  · have : 0 < (σ - c) * ε := mul_pos (by linarith) hε0
    exact ⟨⟨t, by nlinarith⟩, ⟨0, by nlinarith⟩⟩
  · have : 0 < (c - σ) * ε := mul_pos (by linarith) hε0
    exact ⟨⟨0, by nlinarith⟩, ⟨t, by nlinarith⟩⟩

end
end LCC26
