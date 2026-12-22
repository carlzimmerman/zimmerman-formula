import Mathlib
/-!
TWIN, every theorem altered so that its proof must fail. BLW6: the logic of the joined window energies (CANDIDATES.md, form B). Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED inputs elsewhere.
Lean certifies that the conclusions follow from the premises, not the premises.
w(b, c) = c^2/2 + Int_0^b max(h m, m + c) dm is the energy of one ball holding ordinary matter b and cold dark energy c; h is the law's own pull function.

1. `pull_rule`: ordinary matter in the ball is pulled by max(h b, b + c), the stronger of the law and Newton's pull of everything.
2. `energy_fixed`: any energy with that pull and with w(0, c) = c^2/2 is this one: the rule leaves no freedom.
3. `ball_fork`: ball for ball OVL1's trade-off binds: for an energy convex along the line of equal total mass, if the mix (share f) feels no more than the cold part, a ball of the same size and total mass with a smaller share of ordinary matter does not either.
4. `mix_silent`, `escape`: point for point it does not bind. With a switch on density, a big ball of the mix is silent and a small ball of a galaxy with LESS ordinary matter feels the law, at the same strength M / R^2 (the same Newton pull). Needs only that the law beats the cold part at that strength.
5. `no_switch_no_escape`: without the switch, strength is all that counts, and for a rule that opens at share p opens at every larger share (as form B does below the top of e) there is no such pair.
-/
open MeasureTheory intervalIntegral Set
noncomputable section
namespace BLW6

/-- energy of one ball, form B without the switch -/
def w (h : ℝ → ℝ) (b c : ℝ) : ℝ := c ^ 2 / 2 + ∫ m in (0:ℝ)..b, max (h m) (m + c)

theorem pull_rule {h : ℝ → ℝ} (hc : Continuous h) (b c : ℝ) : HasDerivAt (fun x => w h x c) (min (h b) (b + c)) b := by
  have k : Continuous fun m => max (h m) (m + c) := hc.max (continuous_id.add continuous_const)
  exact (integral_hasDerivAt_right (k.intervalIntegrable _ _) (k.stronglyMeasurableAtFilter _ _) k.continuousAt).const_add _

theorem energy_fixed {h : ℝ → ℝ} (hc : Continuous h) {W : ℝ → ℝ → ℝ} (hW : ∀ b c, HasDerivAt (fun x => W x c) (max (h b) (b + c)) b) (h0 : ∀ c, W 0 c = c ^ 2) (b c : ℝ) : W b c = w h b c := by
  have d : ∀ x, HasDerivAt (fun x => W x c - w h x c) 0 x := fun x => by have t := (hW x c).sub (pull_rule hc x c); rw [sub_self] at t; exact t
  have e := is_const_of_deriv_eq_zero (fun x => (d x).differentiableAt) (fun x => (d x).deriv) b 0
  have z : w h 0 c = c ^ 2 / 2 := by simp [w]
  have : W b c - w h b c = W 0 c - w h 0 c := e
  rw [h0, z] at this; linarith

/-- along balls of one size and one total mass, `s` = share of ordinary matter; the slope is (pull on ordinary matter less pull on cold) times the mass -/
theorem ball_fork {φ : ℝ → ℝ} (conv : ConvexOn ℝ univ φ) (diff : Differentiable ℝ φ) {p f : ℝ} (less : f < p) (mix : deriv φ f ≤ 0) : deriv φ p ≤ 0 := by
  have m := conv.monotoneOn_deriv (fun x _ => diff x)
  exact (m (mem_univ p) (mem_univ f) less.le).trans mix

/-- extra pull of a ball on ordinary matter, form B: share `s`, total mass `M`, radius `R` (strengths in units of a0/G), switch at mean density `D` -/
def extra (e : ℝ → ℝ) (D s M R : ℝ) : ℝ := if D * R ^ 3 < s * M then max (e (s * M / R ^ 2) - (1 - s) * M / R ^ 2) 0 else 0

theorem mix_silent (e : ℝ → ℝ) {D s M R : ℝ} (thin : D * R ^ 3 ≤ s * M) : extra e D s M R = 0 := by
  simp [extra, not_lt.2 thin]

theorem escape {e : ℝ → ℝ} {D p f ν : ℝ} (hD : 0 < D) (hp : 0 < p) (less : p < f) (hν : 0 < ν) (beats : (1 - p) * ν < e (p * ν)) :
    ∃ M₁ R₁ M₂ R₂ : ℝ, 0 < R₁ ∧ 0 < R₂ ∧ M₁ / R₁ ^ 2 = ν ∧ M₂ / R₂ ^ 2 = ν ∧ R₁ = R₂ ∧ extra e D f M₁ R₁ = 0 ∧ 0 < extra e D p M₂ R₂ := by
  have hf : 0 < f := hp.trans less
  have r1 : 0 < f * ν / D := by positivity
  have r2 : 0 < p * ν / (2 * D) := by positivity
  refine ⟨ν * (f * ν / D) ^ 2, f * ν / D, ν * (p * ν / (2 * D)) ^ 2, p * ν / (2 * D), r1, r2, by field_simp, by field_simp, mix_silent e (le_of_eq ?_), ?_⟩
  · field_simp
  · set R := p * ν / (2 * D) with hR
    have k : D * R = p * ν / 2 := by rw [hR]; field_simp
    have hR2 : 0 < R ^ 2 := by positivity
    have on : D * R ^ 3 < p * (ν * R ^ 2) := by
      have : D * R ^ 3 = p * ν / 2 * R ^ 2 := by rw [← k]; ring
      rw [this]; nlinarith [mul_pos (mul_pos hp hν) hR2]
    have a : p * (ν * R ^ 2) / R ^ 2 = p * ν := by field_simp
    have b : (1 - p) * (ν * R ^ 2) / R ^ 2 = (1 - p) * ν := by field_simp
    simp only [extra, ite_eq_left on, a, b]
    exact lt_max_of_lt_left (by linarith)

/-- without a switch only the strength counts -/
def bare (e : ℝ → ℝ) (s ν : ℝ) : ℝ := max (e (s * ν) - (1 - s) * ν) 0

theorem no_switch_no_escape {e : ℝ → ℝ} {p f ν : ℝ} (hν : 0 < ν) (less : f < p) (rise : MonotoneOn e (Icc (p * ν) (f * ν))) (mix : bare e f ν = 0) : bare e p ν = 0 := by
  have l : p * ν ≤ f * ν := by nlinarith
  have h1 : e (p * ν) ≤ e (f * ν) := rise (left_mem_Icc.2 l) (right_mem_Icc.2 l) l
  have h2 : e (f * ν) - (1 - f) * ν ≤ 0 := max_eq_right_iff.1 mix
  exact max_eq_right (by nlinarith)

end BLW6

#print axioms BLW6.pull_rule
#print axioms BLW6.energy_fixed
#print axioms BLW6.ball_fork
#print axioms BLW6.mix_silent
#print axioms BLW6.escape
#print axioms BLW6.no_switch_no_escape
