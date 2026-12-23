/- TCL1: the ceiling of the threshold clock. D is the flux of the cold charge in units of a0, E the push in units of a0.
   Rule: D = max(D0, E/(1+E)) while E > 0, E = 0 while D <= D0. No history, no loss time, no state of motion enters.
   Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
import Mathlib
open Finset
namespace TCL1

/-- the rule of the threshold clock (OPR11, HEQ4): a flux D, a push E and the limit D0 belong together -/
def Rule (D0 D E : ℝ) : Prop := 0 ≤ E ∧ (E = 0 → D ≤ D0) ∧ (0 < E → D = max D0 (E / (1 + E)))

/-- form B's flux never reaches one, however large the push -/
theorem share_lt_one {E : ℝ} (h : 0 ≤ E) : E / (1 + E) < 1 := by
  rw [div_lt_one (by linarith)]; linarith

/-- T1. with the limit below one, the flux stays below one for every finite push -/
theorem flux_below_one {D0 D E : ℝ} (h0 : D0 < 1) (h : Rule D0 D E) : D < 1 := by
  obtain ⟨hE, hz, hp⟩ := h
  rcases hE.eq_or_lt with h1 | h1
  · exact lt_of_le_of_lt (hz h1.symm) h0
  · rw [hp h1]; exact max_lt h0 (share_lt_one hE)

/-- T1'. for any limit: the flux stays below one or at the limit, whichever is larger -/
theorem flux_le {D0 D E : ℝ} (h : Rule D0 D E) : D ≤ max D0 1 := by
  obtain ⟨hE, hz, hp⟩ := h
  rcases hE.eq_or_lt with h1 | h1
  · exact le_trans (hz h1.symm) (le_max_left _ _)
  · rw [hp h1]; exact max_le_max le_rfl (share_lt_one hE).le

/-- T2. round body: the cold mass inside r (above the mean) is below a0 r^2/G. No motion, no history, no loss time enters. -/
theorem round_ceiling {G a0 r M D0 E : ℝ} (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r) (h0 : D0 < 1)
    (h : Rule D0 (G * M / (a0 * r ^ 2)) E) : M < a0 * r ^ 2 / G := by
  have h1 := flux_below_one h0 h
  have hp : 0 < a0 * r ^ 2 := by positivity
  rw [div_lt_one hp] at h1
  rw [lt_div_iff₀ hG]; linarith

/-- T3. any shape, on finitely many pieces of the surface: area A i, flux D i through piece i. The charge inside is below the area. -/
theorem any_shape {ι : Type*} (s : Finset ι) (hs : s.Nonempty) (A D E : ι → ℝ) {D0 : ℝ} (h0 : D0 < 1)
    (hA : ∀ i ∈ s, 0 < A i) (h : ∀ i ∈ s, Rule D0 (D i) (E i)) : ∑ i ∈ s, D i * A i < ∑ i ∈ s, A i := by
  apply Finset.sum_lt_sum_of_nonempty hs
  intro i hi
  have h1 := flux_below_one h0 (h i hi)
  nlinarith [hA i hi]

/-- T4. a flux of one or more has no push at all that belongs to it: the equation has no answer there -/
theorem no_push {D0 D : ℝ} (h0 : D0 < 1) (hD : 1 ≤ D) : ¬ ∃ E, Rule D0 D E := by
  rintro ⟨E, h⟩; exact absurd (flux_below_one h0 h) (not_lt.mpr hD)

/-- T5. on the way to the ceiling the push passes every bound: above the limit, D > B/(1+B) needs E > B -/
theorem push_grows {D0 D E B : ℝ} (hB : 0 ≤ B) (hD0 : D0 < D) (h : Rule D0 D E) (hD : B / (1 + B) < D) : B < E := by
  obtain ⟨hE, hz, hp⟩ := h
  rcases hE.eq_or_lt with h1 | h1
  · exact absurd (hz h1.symm) (not_le.mpr hD0)
  · have h2 := hp h1
    have h3 : D = E / (1 + E) := by
      rcases max_choice D0 (E / (1 + E)) with h4 | h4
      · rw [h4] at h2; exact absurd h2 (ne_of_gt hD0)
      · rw [h4] at h2; exact h2
    rw [h3, div_lt_div_iff₀ (by linarith) (by linarith)] at hD
    nlinarith

/-- T6. where charge rests on the law, the cold pull is g/(a0+g) of a0: the same ceiling, reached only at infinite pull -/
theorem law_below {a0 g : ℝ} (ha : 0 < a0) (hg : 0 ≤ g) : a0 * g / (a0 + g) < a0 := by
  rw [div_lt_iff₀ (by linarith)]; nlinarith

/-- T7. a loss of energy cannot lift it: if the ceiling is broken at one time, no push E at that time obeys the rule, whatever came before -/
theorem any_history {G a0 r : ℝ} (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r) (M D0 E : ℝ → ℝ) (h0 : ∀ t, D0 t < 1)
    (h : ∀ t, Rule (D0 t) (G * M t / (a0 * r ^ 2)) (E t)) : ∀ t, M t < a0 * r ^ 2 / G :=
  fun t => round_ceiling hG ha hr (h0 t) (h t)

/-- the rule can be met (it is not empty): below one half with no limit, push one -/
theorem rule_met : Rule 0 (1 / 2) 1 := by
  refine ⟨by norm_num, by norm_num, fun _ => ?_⟩
  rw [max_eq_right (by norm_num)]; norm_num

end TCL1
#print axioms TCL1.share_lt_one
#print axioms TCL1.flux_below_one
#print axioms TCL1.flux_le
#print axioms TCL1.round_ceiling
#print axioms TCL1.any_shape
#print axioms TCL1.no_push
#print axioms TCL1.push_grows
#print axioms TCL1.law_below
#print axioms TCL1.any_history
#print axioms TCL1.rule_met
