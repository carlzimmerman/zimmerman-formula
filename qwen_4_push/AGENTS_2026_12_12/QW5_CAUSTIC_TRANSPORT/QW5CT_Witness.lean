/-
QW5_CAUSTIC_TRANSPORT / QW5CT_Witness.lean

A witness for every hypothesis set of QW5CT_Core.lean (FROZEN_CRITERIA.md section 4):
a three-shell configuration with explicit rational masses and radii, an exact tie on the
surface, one shell leaving the surface, one entering, and the fold algebra `J = 0`,
`dm != 0`.  Nothing here is a new claim; each `example` instantiates a proved theorem.

Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/
import QW5CT_Core

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace QW5.CausticTransport

open Finset

/-- A three-shell configuration: masses 1, 2, 3 at radii 0.5, 1.5, 2.5. -/
def mW : Fin 3 → ℝ := ![1, 2, 3]
def rW : Fin 3 → ℝ := ![0.5, 1.5, 2.5]
/-- The next state: shell 0 falls in, shell 1 rises out, shell 2 stays out. -/
def rW' : Fin 3 → ℝ := ![0.25, 1.75, 2.0]

/-- The pairing is the sum it says it is. -/
example : pairing mW rW (fun x => x) = 1 * 0.5 + 2 * 1.5 + 3 * 2.5 := by
  simp [pairing, mW, rW, Fin.sum_univ_three] <;> norm_num

/-- The constant test pairs to the total mass (mass conservation). -/
example : pairing mW rW (fun _ => 1) = 6 := by
  simp [pairing, mW, rW, Fin.sum_univ_three] <;> norm_num

/-- D4 on the witness: radii 0.5 and 1.5 are inside 1.5, 2.5 is outside (inclusive tie). -/
example : enclosed mW rW 1.5 = 3 := by
  simp [enclosed, mW, rW, rW', Fin.sum_univ_three] <;> norm_num

/-- The strict convention drops exactly the shell on the surface: 3 - 1 = 2 = mass of it. -/
example : enclosed mW rW 1.5 - enclosedStrict mW rW 1.5 = 2 := by
  simp [enclosed, enclosedStrict, mW, rW, Fin.sum_univ_three] <;> norm_num

/-- ... and that difference is the surface atom (S3, strict vs inclusive). -/
example : enclosed mW rW 1.5 = enclosedStrict mW rW 1.5
    + ∑ i ∈ univ.filter (fun i => rW i = 1.5), mW i :=
  enclosed_strict_add_surface mW rW 1.5

/-- The ledger on the witness: the entering shell 0 and the leaving shell 1. -/
example : enclosed mW rW' 1.6 - enclosed mW rW 1.5
    = (∑ i ∈ univ.filter (fun i => ¬ rW i ≤ 1.5 ∧ rW' i ≤ 1.6), mW i)
      - (∑ i ∈ univ.filter (fun i => rW i ≤ 1.5 ∧ ¬ rW' i ≤ 1.6), mW i) :=
  ledger_exact mW rW rW' 1.5 1.6

/-- The witness's ledger, evaluated directly: 1 (inside at t1) - 3 (inside at t0) = -2. -/
example : enclosed mW rW' 1.6 - enclosed mW rW 1.5 = -2 := by
  simp [enclosed, mW, rW, rW', Fin.sum_univ_three] <;> norm_num

/-- A single leaving crossing moves Q by exactly -m (S3b): shell 1, mass 2. -/
example : enclosed mW rW' 1.6 - enclosed mW rW 1.5 = - mW 1 := by
  refine single_crossing_out mW rW rW' 1.5 1.6 1 ?_ ?_ ?_
  · norm_num [rW]
  · norm_num [rW']
  · intro i hi
    fin_cases i <;> simp_all [rW, rW'] <;> norm_num

/-- A single entering crossing moves Q by exactly +m (S3b): two shells, one enters. -/
example : enclosed (fun _ : Fin 2 => (4 : ℝ)) ![0.75, 1.5] 1.0
    - enclosed (fun _ : Fin 2 => (4 : ℝ)) ![0.6, 2.0] 0.5 = 4 := by
  refine single_crossing_in (fun _ : Fin 2 => (4 : ℝ)) ![0.6, 2.0] ![0.75, 1.5] 0.5 1.0 0 ?_ ?_ ?_
  · norm_num
  · norm_num
  · intro i hi
    fin_cases i <;> simp_all <;> norm_num

/-- Telescoping on the witness's two steps. -/
example (Q : ℕ → ℝ) : (Q 1 - Q 0) + (Q 2 - Q 1) = Q 2 - Q 0 := by
  simpa [Finset.sum_range_succ] using ledger_telescope Q 2

/-- S4b at the fold: J = 0 with a nonzero shell mass admits no finite density. -/
example : ¬ ∃ N : ℝ, N * (0 * (1 / 2400 : ℝ)) = (1 / 2400 : ℝ) :=
  no_density_at_fold (1 / 2400) (1 / 2400) 0 (by norm_num) (by norm_num) rfl

/-- S4c on the witness values: m = 1, R = 1/4, w = 1/100. -/
example : (1 / ((4 * Real.pi / 3) * (1 / 4 : ℝ) ^ 3 * ((1 + (1 / 100)) ^ 3 - 1))) * (1 / 100)
    ≤ 1 / (4 * Real.pi * (1 / 4 : ℝ) ^ 3) :=
  band_density_divergence 1 (1 / 4) (1 / 100) (by norm_num) (by norm_num) (by norm_num)

/-- S1 per shell: the mean-value form for `psi = id` between 0.5 and 2.5. -/
example : ∃ ξ : ℝ, (min (0.5 : ℝ) 2.5 ≤ ξ ∧ ξ ≤ max 0.5 2.5) ∧
    (2.5 - 0.5) = deriv (id : ℝ → ℝ) ξ * (2.5 - 0.5) :=
  pairing_change_mvt (id : ℝ → ℝ) (fun x => by rw [deriv_id]; exact hasDerivAt_id x) 0.5 2.5

/-- `t |-> t^2 - t` has derivative `2t - 1` (the `Pi` subtraction of the library lemmas
is replaced by the pointwise function here). -/
private theorem hasDerivAt_sq_sub (x : ℝ) :
    HasDerivAt (fun s : ℝ => s * s - s) (2 * x - 1) x := by
  have h' : HasDerivAt ((fun s : ℝ => s ^ 2) - id) (2 * x ^ (2 - 1) - 1) x :=
    (hasDerivAt_pow 2 x).sub (hasDerivAt_id x)
  have h2 : HasDerivAt (fun s : ℝ => s * s - s) (2 * x ^ (2 - 1) - 1) x :=
    h'.congr_of_eventuallyEq (by
      filter_upwards with y
      simp [Pi.sub_apply, pow_two])
  simpa using h2

/-- `t |-> 1 - t^2` has derivative `-2t`. -/
private theorem hasDerivAt_one_sub_sq (x : ℝ) :
    HasDerivAt (fun s : ℝ => 1 - s ^ 2) (-2 * x) x := by
  have h' : HasDerivAt ((fun _ : ℝ => (1 : ℝ)) - fun s : ℝ => s ^ 2)
      (0 - 2 * x ^ (2 - 1)) x :=
    (hasDerivAt_const x 1).sub (hasDerivAt_pow 2 x)
  have h2 : HasDerivAt (fun s : ℝ => 1 - s ^ 2) (0 - 2 * x ^ (2 - 1)) x :=
    h'.congr_of_eventuallyEq (by
      filter_upwards with y
      simp [Pi.sub_apply])
  simpa using h2

/-- S2 on a concrete shell: psi = id, r(t) = t, zeta = t^2 - t on [0,1]; the two
integrations by parts cancel. -/
example :
    (∫ t in (0 : ℝ)..1, (2 * t - 1) * t) + (∫ t in (0 : ℝ)..1, (t * t - t) * ((1 : ℝ) * 1)) = 0 := by
  refine shell_weak_form (fun x : ℝ => x) (fun _ => (1 : ℝ)) (fun x => hasDerivAt_id x)
    continuous_const (fun t => t) (fun _ => (1 : ℝ)) (fun t => hasDerivAt_id t) continuous_const
    (fun t => t * t - t) (fun t => 2 * t - 1) (fun t => hasDerivAt_sq_sub t) (by fun_prop)
    (by norm_num) (by norm_num)

/-- S3c on a concrete shell: `g(s) = s` leaves the surface at `s = 0`; against
`zeta = 1 - s^2` the distributional pairing is `-zeta 0`, the atom weight `sigma = -1`. -/
example :
    - ∫ s in (-1 : ℝ)..1, (-2 * s) * (if (s : ℝ) ≤ 0 then (1 : ℝ) else 0) = - (1 - (0 : ℝ) ^ 2) := by
  refine shell_jump_leaving (fun s : ℝ => s) (fun s => 1 - s ^ 2) (fun s => -2 * s)
    (fun x => hasDerivAt_one_sub_sq x) (by fun_prop) (by norm_num) (by norm_num) ?_ ?_ (by norm_num)
  · intro s hs
    exact hs.2
  · intro s hs
    exact hs.1

/-- The same shell through the `Jump` case analysis: `sigma = -1` for a leaving shell. -/
example :
    - ∫ s in (-1 : ℝ)..1, (-2 * s) * (if (s : ℝ) ≤ 0 then (1 : ℝ) else 0)
      = (-1 : ℝ) * (1 - (0 : ℝ) ^ 2) := by
  refine shell_jump_any (fun s : ℝ => s) (fun s => 1 - s ^ 2) (fun s => -2 * s)
    (fun x => hasDerivAt_one_sub_sq x) (by fun_prop) (by norm_num)
    (Jump.leaving (by norm_num) rfl ?_ ?_) (by norm_num) (by norm_num)
  · intro s hs
    exact hs.2
  · intro s hs
    exact hs.1

/-- S1 assembled on the witness: the pairing change is a sum of derivative-times-
displacement terms at intermediate radii. -/
example : ∃ ξ : Fin 3 → ℝ, (∀ i, min (rW i) (rW' i) ≤ ξ i ∧ ξ i ≤ max (rW i) (rW' i)) ∧
    pairing mW rW' (id : ℝ → ℝ) - pairing mW rW (id : ℝ → ℝ)
      = ∑ i, mW i * (deriv (id : ℝ → ℝ) (ξ i) * (rW' i - rW i)) :=
  pairing_transport mW rW rW' (id : ℝ → ℝ) (fun x => by rw [deriv_id]; exact hasDerivAt_id x)

end QW5.CausticTransport

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
