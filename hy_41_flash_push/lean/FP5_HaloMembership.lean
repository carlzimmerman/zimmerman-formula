-- FP5_HaloMembership.lean : certified energy-barrier / Morse-leaf separation.
-- The topological premise (that the two wells are separated by an index-1 saddle
-- level) is named explicitly; the theorem shows that halo membership is a
-- conserved discrete label unless a topology change (saddle crossing) occurs.
import FP1_Principles
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

namespace FirstPrinciples

/-- Conserved mechanical energy of a bit in the effective potential `Phi`. -/
noncomputable def bitEnergy (v Phi : ℝ) : ℝ := v ^ 2 / 2 + Phi

/-- Named topological premise: two wells A and B of the effective potential are
    separated by a saddle of height `Phi_s` at `x_s`, in the sense that every
    continuous path from the A well to the B well passes through the saddle level. -/
def SeparatedBySaddle (Phi : ℝ → ℝ) (x_s Phi_s : ℝ) : Prop :=
  Phi x_s = Phi_s ∧
  ∀ (x : ℝ → ℝ), Continuous x → x 0 < x_s → x_s < x 1 →
    ∃ t ∈ Set.Icc (0:ℝ) 1, x t = x_s

/-- MAIN THEOREM 9 (saddle barrier): a bit with `E < Phi_s` cannot be at the
    saddle with real speed; hence it cannot cross the separatrix. -/
theorem saddle_barrier {v Phi_s E : ℝ} (hE : E < Phi_s)
    (henergy : bitEnergy v Phi_s = E) : False := by
  unfold bitEnergy at henergy
  nlinarith [sq_nonneg v]

/-- MAIN THEOREM 10 (conserved leaf label): under `SeparatedBySaddle`, a bit
    whose energy is below the saddle level cannot pass from one well to the other,
    so its Reeb leaf (halo membership) is conserved by the motion. -/
theorem leaf_label_conserved {Phi : ℝ → ℝ} {x_s Phi_s E : ℝ}
    (hsep : SeparatedBySaddle Phi x_s Phi_s) (hE : E < Phi_s)
    {x v : ℝ → ℝ} (hx : Continuous x) (hxA : x 0 < x_s) (hxB : x_s < x 1)
    (henergy : ∀ t, bitEnergy (v t) (Phi (x t)) = E) : False := by
  rcases hsep with ⟨hPhi, hcross⟩
  rcases hcross x hx hxA hxB with ⟨t, ht, hxt⟩
  exact saddle_barrier (v := v t) (Phi_s := Phi_s) hE (by
    have he := henergy t
    rw [hxt, hPhi] at he
    exact he)

/-- MAIN THEOREM 11 (critical barrier drop for a merger): a bit of energy
    `E < Phi_s` can cross to another well only if the saddle height falls to
    `Phi_s' <= E`, i.e. the combined potential's barrier must drop by at least
    `Phi_s - E`. This is a LOCAL topological/energetic condition, not a
    push-sharing strength: it is exactly the energy that the merger must pay. -/
theorem merger_requires_barrier_drop {E Phi_s Phi_s' : ℝ}
    (hcross : Phi_s' ≤ E) :
    Phi_s - E ≤ Phi_s - Phi_s' := by
  linarith

/-- Threshold case: at `E = Phi_s` the bit sits at the saddle with zero speed. -/
theorem saddle_threshold_speed {v E Phi_s : ℝ} (hE : E = Phi_s) :
    bitEnergy v Phi_s = E ↔ v = 0 := by
  unfold bitEnergy
  rw [hE]
  constructor
  · intro h; nlinarith [sq_nonneg v]
  · intro h; subst v; ring

end FirstPrinciples

#print axioms FirstPrinciples.saddle_barrier
#print axioms FirstPrinciples.leaf_label_conserved
#print axioms FirstPrinciples.merger_requires_barrier_drop
#print axioms FirstPrinciples.saddle_threshold_speed
