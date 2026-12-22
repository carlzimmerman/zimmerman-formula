import FEX2_Statement

/-! FEX3, frozen statement: the field far away carries the body's whole mass. Not proved here. -/
noncomputable section
open MeasureTheory
namespace FEX3
open Astra63.Gap (Space energy)
open FEX1 (Potential Solves)
open FEX2 (RoundLump)

/-- if a field of a body with matter density f differs from the field of a round lump of mass M0 by a finite energy, then the body's mass IS M0.
f may have any sign, so a body with the sign of its matter reversed is covered: it cannot have a field that looks like +M from far away. -/
def MassFromAfar (K : SOB1.Coef) : Prop := ∀ (f f0 : Space → ℝ) (g p : Space → Space) (M0 : ℝ), Continuous f → HasCompactSupport f →
  (∃ u, Potential u g) → Solves K f g → RoundLump K M0 f0 p → Integrable (energy K p (fun x => g x - p x)) volume → (∫ x, f x) = M0
end FEX3
