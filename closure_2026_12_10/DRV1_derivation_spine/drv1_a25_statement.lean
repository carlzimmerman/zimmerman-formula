import ELV1.Domain3
import FEX2_Physical
import FEX6_Statement

/-! DRV1 A25, frozen statements for row S2b. Nothing is proved here: every `def ... : Prop` is a target.
FEX1 to FEX6 solve the law's EQUATION on all of space. Row S2b is about the ACTION: ELV1 has the action's static functional (`ELV1.D3.actionU`, with form B's F of postulate P1)
and proves "at rest for the action if and only if the equation holds" on one bounded region, for a density that is continuous on its closure. These statements join the two. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
namespace DRV1.A25
open Astra63.Gap (Space energy)
open FEX1 (Solves)
open FEX2 (RoundLump law)
open FEX6 (Body)

/-- ELV1 writes a point as three numbers; FEX as a point of Euclidean space -/
def pt (x : Fin 3 → ℝ) : Space := WithLp.toLp 2 x

/-- P1, word for word as in `ELV1.D3.formB_weakU_iff`: (a0^2/(8 pi G)) F(s/a0^2), F(s) = s - 2 sqrt s + 2 log(1 + sqrt s), with s the square of the pull -/
def lagrangian (G a0 s : ℝ) : ℝ := a0 ^ 2 / (8 * Real.pi * G) * DRV1.F (s / a0 ^ 2)

/-- the potential φ is at rest for the action with matter ρ, on all of space: whatever bounded open region U one looks at, the action's integral over U
(gradient part plus matter times potential) does not change to first order when φ is changed inside U by a C^1 function of compact support -/
def AtRest (G a0 : ℝ) (ρ φ : Space → ℝ) : Prop := ∀ U : Set (Fin 3 → ℝ), IsOpen U → Bornology.IsBounded U →
  ELV1.D3.StationaryU (n := 2) (lagrangian G a0) (fun x => ρ (pt x)) U (fun x => φ (pt x))

/-- nothing else pulls from far away: the pull differs from that of some round lump of the same mass by a finite energy (the last clause of `FEX2.Isolated`) -/
def Alone (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ φ : Space → ℝ) : Prop := ∃ (f0 : Space → ℝ) (p : Space → Space),
  RoundLump (law G a0 hG ha) (∫ x, ρ x) f0 p ∧ Integrable (energy (law G a0 hG ha) p (fun x => gradient (𝕜 := ℝ) φ x - p x)) volume

/-- J1, the row's own words on all of space: a C^1 potential is at rest for the action if and only if it solves div( |g| g / (a0 + |g|) ) = 4 pi G ρ, g its gradient, against every
smooth test function. ρ may jump and may have any sign; it is measurable, bounded and zero outside some ball. -/
def RestIsEquation : Prop := ∀ (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ φ : Space → ℝ), Body ρ → ContDiff ℝ 1 φ →
  (AtRest G a0 ρ φ ↔ Solves (law G a0 hG ha) ρ (fun x => gradient (𝕜 := ℝ) φ x))

/-- J2, what the row lacked: for matter that is measurable, bounded, nowhere negative and zero outside some ball, the action has a state of rest on all of space, its potential is C^1,
nothing else pulls from far away, and there is only one such state, up to a constant added to the potential -/
def OneStateOfRest : Prop := ∀ (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ : Space → ℝ), Body ρ → (∀ x, 0 ≤ ρ x) →
  ∃ φ : Space → ℝ, ContDiff ℝ 1 φ ∧ AtRest G a0 ρ φ ∧ Alone G a0 hG ha ρ φ ∧
    ∀ ψ : Space → ℝ, ContDiff ℝ 1 ψ → AtRest G a0 ρ ψ → Alone G a0 hG ha ρ ψ → ∃ c : ℝ, ∀ x, ψ x = φ x + c

/-- J3, the tie to row S4: if the matter is smooth and round about the origin, that state's pull is nu(g_N/a0) g_N along the radius at every point but the centre, g_N = G M(r)/r^2 -/
def RoundIsRowS4 : Prop := ∀ (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ φ : Space → ℝ), ContDiff ℝ ∞ ρ → HasCompactSupport ρ → (∀ x, 0 ≤ ρ x) →
  (∀ x y, ‖x‖ = ‖y‖ → ρ x = ρ y) → ContDiff ℝ 1 φ → AtRest G a0 ρ φ → Alone G a0 hG ha ρ φ → ∀ x : Space, x ≠ 0 →
    gradient (𝕜 := ℝ) φ x = (DRV1.nuB (G * (∫ y in ball (0 : Space) ‖x‖, ρ y) / ‖x‖ ^ 2 / a0) * (G * (∫ y in ball (0 : Space) ‖x‖, ρ y) / ‖x‖ ^ 2)) • (‖x‖⁻¹ • x)

/-! two altered statements; both must be proved FALSE -/

/-- T1: J1 with the sign of the matter reversed -/
def WrongSign : Prop := ∀ (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ φ : Space → ℝ), Body ρ → ContDiff ℝ 1 φ →
  (AtRest G a0 ρ φ ↔ Solves (law G a0 hG ha) (fun x => - ρ x) (fun x => gradient (𝕜 := ℝ) φ x))

/-- T2: only one state of rest, without asking that nothing else pulls from far away -/
def OneWithoutAlone : Prop := ∀ (G a0 : ℝ), 0 < G → 0 < a0 → ∀ ρ φ ψ : Space → ℝ, Body ρ → (∀ x, 0 ≤ ρ x) → ContDiff ℝ 1 φ → ContDiff ℝ 1 ψ →
  AtRest G a0 ρ φ → AtRest G a0 ρ ψ → ∃ c : ℝ, ∀ x, ψ x = φ x + c
end DRV1.A25
