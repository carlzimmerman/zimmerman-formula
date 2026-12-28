import Mathlib
/-! HFA1, frozen statements: a field with a helper eta in place of a term |field|^3, at rest.
Nothing is proved here: every `def H... : Prop` is a target, every `def A... : Prop` an altered statement that is to be proved false.
All in units of 1/(4 pi G), c = 1. s: the push on a unit of the cold fluid (the field's strength). Q: the fluid's own weight there. D: the fluid's own pull (the flux).
PUT IN: the fluid's charge, so that push = weight at eta = 0; the potential a0^2 (sinh eta - eta); that eta has no derivative term; which answer of the helper is taken.
NOT HERE: Einstein's equations (NCC1 has them; this file gives the function Q that goes into NCC1's G8 and `law_is_met`); the universe; motion; why any of what is put in should be so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open Real Set Filter Topology

namespace HFA1

/-- the helper's potential -/
noncomputable def pot (a0 η : ℝ) : ℝ := a0 ^ 2 * (Real.sinh η - η)
/-- the field's Lagrangian with the helper, at strength s -/
noncomputable def lagh (a0 s η : ℝ) : ℝ := Real.exp (-η) * s ^ 2 / 2 + pot a0 η
/-- its slope in the helper -/
noncomputable def slope (a0 s η : ℝ) : ℝ := -(Real.exp (-η) * s ^ 2 / 2) + a0 ^ 2 * (Real.cosh η - 1)
/-- the fluid's own weight on the law's answer: the function of NCC1's G8 and `law_is_met` -/
noncomputable def Qlaw (a0 s : ℝ) : ℝ := a0 * s / (a0 + s)
/-- the fluid's own weight on the mirror answer -/
noncomputable def Qmir (a0 s : ℝ) : ℝ := a0 * s / (a0 - s)
/-- the field's energy at a given own pull D of the fluid, as it depends on the helper -/
noncomputable def enh (a0 D η : ℝ) : ℝ := Real.exp η * D ^ 2 / 2 - pot a0 η
/-- its slope in the helper -/
noncomputable def eslope (a0 D η : ℝ) : ℝ := Real.exp η * D ^ 2 / 2 - a0 ^ 2 * (Real.cosh η - 1)
/-- NCC1's `Equal`, word for word: at weak field the push is s^2/a0 more than the weight, but for smaller terms -/
def Equal (Q : ℝ → ℝ) (a0 : ℝ) : Prop := Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 (1 / a0))

/-- H1: `slope` is the slope of the Lagrangian in the helper -/
def H1 : Prop := ∀ a0 s η : ℝ, HasDerivAt (fun y => lagh a0 s y) (slope a0 s η) η
/-- H2: the helper's equation has two answers and no third -/
def H2 : Prop := ∀ a0 s η : ℝ, 0 < a0 → 0 ≤ s → (slope a0 s η = 0 ↔ Real.exp η = 1 + s / a0 ∨ Real.exp η = 1 - s / a0)
/-- H3: on the law's answer the weight is a0 s/(a0 + s), and the Lagrangian is the integral of the weight, which is NCC1's `lagr` times 4 pi G -/
def H3 : Prop := ∀ a0 s : ℝ, 0 < a0 → 0 ≤ s →
  Real.exp (-(Real.log (1 + s / a0))) * s = Qlaw a0 s ∧ lagh a0 s (Real.log (1 + s / a0)) = ∫ z in (0 : ℝ)..s, Qlaw a0 z
/-- H4: the weak end as NCC1 asks for it, and the whole law: ordinary matter pulls with g^2/(a0 + g) -/
def H4 : Prop := ∀ a0 : ℝ, 0 < a0 → Equal (Qlaw a0) a0 ∧ ∀ g, 0 ≤ g → g - Qlaw a0 g = g ^ 2 / (a0 + g)
/-- H5: on the mirror answer the weight is above the push, and ordinary matter would have to push -/
def H5 : Prop := ∀ a0 s : ℝ, 0 < a0 → 0 < s → s < a0 →
  Real.exp (-(Real.log (1 - s / a0))) * s = Qmir a0 s ∧ s < Qmir a0 s ∧ s - Qmir a0 s = -(s ^ 2 / (a0 - s))
/-- H6: the energy at a given own pull: it rises from the mirror answer to the law's answer and falls on either side, beyond the law's answer without end to the fall -/
def H6 : Prop := ∀ a0 D : ℝ, 0 < a0 → 0 < D → D < a0 →
  (∀ η, HasDerivAt (fun y => enh a0 D y) (eslope a0 D η) η) ∧
  eslope a0 D (Real.log (a0 / (a0 - D))) = 0 ∧ eslope a0 D (Real.log (a0 / (a0 + D))) = 0 ∧
  (∀ η, Real.log (a0 / (a0 + D)) < η → η < Real.log (a0 / (a0 - D)) → 0 < eslope a0 D η) ∧
  (∀ η, Real.log (a0 / (a0 - D)) < η → eslope a0 D η < 0) ∧
  (∀ η, η < Real.log (a0 / (a0 + D)) → eslope a0 D η < 0)
/-- H7: the potential is odd; at 0 it has no slope and no bend, and its third slope is a0^2 -/
def H7 : Prop := ∀ a0 : ℝ, (∀ η, pot a0 (-η) = -pot a0 η) ∧
  (∀ η, HasDerivAt (fun y => pot a0 y) (a0 ^ 2 * (Real.cosh η - 1)) η) ∧
  (∀ η, HasDerivAt (fun y => a0 ^ 2 * (Real.cosh y - 1)) (a0 ^ 2 * Real.sinh η) η) ∧
  (∀ η, HasDerivAt (fun y => a0 ^ 2 * Real.sinh y) (a0 ^ 2 * Real.cosh η) η) ∧
  a0 ^ 2 * (Real.cosh 0 - 1) = 0 ∧ a0 ^ 2 * Real.sinh 0 = 0 ∧ a0 ^ 2 * Real.cosh 0 = a0 ^ 2
/-- H8: ripples across the field, speed^2 = Q/(s Q'): above 1 on the law's answer, below 1 on the mirror -/
def H8 : Prop := ∀ a0 s : ℝ, 0 < a0 → 0 < s →
  HasDerivAt (fun z => Qlaw a0 z) (a0 ^ 2 / (a0 + s) ^ 2) s ∧ Qlaw a0 s / (s * (a0 ^ 2 / (a0 + s) ^ 2)) = 1 + s / a0 ∧
  (s < a0 → HasDerivAt (fun z => Qmir a0 z) (a0 ^ 2 / (a0 - s) ^ 2) s ∧ Qmir a0 s / (s * (a0 ^ 2 / (a0 - s) ^ 2)) = 1 - s / a0)
/-- H9: on the law's answer the fluid's own pull stays under a0, and every own pull under a0 is reached -/
def H9 : Prop := ∀ a0 : ℝ, 0 < a0 → (∀ s, 0 ≤ s → Qlaw a0 s < a0) ∧ ∀ D, 0 ≤ D → D < a0 → ∃ s, 0 ≤ s ∧ Qlaw a0 s = D
/-- H10: the match still goes in: with a weight k times as large, k not 1, the weak end is wrong for every acceleration -/
def H10 : Prop := ∀ a0 a1 k : ℝ, 0 < a0 → k ≠ 1 → ¬ Equal (fun s => k * Qlaw a0 s) a1

/-- A1, altered H5: on the mirror answer the weight is not above the push. To be proved false -/
def A1 : Prop := ∀ a0 s : ℝ, 0 < a0 → 0 < s → s < a0 → Qmir a0 s ≤ s
/-- A2, altered H6: beyond the law's answer the energy does not fall. To be proved false -/
def A2 : Prop := ∀ a0 D : ℝ, 0 < a0 → 0 < D → D < a0 → ∀ η, Real.log (a0 / (a0 - D)) < η → 0 ≤ eslope a0 D η

end HFA1
