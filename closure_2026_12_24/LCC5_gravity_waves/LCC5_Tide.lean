import LCC5_Statement
import LCC4_Rip
/-! A bending of space alone, with trace 0, as a table; the second change of Einstein's action by first slopes and of the clock's theta, once by that bending and once by any H. The short formulas were found by computer algebra and are checked in LCC5_LagW and LCC5_ThetaW. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- the bending a^2 g, g reading space alone -/
def wp (a : ℝ) (g : Fin 4 → Fin 4 → ℝ) : Tab := fun i j => a ^ 2 * g i j
/-- its slopes, d the slopes of g, a' = p -/
def wk (a p : ℝ) (g : Fin 4 → Fin 4 → ℝ) (d : Fin 4 → Fin 4 → Fin 4 → ℝ) : Slopes := fun c i j => a ^ 2 * d c i j + if c = 0 then 2 * a * p * g i j else 0

/-- symmetric, trace 0, nothing in time's row -/
structure Flat (g : Fin 4 → Fin 4 → ℝ) (d : Fin 4 → Fin 4 → Fin 4 → ℝ) : Prop where
  g0 : ∀ j, g 0 j = 0
  g1 : ∀ j, g j 0 = 0
  gs : ∀ i j, g i j = g j i
  gt : g 3 3 = -g 1 1 - g 2 2
  d0 : ∀ c j, d c 0 j = 0
  d1 : ∀ c j, d c j 0 = 0
  ds : ∀ c i j, d c i j = d c j i
  dt : ∀ c, d c 3 3 = -d c 1 1 - d c 2 2

section
variable (a p : ℝ) (g : Fin 4 → Fin 4 → ℝ) (d : Fin 4 → Fin 4 → Fin 4 → ℝ) (H : Tab) (K : Slopes)
/-- the divergence -/
def dv (i : Fin 3) : ℝ := ∑ l : Fin 3, d l.succ l.succ i.succ
/-- g against H -/
def gH : ℝ := ∑ i : Fin 3, ∑ j : Fin 3, g i.succ j.succ * H i.succ j.succ
/-- the second change of Einstein's action by first slopes -/
noncomputable def lagW : ℝ :=
  (∑ i : Fin 3, ∑ j : Fin 3, (H i.succ j.succ * (p * d 0 i.succ j.succ - p ^ 2 / a * g i.succ j.succ) + K 0 i.succ j.succ * (a / 2 * d 0 i.succ j.succ + 2 * p * g i.succ j.succ)))
  + (∑ i : Fin 3, ∑ j : Fin 3, ∑ l : Fin 3, K l.succ i.succ j.succ * (d i.succ j.succ l.succ + d j.succ i.succ l.succ - d l.succ i.succ j.succ)) / (2 * a)
  - (∑ i : Fin 3, ∑ l : Fin 3, K l.succ i.succ i.succ * dv d l) / (2 * a)
  - (∑ i : Fin 3, ∑ j : Fin 3, K j.succ 0 i.succ * (a * d 0 i.succ j.succ + p * g i.succ j.succ))
  + (∑ c : Fin 3, K c.succ 0 0 * dv d c) * (a / 2) - p * ∑ i : Fin 3, H 0 i.succ * dv d i
/-- the second change of theta -/
noncomputable def thW : ℝ :=
  ((∑ i : Fin 3, H 0 i.succ * dv d i) + (∑ i : Fin 3, ∑ j : Fin 3, K j.succ 0 i.succ * g i.succ j.succ)
    + ∑ i : Fin 3, ∑ j : Fin 3, (p / a * g i.succ j.succ * H i.succ j.succ - 1 / 2 * K 0 i.succ j.succ * g i.succ j.succ - 1 / 2 * d 0 i.succ j.succ * H i.succ j.succ)) / a ^ 2
/-- the second change of gravity's part of the action -/
noncomputable def gravW (lam Lam : ℝ) : ℝ := lagW a p g d H K - lam * (6 * a ^ 2 * p * thW a p g d H K - 9 / 2 * (p ^ 2 / a) * gH g H) + Lam * a * gH g H
end

end LCC5
