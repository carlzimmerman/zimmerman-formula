import LCC15_PullFacts
/-! One place on two slices: a larger flux pulls more, by a definite amount where the pull acts. -/
open MeasureTheory Set
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
variable (c : Par) {d1 d2 p1 p2 s : ℝ}
/-- a flux larger by s, thresholds much closer than that -/
lemma gap (h1 : 0 < d1) (h2 : 0 < d2) (hs : 0 < s) (h : s ≤ p2 - p1) (hd : c.a0 * |d2 - d1| ≤ 2 * Real.pi * c.G * s) :
    gs c d1 p1 ≤ gs c d2 p2 ∧ (0 < gs c d2 p2 → min (gs c d2 p2) (2 * Real.pi * c.G / (1 + c.eps) * s) ≤ gs c d2 p2 - gs c d1 p1)
      ∧ (gs c d1 p1 < 0 → min (-gs c d1 p1) (2 * Real.pi * c.G / (1 + c.eps) * s) ≤ gs c d2 p2 - gs c d1 p1) := by
  have G := c.hG; have e := c.he
  have a := gs_shift c h1 h2 (p := p1) (q := p1 + s / 2) (by linarith)
  have b := gs_shift c h1 h2 (p := p2 - s / 2) (q := p2) (by linarith)
  have k : 0 < 4 * Real.pi * c.G / (1 + c.eps) := by have := Real.pi_pos; positivity
  have le1 : 2 * Real.pi * c.G / (1 + c.eps) * s = 4 * Real.pi * c.G / (1 + c.eps) * (s / 2) := by ring
  refine ⟨?_, fun p => ?_, fun p => ?_⟩
  · exact a.trans (gs_mono c h2 (by linarith))
  · have t := gs_steep c h2 (p := p1 + s / 2) (q := p2) (by linarith) p
    have m : 4 * Real.pi * c.G / (1 + c.eps) * (s / 2) ≤ 4 * Real.pi * c.G / (1 + c.eps) * (p2 - (p1 + s / 2)) := mul_le_mul_of_nonneg_left (by linarith) k.le
    rw [le1]
    have := (min_le_min_left (gs c d2 p2) m).trans t; linarith
  · have t := gs_steep' c h1 (p := p1) (q := p2 - s / 2) (by linarith) p
    have m : 4 * Real.pi * c.G / (1 + c.eps) * (s / 2) ≤ 4 * Real.pi * c.G / (1 + c.eps) * (p2 - s / 2 - p1) := mul_le_mul_of_nonneg_left (by linarith) k.le
    rw [le1]
    have := (min_le_min_left (-gs c d1 p1) m).trans t; linarith
end LCC15
