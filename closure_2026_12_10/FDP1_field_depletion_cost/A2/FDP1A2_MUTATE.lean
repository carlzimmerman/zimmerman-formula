import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
FDP1 A2 MUTATE twin: hprime_gt_one with the 1/2 dropped (false at large y); must FAIL.
FDP1 A2 certificate (criteria a401fa7aee). Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Standard axioms only, no unfinished proof.
Held state of action (A), spherical: g = nu(y') g_N', g_N' = G (M_b + M_rho)/r^2, y' = g_N'/a0, so
M_tot = (r^2 a0/G) h(y'), M_b + M_rho = (r^2 a0/G) y', with h(y) = y nu(y) = y/2 + s, s = sqrt(y^2/4 + y),
h'(y) = 1/2 + (y/2 + 1)/(2 s). Radial derivatives enter as real symbols tied by the product rule.
-/

namespace FDP1A2

/-- the implicit split: eliminate dy between d(M_tot) and d(M_b + M_rho). -/
theorem h_split (r a0 G y h hp dy dMtot dMt dMb dMrho : ℝ) (hG : G ≠ 0) (hhp : hp ≠ 0)
    (hT : dMtot = (2 * r * a0 / G) * h + (r ^ 2 * a0 / G) * hp * dy)
    (ht : dMt = (2 * r * a0 / G) * y + (r ^ 2 * a0 / G) * dy) (hr : dMrho = dMt - dMb) :
    dMrho = dMtot / hp - dMb - (2 * r * a0 / G) * (h / hp - y) := by
  have e : (r ^ 2 * a0 / G) * dy = (dMtot - (2 * r * a0 / G) * h) / hp := by
    rw [hT]; field_simp; ring
  rw [hr, ht, e]; field_simp; ring

theorem s_facts (y : ℝ) (hy : 0 < y) :
    0 < Real.sqrt (y ^ 2 / 4 + y) ∧ Real.sqrt (y ^ 2 / 4 + y) ^ 2 = y ^ 2 / 4 + y := by
  refine ⟨Real.sqrt_pos.mpr (by positivity), Real.sq_sqrt (by positivity)⟩

/-- h' > 1 for y > 0. -/
theorem hprime_gt_one (y : ℝ) (hy : 0 < y) :
    1 < (y / 2 + 1) / (2 * Real.sqrt (y ^ 2 / 4 + y)) := by
  obtain ⟨sp, hs⟩ := s_facts y hy
  set s := Real.sqrt (y ^ 2 / 4 + y)
  have hlt : s < y / 2 + 1 := by nlinarith
  have : 1 / 2 < (y / 2 + 1) / (2 * s) := by
    rw [lt_div_iff₀ (by positivity)]; linarith
  linarith

/-- h > y h' for y > 0 (nu decreasing: d ln h / d ln y < 1). -/
theorem h_gt_y_hprime (y : ℝ) (hy : 0 < y) :
    y * (1 / 2 + (y / 2 + 1) / (2 * Real.sqrt (y ^ 2 / 4 + y))) < y / 2 + Real.sqrt (y ^ 2 / 4 + y) := by
  obtain ⟨sp, hs⟩ := s_facts y hy
  set s := Real.sqrt (y ^ 2 / 4 + y)
  have : y * ((y / 2 + 1) / (2 * s)) < s := by
    rw [mul_div_assoc', div_lt_iff₀ (by positivity)]; nlinarith
  nlinarith

/-- where the cold is flat (dM_tot = dM_b >= 0) the carrier's enclosed mass strictly falls: negative carrier density,
    for every baryon profile, every a0 > 0, every radius. -/
theorem flat_zone_negative (k y h hp dMb dMrho : ℝ) (hk : 0 < k) (hp1 : 1 < hp) (hdb : 0 ≤ dMb)
    (hh : y * hp < h) (hd : dMrho = dMb / hp - dMb - k * (h / hp - y)) : dMrho < 0 := by
  have hp0 : 0 < hp := by linarith
  have h1 : dMb / hp ≤ dMb := div_le_self hdb hp1.le
  have h2 : y < h / hp := by rw [lt_div_iff₀ hp0]; linarith
  have h3 : 0 < k * (h / hp - y) := mul_pos hk (by linarith)
  linarith

/-- the coefficient 2 r a0 / G is positive. -/
theorem coeff_pos (r a0 G : ℝ) (hr : 0 < r) (ha : 0 < a0) (hG : 0 < G) : 0 < 2 * r * a0 / G := by positivity

/-- held relation (A1): a_c - g = S_x, held a_c = 0, g = -Phi_x, lock rho_x = -(m/K) S_x => rho_x = -(m/K) Phi_x. -/
theorem held_affine (K m Sx ρx Phix ac g : ℝ) (hb : ac - g = Sx) (hg : g = -Phix) (h0 : ac = 0)
    (hlock : ρx = -(m / K) * Sx) : ρx = -(m / K) * Phix := by
  have : Sx = Phix := by linarith
  rw [hlock, this]

/-- words: 0 IS A HELD STATE, 1 NOT A HELD STATE, 2 NOT DECIDED. -/
def heldWord (c1FailsEveryReached c2FailsMajority allPass : Bool) : Nat :=
  if c1FailsEveryReached || c2FailsMajority then 1 else if allPass then 0 else 2
theorem ushape_word : heldWord true false false = 1 := by decide

end FDP1A2
