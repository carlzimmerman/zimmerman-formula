/-
C3 — CONTROL for TW3.  The unmutated statements: the subluminal slow window is
excluded in the sector exactly as proved, and the superluminal branch has no real
root.  The boundary case `vz^2 = 1` is outside the witness theorem's hypotheses
(`vz^2 != 1`) and outside the frozen slow window; the boundary solution that does
exist is at `vz^2 = 1/2` (`sector_hyp_witness`).  Must compile.
-/
import S12dCov

namespace QW4S12D

theorem c3_slow_window_excluded (k m ρ vx vz a b c d : ℝ)
    (hk : k ≠ 0) (hm : m ≠ 0) (hρ : ρ ≠ 0) (hvz : vz ≠ 0) (hslow : 2 * vz ^ 2 < 1) :
    ¬ Held k m ρ vx vz (genTensor a b 0 0 c 0 0 d 0 d) :=
  no_sector_slow k m ρ vx vz a b c d hk hm hρ hvz hslow

theorem c3_superluminal_no_root (vx vz : ℝ) (hvz : 1 < vz ^ 2) :
    vx ^ 2 ≠ (2 * vz ^ 2 - 1) * (1 - vz ^ 2) :=
  sector_relation_no_root_superluminal vx vz hvz

/-- The boundary `vz^2 = 1/2` with `vx = 0` is a genuine held solution in the
sector: the boundary case is handled, not silently excluded. -/
theorem c3_boundary_solution (k m ρ : ℝ) (hk : k ≠ 0) (hd : (Real.sqrt (1 / 2)) ^ 2 = 1 / 2) :
    Held k m ρ 0 (Real.sqrt (1 / 2))
      (genTensor 0 0 0 0 (ρ / (2 * k ^ 2)) 0 0 (ρ / (2 * k ^ 2)) 0 (ρ / (2 * k ^ 2))) :=
  sector_hyp_witness k m ρ (Real.sqrt (1 / 2)) hk hd

end QW4S12D
