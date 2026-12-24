import LCC4_Lag
import LCC4_Theta
/-! The second change of the whole gravity part: Einstein, clock and Lambda. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC4
open LCC1 LCC2 LCC3

/-- the second change of the gravity part: Einstein, clock and Lambda -/
noncomputable def gravRS (lam Lam a p A C : ℝ) (b Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) (H : Tab) (K : Slopes) : ℝ :=
    H 0 0 * (-(A * Lam * a ^ 3) + 3 * Lam * C * a ^ 3 + bd 1 1 * p / 2 + bd 2 2 * p / 2 + bd 3 3 * p / 2 - 9 * C * p ^ 2 * a - 6 * Cd 0 * p * a ^ 2 + 9 * A * p ^ 2 * a - 9 * Cd 0 * lam * p * a ^ 2 + 3 * bd 1 1 * lam * p + 3 * bd 2 2 * lam * p + 3 * bd 3 3 * lam * p - 27 * C * lam * p ^ 2 * a / 2 + 27 * A * lam * p ^ 2 * a / 2)
    + H 0 1 * (-(2 * Lam * b 1 * a) + 2 * Ad 1 * p + 4 * Cd 1 * p + 6 * b 1 * p ^ 2 / a + 6 * Cd 1 * lam * p + 9 * b 1 * lam * p ^ 2 / a)
    + H 0 2 * (-(2 * Lam * b 2 * a) + 2 * Ad 2 * p + 4 * Cd 2 * p + 6 * b 2 * p ^ 2 / a + 6 * Cd 2 * lam * p + 9 * b 2 * lam * p ^ 2 / a)
    + H 0 3 * (-(2 * Lam * b 3 * a) + 2 * Ad 3 * p + 4 * Cd 3 * p + 6 * b 3 * p ^ 2 / a + 6 * Cd 3 * lam * p + 9 * b 3 * lam * p ^ 2 / a)
    + H 1 1 * (bd 1 1 * p / (2 * a ^ 2) - A * Lam * a - Lam * C * a - bd 2 2 * p / (2 * a ^ 2) - bd 3 3 * p / (2 * a ^ 2) + C * p ^ 2 / a + bd 2 2 * lam * p / a ^ 2 + bd 3 3 * lam * p / a ^ 2 - A * p ^ 2 / a - 5 * bd 1 1 * lam * p / a ^ 2 + 2 * Cd 0 * p + 3 * Cd 0 * lam * p - 3 * A * lam * p ^ 2 / (2 * a) + 3 * C * lam * p ^ 2 / (2 * a))
    + H 1 2 * (bd 1 2 * p / a ^ 2 + bd 2 1 * p / a ^ 2 - 6 * bd 1 2 * lam * p / a ^ 2 - 6 * bd 2 1 * lam * p / a ^ 2)
    + H 1 3 * (bd 1 3 * p / a ^ 2 + bd 3 1 * p / a ^ 2 - 6 * bd 1 3 * lam * p / a ^ 2 - 6 * bd 3 1 * lam * p / a ^ 2)
    + H 2 2 * (bd 2 2 * p / (2 * a ^ 2) - A * Lam * a - Lam * C * a - bd 1 1 * p / (2 * a ^ 2) - bd 3 3 * p / (2 * a ^ 2) + C * p ^ 2 / a + bd 1 1 * lam * p / a ^ 2 + bd 3 3 * lam * p / a ^ 2 - A * p ^ 2 / a - 5 * bd 2 2 * lam * p / a ^ 2 + 2 * Cd 0 * p + 3 * Cd 0 * lam * p - 3 * A * lam * p ^ 2 / (2 * a) + 3 * C * lam * p ^ 2 / (2 * a))
    + H 2 3 * (bd 2 3 * p / a ^ 2 + bd 3 2 * p / a ^ 2 - 6 * bd 2 3 * lam * p / a ^ 2 - 6 * bd 3 2 * lam * p / a ^ 2)
    + H 3 3 * (bd 3 3 * p / (2 * a ^ 2) - A * Lam * a - Lam * C * a - bd 1 1 * p / (2 * a ^ 2) - bd 2 2 * p / (2 * a ^ 2) + C * p ^ 2 / a + bd 1 1 * lam * p / a ^ 2 + bd 2 2 * lam * p / a ^ 2 - A * p ^ 2 / a - 5 * bd 3 3 * lam * p / a ^ 2 + 2 * Cd 0 * p + 3 * Cd 0 * lam * p - 3 * A * lam * p ^ 2 / (2 * a) + 3 * C * lam * p ^ 2 / (2 * a))
    + K 0 0 0 * (-(bd 1 1 * a / 2) - bd 2 2 * a / 2 - bd 3 3 * a / 2)
    + K 0 0 1 * (-(Ad 1 * a) + 3 * Cd 1 * a)
    + K 0 0 2 * (-(Ad 2 * a) + 3 * Cd 2 * a)
    + K 0 0 3 * (-(Ad 3 * a) + 3 * Cd 3 * a)
    + K 0 1 1 * (bd 2 2 / (2 * a) + bd 3 3 / (2 * a) - 2 * Cd 0 * a - bd 1 1 / (2 * a) + bd 1 1 * lam / a + bd 2 2 * lam / a + bd 3 3 * lam / a - 3 * Cd 0 * lam * a - 2 * C * p + 2 * A * p - 3 * C * lam * p + 3 * A * lam * p)
    + K 0 1 2 * (-(bd 1 2 / a) - bd 2 1 / a)
    + K 0 1 3 * (-(bd 1 3 / a) - bd 3 1 / a)
    + K 0 2 2 * (bd 1 1 / (2 * a) + bd 3 3 / (2 * a) - 2 * Cd 0 * a - bd 2 2 / (2 * a) + bd 1 1 * lam / a + bd 2 2 * lam / a + bd 3 3 * lam / a - 3 * Cd 0 * lam * a - 2 * C * p + 2 * A * p - 3 * C * lam * p + 3 * A * lam * p)
    + K 0 2 3 * (-(bd 2 3 / a) - bd 3 2 / a)
    + K 0 3 3 * (bd 1 1 / (2 * a) + bd 2 2 / (2 * a) - 2 * Cd 0 * a - bd 3 3 / (2 * a) + bd 1 1 * lam / a + bd 2 2 * lam / a + bd 3 3 * lam / a - 3 * Cd 0 * lam * a - 2 * C * p + 2 * A * p - 3 * C * lam * p + 3 * A * lam * p)
    + K 1 0 0 * (bd 0 1 * a / 2 - 2 * Cd 1 * a - b 1 * p)
    + K 1 0 1 * (Ad 0 * a + Cd 0 * a - 2 * bd 1 1 * lam / a - 2 * bd 2 2 * lam / a - 2 * bd 3 3 * lam / a + 6 * Cd 0 * lam * a + C * p - A * p - 6 * A * lam * p + 6 * C * lam * p)
    + K 1 0 2 * (bd 1 2 / a - bd 2 1 / a)
    + K 1 0 3 * (bd 1 3 / a - bd 3 1 / a)
    + K 1 1 1 * (bd 0 1 / (2 * a) - 3 * b 1 * lam * p / a ^ 2)
    + K 1 1 2 * (-(Ad 2 / a) - Cd 2 / a - b 2 * p / a ^ 2 - 6 * b 2 * lam * p / a ^ 2)
    + K 1 1 3 * (-(Ad 3 / a) - Cd 3 / a - b 3 * p / a ^ 2 - 6 * b 3 * lam * p / a ^ 2)
    + K 1 2 2 * (Ad 1 / a + Cd 1 / a + bd 0 1 / (2 * a) + b 1 * p / a ^ 2 + 3 * b 1 * lam * p / a ^ 2)
    + K 1 3 3 * (Ad 1 / a + Cd 1 / a + bd 0 1 / (2 * a) + b 1 * p / a ^ 2 + 3 * b 1 * lam * p / a ^ 2)
    + K 2 0 0 * (bd 0 2 * a / 2 - 2 * Cd 2 * a - b 2 * p)
    + K 2 0 1 * (bd 2 1 / a - bd 1 2 / a)
    + K 2 0 2 * (Ad 0 * a + Cd 0 * a - 2 * bd 1 1 * lam / a - 2 * bd 2 2 * lam / a - 2 * bd 3 3 * lam / a + 6 * Cd 0 * lam * a + C * p - A * p - 6 * A * lam * p + 6 * C * lam * p)
    + K 2 0 3 * (bd 2 3 / a - bd 3 2 / a)
    + K 2 1 1 * (Ad 2 / a + Cd 2 / a + bd 0 2 / (2 * a) + b 2 * p / a ^ 2 + 3 * b 2 * lam * p / a ^ 2)
    + K 2 1 2 * (-(Ad 1 / a) - Cd 1 / a - b 1 * p / a ^ 2 - 6 * b 1 * lam * p / a ^ 2)
    + K 2 2 2 * (bd 0 2 / (2 * a) - 3 * b 2 * lam * p / a ^ 2)
    + K 2 2 3 * (-(Ad 3 / a) - Cd 3 / a - b 3 * p / a ^ 2 - 6 * b 3 * lam * p / a ^ 2)
    + K 2 3 3 * (Ad 2 / a + Cd 2 / a + bd 0 2 / (2 * a) + b 2 * p / a ^ 2 + 3 * b 2 * lam * p / a ^ 2)
    + K 3 0 0 * (bd 0 3 * a / 2 - 2 * Cd 3 * a - b 3 * p)
    + K 3 0 1 * (bd 3 1 / a - bd 1 3 / a)
    + K 3 0 2 * (bd 3 2 / a - bd 2 3 / a)
    + K 3 0 3 * (Ad 0 * a + Cd 0 * a - 2 * bd 1 1 * lam / a - 2 * bd 2 2 * lam / a - 2 * bd 3 3 * lam / a + 6 * Cd 0 * lam * a + C * p - A * p - 6 * A * lam * p + 6 * C * lam * p)
    + K 3 1 1 * (Ad 3 / a + Cd 3 / a + bd 0 3 / (2 * a) + b 3 * p / a ^ 2 + 3 * b 3 * lam * p / a ^ 2)
    + K 3 1 3 * (-(Ad 1 / a) - Cd 1 / a - b 1 * p / a ^ 2 - 6 * b 1 * lam * p / a ^ 2)
    + K 3 2 2 * (Ad 3 / a + Cd 3 / a + bd 0 3 / (2 * a) + b 3 * p / a ^ 2 + 3 * b 3 * lam * p / a ^ 2)
    + K 3 2 3 * (-(Ad 2 / a) - Cd 2 / a - b 2 * p / a ^ 2 - 6 * b 2 * lam * p / a ^ 2)
    + K 3 3 3 * (bd 0 3 / (2 * a) - 3 * b 3 * lam * p / a ^ 2)

section
variable {a : ℝ} (ha : 0 < a) (p A C : ℝ) (b Ad Cd : Fin 4 → ℝ) (bd : Fin 4 → Fin 4 → ℝ) {H : Tab} {K : Slopes} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i)
include ha hH hK

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 100000 in
lemma grav_jet (lam Lam : ℝ) : ∃ x y z, Jet (fun r s => Lag (met a (rp a A C b) H r s) (slo a p (rk a p C Ad Cd bd) K r s)
      - lam * (vol (met a (rp a A C b) H r s) * Theta (met a (rp a A C b) H r s) (slo a p (rk a p C Ad Cd bd) K r s) ^ 2) - 2 * Lam * vol (met a (rp a A C b) H r s))
    x y z (gravRS lam Lam a p A C b Ad Cd bd H K) := by
  obtain ⟨x, y, z, J⟩ := lag_jet ha p A C b Ad Cd bd hH hK
  have T := theta_jet ha p A C b Ad Cd bd hH hK
  have V := vol_jet ha (rp a A C b) H
  refine ⟨_, _, _, (((J.sub ((V.mul (T.mul T)).scale lam)).sub (V.scale (2 * Lam))).vals rfl rfl rfl ?_).same fun r s => by ring⟩
  simp only [Fin.sum_univ_four]
  simp [gravRS, lagRS, thRS, thA, rp, rk, ev, hH 1 0, hH 2 0, hH 3 0, hH 2 1, hH 3 1, hH 3 2]
  field_simp; ring
end

end LCC4
