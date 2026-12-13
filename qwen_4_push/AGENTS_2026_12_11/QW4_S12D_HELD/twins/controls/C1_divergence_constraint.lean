/-
C1 — CONTROL for TW1.  The unmutated statement: the divergence constraint WITH the
zero-reaction clause forces the lapse perturbation to vanish.  Must compile.
-/
import S12dCov

namespace QW4S12D

theorem c1_divergence_constraint_zero_reaction (k m ρ vx vz : ℝ)
    (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ)
    (hk : k ≠ 0) (hm : m ≠ 0) (hvz : vz ≠ 0)
    (h : Held k m ρ vx vz (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33)) :
    h00 = 0 :=
  stress_free_lapse_zero k m ρ vx vz h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 hk hm hvz h

theorem c1_reaction_divergence (p : Covector) (u : Covector) (ρ m h00 : ℝ)
    (h00' h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) (R : Tensor)
    (hheld : ∀ i j, einstein2 p (genTensor h00' h01 h02 h03 h11 h12 h13 h22 h23 h33) i j =
      ρ * u i * u j + (if i = 0 ∧ j = 0 then 2 * m * h00 else 0) + R i j)
    (jj : Fin 4) :
    (∑ s, raised p s * R s jj) =
      -(ρ * (∑ s, raised p s * u s) * u jj
        + (if jj = 0 then 2 * m * h00 * raised p 0 else 0)) :=
  reaction_divergence_general p u ρ m h00 h00' h01 h02 h03 h11 h12 h13 h22 h23 h33 R hheld jj

end QW4S12D
