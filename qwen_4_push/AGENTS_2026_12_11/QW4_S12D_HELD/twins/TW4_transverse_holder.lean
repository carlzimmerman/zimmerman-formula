/-
TW4 — MUTATED: a bare algebraic reaction with no action source counts as a
holding mechanism.

The mutation claims that a purely transverse reaction block supplies the clock
charge channel: `p^a R_ab` with `R` supported on the {1,2} indices is asserted
equal to `-(2 m h00 (k vz))` in the time equation.  That is false: the transverse
block lies in the kernel of the contraction (`transverse`-kernel check in the
lane's design script), so it contributes nothing, and the mutant would let a bare
algebraic solution pass the holding criterion with no stress that any action
member supplies.

Must exit non-zero with the error inside this file.
-/
import S12dCov

namespace QW4S12D

theorem tw4_transverse_holder (k m vz h00 σ : ℝ) (hk : k ≠ 0) (hm : m ≠ 0)
    (hvz : vz ≠ 0) (hh : h00 ≠ 0) :
    (∑ s, raised (waveCovector (k * vz) k) s *
      (fun i j => if i = 2 ∧ j = 2 then σ else 0) s 0) = -(2 * m * h00 * (k * vz)) := by
  have hker : (∑ s, raised (waveCovector (k * vz) k) s *
      (fun i j => if i = 2 ∧ j = 2 then σ else 0) s 0) = 0 := by
    simp [raised, etaSign, waveCovector, four, Fin.sum_univ_succ]
  rw [hker]
  have hzero : 2 * m * h00 * (k * vz) = 0 := by linarith
  have h1 : 2 * m * h00 = 0 := (mul_eq_zero.mp hzero).resolve_right (mul_ne_zero hk hvz)
  exact absurd ((mul_eq_zero.mp h1).resolve_left (mul_ne_zero two_ne_zero hm)) hh

end QW4S12D
