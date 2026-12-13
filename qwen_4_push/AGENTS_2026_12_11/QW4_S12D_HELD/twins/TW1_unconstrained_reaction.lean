/-
TW1 — MUTATED: the zero-reaction clause is dropped.

The mutation claims that the held system forces the lapse perturbation to vanish
for an UNCONSTRAINED reaction stress R, i.e. that the divergence constraint alone
(without R = 0) forces `h00 = 0`.  That is false: a reaction stress can supply the
clock charge channel exactly (design check D9 of the lane's `s12d_calc.py` exhibits
a held configuration with `h00 = 1` and a nonzero R satisfying the constraint).
The proof below is the lane's own proof of `stress_free_lapse_zero` with the
R = 0 hypothesis removed; it must fail.

Must exit non-zero with the error inside this file.
-/
import S12dCov

namespace QW4S12D

theorem tw1_lapse_zero_unconstrained (k m ρ vx vz : ℝ)
    (h00 h01 h02 h03 h11 h12 h13 h22 h23 h33 : ℝ) (R : Tensor)
    (hk : k ≠ 0) (hm : m ≠ 0) (hvz : vz ≠ 0)
    (h : HeldWith k m ρ vx vz (genTensor h00 h01 h02 h03 h11 h12 h13 h22 h23 h33) R) :
    h00 = 0 := by
  have hdiv := spine4_forcing k m ρ vx vz h00 h00 h01 h02 h03 h11 h12 h13 h22 h23 h33
    R (fun i j => h i j) 0
  simp only [mul_zero, zero_mul, add_zero, zero_add] at hdiv
  have hzero : 2 * m * h00 * (k * vz) = 0 := by linarith
  have h1 : 2 * m * h00 = 0 := (mul_eq_zero.mp hzero).resolve_right (mul_ne_zero hk hvz)
  exact (mul_eq_zero.mp h1).resolve_left (mul_ne_zero two_ne_zero hm)

end QW4S12D
