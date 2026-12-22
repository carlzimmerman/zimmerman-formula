import Mathlib

/-!
# CLF5: how the edge of the clock's halo, its charge and the stiffness are tied together

Units: masses in the ordinary mass `M_b`, lengths in `r_M = sqrt(G M_b/a0)`, pulls in `a0`. `X` the charge, `c` the stiffness mass (the part of the charge that the stiffness turns into a source of the law), `t = (R/r_M)^2` the edge squared.
At the edge the total is `1 + X`, so the pull is `y = (1 + X)/t`, and the held clock obeys the law on `1 + c`: `y^2/(1 + y) = (1 + c)/t`.
Lean certifies that the conclusions follow from the premises, not that nature uses form B.

1. `edge`: the edge is `t = (1 + X)(X - c)/(1 + c)`. 2. `edge_soft`: with no stiffness mass it is `X (1 + X)`. 3. `shrinks`: more stiffness mass, smaller halo at the same charge. 4. `spare_charge`: the stiffness mass is always less than the charge.
5. `more_pull`: the law's pull grows with its source, so a stiffness mass only adds pull. 6. `stiff_mass`: if the clock's potential falls outward, the stiffness mass inside `R` is at least `mu^2 |Xi(R)| R^3/3` (over `G`). 7. `joint`: two scores that add in squares are ruled out together as soon as one of them reaches the line.
-/

open Real MeasureTheory intervalIntegral Set

namespace CLF5

noncomputable def law (n : ℝ) : ℝ := n / 2 + sqrt (n ^ 2 / 4 + n)

theorem edge {X c t : ℝ} (hX : 0 < X) (hc : 0 ≤ c) (ht : 0 < t)
    (h : ((1 + X) / t) ^ 2 / (1 + (1 + X) / t) = (1 + c) / t) : t = (1 + X) * (X - c) / (1 + c) := by
  have h1 : (0 : ℝ) < 1 + X := by linarith
  have h2 : (0 : ℝ) < 1 + c := by linarith
  have h3 : (0 : ℝ) < t + (1 + X) := by linarith
  have e : ((1 + X) / t) ^ 2 / (1 + (1 + X) / t) = (1 + X) ^ 2 / (t * (t + (1 + X))) := by
    field_simp
  rw [e, div_eq_div_iff (by positivity) ht.ne'] at h
  have k : (1 + X) ^ 2 = (1 + c) * (t + (1 + X)) := by
    have : t * ((1 + X) ^ 2 - (1 + c) * (t + (1 + X))) = 0 := by linarith
    rcases mul_eq_zero.1 this with q | q
    · exact absurd q ht.ne'
    · linarith
  rw [eq_div_iff h2.ne']
  linarith

theorem edge_soft {X t : ℝ} (hX : 0 < X) (ht : 0 < t)
    (h : ((1 + X) / t) ^ 2 / (1 + (1 + X) / t) = (1 + 0) / t) : t = X * (1 + X) := by
  have := edge hX le_rfl ht h
  rw [this]
  ring

theorem shrinks {X c d : ℝ} (hX : 0 < X) (hc : 0 ≤ c) (hd : c < d) :
    (1 + X) * (X - d) / (1 + d) < (1 + X) * (X - c) / (1 + c) := by
  have h1 : (0 : ℝ) < 1 + c := by linarith
  have h2 : (0 : ℝ) < 1 + d := by linarith
  rw [div_lt_div_iff₀ h2 h1]
  have : 0 < (1 + X) * (1 + X) * (d - c) := by
    have : 0 < d - c := by linarith
    positivity
  nlinarith

theorem spare_charge {X c t : ℝ} (hX : 0 < X) (hc : 0 ≤ c) (ht : 0 < t)
    (h : ((1 + X) / t) ^ 2 / (1 + (1 + X) / t) = (1 + c) / t) : c < X := by
  have e := edge hX hc ht h
  have h1 : (0 : ℝ) < 1 + X := by linarith
  have h2 : (0 : ℝ) < 1 + c := by linarith
  by_contra q
  have : (1 + X) * (X - c) / (1 + c) ≤ 0 :=
    div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos h1.le (by linarith)) h2.le
  linarith

theorem more_pull {m n : ℝ} (hm : 0 ≤ m) (h : m ≤ n) : law m ≤ law n := by
  unfold law
  have : sqrt (m ^ 2 / 4 + m) ≤ sqrt (n ^ 2 / 4 + n) := by
    apply sqrt_le_sqrt
    nlinarith
  linarith

theorem stiff_mass {f : ℝ → ℝ} {R k : ℝ} (hR : 0 ≤ R) (hf : AntitoneOn f (Icc 0 R)) (hk : 0 ≤ k) :
    k * (f R * R ^ 3 / 3) ≤ k * ∫ r in (0 : ℝ)..R, f r * r ^ 2 := by
  apply mul_le_mul_of_nonneg_left _ hk
  have i1 : IntervalIntegrable f volume 0 R := by
    apply AntitoneOn.intervalIntegrable
    rwa [uIcc_of_le hR]
  have i2 : IntervalIntegrable (fun r => f r * r ^ 2) volume 0 R :=
    i1.mul_continuousOn (by fun_prop)
  have i3 : IntervalIntegrable (fun r : ℝ => f R * r ^ 2) volume 0 R := by
    apply Continuous.intervalIntegrable
    fun_prop
  have e : ∫ r in (0 : ℝ)..R, f R * r ^ 2 = f R * R ^ 3 / 3 := by
    rw [intervalIntegral.integral_const_mul, integral_pow]
    norm_num
    ring
  rw [← e]
  apply intervalIntegral.integral_mono_on hR i3 i2
  intro r hr
  exact mul_le_mul_of_nonneg_right (hf hr ⟨hR, le_rfl⟩ hr.2) (sq_nonneg r)

theorem joint {a b L : ℝ} (hL : 0 ≤ L) (ha : L ≤ a) : L ≤ sqrt (a ^ 2 + b ^ 2) := by
  apply le_sqrt_of_sq_le
  nlinarith [sq_nonneg b]

end CLF5

#print axioms CLF5.edge
#print axioms CLF5.edge_soft
#print axioms CLF5.shrinks
#print axioms CLF5.spare_charge
#print axioms CLF5.more_pull
#print axioms CLF5.stiff_mass
#print axioms CLF5.joint
