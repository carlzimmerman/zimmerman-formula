import Mathlib

namespace DBITwoGates

/- KR1.bg: x = K'(Q)/(2μ²), r = √(1+λx²), Q = 1+x/r.
   e is the physical homogeneous energy divided by its fixed positive 2μ².
   massSq is the squared response mass μ²Q²r³, in inverse square Mpc. -/
noncomputable def r (L x : ℝ) := Real.sqrt (1+L*x^2)
noncomputable def a (L x : ℝ) := Real.sqrt (L+1/x^2)
noncomputable def e (L x : ℝ) := x + x^2/(1+r L x)
noncomputable def massSq (m L x : ℝ) := m^2*(r L x + x)^2*r L x

private theorem hr_pos (L x : ℝ) (hL : 0 ≤ L) : 0 < r L x := by
  unfold r; positivity

/-- Identities with KR1.bg's QI−K energy and Q²K''/2 response mass. -/
theorem native_shapes (m L x : ℝ) (hL : 0 ≤ L) :
    x*(1+x/r L x) - x^2/(r L x*(r L x+1)) = e L x ∧
    m^2*(1+x/r L x)^2*(r L x)^3 = massSq m L x := by
  have hr := hr_pos L x hL
  unfold e massSq
  constructor
  all_goals field_simp
  all_goals ring

private theorem ha_pos (L x : ℝ) (hL : 0 ≤ L) (hx : 0 < x) : 0 < a L x := by
  unfold a; positivity

private theorem r_eq (L x : ℝ) (hL : 0 ≤ L) (hx : 0 < x) :
    r L x = x*a L x := by
  apply (sq_eq_sq₀ (hr_pos _ _ hL).le (mul_pos hx (ha_pos _ _ hL hx)).le).1
  unfold r a
  rw [mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]
  field_simp; ring

private theorem r_order (L s t : ℝ) (hL : 0 ≤ L) (hs : 0 < s) (hst : s ≤ t) :
    r L s ≤ r L t := by
  unfold r; gcongr

private theorem a_order (L s t : ℝ) (_hL : 0 ≤ L) (hs : 0 < s) (hst : s ≤ t) :
    a L t ≤ a L s := by
  unfold a
  apply Real.sqrt_le_sqrt
  apply add_le_add_right
  apply one_div_le_one_div_of_le (sq_pos_of_pos hs)
  gcongr

private theorem energy_rewrite (L x : ℝ) (hL : 0 ≤ L) (hx : 0 < x) :
    e L x = x + x/(1/x+a L x) := by
  unfold e
  rw [r_eq _ _ hL hx]
  have h := ha_pos _ _ hL hx
  field_simp

private theorem energy_order (L s t : ℝ) (hL : 0 ≤ L) (hs : 0 < s) (hst : s ≤ t) :
    e L s ≤ e L t := by
  have ht := hs.trans_le hst
  have h1 := one_div_le_one_div_of_le hs hst
  have h2 := a_order _ _ _ hL hs hst
  have h3 : 0 < 1/t+a L t := add_pos (by positivity) (ha_pos _ _ hL ht)
  rw [energy_rewrite _ _ hL hs, energy_rewrite _ _ hL ht]
  exact add_le_add hst (div_le_div₀ ht.le hst h3 (add_le_add h1 h2))

private theorem energy_rescale (L x : ℝ) (hL : 0 ≤ L) (hx : 0 < x) :
    e L (12.241323*x) ≤ (12.241323 : ℝ)^2*e L x := by
  have hh := r_order L x (12.241323*x) hL hx (by linarith)
  have hr := hr_pos L x hL
  have ht := hr_pos L (12.241323*x) hL
  have h : x^2/(1+r L (12.241323*x)) ≤ x^2/(1+r L x) :=
    div_le_div_of_nonneg_left (sq_nonneg x) (by linarith) (by linarith)
  unfold e
  calc
    _ = 12.241323*x + (12.241323 : ℝ)^2*(x^2/(1+r L (12.241323*x))) := by ring
    _ ≤ (12.241323 : ℝ)^2*(x + x^2/(1+r L x)) := by linarith

private theorem mass_order (m L s t : ℝ) (hL : 0 ≤ L) (hs : 0 < s) (hst : s ≤ t) :
    massSq m L s ≤ massSq m L t := by
  have hr := r_order L s t hL hs hst
  have hpos := hr_pos L s hL
  unfold massSq
  gcongr

private theorem mass_rewrite (m L x : ℝ) (hL : 0 ≤ L) (hx : 0 < x) :
    massSq m L x = x^3*(m^2*(a L x + 1)^2*a L x) := by
  unfold massSq; rw [r_eq _ _ hL hx]; ring

private theorem cubic_scaling (m L x : ℝ) (hL : 0 ≤ L) (hx : 0 < x) :
    (12.241323/64 : ℝ)^3*massSq m L (64*x) ≤ massSq m L (12.241323*x) := by
  have hscale : 0 < 12.241323*x := by positivity
  have h64 : 0 < 64*x := by positivity
  have ho := a_order L (12.241323*x) (64*x) hL hscale (by linarith)
  have hp := ha_pos L (64*x) hL h64
  rw [mass_rewrite _ _ _ hL h64, mass_rewrite _ _ _ hL hscale]
  calc
    _ = (12.241323*x)^3*(m^2*(a L (64*x)+1)^2*a L (64*x)) := by ring
    _ ≤ _ := by gcongr

/-- Under the native R2 and exact GC density matching, the Jeans length must
fall below the native noncapture threshold, without a recombination assumption. -/
theorem two_gate_obstruction (m L x y : ℝ) (hL : 0 ≤ L) (hx : 0 < x) (hy : 0 < y)
    (hgrowth : 630.957 ≤ Real.sqrt (massSq m L (64*x)))
    (hturn : e L y = (5.55 : ℝ)*27*e L x) :
    52.7803 < Real.sqrt (massSq m L y) ∧ 2*Real.pi/Real.sqrt (massSq m L y) < 0.119045 := by
  have he : 0 < e L x := by
    unfold e; have := hr_pos L x hL; positivity
  have hxy : 12.241323*x ≤ y := by
    by_contra! h
    have h1 := energy_order L y (12.241323*x) hL hy h.le
    have h2 := energy_rescale L x hL hx
    linarith
  have hM := (cubic_scaling m L x hL hx).trans (mass_order m L _ _ hL (by positivity) hxy)
  have h0 (z : ℝ) : 0 ≤ massSq m L z := by
    unfold massSq; have := hr_pos L z hL; positivity
  have h3 := (sq_le_sq₀ (by norm_num : (0:ℝ) ≤ 630.957) (Real.sqrt_nonneg _)).2 hgrowth
  rw [Real.sq_sqrt (h0 _)] at h3
  have hmass : 52.7803 < Real.sqrt (massSq m L y) := by
    apply (Real.lt_sqrt (by norm_num)).2
    linarith
  refine ⟨hmass,(div_lt_iff₀ (by linarith)).2 ?_⟩
  linarith [Real.pi_lt_d6]

#print axioms native_shapes
#print axioms two_gate_obstruction

end DBITwoGates
