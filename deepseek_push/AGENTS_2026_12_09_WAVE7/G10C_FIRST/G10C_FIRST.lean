/-
G10C_FIRST -- the self-gravity band-pass arithmetic, certified.

The band-pass is  S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)].  Writing
u = q^n, a = q1^n, b = q2^n, it is  T(a,b,u) = u/(a+u) * b/(b+u).

This file proves, for positive reals:
  (1) 0 < T < 1 (T is a fraction between the two factors);
  (2) the exact difference identity
        T(v) - T(u) = b (v-u)(ab-uv) / [(a+u)(a+v)(b+u)(b+v)],
      hence T is strictly increasing on (0, sqrt(ab)) and strictly decreasing on
      (sqrt(ab), inf): the band-pass is a window with a single peak;
  (3) the two edges have the SAME height, T(a) = T(b) = b/(2(a+b));
  (4) the suppression arithmetic: 9u < a  =>  T < 1/10  (low tail), and
      9b < u  =>  T < 1/10  (high tail); i.e. the "10 % suppressed" region is
      q < q1/9^(1/n) or q > q2*9^(1/n);
  (5) the concrete evaluation that refutes the brief's trial values at the
      record's own q: with (q1,q2,n) = (4/25, 4, 8), q_105 = 173/100 and
      q_faint = 259/100,  T > 99/100 and T > 9/10 -- both samples get the FULL
      boost, so the brief's illustrative band-pass separates nothing.

What this file does NOT do: it does not check the data, the q values, or the
physics of the screen.  The q values 173/100 and 259/100 are copied from
x = q_E in q_table.csv (the lane's computed medians); the piece that is a
*result* -- the arithmetic of the product form and the refutation of the
brief's trial numbers -- is proved.  A green build means the algebra is right,
not that the band-pass is the physics.

No gate word changes.  kappa = 1/2 and 5.41 are FITTED.  Zero proof-term sorry;
the axiom audit is at the foot of the file.
-/

import Mathlib

namespace G10CFirst

/-- The band-pass in the variables u = q^n, a = q1^n, b = q2^n. -/
noncomputable def T (a b u : ℝ) : ℝ := u / (a + u) * (b / (b + u))

/-- T is positive when a, b, u are. -/
theorem T_pos (a b u : ℝ) (ha : 0 < a) (hb : 0 < b) (hu : 0 < u) : 0 < T a b u := by
  unfold T
  positivity

/-- T is below one: a product of two fractions in (0,1). -/
theorem T_lt_one (a b u : ℝ) (ha : 0 < a) (hb : 0 < b) (hu : 0 < u) : T a b u < 1 := by
  unfold T
  have hx : u / (a + u) < 1 := by
    rw [div_lt_one (by positivity)]; linarith
  have hy : b / (b + u) ≤ 1 := by
    rw [div_le_one (by positivity)]; linarith
  have hyp : 0 < b / (b + u) := by positivity
  calc u / (a + u) * (b / (b + u)) < 1 * (b / (b + u)) := by
        exact mul_lt_mul_of_pos_right hx hyp
    _ ≤ 1 * 1 := by
        exact mul_le_mul_of_nonneg_left hy zero_le_one
    _ = 1 := by ring

/-- The exact difference identity.  This is the arithmetic core: the sign of
    T(v) - T(u) is the sign of (v-u)(ab-uv) when a,b,u,v > 0. -/
theorem T_sub (a b u v : ℝ) (ha : 0 < a) (hb : 0 < b) (hu : 0 < u) (hv : 0 < v) :
    T a b v - T a b u =
      b * (v - u) * (a * b - u * v) / ((a + u) * (a + v) * (b + u) * (b + v)) := by
  have hau : a + u ≠ 0 := by positivity
  have hav : a + v ≠ 0 := by positivity
  have hbu : b + u ≠ 0 := by positivity
  have hbv : b + v ≠ 0 := by positivity
  unfold T
  field_simp
  ring

/-- T is strictly increasing below the peak u = sqrt(ab). -/
theorem T_strictMonoOn (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    StrictMonoOn (T a b) (Set.Ioo 0 (Real.sqrt (a * b))) := by
  intro u hu v hv huv
  have hu0 : 0 < u := hu.1
  have hv0 : 0 < v := hv.1
  have hsq : Real.sqrt (a * b) * Real.sqrt (a * b) = a * b := by
    rw [← sq]; exact Real.sq_sqrt (by positivity)
  have hprod : u * v < a * b := by
    have h1 : u * v < Real.sqrt (a * b) * Real.sqrt (a * b) :=
      mul_lt_mul hu.2 hv.2.le hv0 (Real.sqrt_nonneg _)
    linarith
  have hpos : 0 < T a b v - T a b u := by
    rw [T_sub a b u v ha hb hu0 hv0]
    have h2 : 0 < v - u := by linarith
    have h3 : 0 < a * b - u * v := by linarith
    exact div_pos (by positivity) (by positivity)
  linarith

/-- T is strictly decreasing above the peak u = sqrt(ab). -/
theorem T_strictAntiOn (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    StrictAntiOn (T a b) (Set.Ioi (Real.sqrt (a * b))) := by
  intro u hu v hv huv
  have hs : 0 < Real.sqrt (a * b) := Real.sqrt_pos.2 (by positivity)
  have hu0 : 0 < u := lt_trans hs hu
  have hv0 : 0 < v := lt_trans hs hv
  have hsq : Real.sqrt (a * b) * Real.sqrt (a * b) = a * b := by
    rw [← sq]; exact Real.sq_sqrt (by positivity)
  have hprod : a * b < u * v := by
    have h1 : Real.sqrt (a * b) * Real.sqrt (a * b) < u * v :=
      mul_lt_mul hu (le_of_lt hv) hs hu0.le
    linarith
  have hneg : T a b v - T a b u < 0 := by
    rw [T_sub a b u v ha hb hu0 hv0]
    have h2 : 0 < v - u := by linarith
    have h3 : a * b - u * v < 0 := by linarith
    exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg (mul_pos hb h2) h3) (by positivity)
  linarith

/-- The two edges have the same height: T(q1) = T(q2) = b/(2(a+b)). -/
theorem T_at_a (a b : ℝ) (ha : 0 < a) (hb : 0 < b) : T a b a = b / (2 * (a + b)) := by
  have h : a + a ≠ 0 := by positivity
  unfold T
  field_simp
  ring

theorem T_at_b (a b : ℝ) (ha : 0 < a) (hb : 0 < b) : T a b b = b / (2 * (a + b)) := by
  have h : b + b ≠ 0 := by positivity
  unfold T
  field_simp
  ring

/-- The low-tail suppression bound: 9u < a  =>  T < 1/10. -/
theorem T_lt_tenth_of_low (a b u : ℝ) (ha : 0 < a) (hb : 0 < b) (hu : 0 < u)
    (h : 9 * u < a) : T a b u < 1 / 10 := by
  unfold T
  have h1 : u / (a + u) < 1 / 10 := by
    rw [div_lt_iff₀ (by positivity : (0 : ℝ) < a + u)]
    nlinarith
  have h2 : b / (b + u) < 1 := by
    rw [div_lt_one (by positivity)]; linarith
  have h2p : 0 < b / (b + u) := by positivity
  calc u / (a + u) * (b / (b + u)) < (1 / 10) * (b / (b + u)) := by
        exact mul_lt_mul_of_pos_right h1 h2p
    _ < (1 / 10) * 1 := by
        exact mul_lt_mul_of_pos_left h2 (by norm_num)
    _ = 1 / 10 := by ring

/-- The high-tail suppression bound: 9b < u  =>  T < 1/10. -/
theorem T_lt_tenth_of_high (a b u : ℝ) (ha : 0 < a) (hb : 0 < b) (hu : 0 < u)
    (h : 9 * b < u) : T a b u < 1 / 10 := by
  unfold T
  have h1 : u / (a + u) < 1 := by
    rw [div_lt_one (by positivity)]; linarith
  have h2 : b / (b + u) < 1 / 10 := by
    rw [div_lt_iff₀ (by positivity : (0 : ℝ) < b + u)]
    nlinarith
  have h1p : 0 < u / (a + u) := by positivity
  calc u / (a + u) * (b / (b + u)) < u / (a + u) * (1 / 10) := by
        exact mul_lt_mul_of_pos_left h2 h1p
    _ < 1 * (1 / 10) := by
        exact mul_lt_mul_of_pos_right h1 (by norm_num)
    _ = 1 / 10 := by ring

/-- The brief's trial values at the record's own 105 median q = 173/100:
    (q1,q2,n) = (4/25, 4, 8) gives the 105 MORE than 99/100 -- the full boost,
    not the zero the hypothesis needs. -/
theorem brief_trial_105_full_boost :
    (99 / 100 : ℝ) < T ((4 / 25) ^ 8) (4 ^ 8) ((173 / 100) ^ 8) := by
  unfold T
  norm_num

/-- The same trial values at the record's own faint-quartile median q = 259/100
    give more than 9/10 -- also the full boost, so the trial band-pass does not
    separate the two samples. -/
theorem brief_trial_faint_full_boost :
    (9 / 10 : ℝ) < T ((4 / 25) ^ 8) (4 ^ 8) ((259 / 100) ^ 8) := by
  unfold T
  norm_num

/-- The conditional four-word arithmetic: if a row sits on the low tail
    (9 q^n < q1^n) then its boost fraction is below 1/10; if it sits on the
    high tail (9 q2^n < q^n) the same holds.  These are the only two ways a
    band-pass can give a row S ~ 0, and both are strict inequalities on q
    alone -- the arithmetic the lane's window count uses. -/
theorem bandpass_suppressed_low (q q1 q2 : ℝ) (n : ℕ) (hq1 : 0 < q1) (hq2 : 0 < q2)
    (hq : 0 < q) (_hn : 0 < n) (h : 9 * q ^ n < q1 ^ n) :
    T (q1 ^ n) (q2 ^ n) (q ^ n) < 1 / 10 :=
  T_lt_tenth_of_low (q1 ^ n) (q2 ^ n) (q ^ n) (pow_pos hq1 n) (pow_pos hq2 n) (pow_pos hq n) h

theorem bandpass_suppressed_high (q q1 q2 : ℝ) (n : ℕ) (hq1 : 0 < q1) (hq2 : 0 < q2)
    (hq : 0 < q) (_hn : 0 < n) (h : 9 * q2 ^ n < q ^ n) :
    T (q1 ^ n) (q2 ^ n) (q ^ n) < 1 / 10 :=
  T_lt_tenth_of_high (q1 ^ n) (q2 ^ n) (q ^ n) (pow_pos hq1 n) (pow_pos hq2 n) (pow_pos hq n) h

end G10CFirst

#print axioms G10CFirst.T_pos
#print axioms G10CFirst.T_lt_one
#print axioms G10CFirst.T_sub
#print axioms G10CFirst.T_strictMonoOn
#print axioms G10CFirst.T_strictAntiOn
#print axioms G10CFirst.T_at_a
#print axioms G10CFirst.T_at_b
#print axioms G10CFirst.T_lt_tenth_of_low
#print axioms G10CFirst.T_lt_tenth_of_high
#print axioms G10CFirst.brief_trial_105_full_boost
#print axioms G10CFirst.brief_trial_faint_full_boost
#print axioms G10CFirst.bandpass_suppressed_low
#print axioms G10CFirst.bandpass_suppressed_high
