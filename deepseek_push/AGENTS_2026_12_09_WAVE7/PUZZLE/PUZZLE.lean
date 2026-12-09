/-
PUZZLE.lean -- the algebraic certificate for the wave-7 unification candidate.

SCOPE.  This file certifies the ALGEBRA of two claims, and nothing else:

  (A) the band-pass  S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]  (0 < q1 < q2, n > 0)
      is positive, below one, symmetric at its two edges, and SINGLE-PEAKED:
      if q_a < q_b < q_c and S(q_a) > S(q_b), then S(q_b) > S(q_c).
      Consequently no band-pass can produce a VALLEY -- a middle q with less
      screen than both a lower and a higher q.  The two numeric instances at the
      end use the committed representative values q(WB)=0.113 (the mean of the
      0.101-0.125 bracket), q(Pal4)=0.234, q(105)=1.728, q(SPARC faint)=2.588
      (SELFGRAV, 2026-12-09).  The theorem is CONDITIONAL on those q values: it
      certifies the arithmetic, not that the q's are the right physical variables
      and not that the screen is a law of nature.

  (B) the charge core: for a current J^mu = n u^mu in an FRW background,
      n' + 3Hn = 0 and n_b' + 3Hn_b = 0 imply d/dt(n/n_b) = 0 and
      d/dt(n a^3) = 0.  The charge per baryon is a first integral; its value 5.41
      is the integration constant (a boundary condition at the third caustic),
      not a derived number.  This is the algebraic core of grad_mu J^mu = 0,
      not the full covariant PDE.

What is NOT certified: that the band-pass is derived from the modulus mass, the
5.41 share or the action's scales (it is not -- see REPORT.md), that the
Newtonian wide-binary limit follows from the field equations (it does not -- it
is imposed by the interpolation/screen), or that the screen fits the data.  The
file is a certificate of consistency and of one impossibility, not of a theory.

Compile: lake env lean PUZZLE.lean  (Lean 4.34.0-rc2, cached Mathlib).
Axioms: #print axioms below; allowed set {propext, Classical.choice, Quot.sound}.
-/
import Mathlib

noncomputable section

/-- The band-pass core, with a = q1^n, b = q2^n, x = q^n. -/
noncomputable def bp (a b x : ℝ) : ℝ := (x / (a + x)) * (b / (b + x))

/-- The band-pass in the physical variable q. -/
noncomputable def bandpass (q1 q2 : ℝ) (n : ℕ) (q : ℝ) : ℝ :=
  (q ^ n / (q1 ^ n + q ^ n)) * (q2 ^ n / (q2 ^ n + q ^ n))

lemma bandpass_eq_bp (q1 q2 : ℝ) (n : ℕ) (q : ℝ) :
    bandpass q1 q2 n q = bp (q1 ^ n) (q2 ^ n) (q ^ n) := by
  unfold bandpass bp
  rfl

/-- 0 < S(q). -/
theorem bandpass_pos (q1 q2 : ℝ) (n : ℕ) (q : ℝ)
    (hq1 : 0 < q1) (hq2 : 0 < q2) (hq : 0 < q) : 0 < bandpass q1 q2 n q := by
  rw [bandpass_eq_bp]
  unfold bp
  apply mul_pos
  · exact div_pos (pow_pos hq n) (by positivity)
  · exact div_pos (pow_pos hq2 n) (by positivity)

/-- S(q) < 1. -/
theorem bandpass_lt_one (q1 q2 : ℝ) (n : ℕ) (q : ℝ)
    (hq1 : 0 < q1) (hq2 : 0 < q2) (hq : 0 < q) : bandpass q1 q2 n q < 1 := by
  rw [bandpass_eq_bp]
  unfold bp
  have h1 : q ^ n / (q1 ^ n + q ^ n) < 1 := by
    rw [div_lt_one (by positivity)]
    linarith [pow_pos hq1 n]
  have h2 : q2 ^ n / (q2 ^ n + q ^ n) < 1 := by
    rw [div_lt_one (by positivity)]
    linarith [pow_pos hq n]
  have h1p : 0 < q ^ n / (q1 ^ n + q ^ n) := div_pos (pow_pos hq n) (by positivity)
  have h2p : 0 < q2 ^ n / (q2 ^ n + q ^ n) := div_pos (pow_pos hq2 n) (by positivity)
  nlinarith [mul_pos h1p h2p]

/-- S(q1) = S(q2): the two edges carry the same value. -/
theorem bandpass_sym (q1 q2 : ℝ) (n : ℕ)
    (_hq1 : 0 < q1) (_hq2 : 0 < q2) :
    bandpass q1 q2 n q1 = bandpass q1 q2 n q2 := by
  unfold bandpass
  field_simp
  ring

/-- The difference identity behind the single-peak property. -/
lemma bp_diff (a b x1 x2 : ℝ) (ha : 0 < a) (hb : 0 < b) (hx1 : 0 < x1) (hx2 : 0 < x2) :
    bp a b x2 - bp a b x1
      = b * (x2 - x1) * (a * b - x1 * x2) / ((a + x1) * (a + x2) * (b + x1) * (b + x2)) := by
  unfold bp
  field_simp
  ring

/-- SINGLE CROSSING.  If a lower x already has more screen than a middle x, the
    middle has more than any higher x.  A band-pass has a peak, never a valley. -/
lemma bp_single_crossing (a b x1 x2 x3 : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hx1 : 0 < x1) (hx2 : 0 < x2) (hx3 : 0 < x3)
    (h12 : x1 < x2) (h23 : x2 < x3) (hS : bp a b x1 > bp a b x2) :
    bp a b x2 > bp a b x3 := by
  have hden1 : 0 < (a + x1) * (a + x2) * (b + x1) * (b + x2) := by positivity
  have hdiff1 : bp a b x2 - bp a b x1 < 0 := by linarith
  rw [bp_diff a b x1 x2 ha hb hx1 hx2] at hdiff1
  have hnum1 : b * (x2 - x1) * (a * b - x1 * x2) < 0 := by
    by_contra h
    have hle : 0 ≤ b * (x2 - x1) * (a * b - x1 * x2) := le_of_not_gt h
    have hnn : 0 ≤ b * (x2 - x1) * (a * b - x1 * x2) /
        ((a + x1) * (a + x2) * (b + x1) * (b + x2)) :=
      div_nonneg hle (le_of_lt hden1)
    linarith
  have hbpos : 0 < b := hb
  have hdx : 0 < x2 - x1 := by linarith
  have hprod : 0 < b * (x2 - x1) := mul_pos hbpos hdx
  have hcross : a * b - x1 * x2 < 0 := by
    by_contra h
    have hle : 0 ≤ a * b - x1 * x2 := le_of_not_gt h
    have hz : 0 ≤ b * (x2 - x1) * (a * b - x1 * x2) := mul_nonneg (le_of_lt hprod) hle
    linarith
  have hab : a * b < x1 * x2 := by linarith
  have hx1x2_lt : x1 * x2 < x2 * x3 := by
    have h1 : x1 * x2 < x1 * x3 := mul_lt_mul_of_pos_left h23 hx1
    have h2 : x1 * x3 < x2 * x3 := mul_lt_mul_of_pos_right h12 hx3
    linarith
  have hcross2 : a * b - x2 * x3 < 0 := by linarith
  have hden2 : 0 < (a + x2) * (a + x3) * (b + x2) * (b + x3) := by positivity
  have hnum2 : b * (x3 - x2) * (a * b - x2 * x3) < 0 := by
    have h1 : 0 < b * (x3 - x2) := mul_pos hb (by linarith)
    exact mul_neg_of_pos_of_neg h1 hcross2
  have hdiff2 : bp a b x3 - bp a b x2 < 0 := by
    rw [bp_diff a b x2 x3 ha hb hx2 hx3]
    exact div_neg_of_neg_of_pos hnum2 hden2
  linarith

/-- The single-crossing property lifted to q, with x = q^n. -/
theorem bandpass_single_crossing (q1 q2 : ℝ) (n : ℕ) (qa qb qc : ℝ)
    (hq1 : 0 < q1) (hq12 : q1 < q2) (hn : 0 < n)
    (ha : 0 < qa) (hbq : 0 < qb) (hc : 0 < qc)
    (hab : qa < qb) (hbc : qb < qc)
    (hS : bandpass q1 q2 n qa > bandpass q1 q2 n qb) :
    bandpass q1 q2 n qb > bandpass q1 q2 n qc := by
  have hq2 : 0 < q2 := lt_trans hq1 hq12
  have hqn : n ≠ 0 := Nat.ne_of_gt hn
  have ha' : 0 < q1 ^ n := pow_pos hq1 n
  have hb' : 0 < q2 ^ n := pow_pos hq2 n
  have hx1 : 0 < qa ^ n := pow_pos ha n
  have hx2 : 0 < qb ^ n := pow_pos hbq n
  have hx3 : 0 < qc ^ n := pow_pos hc n
  have h12 : qa ^ n < qb ^ n := pow_lt_pow_left₀ hab (le_of_lt ha) hqn
  have h23 : qb ^ n < qc ^ n := pow_lt_pow_left₀ hbc (le_of_lt hbq) hqn
  rw [bandpass_eq_bp] at hS ⊢
  exact bp_single_crossing (q1 ^ n) (q2 ^ n) (qa ^ n) (qb ^ n) (qc ^ n)
    ha' hb' hx1 hx2 hx3 h12 h23 hS

/-- INSTANCE 1 (the load-bearing one).  Committed medians: q(WB) = 0.113,
    q(Pal4) = 0.234, q(105) = 1.728.  The recorded words require the wide binary
    to get more screen than Pal 4 and the 105 to get more screen than Pal 4: a
    valley at Pal 4.  No band-pass has one. -/
theorem no_bandpass_fits_WB_Pal4_105 (q1 q2 : ℝ) (n : ℕ)
    (hq1 : 0 < q1) (hq12 : q1 < q2) (hn : 0 < n)
    (hWB : bandpass q1 q2 n (113 / 1000) > bandpass q1 q2 n (234 / 1000))
    (h105 : bandpass q1 q2 n (1728 / 1000) > bandpass q1 q2 n (234 / 1000)) : False := by
  have h := bandpass_single_crossing q1 q2 n (113 / 1000) (234 / 1000) (1728 / 1000)
    hq1 hq12 hn (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) hWB
  linarith

/-- INSTANCE 2.  Committed medians q(WB) = 0.113, q(105) = 1.728,
    q(SPARC faint) = 2.588.  The words require a valley at the 105 as well:
    more screen at the wide binary and at SPARC than at the 105. -/
theorem no_bandpass_fits_WB_105_SPARC (q1 q2 : ℝ) (n : ℕ)
    (hq1 : 0 < q1) (hq12 : q1 < q2) (hn : 0 < n)
    (hWB : bandpass q1 q2 n (113 / 1000) > bandpass q1 q2 n (1728 / 1000))
    (hSP : bandpass q1 q2 n (2588 / 1000) > bandpass q1 q2 n (1728 / 1000)) : False := by
  have h := bandpass_single_crossing q1 q2 n (113 / 1000) (1728 / 1000) (2588 / 1000)
    hq1 hq12 hn (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) hWB
  linarith

/-! ## The charge core -/

/-- FRW charge conservation: if n' = -3Hn and n_b' = -3Hn_b, the ratio n/n_b
    has zero derivative.  n/n_b is the charge per baryon; 5.41 is its value. -/
theorem charge_ratio_deriv_zero (n nb dn dnb H : ℝ) (hnb : nb ≠ 0)
    (hn : dn = -3 * H * n) (hnb' : dnb = -3 * H * nb) :
    (dn * nb - n * dnb) / nb ^ 2 = 0 := by
  rw [hn, hnb']
  field_simp
  ring

/-- The same conservation as d/dt(n a^3) = 0, with a' = Ha. -/
theorem comoving_charge_conserved (n a dn da H : ℝ) (_ha : a ≠ 0)
    (hn : dn = -3 * H * n) (hda : da = H * a) :
    dn * a ^ 3 + 3 * n * a ^ 2 * da = 0 := by
  rw [hn, hda]
  ring

/-- The first-integral form: the charge is the ratio times the baryon number. -/
theorem charge_is_first_integral (n nb : ℝ) (hnb : nb ≠ 0) :
    n = (n / nb) * nb := by
  field_simp

#print axioms bandpass_pos
#print axioms bandpass_lt_one
#print axioms bandpass_sym
#print axioms bandpass_single_crossing
#print axioms no_bandpass_fits_WB_Pal4_105
#print axioms no_bandpass_fits_WB_105_SPARC
#print axioms charge_ratio_deriv_zero
#print axioms comoving_charge_conserved
#print axioms charge_is_first_integral

end
