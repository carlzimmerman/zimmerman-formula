import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# DBI1 MUTATE twin (bound halved to (R^2-1)/4; must FAIL to compile) — the DBI depth bound under the forest cap

Lane DBI1 (closure_2026_12_10/DBI1_saturating_cold_wall/FROZEN_CRITERIA.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.
The cold component is cold dark energy.

Record DBI on the held static clock (CODEX mixed_clock, KR1): w = sqrt(lambda_D) n/(2 mu^2), eps = lambda_D^(-1/2),
s(w) = w/sqrt(1+w^2), shift charge Q = 1 + eps s(w), adiabatic speed c_ad^2 = c^2 eps w/[(1+w^2)^(3/2)(1 + eps s(w))],
held-clock depth from the edge w_e to w: c^2 ln(Q(w)/Q(w_e)). (These formulas are CITED; the sympy check in
dbi1_sympy.py re-derives them from K.) The forest cap is c_ad^2(w_F) <= c_F^2 at the forest density w_F = R w_e.

`depth_bound` : for every eps > 0 (every q_max) and every scale (every rho_*), the depth a well can hold before its cold
density reaches the forest density is < c_F^2 (R^2 - 1)/2.
`depth_bound_B2` : the same for DeepSeek's B2 form (eps -> 0 limit, depth = q_max c^2 (s(w_F) - s(w_e))).
-/

namespace DBI1

noncomputable def s (w : ℝ) : ℝ := w / Real.sqrt (1 + w ^ 2)

/-- record exact adiabatic speed squared -/
noncomputable def cad2 (c2 eps w : ℝ) : ℝ :=
  c2 * eps * (w / (Real.sqrt (1 + w ^ 2)) ^ 3) / (1 + eps * s w)

/-- record held-clock depth from edge we to w -/
noncomputable def depth (c2 eps we w : ℝ) : ℝ := c2 * Real.log ((1 + eps * s w) / (1 + eps * s we))

/-- B2's sound speed and depth (eps -> 0 limit; q = q_max) -/
noncomputable def cs2B2 (c2 q w : ℝ) : ℝ := c2 * q * (w / (Real.sqrt (1 + w ^ 2)) ^ 3)
noncomputable def depthB2 (c2 q we w : ℝ) : ℝ := c2 * q * (s w - s we)

/-- the geometric core: R a b - b^2 < (R^2 - 1)/2 when a^2 = 1 + x, b^2 = 1 + R^2 x -/
theorem geom (R a b x : ℝ) (hR : 1 < R) (ha : 0 < a) (hb : 0 < b) (hx : 0 ≤ x)
    (ha2 : a ^ 2 = 1 + x) (hb2 : b ^ 2 = 1 + R ^ 2 * x) :
    R * a * b - b ^ 2 < (R ^ 2 - 1) / 4 := by
  have hT : 0 < b ^ 2 + (R ^ 2 - 1) / 4 := by nlinarith
  have hsq : (R * a * b) ^ 2 < (b ^ 2 + (R ^ 2 - 1) / 4) ^ 2 := by
    have e1 : (R * a * b) ^ 2 = R ^ 2 * (1 + x) * (1 + R ^ 2 * x) := by
      rw [show (R * a * b) ^ 2 = R ^ 2 * a ^ 2 * b ^ 2 by ring, ha2, hb2]
    rw [e1, hb2]
    nlinarith [sq_pos_of_pos (show (0:ℝ) < R ^ 2 - 1 by nlinarith)]
  have hRab : 0 < R * a * b := by positivity
  nlinarith [hsq, hT, hRab]

/-- s(w_e) <= s(w_F) and both positive, written with explicit square roots a, b -/
theorem s_le (R we a b : ℝ) (hR : 1 < R) (hwe : 0 < we) (ha : 0 < a) (hb : 0 < b)
    (ha2 : a ^ 2 = 1 + we ^ 2) (hb2 : b ^ 2 = 1 + (R * we) ^ 2) :
    we / a ≤ R * we / b := by
  have hRa2 : (R * a) ^ 2 = R ^ 2 + R ^ 2 * we ^ 2 := by rw [mul_pow, ha2]; ring
  have hb2' : b ^ 2 = 1 + R ^ 2 * we ^ 2 := by rw [hb2]; ring
  have hR2 : 1 < R ^ 2 := by nlinarith
  have hba : b ≤ R * a := by
    have hRa : 0 < R * a := by positivity
    have hsq : b ^ 2 ≤ (R * a) ^ 2 := by rw [hRa2, hb2']; linarith
    exact (pow_le_pow_iff_left₀ hb.le hRa.le (by norm_num : (2:ℕ) ≠ 0)).mp hsq
  rw [div_le_div_iff₀ ha hb]
  have := mul_le_mul_of_nonneg_left hba hwe.le
  nlinarith [this]

/-- the abstract core: atoms only -/
theorem core_abs (c2 cF2 eps se sF bb K M : ℝ) (hc2 : 0 < c2) (heps : 0 < eps) (hse : 0 < se)
    (hle : se ≤ sF) (hbb : 0 < bb)
    (hcap : c2 * eps * sF ≤ cF2 * ((1 + eps * sF) * bb))
    (hratio : bb * (sF - se) = K * se) (hK : K < M) :
    c2 * Real.log ((1 + eps * sF) / (1 + eps * se)) < cF2 * M := by
  have hsF : 0 < sF := lt_of_lt_of_le hse hle
  have hDe : 0 < 1 + eps * se := by positivity
  have hDF : 0 < 1 + eps * sF := by positivity
  have hcF : 0 < cF2 := by
    by_contra h
    push Not at h
    have h1 : cF2 * ((1 + eps * sF) * bb) ≤ 0 := mul_nonpos_of_nonpos_of_nonneg h (by positivity)
    have h2 : 0 < c2 * eps * sF := by positivity
    linarith
  have hy : 0 < (1 + eps * sF) / (1 + eps * se) := div_pos hDF hDe
  have hlog := Real.log_le_sub_one_of_pos hy
  have hy1 : (1 + eps * sF) / (1 + eps * se) - 1 = eps * (sF - se) / (1 + eps * se) := by
    field_simp; try ring
  have hd : 0 ≤ sF - se := by linarith
  have hswap : (1 + eps * sF) * se ≤ (1 + eps * se) * sF := by nlinarith
  -- chain on c2 eps (sF - se) * (se * sF)
  have h1 : c2 * eps * sF * ((sF - se) * se) ≤ cF2 * ((1 + eps * sF) * bb) * ((sF - se) * se) :=
    mul_le_mul_of_nonneg_right hcap (mul_nonneg hd hse.le)
  have h2 : (1 + eps * sF) * se * (cF2 * bb * (sF - se)) ≤ (1 + eps * se) * sF * (cF2 * bb * (sF - se)) :=
    mul_le_mul_of_nonneg_right hswap (by positivity)
  have h4 : K * (cF2 * (1 + eps * se) * se * sF) < M * (cF2 * (1 + eps * se) * se * sF) :=
    mul_lt_mul_of_pos_right hK (by positivity)
  have e1 : cF2 * ((1 + eps * sF) * bb) * ((sF - se) * se) = (1 + eps * sF) * se * (cF2 * bb * (sF - se)) := by
    ring
  have e2 : (1 + eps * se) * sF * (cF2 * bb * (sF - se)) = K * (cF2 * (1 + eps * se) * se * sF) := by
    rw [show (1 + eps * se) * sF * (cF2 * bb * (sF - se)) = cF2 * (1 + eps * se) * sF * (bb * (sF - se)) by ring,
      hratio]; ring
  have h5 : (c2 * eps * (sF - se)) * (se * sF) < (cF2 * M * (1 + eps * se)) * (se * sF) := by
    have := lt_of_le_of_lt (le_trans (le_of_eq_of_le rfl h1 |>.trans (le_of_eq e1)) (h2.trans (le_of_eq e2))) h4
    nlinarith [this]
  have h6 : c2 * eps * (sF - se) < cF2 * M * (1 + eps * se) :=
    lt_of_mul_lt_mul_right h5 (by positivity)
  have key2 : c2 * (eps * (sF - se) / (1 + eps * se)) < cF2 * M := by
    rw [mul_div_assoc', div_lt_iff₀ hDe]
    linarith [h6]
  calc c2 * Real.log ((1 + eps * sF) / (1 + eps * se))
      ≤ c2 * ((1 + eps * sF) / (1 + eps * se) - 1) := mul_le_mul_of_nonneg_left hlog hc2.le
    _ = c2 * (eps * (sF - se) / (1 + eps * se)) := by rw [hy1]
    _ < cF2 * M := key2

/-- the algebraic core, square roots named a = sqrt(1+we^2), b = sqrt(1+wF^2) -/
theorem core (c2 cF2 eps we R a b : ℝ) (hc2 : 0 < c2) (heps : 0 < eps) (hwe : 0 < we) (hR : 1 < R)
    (ha : 0 < a) (hb : 0 < b) (ha2 : a ^ 2 = 1 + we ^ 2) (hb2 : b ^ 2 = 1 + (R * we) ^ 2)
    (hF : c2 * eps * (R * we / b ^ 3) / (1 + eps * (R * we / b)) ≤ cF2) :
    c2 * Real.log ((1 + eps * (R * we / b)) / (1 + eps * (we / a))) < cF2 * ((R ^ 2 - 1) / 4) := by
  have hR0 : 0 < R := by linarith
  have hsFp : 0 < R * we / b := div_pos (mul_pos hR0 hwe) hb
  have hDF : 0 < 1 + eps * (R * we / b) := by positivity
  have hcap : c2 * eps * (R * we / b) ≤ cF2 * ((1 + eps * (R * we / b)) * b ^ 2) := by
    rw [div_le_iff₀ hDF] at hF
    have e : c2 * eps * (R * we / b) = c2 * eps * (R * we / b ^ 3) * b ^ 2 := by field_simp; try ring
    rw [e]
    have := mul_le_mul_of_nonneg_right hF (sq_nonneg b)
    linarith [this, show cF2 * (1 + eps * (R * we / b)) * b ^ 2 = cF2 * ((1 + eps * (R * we / b)) * b ^ 2) by ring]
  have hratio : b ^ 2 * (R * we / b - we / a) = (R * a * b - b ^ 2) * (we / a) := by
    field_simp; try ring
  exact core_abs c2 cF2 eps (we / a) (R * we / b) (b ^ 2) (R * a * b - b ^ 2) ((R ^ 2 - 1) / 4)
    hc2 heps (div_pos hwe ha) (s_le R we a b hR hwe ha hb ha2 hb2) (by positivity) hcap hratio
    (geom R a b (we ^ 2) hR ha hb (sq_nonneg we) ha2 (by rw [hb2]; ring))

/-- T1: the DBI depth bound (record exact form), every eps = q_max > 0 and every scale rho_* -/
theorem depth_bound (c2 cF2 eps we R : ℝ) (hc2 : 0 < c2) (heps : 0 < eps) (hwe : 0 < we) (hR : 1 < R)
    (hF : cad2 c2 eps (R * we) ≤ cF2) :
    depth c2 eps we (R * we) < cF2 * ((R ^ 2 - 1) / 4) := by
  have ha : 0 < Real.sqrt (1 + we ^ 2) := Real.sqrt_pos.mpr (by positivity)
  have hb : 0 < Real.sqrt (1 + (R * we) ^ 2) := Real.sqrt_pos.mpr (by positivity)
  have ha2 : Real.sqrt (1 + we ^ 2) ^ 2 = 1 + we ^ 2 := Real.sq_sqrt (by positivity)
  have hb2 : Real.sqrt (1 + (R * we) ^ 2) ^ 2 = 1 + (R * we) ^ 2 := Real.sq_sqrt (by positivity)
  unfold depth
  unfold cad2 at hF
  unfold s at hF ⊢
  exact core c2 cF2 eps we R _ _ hc2 heps hwe hR ha hb ha2 hb2 hF

/-- abstract core of the B2 form (no log) -/
theorem core_abs_B2 (c2 cF2 q se sF bb K M : ℝ) (hc2 : 0 < c2) (hq : 0 < q) (hse : 0 < se)
    (hle : se ≤ sF) (hbb : 0 < bb) (hcap : c2 * q * sF ≤ cF2 * bb)
    (hratio : bb * (sF - se) = K * se) (hK : K < M) :
    c2 * q * (sF - se) < cF2 * M := by
  have hsF : 0 < sF := lt_of_lt_of_le hse hle
  have hcF : 0 < cF2 := by
    by_contra h
    push Not at h
    have h1 : cF2 * bb ≤ 0 := mul_nonpos_of_nonpos_of_nonneg h hbb.le
    have h2 : 0 < c2 * q * sF := by positivity
    linarith
  have hd : 0 ≤ sF - se := by linarith
  have h1 : c2 * q * sF * (sF - se) ≤ cF2 * bb * (sF - se) := mul_le_mul_of_nonneg_right hcap hd
  have e2 : cF2 * bb * (sF - se) = cF2 * K * se := by
    rw [mul_assoc, hratio]; ring
  have h4 : cF2 * K * se < cF2 * M * se := by
    have := mul_lt_mul_of_pos_left hK hcF
    exact mul_lt_mul_of_pos_right this hse
  have h4' : cF2 * M * se ≤ cF2 * M * sF := by
    have hM : 0 < M := by
      by_contra h
      push Not at h
      -- K < M <= 0 but bb (sF - se) = K se >= 0
      have : 0 ≤ K * se := by rw [← hratio]; positivity
      have hK0 : K < 0 := lt_of_lt_of_le hK h
      nlinarith
    exact mul_le_mul_of_nonneg_left hle (by positivity)
  have h5 : (c2 * q * (sF - se)) * sF < (cF2 * M) * sF := by nlinarith [h1, e2, h4, h4']
  exact lt_of_mul_lt_mul_right h5 hsF.le

/-- T1b: the same bound for B2's own form (eps -> 0 limit): depth q c2 (s(w_F) - s(w_e)) -/
theorem depth_bound_B2 (c2 cF2 q we R : ℝ) (hc2 : 0 < c2) (hq : 0 < q) (hwe : 0 < we) (hR : 1 < R)
    (hF : cs2B2 c2 q (R * we) ≤ cF2) :
    depthB2 c2 q we (R * we) < cF2 * ((R ^ 2 - 1) / 4) := by
  have ha : 0 < Real.sqrt (1 + we ^ 2) := Real.sqrt_pos.mpr (by positivity)
  have hb : 0 < Real.sqrt (1 + (R * we) ^ 2) := Real.sqrt_pos.mpr (by positivity)
  have ha2 : Real.sqrt (1 + we ^ 2) ^ 2 = 1 + we ^ 2 := Real.sq_sqrt (by positivity)
  have hb2 : Real.sqrt (1 + (R * we) ^ 2) ^ 2 = 1 + (R * we) ^ 2 := Real.sq_sqrt (by positivity)
  unfold depthB2 s
  unfold cs2B2 at hF
  generalize Real.sqrt (1 + we ^ 2) = a at ha ha2 ⊢
  generalize Real.sqrt (1 + (R * we) ^ 2) = b at hb hb2 hF ⊢
  have hR0 : 0 < R := by linarith
  have hcap : c2 * q * (R * we / b) ≤ cF2 * b ^ 2 := by
    have e : c2 * q * (R * we / b) = c2 * q * (R * we / b ^ 3) * b ^ 2 := by field_simp; try ring
    rw [e]
    exact mul_le_mul_of_nonneg_right hF (sq_nonneg b)
  have hratio : b ^ 2 * (R * we / b - we / a) = (R * a * b - b ^ 2) * (we / a) := by
    field_simp; try ring
  exact core_abs_B2 c2 cF2 q (we / a) (R * we / b) (b ^ 2) (R * a * b - b ^ 2) ((R ^ 2 - 1) / 4)
    hc2 hq (div_pos hwe ha) (s_le R we a b hR hwe ha hb ha2 hb2) (by positivity) hcap hratio
    (geom R a b (we ^ 2) hR ha hb (sq_nonneg we) ha2 (by rw [hb2]; ring))

end DBI1

#print axioms DBI1.geom
#print axioms DBI1.s_le
#print axioms DBI1.core_abs
#print axioms DBI1.core
#print axioms DBI1.core_abs_B2
#print axioms DBI1.depth_bound
#print axioms DBI1.depth_bound_B2
