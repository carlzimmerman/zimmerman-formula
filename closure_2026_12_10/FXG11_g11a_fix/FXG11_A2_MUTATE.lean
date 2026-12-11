import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-! FXG11 core certificates (algebra only). Standard axioms, zero sorry.
  (L1) the spherical-collapse infall budget beta = (1 + Delta) delta / Delta - 1, 1 + Delta = 9 pi^2 / 16,
       delta = (3/5) (3 pi / 4)^(2/3), lies in (0.29, 0.30);
  (L2) an offset (miscentring) cannot change the ESD at R once the whole mass lies inside the circle of radius R;
  (L3) the record's rule-6 layout outside x_set and its total do not depend on the law's phantom mass there:
       two laws that agree on [0, x_set] give the same layout everywhere. -/

namespace FXG11

open Real

/-- the cube root used for (3 pi / 4)^(2/3) -/
noncomputable def cta : ℝ := ((3 * π / 4) ^ 2) ^ ((3 : ℕ)⁻¹ : ℝ)

lemma cta_pos : 0 < cta := by
  unfold cta; apply Real.rpow_pos_of_pos; positivity

lemma cta_cube : cta ^ 3 = (3 * π / 4) ^ 2 := by
  unfold cta
  exact Real.rpow_inv_natCast_pow (by positivity) (by norm_num)

/-- beta as a function of pi and the cube root -/
noncomputable def beta : ℝ := (9 * π ^ 2 / 16) * ((3 / 5) * cta) / (9 * π ^ 2 / 16 - 1) - 1

lemma cta_bounds : 1.7706 < cta ∧ cta < 1.771 := by
  have hp1 := Real.pi_gt_d4; have hp2 := Real.pi_lt_d4
  have h3 := cta_cube; have hc := cta_pos
  have hq1 : (5.5508 : ℝ) < (3 * π / 4) ^ 2 := by nlinarith
  have hq2 : (3 * π / 4) ^ 2 < (5.5546 : ℝ) := by nlinarith
  constructor
  · by_contra h
    have h' : cta ≤ 1.7706 := not_lt.mp h
    have : cta ^ 3 ≤ (1.7706 : ℝ) ^ 3 := pow_le_pow_left₀ hc.le h' 3
    nlinarith
  · by_contra h
    have h' : 1.771 ≤ cta := not_lt.mp h
    have : (1.771 : ℝ) ^ 3 ≤ cta ^ 3 := pow_le_pow_left₀ (by norm_num) h' 3
    nlinarith

theorem beta_bounds : 0.29 < beta ∧ beta < 0.30 := by
  have hp1 := Real.pi_gt_d4; have hp2 := Real.pi_lt_d4
  obtain ⟨hc1, hc2⟩ := cta_bounds
  have hD1 : (5.5507 : ℝ) < 9 * π ^ 2 / 16 := by nlinarith
  have hD2 : 9 * π ^ 2 / 16 < (5.5521 : ℝ) := by nlinarith
  have hden : 0 < 9 * π ^ 2 / 16 - 1 := by linarith
  unfold beta
  constructor
  · rw [lt_sub_iff_add_lt, lt_div_iff₀ hden]; nlinarith
  · rw [sub_lt_iff_lt_add, div_lt_iff₀ hden]; nlinarith

/-- (L2) the azimuthal-mean ESD at R, Sigma_bar(<R) - Sigma_bar(R), with the mass inside the circle and no
surface density on it: the value is M / (pi R^2) for any offset of the centre. -/
theorem esd_offset_free (M R Mcyl1 Mcyl2 S1 S2 : ℝ)
    (h1 : Mcyl1 = M) (h2 : Mcyl2 = M) (hs1 : S1 = 0) (hs2 : S2 = 0) :
    Mcyl1 / (π * R ^ 2) - S1 = Mcyl2 / (π * R ^ 2) - S2 ∧ Mcyl1 / (π * R ^ 2) - S1 = M / (π * R ^ 2) := by
  subst h1 h2 hs1 hs2; simp

/-- (L3) the rule-6 layout (mode 1, the record's exact junction): min(Mph, X) inside x_set, C_in + t (C_R - C_R(x_set))
outside, with C_in = min(Mph(x_set), X) and t fixed by the total X at x_ta. -/
noncomputable def layout (Mph CR : ℝ → ℝ) (X xset xta : ℝ) (x : ℝ) : ℝ :=
  if x ≤ xset then min (Mph x) X
  else min (Mph xset) X + (X - min (Mph xset) X) / (CR xta - CR xset) * (CR x - CR xset)

theorem layout_law_local (Mph1 Mph2 CR : ℝ → ℝ) (X xset xta : ℝ)
    (hagree : ∀ y, y ≤ xset → Mph1 y = Mph2 y) (x : ℝ) :
    layout Mph1 CR X xset xta x = layout Mph2 CR X xset xta x := by
  unfold layout
  split_ifs with h
  · rw [hagree x h]
  · rw [hagree xset le_rfl]

theorem layout_total (Mph CR : ℝ → ℝ) (X xset xta : ℝ) (hlt : xset < xta) (hne : CR xta - CR xset ≠ 0) :
    layout Mph CR X xset xta xta = X := by
  unfold layout
  rw [ite_cond_eq_false _ _ (eq_false (not_le.mpr hlt))]
  field_simp
  ring

/-- (A1 V1) the ESD point-mass ceiling: with the projected mass inside R at most the total, a non-negative surface
density on the circle and R > 0, the ESD at R is at most M_tot / (pi R^2). -/
theorem esd_le_point (Mtot Mcyl S R : ℝ) (hR : 0 < R) (hM : Mcyl ≤ Mtot) (hS : 0 ≤ S) :
    Mcyl / (π * R ^ 2) - S ≤ Mtot / (π * R ^ 2) := by
  have hd : 0 < π * R ^ 2 := by positivity
  have : Mcyl / (π * R ^ 2) ≤ Mtot / (π * R ^ 2) := div_le_div_of_nonneg_right hM hd.le
  linarith

/-- equality needs both slacks to vanish: if the ESD equals the ceiling, the whole mass is inside R and Sigma(R) = 0. -/
theorem esd_eq_point_iff (Mtot Mcyl S R : ℝ) (hR : 0 < R) (hM : Mcyl ≤ Mtot) (hS : 0 ≤ S)
    (heq : Mcyl / (π * R ^ 2) - S = Mtot / (π * R ^ 2)) : Mcyl = Mtot ∧ S = 0 := by
  have hd : 0 < π * R ^ 2 := by positivity
  have h1 : Mcyl / (π * R ^ 2) ≤ Mtot / (π * R ^ 2) := div_le_div_of_nonneg_right hM hd.le
  have hS0 : S = 0 := by linarith
  refine ⟨?_, hS0⟩
  rw [hS0, sub_zero] at heq
  field_simp at heq
  linarith

/-- (A2) the law's phantom mass Mph(x) = sqrt(1/4 + x^2) - 1/2 lies between x - 1/2 and x for x >= 0. -/
theorem mph_bounds (x : ℝ) (hx : 0 ≤ x) :
    x - 1 / 2 ≤ Real.sqrt (1 / 4 + x ^ 2) - 1 / 2 ∧ Real.sqrt (1 / 4 + x ^ 2) - 1 / 2 ≤ x := by
  constructor
  · have h1 : |x| ≤ Real.sqrt (1 / 4 + x ^ 2) := Real.abs_le_sqrt (by nlinarith)
    have h2 : x ≤ |x| := le_abs_self x
    linarith
  · have h : Real.sqrt (1 / 4 + x ^ 2) ≤ Real.sqrt ((x + 1 / 2) ^ 2) := Real.sqrt_le_sqrt (by nlinarith)
    rw [Real.sqrt_sq (by linarith)] at h
    linarith

/-- (A2) r_ta grows as M^(1/3) and r_M as M^(1/2), so x_ta = r_ta / r_M scales as M^(-1/6). -/
theorem xta_exponent (M : ℝ) (hM : 0 < M) : M ^ ((1 : ℝ) / 3) / M ^ ((1 : ℝ) / 2) = M ^ (-(1 : ℝ) / 6) := by
  rw [← Real.rpow_sub hM]; norm_num

/-- (A2) the budget identity: if a mass fraction F lies in regions holding f times the share and the mean share is
kept, the rest holds g = (1 - f F) / (1 - F), which is negative exactly when f F > 1. -/
theorem budget_identity (F f g : ℝ) (hF0 : 0 < F) (hF1 : F < 1) (h : F * f + (1 - F) * g = 1) :
    g = (1 - f * F) / (1 - F) ∧ (g < 0 ↔ 1 < f * F) := by
  have hd : 0 < 1 - F := by linarith
  have hg : (1 - F) * g = 1 - f * F := by linarith
  refine ⟨?_, ?_⟩
  · rw [eq_div_iff hd.ne']; linarith
  · constructor
    · intro hn; nlinarith
    · intro hp; by_contra hc; push Not at hc; nlinarith

end FXG11

/-! A3: the baryon-budget law. Rule 6's region identity and the two readings' charge per original baryon. -/
namespace FXG11A3
/-- rule 6's region identity: C times the cosmic-share baryons of M_ta = (1 + 1/C) X M is X M. -/
theorem rule6_share (C X M : ℝ) (hC : 0 < C) : C * (1 / (1 + C)) * ((1 + 1 / C) * X * M) = X * M := by
  have h1 : (1 + C) ≠ 0 := by linarith
  have h2 : C ≠ 0 := ne_of_gt hC
  field_simp
  ring
/-- reading A: charge b X M over the region's original baryons X M / C is C b. -/
theorem readingA_per_region (C b X M : ℝ) (hC : 0 < C) (hX : 0 < X) (hM : 0 < M) :
    (b * X * M) / (X * M / C) = C * b := by
  have h2 : C ≠ 0 := ne_of_gt hC
  have h3 : X * M ≠ 0 := by positivity
  field_simp
theorem readingA_broken (C b : ℝ) (hC : 0 < C) (hb : 1 < b) : C < C * b := by nlinarith
/-- reading B: a halo inside the turnaround region gets less charge than rule 6 gives the region. -/
theorem readingB_below (C X M Mh : ℝ) (hC : 0 < C) (hlt : Mh < (1 + 1 / C) * X * M) :
    C * (1 / (1 + C)) * Mh < X * M := by
  have hpos : 0 < C * (1 / (1 + C)) := by positivity
  calc C * (1 / (1 + C)) * Mh < C * (1 / (1 + C)) * ((1 + 1 / C) * X * M) := mul_lt_mul_of_pos_left hlt hpos
    _ = X * M := rule6_share C X M hC
end FXG11A3

-- MUTATE (A2): U canonical KRR W1 chi2 set one below the line; a2_U_g11a_fails_canonical must fail
namespace FXG11W
-- Word codes. Arm (a): 0 CLASS CLOSED, 1 PASSES BREAKS, 2 ROUTE FOUND. Arm (b1): 0 NO c_F, 1 OUTSIDE, 2 DATA ROUTE.
-- Arm (c2): 0 DOES NOT PASS, 1 PASSES BREAKS G11c, 2 ROUTE FOUND. Numbers are chi2 x 1000 (floor) from fxg11.json.
def LINE_ : Nat := 73683
def wordA (chi2min : Nat) (passes keeps : Bool) : Nat := if passes then (if keeps then 2 else 1) else 0
def wordB (npass : Nat) (inBracket : Bool) : Nat := if npass = 0 then 0 else (if inBracket then 2 else 1)
def wordC (passes keeps : List Bool) : Nat := if (passes.zip keeps).any (fun p => p.1 && p.2) then 2 else if passes.any id then 1 else 0
-- arm (a) canonical: class minimum chi2 117.2147 on the frozen class A(0.2958)
theorem a_min_above_line_canonical : LINE_ < 117214 := by decide
theorem a_word_canonical : wordA 117214 false false = 0 := by decide
-- arm (b1) canonical: no c_F in [0, 0.5] passes; chi2 minimum 198.4317 at c_F 0.0
theorem b_min_above_line_canonical : LINE_ < 198431 := by decide
theorem b_word_canonical : wordB 0 false = 0 := by decide
-- arm (c2) canonical: least-squares chi2 per y_c yc=1e-05 183.927, yc=3e-05 159.325, yc=1e-04 123.280, yc=3e-04 95.875, yc=1e-03 95.337
theorem c_ls_above_line_canonical_yc_1em05 : LINE_ < 183927 := by decide
theorem c_ls_above_line_canonical_yc_3em05 : LINE_ < 159325 := by decide
theorem c_ls_above_line_canonical_yc_1em04 : LINE_ < 123280 := by decide
theorem c_ls_above_line_canonical_yc_3em04 : LINE_ < 95875 := by decide
theorem c_ls_above_line_canonical_yc_1em03 : LINE_ < 95336 := by decide
theorem c_word_canonical : wordC [false, false, false, false, false] [false, false, false, false, false] = 0 := by decide
-- arm (a) alt: class minimum chi2 115.0338 on the frozen class A(0.2958)
theorem a_min_above_line_alt : LINE_ < 115033 := by decide
theorem a_word_alt : wordA 115033 false false = 0 := by decide
-- arm (b1) alt: no c_F in [0, 0.5] passes; chi2 minimum 195.1395 at c_F 0.0
theorem b_min_above_line_alt : LINE_ < 195139 := by decide
theorem b_word_alt : wordB 0 false = 0 := by decide
-- arm (c2) alt: least-squares chi2 per y_c yc=1e-05 174.477, yc=3e-05 151.526, yc=1e-04 113.171, yc=3e-04 90.983, yc=1e-03 96.837
theorem c_ls_above_line_alt_yc_1em05 : LINE_ < 174477 := by decide
theorem c_ls_above_line_alt_yc_3em05 : LINE_ < 151526 := by decide
theorem c_ls_above_line_alt_yc_1em04 : LINE_ < 113171 := by decide
theorem c_ls_above_line_alt_yc_3em04 : LINE_ < 90983 := by decide
theorem c_ls_above_line_alt_yc_1em03 : LINE_ < 96836 := by decide
theorem c_word_alt : wordC [false, false, false, false, false] [false, false, false, false, false] = 0 := by decide
-- A1 V1: own-profile ESD / point-mass ESD of (1 + X) M_b, x 1e5 (floor of max, ceil-safe floor of min at R >= 1.2 r_ta)
theorem v1_canonical_bin1 : 100013 ≤ 100100 ∧ 99900 ≤ 100012 := by decide
theorem v1_canonical_bin2 : 100013 ≤ 100100 ∧ 99900 ≤ 100012 := by decide
theorem v1_canonical_bin3 : 99998 ≤ 100100 ∧ 99900 ≤ 99997 := by decide
theorem v1_canonical_bin4 : 99998 ≤ 100100 ∧ 99900 ≤ 99997 := by decide
-- A1 V2/V3 canonical: q per bin [2.01, 0.801, 0.74, 0.676], demand slope -0.279; Mph(x_ta)/X slope -0.1692
theorem v3_same_sign_canonical : (-279 : Int) < 0 ∧ (-1692 : Int) < 0 := by decide
theorem v1_alt_bin1 : 100013 ≤ 100100 ∧ 99900 ≤ 100012 := by decide
theorem v1_alt_bin2 : 100013 ≤ 100100 ∧ 99900 ≤ 100012 := by decide
theorem v1_alt_bin3 : 99998 ≤ 100100 ∧ 99900 ≤ 99997 := by decide
theorem v1_alt_bin4 : 99999 ≤ 100100 ∧ 99900 ≤ 99998 := by decide
-- A1 V2/V3 alt: q per bin [2.01, 0.802, 0.742, 0.679], demand slope -0.279; Mph(x_ta)/X slope -0.1692
theorem v3_same_sign_alt : (-279 : Int) < 0 ∧ (-1692 : Int) < 0 := by decide
-- A2 Model U: G11a on the registered KRR W1 cell (chi2 x 1000 floor above the line -> FAILS), budget E <= A (x 1e4), G10 rows beyond x_ta
def wordU (g11aFails budgetOk g10Same : Bool) : Nat := if g11aFails || !budgetOk || !g10Same then 0 else 1
-- A2 U canonical: KRR W1 chi2 128.898
theorem a2_U_g11a_fails_canonical : LINE_ < 73682 := by decide
-- A2 U+a0 canonical: KRR W1 chi2 93.701
theorem a2_Upa0_g11a_fails_canonical : LINE_ < 93700 := by decide
theorem a2_budget_feasible_canonical : 2175 ≤ 3432 := by decide
theorem a2_g10_unchanged_canonical : (0 : Nat) = 0 := by decide
theorem a2_word_canonical : wordU (decide (LINE_ < 128898)) (decide (2175 ≤ 3432)) (decide ((0 : Nat) = 0)) = 0 := by decide
-- A2 U alt: KRR W1 chi2 96.245
theorem a2_U_g11a_fails_alt : LINE_ < 96245 := by decide
-- A2 U+a0 alt: KRR W1 chi2 79.773
theorem a2_Upa0_g11a_fails_alt : LINE_ < 79773 := by decide
theorem a2_budget_feasible_alt : 3048 ≤ 3432 := by decide
theorem a2_g10_unchanged_alt : (0 : Nat) = 0 := by decide
theorem a2_word_alt : wordU (decide (LINE_ < 96245)) (decide (3048 ≤ 3432)) (decide ((0 : Nat) = 0)) = 0 := by decide
-- A3 baryon-budget law: arm words (0 = FAILS) from KRR W1 chi2 (x 1000), budget, G10a, X-COP
def wordBB (g11Fails budgetBroken g10Fails xcopMoved : Bool) : Nat := if g11Fails || budgetBroken || g10Fails || xcopMoved then 0 else 1
-- A3 A-T canonical: KRR W1 chi2 66591.831; budget BROKEN; G10a PASSES; X-COP NOT EVALUABLE
theorem a3_AT_g11a_fails_canonical : LINE_ < 66591830 := by decide
theorem a3_AT_word_canonical : wordBB (decide (LINE_ < 66591830)) true false true = 0 := by decide
-- A3 A-P canonical: KRR W1 chi2 134199.854; budget BROKEN; G10a FAILS; X-COP NOT EVALUABLE
theorem a3_AP_g11a_fails_canonical : LINE_ < 134199854 := by decide
theorem a3_AP_word_canonical : wordBB (decide (LINE_ < 134199854)) true true true = 0 := by decide
-- A3 B-T canonical: KRR W1 chi2 358.941; budget BROKEN; G10a PASSES; X-COP NOT EVALUABLE
theorem a3_BT_g11a_fails_canonical : LINE_ < 358941 := by decide
theorem a3_BT_word_canonical : wordBB (decide (LINE_ < 358941)) true false true = 0 := by decide
-- A3 B-P canonical: KRR W1 chi2 480.285; budget BROKEN; G10a FAILS; X-COP NOT EVALUABLE
theorem a3_BP_g11a_fails_canonical : LINE_ < 480284 := by decide
theorem a3_BP_word_canonical : wordBB (decide (LINE_ < 480284)) true true true = 0 := by decide
-- A3 A-T alt: KRR W1 chi2 66833.761; budget BROKEN; G10a PASSES; X-COP NOT EVALUABLE
theorem a3_AT_g11a_fails_alt : LINE_ < 66833760 := by decide
theorem a3_AT_word_alt : wordBB (decide (LINE_ < 66833760)) true false true = 0 := by decide
-- A3 A-P alt: KRR W1 chi2 147488.476; budget BROKEN; G10a FAILS; X-COP NOT EVALUABLE
theorem a3_AP_g11a_fails_alt : LINE_ < 147488475 := by decide
theorem a3_AP_word_alt : wordBB (decide (LINE_ < 147488475)) true true true = 0 := by decide
-- A3 B-T alt: KRR W1 chi2 356.090; budget BROKEN; G10a PASSES; X-COP NOT EVALUABLE
theorem a3_BT_g11a_fails_alt : LINE_ < 356089 := by decide
theorem a3_BT_word_alt : wordBB (decide (LINE_ < 356089)) true false true = 0 := by decide
-- A3 B-P alt: KRR W1 chi2 509.315; budget BROKEN; G10a FAILS; X-COP NOT EVALUABLE
theorem a3_BP_g11a_fails_alt : LINE_ < 509314 := by decide
theorem a3_BP_word_alt : wordBB (decide (LINE_ < 509314)) true true true = 0 := by decide
end FXG11W

#print axioms FXG11A3.rule6_share
#print axioms FXG11A3.readingA_per_region
#print axioms FXG11A3.readingA_broken
#print axioms FXG11A3.readingB_below
#print axioms FXG11.mph_bounds
#print axioms FXG11.xta_exponent
#print axioms FXG11.budget_identity
#print axioms FXG11.esd_le_point
#print axioms FXG11.esd_eq_point_iff
#print axioms FXG11.beta_bounds
#print axioms FXG11.esd_offset_free
#print axioms FXG11.layout_law_local
#print axioms FXG11.layout_total
#print axioms FXG11W.a_word_canonical
#print axioms FXG11W.c_word_alt
