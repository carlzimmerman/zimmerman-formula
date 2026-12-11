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
