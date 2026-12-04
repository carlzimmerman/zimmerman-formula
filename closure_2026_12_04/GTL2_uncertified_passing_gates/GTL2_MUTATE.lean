/-
GTL2 (closure_2026_12_04/GTL2_uncertified_passing_gates): the uncertified pieces of form B's PASSES gates.
Every literal from a source is an exact rational with a fact tag, read from gtl2_facts.json (sources at origin
38e43279fa, `git show <commit>:<path>`); a src tag marks a hypothesis or formula whose text is a fact.
A theorem here is certified under its stated hypotheses. It certifies nothing about the inputs, the data, or the code
that produced the numbers.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

open Filter Topology Set

namespace GTL2_MUTATE

/-- The lane's quadratic Lagrangian (per 4 pi r^2 dr, c = 1, K = 4 pi G): the epsilon^2 part of the record's reduced
Lagrangian with Lambda = mu_K = 0 (hypothesis H1, checked in gtl2_sympy_h1.py against /- src G5_H1_LGR -/ and
/- src G5_H1_LP -/; s is the stiffness: gamma_L for the raw form, 2 c2 for any F with F(0) = F'(0) = 0,
/- src G5_blend_f0 -/). Arguments: phid = Phi', psid = Psi', P, Pd = P'. No undifferentiated Psi appears. -/
noncomputable def L2 (K s r phid psid P Pd : ℝ) : ℝ :=
  r^2*(psid^2 - 2*phid*psid)/(2*K) + r^2*(P*phid - K*P^2/2) - s*r^2*(Pd + 2*P/r)^2/2

/-- TWIN of G5_psi_momentum: planted P-sector coupling r^2 P Psi' added to L2. Must fail. -/
theorem TWIN_G5_psi_momentum (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) :
    (L2 K s r phid (psid + h) P Pd + r ^ 2 * P * (psid + h)) - (L2 K s r phid psid P Pd + r ^ 2 * P * psid)
      = h * (r ^ 2 * (psid - phid) / K) + h ^ 2 * (r ^ 2 / (2 * K)) := by
  unfold L2; field_simp; ring

/-- TWIN of G5_phi_momentum: claimed momentum without the r^2 P term. Must fail. -/
theorem TWIN_G5_phi_momentum (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) :
    L2 K s r (phid + h) psid P Pd - L2 K s r phid psid P Pd
      = h * (-(r ^ 2 * psid / K)) := by
  unfold L2; field_simp; ring

/-- TWIN of G5_P_momenta: stiffness force with the wrong factor (s r instead of 2 s r). Must fail. -/
theorem TWIN_G5_P_momenta (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) (hr : r ≠ 0) :
    (L2 K s r phid psid (P + h) Pd - L2 K s r phid psid P Pd
      = h * (r ^ 2 * phid - K * r ^ 2 * P - s * r * (Pd + 2 * P / r)) - h ^ 2 * (K * r ^ 2 / 2 + 2 * s)) ∧
    (L2 K s r phid psid P (Pd + h) - L2 K s r phid psid P Pd
      = h * (-(s * r ^ 2 * (Pd + 2 * P / r))) - h ^ 2 * (s * r ^ 2 / 2)) := by
  constructor <;> (unfold L2; field_simp; ring)

/-- TWIN of G5_slip_zero: hypothesis H2 (no point source) dropped. Must fail (D = 1/r is a counterexample). -/
theorem TWIN_G5_slip_zero (D : ℝ → ℝ)
    (hD : DifferentiableOn ℝ D (Ioi 0))
    (hg : DifferentiableOn ℝ (fun r => r ^ 2 * deriv D r) (Ioi 0))
    (hpsi : (Ioi (0:ℝ)).EqOn (deriv (fun r => r ^ 2 * deriv D r)) 0)
    (hnorm : Tendsto D atTop (𝓝 0)) :
    ∀ r ∈ Ioi (0:ℝ), D r = 0 := by
  obtain ⟨B, hB⟩ := isOpen_Ioi.exists_is_const_of_deriv_eq_zero isPreconnected_Ioi hg hpsi
  have hB0 : B = 0 := by
    have h1 : Tendsto (fun r => r ^ 2 * deriv D r) (𝓝[>] 0) (𝓝 B) :=
      tendsto_const_nhds.congr' (by
        filter_upwards [self_mem_nhdsWithin] with x hx using (hB x hx).symm)
    exact tendsto_nhds_unique h1 hsrc
  have hD' : (Ioi (0:ℝ)).EqOn (deriv D) 0 := by
    intro r hr
    have h2 := hB r hr
    rw [hB0] at h2
    have hr2 : r ^ 2 ≠ 0 := pow_ne_zero 2 (ne_of_gt hr)
    show deriv D r = 0
    rcases mul_eq_zero.mp h2 with h | h
    · exact absurd h hr2
    · exact h
  obtain ⟨A, hA⟩ := isOpen_Ioi.exists_is_const_of_deriv_eq_zero isPreconnected_Ioi hD hD'
  have hA0 : A = 0 := by
    have h1 : Tendsto D atTop (𝓝 A) :=
      tendsto_const_nhds.congr' (by
        filter_upwards [eventually_gt_atTop 0] with x hx using (hA x hx).symm)
    exact tendsto_nhds_unique h1 hnorm
  intro r hr
  rw [hA r hr, hA0]

/-- TWIN of G5_source_needed: claims the counterexample vanishes at r = 1. Must fail. -/
theorem TWIN_G5_source_needed :
    (∀ r ∈ Ioi (0:ℝ), r ^ 2 * deriv (fun x : ℝ => x⁻¹) r = -1) ∧
    Tendsto (fun x : ℝ => x⁻¹) atTop (𝓝 0) ∧ (fun x : ℝ => x⁻¹) 1 = 0 := by
  refine ⟨?_, tendsto_inv_atTop_zero, by norm_num⟩
  intro r hr
  have hr0 : r ≠ 0 := ne_of_gt hr
  rw [deriv_inv]
  field_simp

/-- TWIN of G5_hedgehog: planted amplitude p0 = m / (2 L*^2). Must fail (the P equation's residual is m/2). -/
theorem TWIN_G5_hedgehog (m L K r s p0 : ℝ) (hL : L ≠ 0) (hK : K ≠ 0) (hr : r ≠ 0)
    (hs : s = K * L ^ 2 / 2) (hp : p0 = m / (2 * L ^ 2)) :
    HasDerivAt (fun x => -m / x + p0 * x) (m / r ^ 2 + p0) r ∧
    r ^ 2 * ((m / r ^ 2 + p0) - (m / r ^ 2 + p0)) / K = 0 ∧
    -(r ^ 2 * (m / r ^ 2 + p0) / K) + r ^ 2 * (p0 / K) = -(m / K) ∧
    HasDerivAt (fun x => (2 * (p0 / K)) * x) (2 * (p0 / K)) r ∧
    r ^ 2 * (0 + 2 * (p0 / K) / r) = 2 * (p0 / K) * r ∧
    r ^ 2 * (m / r ^ 2 + p0) - K * r ^ 2 * (p0 / K) - 2 * s * r * (0 + 2 * (p0 / K) / r) + s * (2 * (p0 / K)) = 0 := by
  refine ⟨?_, by ring, by field_simp; ring, ?_, by field_simp; ring, ?_⟩
  · have h := ((hasDerivAt_inv hr).const_mul (-m)).add ((hasDerivAt_id r).const_mul p0)
    have hf : (fun x => -m / x + p0 * x) = fun y => -m * y⁻¹ + p0 * id y := by
      funext x; simp only [id, div_eq_mul_inv]
    rw [hf]
    exact h.congr_deriv (by ring)
  · simpa using (hasDerivAt_id r).const_mul (2 * (p0 / K))
  · subst hs hp; field_simp; ring

/-- TWIN of G5_slip_canonical: planted slip 2e-6. Must fail. -/
theorem TWIN_G5_slip_canonical : (/- plant G5_slip_can -/ (2 / 10 ^ 6 : ℚ)) < (/- fact G5_slip_line -/ (1 / 10 ^ 6 : ℚ)) := by norm_num

/-- TWIN of G5_slip_alt: planted slip 2e-6. Must fail. -/
theorem TWIN_G5_slip_alt : (/- plant G5_slip_alt -/ (2 / 10 ^ 6 : ℚ)) < (/- fact G5_slip_line -/ (1 / 10 ^ 6 : ℚ)) := by norm_num

/-- TWIN of G9_alpha1_canonical: planted residual 4e-5. Must fail. -/
theorem TWIN_G9_alpha1_canonical :
    (/- fact G9_SW_lo -/ (-35 / 10 ^ 6 : ℚ)) < (/- fact G9_AX1 -/ (0 : ℚ)) - (/- plant G9_resid -/ (4 / 10 ^ 5 : ℚ)) ∧ (/- fact G9_AX1 -/ (0 : ℚ)) + (/- plant G9_resid -/ (4 / 10 ^ 5 : ℚ)) < (/- fact G9_SW_hi -/ (33 / 10 ^ 6 : ℚ)) ∧
    (/- fact G9_LLR_c -/ (-7 / 10 ^ 5 : ℚ)) - (/- fact G9_LLR_s -/ (18 / 10 ^ 5 : ℚ)) ≤ (/- fact G9_AX1 -/ (0 : ℚ)) - (/- plant G9_resid -/ (4 / 10 ^ 5 : ℚ)) ∧ (/- fact G9_AX1 -/ (0 : ℚ)) + (/- plant G9_resid -/ (4 / 10 ^ 5 : ℚ)) ≤ (/- fact G9_LLR_c -/ (-7 / 10 ^ 5 : ℚ)) + (/- fact G9_LLR_s -/ (18 / 10 ^ 5 : ℚ)) := by
  norm_num

/-- TWIN of G9_alpha1_alt: planted residual 4e-5. Must fail. -/
theorem TWIN_G9_alpha1_alt :
    (/- fact G9_SW_lo -/ (-35 / 10 ^ 6 : ℚ)) < (/- fact G9_AX1 -/ (0 : ℚ)) - (/- plant G9_resid -/ (4 / 10 ^ 5 : ℚ)) ∧ (/- fact G9_AX1 -/ (0 : ℚ)) + (/- plant G9_resid -/ (4 / 10 ^ 5 : ℚ)) < (/- fact G9_SW_hi -/ (33 / 10 ^ 6 : ℚ)) ∧
    (/- fact G9_LLR_c -/ (-7 / 10 ^ 5 : ℚ)) - (/- fact G9_LLR_s -/ (18 / 10 ^ 5 : ℚ)) ≤ (/- fact G9_AX1 -/ (0 : ℚ)) - (/- plant G9_resid -/ (4 / 10 ^ 5 : ℚ)) ∧ (/- fact G9_AX1 -/ (0 : ℚ)) + (/- plant G9_resid -/ (4 / 10 ^ 5 : ℚ)) ≤ (/- fact G9_LLR_c -/ (-7 / 10 ^ 5 : ℚ)) + (/- fact G9_LLR_s -/ (18 / 10 ^ 5 : ℚ)) := by
  norm_num

/-- TWIN of G14_shared_H0free: planted form B chi2 3733.2558. Must fail. -/
theorem TWIN_G14_shared_H0free :
    (/- fact G14_L6P_k -/ (6 : ℚ)) = (/- fact G14_B6P_k -/ (6 : ℚ)) ∧ |(/- plant G14_B6P_chi2 -/ (37332558 / 10 ^ 4 : ℚ)) - (/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ))| ≤ (/- fact G14_line_shared -/ (5 / 10 ^ 1 : ℚ)) ∧
    (/- fact G14_B6P_chi2 -/ (37327558 / 10 ^ 4 : ℚ)) = (/- fact G14_BCS1 -/ (37327558 / 10 ^ 4 : ℚ)) := by
  norm_num [abs_le]

/-- TWIN of G14_tied_canonical: planted tied chi2 3735.0. Must fail. -/
theorem TWIN_G14_tied_canonical :
    ((/- plant G14_B5c_chi2 -/ (3735 : ℚ)) + 2 * (/- fact G14_B5c_k -/ (5 : ℚ))) - ((/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ)) + 2 * (/- fact G14_L6P_k -/ (6 : ℚ))) > (/- fact G14_line_aic -/ (4 : ℚ)) := by
  norm_num

/-- TWIN of G14_tied_alt: planted tied chi2 3735.0. Must fail. -/
theorem TWIN_G14_tied_alt :
    ((/- plant G14_B5a_chi2 -/ (3735 : ℚ)) + 2 * (/- fact G14_B5a_k -/ (5 : ℚ))) - ((/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ)) + 2 * (/- fact G14_L6P_k -/ (6 : ℚ))) > (/- fact G14_line_aic -/ (4 : ℚ)) := by
  norm_num

/-- TWIN of G14_share_B6P: planted X moved by 0.1. Must fail. -/
theorem TWIN_G14_share_B6P :
    |(/- plant G14_B6P_X -/ (53137 / 10 ^ 4 : ℚ)) * (/- fact G14_B6P_wb -/ (22541 / 10 ^ 6 : ℚ)) - (/- fact G14_B6P_wc -/ (117521 / 10 ^ 6 : ℚ))|
      ≤ (1 / 2) * (1 / 10 ^ 4) * (/- fact G14_B6P_wb -/ (22541 / 10 ^ 6 : ℚ)) + (/- fact G14_B6P_X -/ (52137 / 10 ^ 4 : ℚ)) * ((1 / 2) * (1 / 10 ^ 6)) + (1 / 2) * (1 / 10 ^ 6) := by
  norm_num [abs_le]

/-- TWIN of G14_share_B5c: planted X moved by 0.1. Must fail. -/
theorem TWIN_G14_share_B5c :
    |(/- plant G14_B5c_X -/ (55096 / 10 ^ 4 : ℚ)) * (/- fact G14_B5c_wb -/ (22357 / 10 ^ 6 : ℚ)) - (/- fact G14_B5c_wc -/ (120942 / 10 ^ 6 : ℚ))|
      ≤ (1 / 2) * (1 / 10 ^ 4) * (/- fact G14_B5c_wb -/ (22357 / 10 ^ 6 : ℚ)) + (/- fact G14_B5c_X -/ (54096 / 10 ^ 4 : ℚ)) * ((1 / 2) * (1 / 10 ^ 6)) + (1 / 2) * (1 / 10 ^ 6) := by
  norm_num [abs_le]

/-- TWIN of G14_share_B5a: planted X moved by 0.1. Must fail. -/
theorem TWIN_G14_share_B5a :
    |(/- plant G14_B5a_X -/ (55112 / 10 ^ 4 : ℚ)) * (/- fact G14_B5a_wb -/ (22347 / 10 ^ 6 : ℚ)) - (/- fact G14_B5a_wc -/ (120926 / 10 ^ 6 : ℚ))|
      ≤ (1 / 2) * (1 / 10 ^ 4) * (/- fact G14_B5a_wb -/ (22347 / 10 ^ 6 : ℚ)) + (/- fact G14_B5a_X -/ (54112 / 10 ^ 4 : ℚ)) * ((1 / 2) * (1 / 10 ^ 6)) + (1 / 2) * (1 / 10 ^ 6) := by
  norm_num [abs_le]

/-- TWIN of G14_share_541: planted H0-free share 5.4137. Must fail. -/
theorem TWIN_G14_share_541 :
    |(/- fact G14_F1A_X -/ (54096 / 10 ^ 4 : ℚ)) - (/- fact G14_share -/ (541 / 10 ^ 2 : ℚ))| ≤ (1 / 2) * (1 / 10 ^ 2) ∧ (/- fact G14_B5c_X -/ (54096 / 10 ^ 4 : ℚ)) = (/- fact G14_F1A_X -/ (54096 / 10 ^ 4 : ℚ)) ∧
    (1 / 2) * (1 / 10 ^ 2) < |(/- plant G14_B6P_X -/ (54137 / 10 ^ 4 : ℚ)) - (/- fact G14_share -/ (541 / 10 ^ 2 : ℚ))| := by
  norm_num [abs_le, lt_abs]

/-- Count list as in the certificate file. -/
def certifiedAfter : List (String × Bool) :=
  [("G1", true), ("G3", true), ("G4", true), ("G5", true), ("G6", true), ("G7", false), ("G9", true && true),
   ("G12", true), ("G14", false)]

/-- TWIN of count_certified_canonical: claims 8. Must fail. -/
theorem TWIN_count_certified_canonical : (certifiedAfter.filter (·.2)).length = /- claim -/ 8 ∧ certifiedAfter.length = (/- fact count_passes -/ (9 : ℚ)) := by decide

/-- TWIN of count_certified_alt: claims 8. Must fail. -/
theorem TWIN_count_certified_alt : (certifiedAfter.filter (·.2)).length = /- claim -/ 8 ∧ certifiedAfter.length = (/- fact count_passes -/ (9 : ℚ)) := by decide

end GTL2_MUTATE
