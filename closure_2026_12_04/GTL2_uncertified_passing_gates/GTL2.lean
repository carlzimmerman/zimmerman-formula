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

namespace GTL2

/-- The lane's quadratic Lagrangian (per 4 pi r^2 dr, c = 1, K = 4 pi G): the epsilon^2 part of the record's reduced
Lagrangian with Lambda = mu_K = 0 (hypothesis H1, checked in gtl2_sympy_h1.py against /- src G5_H1_LGR -/ and
/- src G5_H1_LP -/; s is the stiffness: gamma_L for the raw form, 2 c2 for any F with F(0) = F'(0) = 0,
/- src G5_blend_f0 -/). Arguments: phid = Phi', psid = Psi', P, Pd = P'. No undifferentiated Psi appears. -/
noncomputable def L2 (K s r phid psid P Pd : ℝ) : ℝ :=
  r^2*(psid^2 - 2*phid*psid)/(2*K) + r^2*(P*phid - K*P^2/2) - s*r^2*(Pd + 2*P/r)^2/2

/-- G5 (a): the Psi'-momentum of L2 is r^2 (Psi' - Phi')/K for every stiffness s and every P, P' (exact Taylor
identity), so the linearised Psi equation is (r^2 (Psi1' - Phi1'))' = 0 /- src G5_H1_O1 -/. -/
theorem G5_psi_momentum (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) :
    L2 K s r phid (psid + h) P Pd - L2 K s r phid psid P Pd
      = h * (r ^ 2 * (psid - phid) / K) + h ^ 2 * (r ^ 2 / (2 * K)) := by
  unfold L2; field_simp; ring

/-- G5 (a'): the Phi'-momentum of L2 is -r^2 Psi'/K + r^2 P (exact Taylor identity). -/
theorem G5_phi_momentum (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) :
    L2 K s r (phid + h) psid P Pd - L2 K s r phid psid P Pd
      = h * (-(r ^ 2 * psid / K) + r ^ 2 * P) := by
  unfold L2; field_simp; ring

/-- G5 (a''): the P- and P'-variations of L2 (exact Taylor identities), giving the linearised P equation
r^2 Phi' - K r^2 P - 2 s r S + s (r^2 S)' = 0 with S = P' + 2P/r. -/
theorem G5_P_momenta (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) (hr : r ≠ 0) :
    (L2 K s r phid psid (P + h) Pd - L2 K s r phid psid P Pd
      = h * (r ^ 2 * phid - K * r ^ 2 * P - 2 * s * r * (Pd + 2 * P / r)) - h ^ 2 * (K * r ^ 2 / 2 + 2 * s)) ∧
    (L2 K s r phid psid P (Pd + h) - L2 K s r phid psid P Pd
      = h * (-(s * r ^ 2 * (Pd + 2 * P / r))) - h ^ 2 * (s * r ^ 2 / 2)) := by
  constructor <;> (unfold L2; field_simp; ring)

/-- G5 (b): zero slip at O(GM). D = Phi1 - Psi1. Hypotheses: the linearised Psi equation (r^2 D')' = 0 on r > 0
(from G5_psi_momentum and H1); H2, no point source in the Psi equation /- src G5_H2 -/, as vanishing flux r^2 D' at
r -> 0+ /- src G5_H3 -/; H3, the normalisation D -> 0 at large r (a constant in Phi - Psi is a rescaling of t or of
space). Then D = 0 for every r > 0: Psi1 = Phi1 /- src G5_V3W_word -/. -/
theorem G5_slip_zero (D : ℝ → ℝ)
    (hD : DifferentiableOn ℝ D (Ioi 0))
    (hg : DifferentiableOn ℝ (fun r => r ^ 2 * deriv D r) (Ioi 0))
    (hpsi : (Ioi (0:ℝ)).EqOn (deriv (fun r => r ^ 2 * deriv D r)) 0)
    (hsrc : Tendsto (fun r => r ^ 2 * deriv D r) (𝓝[>] 0) (𝓝 0))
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

/-- G5 (c): H2 is needed. D = 1/r has constant flux r^2 D' = -1 (so (r^2 D')' = 0) and vanishes at large r, but
is not zero: without the no-source hypothesis the linearised equation allows a slip. -/
theorem G5_source_needed :
    (∀ r ∈ Ioi (0:ℝ), r ^ 2 * deriv (fun x : ℝ => x⁻¹) r = -1) ∧
    Tendsto (fun x : ℝ => x⁻¹) atTop (𝓝 0) ∧ (fun x : ℝ => x⁻¹) 1 ≠ 0 := by
  refine ⟨?_, tendsto_inv_atTop_zero, by norm_num⟩
  intro r hr
  have hr0 : r ≠ 0 := ne_of_gt hr
  rw [deriv_inv]
  field_simp

/-- G5 (d): the record's first-order hedgehog solves the three linearised equations of L2 in vacuum
(Phi1 = Psi1 = -m/r + p0 r /- src G5_phi1 -/, K P = p0 /- src G5_P1 -/, p0 = m/L*^2 /- src G5_p0 -/,
s = gamma_L = K L*^2 / 2 /- src G5_gL -/): Phi1' = m/r^2 + p0; the Psi momentum vanishes; the Phi momentum is the
constant -m/K (so its r-derivative vanishes); r^2 S = 2 (p0/K) r has derivative 2 p0/K; the P equation's residual
r^2 Phi1' - K r^2 P - 2 s r S + s (r^2 S)' is 0. -/
theorem G5_hedgehog (m L K r s p0 : ℝ) (hL : L ≠ 0) (hK : K ≠ 0) (hr : r ≠ 0)
    (hs : s = K * L ^ 2 / 2) (hp : p0 = m / L ^ 2) :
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

/-- G5 numbers, canonical: QX19's blend slip for the v3s column /- src G5_blend_col -/ is below QX19's frozen line. -/
theorem G5_slip_canonical : (/- fact G5_slip_can -/ (365 / 10 ^ 17 : ℚ)) < (/- fact G5_slip_line -/ (1 / 10 ^ 6 : ℚ)) := by norm_num

/-- G5 numbers, alt: QX19's blend slip for the v3s column is below QX19's frozen line. -/
theorem G5_slip_alt : (/- fact G5_slip_alt -/ (587 / 10 ^ 17 : ℚ)) < (/- fact G5_slip_line -/ (1 / 10 ^ 6 : ℚ)) := by norm_num

/-- G9 alpha1 clause, canonical (one source value for both footings): the derived alpha1 = 0 /- src G9_AX1 -/, widened
by the quoted residual, lies strictly inside the bound the record quotes (CFG291, Shao & Wex 2012, on alpha-hat1;
alpha-hat1 = alpha1 for form B is a hypothesis), and inside the quoted LLR one-sigma interval. -/
theorem G9_alpha1_canonical :
    (/- fact G9_SW_lo -/ (-35 / 10 ^ 6 : ℚ)) < (/- fact G9_AX1 -/ (0 : ℚ)) - (/- fact G9_resid -/ (36 / 10 ^ 11 : ℚ)) ∧ (/- fact G9_AX1 -/ (0 : ℚ)) + (/- fact G9_resid -/ (36 / 10 ^ 11 : ℚ)) < (/- fact G9_SW_hi -/ (33 / 10 ^ 6 : ℚ)) ∧
    (/- fact G9_LLR_c -/ (-7 / 10 ^ 5 : ℚ)) - (/- fact G9_LLR_s -/ (18 / 10 ^ 5 : ℚ)) ≤ (/- fact G9_AX1 -/ (0 : ℚ)) - (/- fact G9_resid -/ (36 / 10 ^ 11 : ℚ)) ∧ (/- fact G9_AX1 -/ (0 : ℚ)) + (/- fact G9_resid -/ (36 / 10 ^ 11 : ℚ)) ≤ (/- fact G9_LLR_c -/ (-7 / 10 ^ 5 : ℚ)) + (/- fact G9_LLR_s -/ (18 / 10 ^ 5 : ℚ)) := by
  norm_num

/-- G9 alpha1 clause, alt (one source value for both footings): the derived alpha1 = 0 /- src G9_AX1 -/, widened
by the quoted residual, lies strictly inside the bound the record quotes (CFG291, Shao & Wex 2012, on alpha-hat1;
alpha-hat1 = alpha1 for form B is a hypothesis), and inside the quoted LLR one-sigma interval. -/
theorem G9_alpha1_alt :
    (/- fact G9_SW_lo -/ (-35 / 10 ^ 6 : ℚ)) < (/- fact G9_AX1 -/ (0 : ℚ)) - (/- fact G9_resid -/ (36 / 10 ^ 11 : ℚ)) ∧ (/- fact G9_AX1 -/ (0 : ℚ)) + (/- fact G9_resid -/ (36 / 10 ^ 11 : ℚ)) < (/- fact G9_SW_hi -/ (33 / 10 ^ 6 : ℚ)) ∧
    (/- fact G9_LLR_c -/ (-7 / 10 ^ 5 : ℚ)) - (/- fact G9_LLR_s -/ (18 / 10 ^ 5 : ℚ)) ≤ (/- fact G9_AX1 -/ (0 : ℚ)) - (/- fact G9_resid -/ (36 / 10 ^ 11 : ℚ)) ∧ (/- fact G9_AX1 -/ (0 : ℚ)) + (/- fact G9_resid -/ (36 / 10 ^ 11 : ℚ)) ≤ (/- fact G9_LLR_c -/ (-7 / 10 ^ 5 : ℚ)) + (/- fact G9_LLR_s -/ (18 / 10 ^ 5 : ℚ)) := by
  norm_num

/-- G14, CSA1's frozen SHARED rule for the H0-free fits (no footing enters): the same number of free numbers and
|Delta chi2| <= 0.5. This is CSA1's word SHARED, not the gate's PASSES. -/
theorem G14_shared_H0free :
    (/- fact G14_L6P_k -/ (6 : ℚ)) = (/- fact G14_B6P_k -/ (6 : ℚ)) ∧ |(/- fact G14_B6P_chi2 -/ (37327558 / 10 ^ 4 : ℚ)) - (/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ))| ≤ (/- fact G14_line_shared -/ (5 / 10 ^ 1 : ℚ)) ∧
    (/- fact G14_B6P_chi2 -/ (37327558 / 10 ^ 4 : ℚ)) = (/- fact G14_BCS1 -/ (37327558 / 10 ^ 4 : ℚ)) := by
  norm_num [abs_le]

/-- G14 information, canonical: form B with h tied to a0 by kappa = 1/2 (B5c) against LCDM on CSA1's frozen AIC rule
(chi2 + 2 x free numbers): Delta AIC > 4, CSA1's word LCDM STRONGER (without the post hoc tau prior). -/
theorem G14_tied_canonical :
    ((/- fact G14_B5c_chi2 -/ (37401571 / 10 ^ 4 : ℚ)) + 2 * (/- fact G14_B5c_k -/ (5 : ℚ))) - ((/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ)) + 2 * (/- fact G14_L6P_k -/ (6 : ℚ))) > (/- fact G14_line_aic -/ (4 : ℚ)) := by
  norm_num

/-- G14 information, alt: form B with h tied to a0 by kappa = 1/2 (B5a) against LCDM on CSA1's frozen AIC rule
(chi2 + 2 x free numbers): Delta AIC > 4, CSA1's word LCDM STRONGER (without the post hoc tau prior). -/
theorem G14_tied_alt :
    ((/- fact G14_B5a_chi2 -/ (37402221 / 10 ^ 4 : ℚ)) + 2 * (/- fact G14_B5a_k -/ (5 : ℚ))) - ((/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ)) + 2 * (/- fact G14_L6P_k -/ (6 : ℚ))) > (/- fact G14_line_aic -/ (4 : ℚ)) := by
  norm_num

/-- G14 arithmetic, H0-free form B fit: omega_c = X omega_b to the rounding of the quoted digits (half a unit in the last place
of X, omega_b and omega_c). -/
theorem G14_share_B6P :
    |(/- fact G14_B6P_X -/ (52137 / 10 ^ 4 : ℚ)) * (/- fact G14_B6P_wb -/ (22541 / 10 ^ 6 : ℚ)) - (/- fact G14_B6P_wc -/ (117521 / 10 ^ 6 : ℚ))|
      ≤ (1 / 2) * (1 / 10 ^ 4) * (/- fact G14_B6P_wb -/ (22541 / 10 ^ 6 : ℚ)) + (/- fact G14_B6P_X -/ (52137 / 10 ^ 4 : ℚ)) * ((1 / 2) * (1 / 10 ^ 6)) + (1 / 2) * (1 / 10 ^ 6) := by
  norm_num [abs_le]

/-- G14 arithmetic, tied canonical fit: omega_c = X omega_b to the rounding of the quoted digits (half a unit in the last place
of X, omega_b and omega_c). -/
theorem G14_share_B5c :
    |(/- fact G14_B5c_X -/ (54096 / 10 ^ 4 : ℚ)) * (/- fact G14_B5c_wb -/ (22357 / 10 ^ 6 : ℚ)) - (/- fact G14_B5c_wc -/ (120942 / 10 ^ 6 : ℚ))|
      ≤ (1 / 2) * (1 / 10 ^ 4) * (/- fact G14_B5c_wb -/ (22357 / 10 ^ 6 : ℚ)) + (/- fact G14_B5c_X -/ (54096 / 10 ^ 4 : ℚ)) * ((1 / 2) * (1 / 10 ^ 6)) + (1 / 2) * (1 / 10 ^ 6) := by
  norm_num [abs_le]

/-- G14 arithmetic, tied alt fit: omega_c = X omega_b to the rounding of the quoted digits (half a unit in the last place
of X, omega_b and omega_c). -/
theorem G14_share_B5a :
    |(/- fact G14_B5a_X -/ (54112 / 10 ^ 4 : ℚ)) * (/- fact G14_B5a_wb -/ (22347 / 10 ^ 6 : ℚ)) - (/- fact G14_B5a_wc -/ (120926 / 10 ^ 6 : ℚ))|
      ≤ (1 / 2) * (1 / 10 ^ 4) * (/- fact G14_B5a_wb -/ (22347 / 10 ^ 6 : ℚ)) + (/- fact G14_B5a_X -/ (54112 / 10 ^ 4 : ℚ)) * ((1 / 2) * (1 / 10 ^ 6)) + (1 / 2) * (1 / 10 ^ 6) := by
  norm_num [abs_le]

/-- G14 arithmetic: the share 5.41 is the tied fit's 5.4096 /- src G14_F1A_X -/ to two decimals, and is not the H0-free
fit's 5.2137 to two decimals (the cold share the peaks require moves with H0). -/
theorem G14_share_541 :
    |(/- fact G14_F1A_X -/ (54096 / 10 ^ 4 : ℚ)) - (/- fact G14_share -/ (541 / 10 ^ 2 : ℚ))| ≤ (1 / 2) * (1 / 10 ^ 2) ∧ (/- fact G14_B5c_X -/ (54096 / 10 ^ 4 : ℚ)) = (/- fact G14_F1A_X -/ (54096 / 10 ^ 4 : ℚ)) ∧
    (1 / 2) * (1 / 10 ^ 2) < |(/- fact G14_B6P_X -/ (52137 / 10 ^ 4 : ℚ)) - (/- fact G14_share -/ (541 / 10 ^ 2 : ℚ))| := by
  norm_num [abs_le, lt_abs]

/-- Count after GTL2 (per footing, identical on canonical and alt, never pooled): form B's 9 PASSES gates with
true = a certificate with a biting twin (GTL1: G1, G3, G4, G6, G12, G9 alpha2; GTL2: G5, G9 alpha1). G9 counts only
with both clauses. -/
def certifiedAfter : List (String × Bool) :=
  [("G1", true), ("G3", true), ("G4", true), ("G5", true), ("G6", true), ("G7", false), ("G9", true && true),
   ("G12", true), ("G14", false)]

theorem count_certified_canonical : (certifiedAfter.filter (·.2)).length = /- claim -/ 7 ∧ certifiedAfter.length = (/- fact count_passes -/ (9 : ℚ)) := by decide

theorem count_certified_alt : (certifiedAfter.filter (·.2)).length = /- claim -/ 7 ∧ certifiedAfter.length = (/- fact count_passes -/ (9 : ℚ)) := by decide

end GTL2

#print axioms GTL2.G5_psi_momentum
#print axioms GTL2.G5_phi_momentum
#print axioms GTL2.G5_P_momenta
#print axioms GTL2.G5_slip_zero
#print axioms GTL2.G5_source_needed
#print axioms GTL2.G5_hedgehog
#print axioms GTL2.G5_slip_canonical
#print axioms GTL2.G5_slip_alt
#print axioms GTL2.G9_alpha1_canonical
#print axioms GTL2.G9_alpha1_alt
#print axioms GTL2.G14_shared_H0free
#print axioms GTL2.G14_tied_canonical
#print axioms GTL2.G14_tied_alt
#print axioms GTL2.G14_share_B6P
#print axioms GTL2.G14_share_B5c
#print axioms GTL2.G14_share_B5a
#print axioms GTL2.G14_share_541
#print axioms GTL2.count_certified_canonical
#print axioms GTL2.count_certified_alt
