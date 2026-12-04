#!/usr/bin/env python3
"""GTL2: build GTL2.lean (certificates) and GTL2_MUTATE.lean (one twin per theorem) from gtl2_facts.json.

Placeholders in the templates: {F:id} -> the fact's exact rational, tagged /- fact id -/; {P:id=value} -> a planted
value, tagged /- plant id -/ (twins only). The quadratic Lagrangian L2 is translated from the same string the sympy
check of H1 uses (gtl2_sympy_h1.py L2_STRING).
Run: python3 gtl2_build_lean.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, os, re
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
FACTS = {f["id"]: f for f in json.load(open(os.path.join(HERE, "gtl2_facts.json")))["facts"]}
L2_STRING = "r**2*(psid**2 - 2*phid*psid)/(2*K) + r**2*(P*phid - K*P**2/2) - s*r**2*(Pd + 2*P/r)**2/2"


def rat(v):
    """'3.65e-15' -> '(365 / 10 ^ 17 : ℚ)'; '-0.7e-4' -> '(-7 / 10 ^ 5 : ℚ)'."""
    mant, _, ex = v.partition("e")
    ex = int(ex) if ex else 0
    neg = mant.startswith("-")
    mant = mant.lstrip("-")
    if "." in mant:
        a, b = mant.split(".")
        digits, ex = int(a + b), ex - len(b)
    else:
        digits = int(mant)
    while digits % 10 == 0 and digits != 0 and ex < 0:
        digits //= 10; ex += 1
    sgn = "-" if neg else ""
    if ex >= 0:
        return f"({sgn}{digits * 10 ** ex} : ℚ)"
    return f"({sgn}{digits} / 10 ^ {-ex} : ℚ)"


def value_of(v):
    mant, _, ex = v.partition("e")
    return Fraction(mant) * Fraction(10) ** (int(ex) if ex else 0)


def fill(t):
    t = re.sub(r"\{F:([A-Za-z0-9_]+)\}", lambda m: f"(/- fact {m.group(1)} -/ {rat(FACTS[m.group(1)]['value'])})", t)
    t = re.sub(r"\{P:([A-Za-z0-9_]+)=([-0-9.e]+)\}", lambda m: f"(/- plant {m.group(1)} -/ {rat(m.group(2))})", t)
    return t


L2_LEAN = L2_STRING.replace("**", "^")

HEADER = """/-
GTL2 (closure_2026_12_04/GTL2_uncertified_passing_gates): the uncertified pieces of form B's PASSES gates.
Every literal from a source is an exact rational with a fact tag, read from gtl2_facts.json (sources at origin
38e43279fa, `git show <commit>:<path>`); a src tag marks a hypothesis or formula whose text is a fact.
A theorem here is certified under its stated hypotheses. It certifies nothing about the inputs, the data, or the code
that produced the numbers.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

open Filter Topology Set

namespace GTL2{suffix}

/-- The lane's quadratic Lagrangian (per 4 pi r^2 dr, c = 1, K = 4 pi G): the epsilon^2 part of the record's reduced
Lagrangian with Lambda = mu_K = 0 (hypothesis H1, checked in gtl2_sympy_h1.py against /- src G5_H1_LGR -/ and
/- src G5_H1_LP -/; s is the stiffness: gamma_L for the raw form, 2 c2 for any F with F(0) = F'(0) = 0,
/- src G5_blend_f0 -/). Arguments: phid = Phi', psid = Psi', P, Pd = P'. No undifferentiated Psi appears. -/
noncomputable def L2 (K s r phid psid P Pd : ℝ) : ℝ :=
  {L2}
"""

# ------------------------------------------------------------------ certificates
THMS = {}
THMS["G5_psi_momentum"] = ("""/-- G5 (a): the Psi'-momentum of L2 is r^2 (Psi' - Phi')/K for every stiffness s and every P, P' (exact Taylor
identity), so the linearised Psi equation is (r^2 (Psi1' - Phi1'))' = 0 /- src G5_H1_O1 -/. -/
theorem G5_psi_momentum (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) :
    L2 K s r phid (psid + h) P Pd - L2 K s r phid psid P Pd
      = h * (r ^ 2 * (psid - phid) / K) + h ^ 2 * (r ^ 2 / (2 * K)) := by
  unfold L2; field_simp; ring
""", """/-- TWIN of G5_psi_momentum: planted P-sector coupling r^2 P Psi' added to L2. Must fail. -/
theorem TWIN_G5_psi_momentum (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) :
    (L2 K s r phid (psid + h) P Pd + r ^ 2 * P * (psid + h)) - (L2 K s r phid psid P Pd + r ^ 2 * P * psid)
      = h * (r ^ 2 * (psid - phid) / K) + h ^ 2 * (r ^ 2 / (2 * K)) := by
  unfold L2; field_simp; ring
""")

THMS["G5_phi_momentum"] = ("""/-- G5 (a'): the Phi'-momentum of L2 is -r^2 Psi'/K + r^2 P (exact Taylor identity). -/
theorem G5_phi_momentum (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) :
    L2 K s r (phid + h) psid P Pd - L2 K s r phid psid P Pd
      = h * (-(r ^ 2 * psid / K) + r ^ 2 * P) := by
  unfold L2; field_simp; ring
""", """/-- TWIN of G5_phi_momentum: claimed momentum without the r^2 P term. Must fail. -/
theorem TWIN_G5_phi_momentum (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) :
    L2 K s r (phid + h) psid P Pd - L2 K s r phid psid P Pd
      = h * (-(r ^ 2 * psid / K)) := by
  unfold L2; field_simp; ring
""")

THMS["G5_P_momenta"] = ("""/-- G5 (a''): the P- and P'-variations of L2 (exact Taylor identities), giving the linearised P equation
r^2 Phi' - K r^2 P - 2 s r S + s (r^2 S)' = 0 with S = P' + 2P/r. -/
theorem G5_P_momenta (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) (hr : r ≠ 0) :
    (L2 K s r phid psid (P + h) Pd - L2 K s r phid psid P Pd
      = h * (r ^ 2 * phid - K * r ^ 2 * P - 2 * s * r * (Pd + 2 * P / r)) - h ^ 2 * (K * r ^ 2 / 2 + 2 * s)) ∧
    (L2 K s r phid psid P (Pd + h) - L2 K s r phid psid P Pd
      = h * (-(s * r ^ 2 * (Pd + 2 * P / r))) - h ^ 2 * (s * r ^ 2 / 2)) := by
  constructor <;> (unfold L2; field_simp; ring)
""", """/-- TWIN of G5_P_momenta: stiffness force with the wrong factor (s r instead of 2 s r). Must fail. -/
theorem TWIN_G5_P_momenta (K s r phid psid P Pd h : ℝ) (hK : K ≠ 0) (hr : r ≠ 0) :
    (L2 K s r phid psid (P + h) Pd - L2 K s r phid psid P Pd
      = h * (r ^ 2 * phid - K * r ^ 2 * P - s * r * (Pd + 2 * P / r)) - h ^ 2 * (K * r ^ 2 / 2 + 2 * s)) ∧
    (L2 K s r phid psid P (Pd + h) - L2 K s r phid psid P Pd
      = h * (-(s * r ^ 2 * (Pd + 2 * P / r))) - h ^ 2 * (s * r ^ 2 / 2)) := by
  constructor <;> (unfold L2; field_simp; ring)
""")

SLIP_BODY = """  obtain ⟨B, hB⟩ := isOpen_Ioi.exists_is_const_of_deriv_eq_zero isPreconnected_Ioi hg hpsi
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
"""
THMS["G5_slip_zero"] = ("""/-- G5 (b): zero slip at O(GM). D = Phi1 - Psi1. Hypotheses: the linearised Psi equation (r^2 D')' = 0 on r > 0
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
""" + SLIP_BODY, """/-- TWIN of G5_slip_zero: hypothesis H2 (no point source) dropped. Must fail (D = 1/r is a counterexample). -/
theorem TWIN_G5_slip_zero (D : ℝ → ℝ)
    (hD : DifferentiableOn ℝ D (Ioi 0))
    (hg : DifferentiableOn ℝ (fun r => r ^ 2 * deriv D r) (Ioi 0))
    (hpsi : (Ioi (0:ℝ)).EqOn (deriv (fun r => r ^ 2 * deriv D r)) 0)
    (hnorm : Tendsto D atTop (𝓝 0)) :
    ∀ r ∈ Ioi (0:ℝ), D r = 0 := by
""" + SLIP_BODY)

THMS["G5_source_needed"] = ("""/-- G5 (c): H2 is needed. D = 1/r has constant flux r^2 D' = -1 (so (r^2 D')' = 0) and vanishes at large r, but
is not zero: without the no-source hypothesis the linearised equation allows a slip. -/
theorem G5_source_needed :
    (∀ r ∈ Ioi (0:ℝ), r ^ 2 * deriv (fun x : ℝ => x⁻¹) r = -1) ∧
    Tendsto (fun x : ℝ => x⁻¹) atTop (𝓝 0) ∧ (fun x : ℝ => x⁻¹) 1 ≠ 0 := by
  refine ⟨?_, tendsto_inv_atTop_zero, by norm_num⟩
  intro r hr
  have hr0 : r ≠ 0 := ne_of_gt hr
  rw [deriv_inv]
  field_simp
""", """/-- TWIN of G5_source_needed: claims the counterexample vanishes at r = 1. Must fail. -/
theorem TWIN_G5_source_needed :
    (∀ r ∈ Ioi (0:ℝ), r ^ 2 * deriv (fun x : ℝ => x⁻¹) r = -1) ∧
    Tendsto (fun x : ℝ => x⁻¹) atTop (𝓝 0) ∧ (fun x : ℝ => x⁻¹) 1 = 0 := by
  refine ⟨?_, tendsto_inv_atTop_zero, by norm_num⟩
  intro r hr
  have hr0 : r ≠ 0 := ne_of_gt hr
  rw [deriv_inv]
  field_simp
""")

HEDGE_MAIN = """/-- G5 (d): the record's first-order hedgehog solves the three linearised equations of L2 in vacuum
(Phi1 = Psi1 = -m/r + p0 r /- src G5_phi1 -/, K P = p0 /- src G5_P1 -/, p0 = m/L*^2 /- src G5_p0 -/,
s = gamma_L = K L*^2 / 2 /- src G5_gL -/): Phi1' = m/r^2 + p0; the Psi momentum vanishes; the Phi momentum is the
constant -m/K (so its r-derivative vanishes); r^2 S = 2 (p0/K) r has derivative 2 p0/K; the P equation's residual
r^2 Phi1' - K r^2 P - 2 s r S + s (r^2 S)' is 0. -/
theorem G5_hedgehog (m L K r s p0 : ℝ) (hL : L ≠ 0) (hK : K ≠ 0) (hr : r ≠ 0)
    (hs : s = K * L ^ 2 / 2) (hp : p0 = m / L ^ 2) :
"""
HEDGE_TWIN = """/-- TWIN of G5_hedgehog: planted amplitude p0 = m / (2 L*^2). Must fail (the P equation's residual is m/2). -/
theorem TWIN_G5_hedgehog (m L K r s p0 : ℝ) (hL : L ≠ 0) (hK : K ≠ 0) (hr : r ≠ 0)
    (hs : s = K * L ^ 2 / 2) (hp : p0 = m / (2 * L ^ 2)) :
"""
HEDGE_BODY = """    HasDerivAt (fun x => -m / x + p0 * x) (m / r ^ 2 + p0) r ∧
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
"""
THMS["G5_hedgehog"] = (HEDGE_MAIN + HEDGE_BODY, HEDGE_TWIN + HEDGE_BODY)

THMS["G5_slip_canonical"] = ("""/-- G5 numbers, canonical: QX19's blend slip for the v3s column /- src G5_blend_col -/ is below QX19's frozen line. -/
theorem G5_slip_canonical : {F:G5_slip_can} < {F:G5_slip_line} := by norm_num
""", """/-- TWIN of G5_slip_canonical: planted slip 2e-6. Must fail. -/
theorem TWIN_G5_slip_canonical : {P:G5_slip_can=2e-6} < {F:G5_slip_line} := by norm_num
""")
THMS["G5_slip_alt"] = ("""/-- G5 numbers, alt: QX19's blend slip for the v3s column is below QX19's frozen line. -/
theorem G5_slip_alt : {F:G5_slip_alt} < {F:G5_slip_line} := by norm_num
""", """/-- TWIN of G5_slip_alt: planted slip 2e-6. Must fail. -/
theorem TWIN_G5_slip_alt : {P:G5_slip_alt=2e-6} < {F:G5_slip_line} := by norm_num
""")

for ft in ("canonical", "alt"):
    THMS[f"G9_alpha1_{ft}"] = (f"""/-- G9 alpha1 clause, {ft} (one source value for both footings): the derived alpha1 = 0 /- src G9_AX1 -/, widened
by the quoted residual, lies strictly inside the bound the record quotes (CFG291, Shao & Wex 2012, on alpha-hat1;
alpha-hat1 = alpha1 for form B is a hypothesis), and inside the quoted LLR one-sigma interval. -/
theorem G9_alpha1_{ft} :
    {{F:G9_SW_lo}} < {{F:G9_AX1}} - {{F:G9_resid}} ∧ {{F:G9_AX1}} + {{F:G9_resid}} < {{F:G9_SW_hi}} ∧
    {{F:G9_LLR_c}} - {{F:G9_LLR_s}} ≤ {{F:G9_AX1}} - {{F:G9_resid}} ∧ {{F:G9_AX1}} + {{F:G9_resid}} ≤ {{F:G9_LLR_c}} + {{F:G9_LLR_s}} := by
  norm_num
""", f"""/-- TWIN of G9_alpha1_{ft}: planted residual 4e-5. Must fail. -/
theorem TWIN_G9_alpha1_{ft} :
    {{F:G9_SW_lo}} < {{F:G9_AX1}} - {{P:G9_resid=4e-5}} ∧ {{F:G9_AX1}} + {{P:G9_resid=4e-5}} < {{F:G9_SW_hi}} ∧
    {{F:G9_LLR_c}} - {{F:G9_LLR_s}} ≤ {{F:G9_AX1}} - {{P:G9_resid=4e-5}} ∧ {{F:G9_AX1}} + {{P:G9_resid=4e-5}} ≤ {{F:G9_LLR_c}} + {{F:G9_LLR_s}} := by
  norm_num
""")

THMS["G14_shared_H0free"] = ("""/-- G14, CSA1's frozen SHARED rule for the H0-free fits (no footing enters): the same number of free numbers and
|Delta chi2| <= 0.5. This is CSA1's word SHARED, not the gate's PASSES. -/
theorem G14_shared_H0free :
    {F:G14_L6P_k} = {F:G14_B6P_k} ∧ |{F:G14_B6P_chi2} - {F:G14_L6P_chi2}| ≤ {F:G14_line_shared} ∧
    {F:G14_B6P_chi2} = {F:G14_BCS1} := by
  norm_num [abs_le]
""", """/-- TWIN of G14_shared_H0free: planted form B chi2 3733.2558. Must fail. -/
theorem TWIN_G14_shared_H0free :
    {F:G14_L6P_k} = {F:G14_B6P_k} ∧ |{P:G14_B6P_chi2=3733.2558} - {F:G14_L6P_chi2}| ≤ {F:G14_line_shared} ∧
    {F:G14_B6P_chi2} = {F:G14_BCS1} := by
  norm_num [abs_le]
""")
for ft, tag in (("canonical", "B5c"), ("alt", "B5a")):
    THMS[f"G14_tied_{ft}"] = (f"""/-- G14 information, {ft}: form B with h tied to a0 by kappa = 1/2 ({tag}) against LCDM on CSA1's frozen AIC rule
(chi2 + 2 x free numbers): Delta AIC > 4, CSA1's word LCDM STRONGER (without the post hoc tau prior). -/
theorem G14_tied_{ft} :
    ({{F:G14_{tag}_chi2}} + 2 * {{F:G14_{tag}_k}}) - ({{F:G14_L6P_chi2}} + 2 * {{F:G14_L6P_k}}) > {{F:G14_line_aic}} := by
  norm_num
""", f"""/-- TWIN of G14_tied_{ft}: planted tied chi2 3735.0. Must fail. -/
theorem TWIN_G14_tied_{ft} :
    ({{P:G14_{tag}_chi2=3735.0}} + 2 * {{F:G14_{tag}_k}}) - ({{F:G14_L6P_chi2}} + 2 * {{F:G14_L6P_k}}) > {{F:G14_line_aic}} := by
  norm_num
""")
for tag, what in (("B6P", "H0-free form B fit"), ("B5c", "tied canonical fit"), ("B5a", "tied alt fit")):
    THMS[f"G14_share_{tag}"] = (f"""/-- G14 arithmetic, {what}: omega_c = X omega_b to the rounding of the quoted digits (half a unit in the last place
of X, omega_b and omega_c). -/
theorem G14_share_{tag} :
    |{{F:G14_{tag}_X}} * {{F:G14_{tag}_wb}} - {{F:G14_{tag}_wc}}|
      ≤ (1 / 2) * (1 / 10 ^ 4) * {{F:G14_{tag}_wb}} + {{F:G14_{tag}_X}} * ((1 / 2) * (1 / 10 ^ 6)) + (1 / 2) * (1 / 10 ^ 6) := by
  norm_num [abs_le]
""", f"""/-- TWIN of G14_share_{tag}: planted X moved by 0.1. Must fail. -/
theorem TWIN_G14_share_{tag} :
    |{{P:G14_{tag}_X={'5.3137' if tag == 'B6P' else ('5.5096' if tag == 'B5c' else '5.5112')}}} * {{F:G14_{tag}_wb}} - {{F:G14_{tag}_wc}}|
      ≤ (1 / 2) * (1 / 10 ^ 4) * {{F:G14_{tag}_wb}} + {{F:G14_{tag}_X}} * ((1 / 2) * (1 / 10 ^ 6)) + (1 / 2) * (1 / 10 ^ 6) := by
  norm_num [abs_le]
""")
THMS["G14_share_541"] = ("""/-- G14 arithmetic: the share 5.41 is the tied fit's 5.4096 /- src G14_F1A_X -/ to two decimals, and is not the H0-free
fit's 5.2137 to two decimals (the cold share the peaks require moves with H0). -/
theorem G14_share_541 :
    |{F:G14_F1A_X} - {F:G14_share}| ≤ (1 / 2) * (1 / 10 ^ 2) ∧ {F:G14_B5c_X} = {F:G14_F1A_X} ∧
    (1 / 2) * (1 / 10 ^ 2) < |{F:G14_B6P_X} - {F:G14_share}| := by
  norm_num [abs_le, lt_abs]
""", """/-- TWIN of G14_share_541: planted H0-free share 5.4137. Must fail. -/
theorem TWIN_G14_share_541 :
    |{F:G14_F1A_X} - {F:G14_share}| ≤ (1 / 2) * (1 / 10 ^ 2) ∧ {F:G14_B5c_X} = {F:G14_F1A_X} ∧
    (1 / 2) * (1 / 10 ^ 2) < |{P:G14_B6P_X=5.4137} - {F:G14_share}| := by
  norm_num [abs_le, lt_abs]
""")

COUNT = """/-- Count after GTL2 (per footing, identical on canonical and alt, never pooled): form B's 9 PASSES gates with
true = a certificate with a biting twin (GTL1: G1, G3, G4, G6, G12, G9 alpha2; GTL2: G5, G9 alpha1). G9 counts only
with both clauses. -/
def certifiedAfter : List (String × Bool) :=
  [("G1", true), ("G3", true), ("G4", true), ("G5", true), ("G6", true), ("G7", false), ("G9", true && true),
   ("G12", true), ("G14", false)]

theorem count_certified_{ft} : (certifiedAfter.filter (·.2)).length = /- claim -/ 7 ∧ certifiedAfter.length = {F:count_passes} := by decide
"""
COUNT_TWIN = """/-- Count list as in the certificate file. -/
def certifiedAfter : List (String × Bool) :=
  [("G1", true), ("G3", true), ("G4", true), ("G5", true), ("G6", true), ("G7", false), ("G9", true && true),
   ("G12", true), ("G14", false)]

/-- TWIN of count_certified_{ft}: claims 8. Must fail. -/
theorem TWIN_count_certified_{ft} : (certifiedAfter.filter (·.2)).length = /- claim -/ 8 ∧ certifiedAfter.length = {F:count_passes} := by decide
"""


def main():
    main_parts = [HEADER.format(suffix="", L2=L2_LEAN)]
    twin_parts = [HEADER.format(suffix="_MUTATE", L2=L2_LEAN)]
    names = []
    for name, (thm, twin) in THMS.items():
        main_parts.append(fill(thm)); twin_parts.append(fill(twin)); names.append(name)
    main_parts.append(fill(COUNT.replace("{ft}", "canonical") + "\n"
                      + "theorem count_certified_alt : (certifiedAfter.filter (·.2)).length = /- claim -/ 7 ∧ certifiedAfter.length = {F:count_passes} := by decide\n"))
    twin_parts.append(fill(COUNT_TWIN.replace("{ft}", "canonical") +
                      "\n/-- TWIN of count_certified_alt: claims 8. Must fail. -/\n"
                      "theorem TWIN_count_certified_alt : (certifiedAfter.filter (·.2)).length = /- claim -/ 8 ∧ certifiedAfter.length = {F:count_passes} := by decide\n"))
    names += ["count_certified_canonical", "count_certified_alt"]
    axioms = "\n".join(f"#print axioms GTL2.{n}" for n in names)
    main_parts.append("end GTL2\n\n" + axioms + "\n")
    twin_parts.append("end GTL2_MUTATE\n")
    open(os.path.join(HERE, "GTL2.lean"), "w").write("\n".join(main_parts))
    open(os.path.join(HERE, "GTL2_MUTATE.lean"), "w").write("\n".join(twin_parts))
    json.dump(dict(theorems=names, twins=["TWIN_" + n for n in names]), open(os.path.join(HERE, "gtl2_theorems.json"), "w"), indent=1)
    print(f"{len(names)} theorems, {len(names)} twins written")


if __name__ == "__main__":
    main()
