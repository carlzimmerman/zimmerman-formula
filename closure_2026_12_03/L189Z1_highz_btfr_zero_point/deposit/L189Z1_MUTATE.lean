/-
L189Z1: Lean certificate for the arithmetic the L189Z1 note states, and nothing else.
Every number is a fact read from the lane's outputs by L189Z1_build.py (marked /- fact ID -/); L189Z1_audit.py checks each against L189Z1_facts.json.
It certifies that each printed word follows from its printed numbers under the frozen thresholds (FROZEN_CRITERIA.md
section 4), that K-L fails as printed, and the comparisons the note states. It certifies nothing about the physics,
rule 6, XJ1's layout or the code paths.
kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace L189Z1

theorem gap_lambda_canonical :
    ¬ (|((/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact w.canonical.Lambda.DBmax -/ (0.069 : ℝ))) - (/- fact w.canonical.Lambda.gap -/ (0.161 : ℝ))| ≤ (0.0006 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem word_lambda_canonical :
    ¬ ((/- fact w.canonical.Lambda.gap -/ (0.161 : ℝ)) < (/- fact rule.sep10 -/ (0.2 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hubble_lambda_canonical :
    ¬ ((/- fact rule.sep -/ (0.26 : ℝ)) ≤ (/- fact w.canonical.Lambda.gapH -/ (0.507 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem gap_desimid_canonical :
    ¬ (|((/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact w.canonical.DESI-mid.DBmax -/ (0.0097 : ℝ))) - (/- fact w.canonical.DESI-mid.gap -/ (0.22 : ℝ))| ≤ (0.0006 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem word_desimid_canonical :
    ¬ ((/- fact rule.sep10 -/ (0.2 : ℝ)) ≤ (/- fact w.canonical.DESI-mid.gap -/ (0.22 : ℝ)) ∧ (/- fact w.canonical.DESI-mid.gap -/ (0.22 : ℝ)) < (/- fact rule.sep -/ (0.26 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hubble_desimid_canonical :
    ¬ ((/- fact rule.sep -/ (0.26 : ℝ)) ≤ (/- fact w.canonical.DESI-mid.gapH -/ (0.566 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem gap_desihi_canonical :
    ¬ (|((/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact w.canonical.DESI-hi.DBmax -/ (0.0407 : ℝ))) - (/- fact w.canonical.DESI-hi.gap -/ (0.189 : ℝ))| ≤ (0.0006 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem word_desihi_canonical :
    ¬ ((/- fact w.canonical.DESI-hi.gap -/ (0.189 : ℝ)) < (/- fact rule.sep10 -/ (0.2 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hubble_desihi_canonical :
    ¬ ((/- fact rule.sep -/ (0.26 : ℝ)) ≤ (/- fact w.canonical.DESI-hi.gapH -/ (0.535 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem zero_point_canonical :
    ¬ ((/- fact zp.canonical.absmax -/ (1.929e-16 : ℝ)) ≤ (/- fact rule.zero_tol -/ (0.01 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem grid_driver_canonical :
    ¬ ((/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact g.canonical.9.0_8 -/ (0.069 : ℝ)) < (/- fact rule.sep10 -/ (0.2 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem targets_lambda_canonical :
    ¬ ((/- fact rule.sep10 -/ (0.2 : ℝ)) ≤ (/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - 0 ∧ (/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - 0 < (/- fact rule.sep -/ (0.26 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem targets_desimid_canonical :
    ¬ ((/- fact rule.sep -/ (0.26 : ℝ)) ≤ (/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact inf.canonical.desi_mid_target_max -/ (-0.0685 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem t2_bites_canonical :
    ¬ ((/- fact rule.t2_min -/ (0.1 : ℝ)) ≤ (/- fact t2.canonical -/ (0.555 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem desi_order_M0717_02064_canonical :
    ¬ ((/- fact t.M0717-02064.canonical.DESI-lo -/ (-0.1067 : ℝ)) < (/- fact t.M0717-02064.canonical.DESI-mid -/ (-0.0685 : ℝ)) ∧ (/- fact t.M0717-02064.canonical.DESI-mid -/ (-0.0685 : ℝ)) < (/- fact t.M0717-02064.canonical.DESI-hi -/ (-0.0312 : ℝ)) ∧ (/- fact t.M0717-02064.canonical.DESI-hi -/ (-0.0312 : ℝ)) < 0) := by norm_num [abs_lt, abs_le]

theorem inside_R3_M0717_02064_canonical :
    ¬ ((/- fact t.M0717-02064.canonical.rR3max -/ (0.38 : ℝ)) < 1 ∧ (/- fact t.M0717-02064.canonical.vLmax -/ (50 : ℝ)) < (/- fact t.M0717-02064.canonical.vsmin -/ (213 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem desi_order_A1689B11_canonical :
    ¬ ((/- fact t.A1689B11.canonical.DESI-lo -/ (-0.1564 : ℝ)) < (/- fact t.A1689B11.canonical.DESI-mid -/ (-0.1007 : ℝ)) ∧ (/- fact t.A1689B11.canonical.DESI-mid -/ (-0.1007 : ℝ)) < (/- fact t.A1689B11.canonical.DESI-hi -/ (-0.0475 : ℝ)) ∧ (/- fact t.A1689B11.canonical.DESI-hi -/ (-0.0475 : ℝ)) < 0) := by norm_num [abs_lt, abs_le]

theorem inside_R3_A1689B11_canonical :
    ¬ ((/- fact t.A1689B11.canonical.rR3max -/ (0.12 : ℝ)) < 1 ∧ (/- fact t.A1689B11.canonical.vLmax -/ (138 : ℝ)) < (/- fact t.A1689B11.canonical.vsmin -/ (175 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem gap_lambda_alt :
    ¬ (|((/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact w.alt.Lambda.DBmax -/ (0.0386 : ℝ))) - (/- fact w.alt.Lambda.gap -/ (0.191 : ℝ))| ≤ (0.0006 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem word_lambda_alt :
    ¬ ((/- fact w.alt.Lambda.gap -/ (0.191 : ℝ)) < (/- fact rule.sep10 -/ (0.2 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hubble_lambda_alt :
    ¬ ((/- fact rule.sep -/ (0.26 : ℝ)) ≤ (/- fact w.alt.Lambda.gapH -/ (0.537 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem gap_desimid_alt :
    ¬ (|((/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact w.alt.DESI-mid.DBmax -/ (-0.0229 : ℝ))) - (/- fact w.alt.DESI-mid.gap -/ (0.253 : ℝ))| ≤ (0.0006 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem word_desimid_alt :
    ¬ ((/- fact rule.sep10 -/ (0.2 : ℝ)) ≤ (/- fact w.alt.DESI-mid.gap -/ (0.253 : ℝ)) ∧ (/- fact w.alt.DESI-mid.gap -/ (0.253 : ℝ)) < (/- fact rule.sep -/ (0.26 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hubble_desimid_alt :
    ¬ ((/- fact rule.sep -/ (0.26 : ℝ)) ≤ (/- fact w.alt.DESI-mid.gapH -/ (0.599 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem gap_desihi_alt :
    ¬ (|((/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact w.alt.DESI-hi.DBmax -/ (0.0093 : ℝ))) - (/- fact w.alt.DESI-hi.gap -/ (0.221 : ℝ))| ≤ (0.0006 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem word_desihi_alt :
    ¬ ((/- fact rule.sep10 -/ (0.2 : ℝ)) ≤ (/- fact w.alt.DESI-hi.gap -/ (0.221 : ℝ)) ∧ (/- fact w.alt.DESI-hi.gap -/ (0.221 : ℝ)) < (/- fact rule.sep -/ (0.26 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hubble_desihi_alt :
    ¬ ((/- fact rule.sep -/ (0.26 : ℝ)) ≤ (/- fact w.alt.DESI-hi.gapH -/ (0.567 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem zero_point_alt :
    ¬ ((/- fact zp.alt.absmax -/ (3.375e-16 : ℝ)) ≤ (/- fact rule.zero_tol -/ (0.01 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem grid_driver_alt :
    ¬ ((/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact g.alt.9.0_8 -/ (0.0386 : ℝ)) < (/- fact rule.sep10 -/ (0.2 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem targets_lambda_alt :
    ¬ ((/- fact rule.sep10 -/ (0.2 : ℝ)) ≤ (/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - 0 ∧ (/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - 0 < (/- fact rule.sep -/ (0.26 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem targets_desimid_alt :
    ¬ ((/- fact rule.sep -/ (0.26 : ℝ)) ≤ (/- fact rule.lcdm_lo_used -/ (0.23 : ℝ)) - (/- fact inf.alt.desi_mid_target_max -/ (-0.0685 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem t2_bites_alt :
    ¬ ((/- fact rule.t2_min -/ (0.1 : ℝ)) ≤ (/- fact t2.alt -/ (0.513 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem desi_order_M0717_02064_alt :
    ¬ ((/- fact t.M0717-02064.alt.DESI-lo -/ (-0.1067 : ℝ)) < (/- fact t.M0717-02064.alt.DESI-mid -/ (-0.0685 : ℝ)) ∧ (/- fact t.M0717-02064.alt.DESI-mid -/ (-0.0685 : ℝ)) < (/- fact t.M0717-02064.alt.DESI-hi -/ (-0.0312 : ℝ)) ∧ (/- fact t.M0717-02064.alt.DESI-hi -/ (-0.0312 : ℝ)) < 0) := by norm_num [abs_lt, abs_le]

theorem inside_R3_M0717_02064_alt :
    ¬ ((/- fact t.M0717-02064.alt.rR3max -/ (0.38 : ℝ)) < 1 ∧ (/- fact t.M0717-02064.alt.vLmax -/ (50 : ℝ)) < (/- fact t.M0717-02064.alt.vsmin -/ (258 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem desi_order_A1689B11_alt :
    ¬ ((/- fact t.A1689B11.alt.DESI-lo -/ (-0.1564 : ℝ)) < (/- fact t.A1689B11.alt.DESI-mid -/ (-0.1007 : ℝ)) ∧ (/- fact t.A1689B11.alt.DESI-mid -/ (-0.1007 : ℝ)) < (/- fact t.A1689B11.alt.DESI-hi -/ (-0.0475 : ℝ)) ∧ (/- fact t.A1689B11.alt.DESI-hi -/ (-0.0475 : ℝ)) < 0) := by norm_num [abs_lt, abs_le]

theorem inside_R3_A1689B11_alt :
    ¬ ((/- fact t.A1689B11.alt.rR3max -/ (0.12 : ℝ)) < 1 ∧ (/- fact t.A1689B11.alt.vLmax -/ (138 : ℝ)) < (/- fact t.A1689B11.alt.vsmin -/ (211 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem kl_fails :
    ¬ ((/- fact rule.kl_tol -/ (0.02 : ℝ)) < |(/- fact kl.lo -/ (0.096 : ℝ)) - (/- fact rule.paper14_lo -/ (0.23 : ℝ))| ∧ (/- fact rule.kl_tol -/ (0.02 : ℝ)) < |(/- fact kl.hi -/ (0.58 : ℝ)) - (/- fact rule.paper14_hi -/ (0.46 : ℝ))|) := by norm_num [abs_lt, abs_le]

theorem kl_dm14_lower_edge_not_reproduced :
    ¬ ((/- fact rule.kl_tol -/ (0.02 : ℝ)) < |(/- fact kl.dm14_m -/ (0.2 : ℝ)) - (/- fact rule.paper14_lo -/ (0.23 : ℝ))| + 0.0005) := by norm_num [abs_lt, abs_le]

theorem check_agrees :
    ¬ ((/- fact check.worst -/ (6.0e-15 : ℝ)) ≤ (/- fact rule.check_tol -/ (0.001 : ℝ))) := by norm_num [abs_lt, abs_le]

end L189Z1
