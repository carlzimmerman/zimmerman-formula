/-
DR4RES1 MUTATE twin: every theorem below is the negation of the certified one, with the same proof; each must fail.
Every number is a fact read from a source file at build time by DR4RES1_generate.py (marked /- fact ID -/);
DR4RES1_audit.py checks each against its source. The certificate shows that each printed label follows from its
printed numbers under the frozen rule (LFL1 criteria section 3; mwb1_score.py label and scalar_label;
dr4_outcome_map.py rows, label and r_label), and the comparisons the note writes in words.
It certifies nothing about the physics, the data, or the scorers' code paths.
Wide-binary part: included.
kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace DR4RES1M

theorem lfl1_vector_canonical :
    ¬ (¬ ((/- fact mw.lfl1.canonical.vec.pF -/ (1 : ℝ)) < (/- fact rule.lfl1.both_p -/ (0.0027 : ℝ)) ∧ (/- fact mw.lfl1.canonical.vec.pL -/ (1 : ℝ)) < (/- fact rule.lfl1.both_p -/ (0.0027 : ℝ))) ∧ -(/- fact rule.lfl1.gap -/ (9 : ℝ)) < (/- fact mw.lfl1.canonical.vec.d -/ (-0.48 : ℝ)) ∧ (/- fact mw.lfl1.canonical.vec.d -/ (-0.48 : ℝ)) < (/- fact rule.lfl1.gap -/ (9 : ℝ))) := by norm_num

theorem lfl1_vector_gap_canonical :
    ¬ (|((/- fact mw.lfl1.canonical.vec.best -/ (7.24 : ℝ)) - (/- fact mw.lfl1.canonical.vec.cF -/ (7.72 : ℝ))) - (/- fact mw.lfl1.canonical.vec.d -/ (-0.48 : ℝ))| ≤ (0.015 : ℝ)) := by norm_num [abs_le]

theorem lfl1_P2_Vc_R0_canonical :
    ¬ (¬ ((/- fact mw.lfl1.canonical.P2_Vc_R0.dF -/ (0.00 : ℝ)) ≤ (/- fact rule.lfl1.dcons -/ (2 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.canonical.P2_Vc_R0.dL -/ (0.00 : ℝ))) ∧ ¬ ((/- fact mw.lfl1.canonical.P2_Vc_R0.dL -/ (0.00 : ℝ)) ≤ (/- fact rule.lfl1.dcons -/ (2 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.canonical.P2_Vc_R0.dF -/ (0.00 : ℝ))) ∧ ¬ ((/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.canonical.P2_Vc_R0.dF -/ (0.00 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.canonical.P2_Vc_R0.dL -/ (0.00 : ℝ)))) := by norm_num

theorem lfl1_P2_V20_canonical :
    ¬ (¬ ((/- fact mw.lfl1.canonical.P2_V20.dF -/ (0.00 : ℝ)) ≤ (/- fact rule.lfl1.dcons -/ (2 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.canonical.P2_V20.dL -/ (0.00 : ℝ))) ∧ ¬ ((/- fact mw.lfl1.canonical.P2_V20.dL -/ (0.00 : ℝ)) ≤ (/- fact rule.lfl1.dcons -/ (2 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.canonical.P2_V20.dF -/ (0.00 : ℝ))) ∧ ¬ ((/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.canonical.P2_V20.dF -/ (0.00 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.canonical.P2_V20.dL -/ (0.00 : ℝ)))) := by norm_num

theorem mwb1_vector_canonical :
    ¬ (¬ (((/- fact rule.mwb1.pcons -/ (0.0455 : ℝ)) ≤ (/- fact mw.det.canonical.vec.pF -/ (1.000 : ℝ))) ∧ ((/- fact mw.det.canonical.vec.pR -/ (1.000 : ℝ)) < (/- fact rule.mwb1.pexcl -/ (0.0027 : ℝ)))) ∧ ¬ (((/- fact mw.det.canonical.vec.pF -/ (1.000 : ℝ)) < (/- fact rule.mwb1.pexcl -/ (0.0027 : ℝ))) ∧ ((/- fact rule.mwb1.pcons -/ (0.0455 : ℝ)) ≤ (/- fact mw.det.canonical.vec.pR -/ (1.000 : ℝ)))) ∧ ¬ (((/- fact mw.det.canonical.vec.pF -/ (1.000 : ℝ)) < (/- fact rule.mwb1.pexcl -/ (0.0027 : ℝ))) ∧ ((/- fact mw.det.canonical.vec.pR -/ (1.000 : ℝ)) < (/- fact rule.mwb1.pexcl -/ (0.0027 : ℝ))))) := by norm_num

theorem mwb1_P2_slope_15_22_canonical :
    ¬ ((/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ)) < (/- fact mw.det.canonical.P2_slope_15_22.flo -/ (-0.1724 : ℝ)) ∧ (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ)) < (/- fact mw.det.canonical.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) ∧ (¬ ((((/- fact mw.det.canonical.P2_slope_15_22.flo -/ (-0.1724 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ))) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ))))) ∧ ¬ (((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_slope_15_22.flo -/ (-0.1724 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ)))) ∧ (((/- fact mw.det.canonical.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ)))) ∧ ¬ (((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_slope_15_22.flo -/ (-0.1724 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ)))) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ))))))) := by norm_num

theorem mwb1_P2_slope_15_22_canonical_dF :
    ¬ (|((/- fact mw.det.canonical.P2_slope_15_22.flo -/ (-0.1724 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ))) - (/- fact mw.det.canonical.P2_slope_15_22.dF -/ (1.76 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_slope_15_22_canonical_dR :
    ¬ (|((/- fact mw.det.canonical.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_22.m -/ (-0.3062 : ℝ))) - (/- fact mw.det.canonical.P2_slope_15_22.dR -/ (1.71 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.canonical.P2_slope_15_22.s -/ (0.0762 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_slope_15_27p5_canonical :
    ¬ ((/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ)) < (/- fact mw.det.canonical.P2_slope_15_27.5.flo -/ (-0.1573 : ℝ)) ∧ (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ)) < (/- fact mw.det.canonical.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) ∧ (¬ ((((/- fact mw.det.canonical.P2_slope_15_27.5.flo -/ (-0.1573 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ))) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))))) ∧ ¬ (((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_slope_15_27.5.flo -/ (-0.1573 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ)))) ∧ (((/- fact mw.det.canonical.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ)))) ∧ ¬ (((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_slope_15_27.5.flo -/ (-0.1573 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ)))) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))))))) := by norm_num

theorem mwb1_P2_slope_15_27p5_canonical_dF :
    ¬ (|((/- fact mw.det.canonical.P2_slope_15_27.5.flo -/ (-0.1573 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))) - (/- fact mw.det.canonical.P2_slope_15_27.5.dF -/ (2.10 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_slope_15_27p5_canonical_dR :
    ¬ (|((/- fact mw.det.canonical.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) - (/- fact mw.det.canonical.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))) - (/- fact mw.det.canonical.P2_slope_15_27.5.dR -/ (1.75 : ℝ)) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.canonical.P2_slope_15_27.5.s -/ (0.0722 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_V20_canonical :
    ¬ (((/- fact mw.det.canonical.P2_V20.flo -/ (193.9414 : ℝ)) ≤ (/- fact mw.det.canonical.P2_V20.m -/ (202.5020 : ℝ)) ∧ (/- fact mw.det.canonical.P2_V20.m -/ (202.5020 : ℝ)) ≤ (/- fact mw.det.canonical.P2_V20.fhi -/ (204.8192 : ℝ))) ∧ (/- fact mw.det.canonical.P2_V20.m -/ (202.5020 : ℝ)) < (/- fact mw.det.canonical.P2_V20.rlo -/ (207.2227 : ℝ)) ∧ (¬ ((True) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_V20.s -/ (8.8143 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_V20.rlo -/ (207.2227 : ℝ)) - (/- fact mw.det.canonical.P2_V20.m -/ (202.5020 : ℝ))))) ∧ ¬ ((False) ∧ (((/- fact mw.det.canonical.P2_V20.rlo -/ (207.2227 : ℝ)) - (/- fact mw.det.canonical.P2_V20.m -/ (202.5020 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.canonical.P2_V20.s -/ (8.8143 : ℝ)))) ∧ ¬ ((False) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_V20.s -/ (8.8143 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_V20.rlo -/ (207.2227 : ℝ)) - (/- fact mw.det.canonical.P2_V20.m -/ (202.5020 : ℝ))))))) := by norm_num

theorem mwb1_P2_V20_canonical_dF :
    ¬ ((/- fact mw.det.canonical.P2_V20.dF -/ (0.00 : ℝ)) = 0) := by norm_num

theorem mwb1_P2_V20_canonical_dR :
    ¬ (|((/- fact mw.det.canonical.P2_V20.rlo -/ (207.2227 : ℝ)) - (/- fact mw.det.canonical.P2_V20.m -/ (202.5020 : ℝ))) - (/- fact mw.det.canonical.P2_V20.dR -/ (0.54 : ℝ)) * (/- fact mw.det.canonical.P2_V20.s -/ (8.8143 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.canonical.P2_V20.s -/ (8.8143 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_Vc_R0_canonical :
    ¬ (((/- fact mw.det.canonical.P2_Vc_R0.flo -/ (217.5782 : ℝ)) ≤ (/- fact mw.det.canonical.P2_Vc_R0.m -/ (229.1496 : ℝ)) ∧ (/- fact mw.det.canonical.P2_Vc_R0.m -/ (229.1496 : ℝ)) ≤ (/- fact mw.det.canonical.P2_Vc_R0.fhi -/ (234.7312 : ℝ))) ∧ (/- fact mw.det.canonical.P2_Vc_R0.m -/ (229.1496 : ℝ)) < (/- fact mw.det.canonical.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) ∧ (¬ ((True) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_Vc_R0.s -/ (9.7999 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) - (/- fact mw.det.canonical.P2_Vc_R0.m -/ (229.1496 : ℝ))))) ∧ ¬ ((False) ∧ (((/- fact mw.det.canonical.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) - (/- fact mw.det.canonical.P2_Vc_R0.m -/ (229.1496 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.canonical.P2_Vc_R0.s -/ (9.7999 : ℝ)))) ∧ ¬ ((False) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.canonical.P2_Vc_R0.s -/ (9.7999 : ℝ)) ≤ ((/- fact mw.det.canonical.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) - (/- fact mw.det.canonical.P2_Vc_R0.m -/ (229.1496 : ℝ))))))) := by norm_num

theorem mwb1_P2_Vc_R0_canonical_dF :
    ¬ ((/- fact mw.det.canonical.P2_Vc_R0.dF -/ (0.00 : ℝ)) = 0) := by norm_num

theorem mwb1_P2_Vc_R0_canonical_dR :
    ¬ (|((/- fact mw.det.canonical.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) - (/- fact mw.det.canonical.P2_Vc_R0.m -/ (229.1496 : ℝ))) - (/- fact mw.det.canonical.P2_Vc_R0.dR -/ (0.49 : ℝ)) * (/- fact mw.det.canonical.P2_Vc_R0.s -/ (9.7999 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.canonical.P2_Vc_R0.s -/ (9.7999 : ℝ))) := by norm_num [abs_le]

theorem lfl1_vector_alt :
    ¬ (¬ ((/- fact mw.lfl1.alt.vec.pF -/ (1 : ℝ)) < (/- fact rule.lfl1.both_p -/ (0.0027 : ℝ)) ∧ (/- fact mw.lfl1.alt.vec.pL -/ (1 : ℝ)) < (/- fact rule.lfl1.both_p -/ (0.0027 : ℝ))) ∧ -(/- fact rule.lfl1.gap -/ (9 : ℝ)) < (/- fact mw.lfl1.alt.vec.d -/ (0.23 : ℝ)) ∧ (/- fact mw.lfl1.alt.vec.d -/ (0.23 : ℝ)) < (/- fact rule.lfl1.gap -/ (9 : ℝ))) := by norm_num

theorem lfl1_vector_gap_alt :
    ¬ (|((/- fact mw.lfl1.alt.vec.best -/ (7.24 : ℝ)) - (/- fact mw.lfl1.alt.vec.cF -/ (7.01 : ℝ))) - (/- fact mw.lfl1.alt.vec.d -/ (0.23 : ℝ))| ≤ (0.015 : ℝ)) := by norm_num [abs_le]

theorem lfl1_P2_Vc_R0_alt :
    ¬ (¬ ((/- fact mw.lfl1.alt.P2_Vc_R0.dF -/ (0.00 : ℝ)) ≤ (/- fact rule.lfl1.dcons -/ (2 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.alt.P2_Vc_R0.dL -/ (0.00 : ℝ))) ∧ ¬ ((/- fact mw.lfl1.alt.P2_Vc_R0.dL -/ (0.00 : ℝ)) ≤ (/- fact rule.lfl1.dcons -/ (2 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.alt.P2_Vc_R0.dF -/ (0.00 : ℝ))) ∧ ¬ ((/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.alt.P2_Vc_R0.dF -/ (0.00 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.alt.P2_Vc_R0.dL -/ (0.00 : ℝ)))) := by norm_num

theorem lfl1_P2_V20_alt :
    ¬ (¬ ((/- fact mw.lfl1.alt.P2_V20.dF -/ (0.00 : ℝ)) ≤ (/- fact rule.lfl1.dcons -/ (2 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.alt.P2_V20.dL -/ (0.00 : ℝ))) ∧ ¬ ((/- fact mw.lfl1.alt.P2_V20.dL -/ (0.00 : ℝ)) ≤ (/- fact rule.lfl1.dcons -/ (2 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.alt.P2_V20.dF -/ (0.00 : ℝ))) ∧ ¬ ((/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.alt.P2_V20.dF -/ (0.00 : ℝ)) ∧ (/- fact rule.lfl1.dexcl -/ (3 : ℝ)) ≤ (/- fact mw.lfl1.alt.P2_V20.dL -/ (0.00 : ℝ)))) := by norm_num

theorem mwb1_vector_alt :
    ¬ (¬ (((/- fact rule.mwb1.pcons -/ (0.0455 : ℝ)) ≤ (/- fact mw.det.alt.vec.pF -/ (1.000 : ℝ))) ∧ ((/- fact mw.det.alt.vec.pR -/ (1.000 : ℝ)) < (/- fact rule.mwb1.pexcl -/ (0.0027 : ℝ)))) ∧ ¬ (((/- fact mw.det.alt.vec.pF -/ (1.000 : ℝ)) < (/- fact rule.mwb1.pexcl -/ (0.0027 : ℝ))) ∧ ((/- fact rule.mwb1.pcons -/ (0.0455 : ℝ)) ≤ (/- fact mw.det.alt.vec.pR -/ (1.000 : ℝ)))) ∧ ¬ (((/- fact mw.det.alt.vec.pF -/ (1.000 : ℝ)) < (/- fact rule.mwb1.pexcl -/ (0.0027 : ℝ))) ∧ ((/- fact mw.det.alt.vec.pR -/ (1.000 : ℝ)) < (/- fact rule.mwb1.pexcl -/ (0.0027 : ℝ))))) := by norm_num

theorem mwb1_P2_slope_15_22_alt :
    ¬ ((/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ)) < (/- fact mw.det.alt.P2_slope_15_22.flo -/ (-0.1595 : ℝ)) ∧ (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ)) < (/- fact mw.det.alt.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) ∧ (¬ ((((/- fact mw.det.alt.P2_slope_15_22.flo -/ (-0.1595 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ))) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ)) ≤ ((/- fact mw.det.alt.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ))))) ∧ ¬ (((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ)) ≤ ((/- fact mw.det.alt.P2_slope_15_22.flo -/ (-0.1595 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ)))) ∧ (((/- fact mw.det.alt.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ)))) ∧ ¬ (((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ)) ≤ ((/- fact mw.det.alt.P2_slope_15_22.flo -/ (-0.1595 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ)))) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ)) ≤ ((/- fact mw.det.alt.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ))))))) := by norm_num

theorem mwb1_P2_slope_15_22_alt_dF :
    ¬ (|((/- fact mw.det.alt.P2_slope_15_22.flo -/ (-0.1595 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ))) - (/- fact mw.det.alt.P2_slope_15_22.dF -/ (1.93 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_slope_15_22_alt_dR :
    ¬ (|((/- fact mw.det.alt.P2_slope_15_22.rlo -/ (-0.1761 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_22.m -/ (-0.3062 : ℝ))) - (/- fact mw.det.alt.P2_slope_15_22.dR -/ (1.71 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.alt.P2_slope_15_22.s -/ (0.0762 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_slope_15_27p5_alt :
    ¬ ((/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ)) < (/- fact mw.det.alt.P2_slope_15_27.5.flo -/ (-0.1454 : ℝ)) ∧ (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ)) < (/- fact mw.det.alt.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) ∧ (¬ ((((/- fact mw.det.alt.P2_slope_15_27.5.flo -/ (-0.1454 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ))) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ)) ≤ ((/- fact mw.det.alt.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))))) ∧ ¬ (((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ)) ≤ ((/- fact mw.det.alt.P2_slope_15_27.5.flo -/ (-0.1454 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ)))) ∧ (((/- fact mw.det.alt.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ)))) ∧ ¬ (((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ)) ≤ ((/- fact mw.det.alt.P2_slope_15_27.5.flo -/ (-0.1454 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ)))) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ)) ≤ ((/- fact mw.det.alt.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))))))) := by norm_num

theorem mwb1_P2_slope_15_27p5_alt_dF :
    ¬ (|((/- fact mw.det.alt.P2_slope_15_27.5.flo -/ (-0.1454 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))) - (/- fact mw.det.alt.P2_slope_15_27.5.dF -/ (2.26 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_slope_15_27p5_alt_dR :
    ¬ (|((/- fact mw.det.alt.P2_slope_15_27.5.rlo -/ (-0.1823 : ℝ)) - (/- fact mw.det.alt.P2_slope_15_27.5.m -/ (-0.3089 : ℝ))) - (/- fact mw.det.alt.P2_slope_15_27.5.dR -/ (1.75 : ℝ)) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.alt.P2_slope_15_27.5.s -/ (0.0722 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_V20_alt :
    ¬ (((/- fact mw.det.alt.P2_V20.flo -/ (200.9207 : ℝ)) ≤ (/- fact mw.det.alt.P2_V20.m -/ (202.5020 : ℝ)) ∧ (/- fact mw.det.alt.P2_V20.m -/ (202.5020 : ℝ)) ≤ (/- fact mw.det.alt.P2_V20.fhi -/ (212.0109 : ℝ))) ∧ (/- fact mw.det.alt.P2_V20.m -/ (202.5020 : ℝ)) < (/- fact mw.det.alt.P2_V20.rlo -/ (207.2227 : ℝ)) ∧ (¬ ((True) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_V20.s -/ (8.8143 : ℝ)) ≤ ((/- fact mw.det.alt.P2_V20.rlo -/ (207.2227 : ℝ)) - (/- fact mw.det.alt.P2_V20.m -/ (202.5020 : ℝ))))) ∧ ¬ ((False) ∧ (((/- fact mw.det.alt.P2_V20.rlo -/ (207.2227 : ℝ)) - (/- fact mw.det.alt.P2_V20.m -/ (202.5020 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.alt.P2_V20.s -/ (8.8143 : ℝ)))) ∧ ¬ ((False) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_V20.s -/ (8.8143 : ℝ)) ≤ ((/- fact mw.det.alt.P2_V20.rlo -/ (207.2227 : ℝ)) - (/- fact mw.det.alt.P2_V20.m -/ (202.5020 : ℝ))))))) := by norm_num

theorem mwb1_P2_V20_alt_dF :
    ¬ ((/- fact mw.det.alt.P2_V20.dF -/ (0.00 : ℝ)) = 0) := by norm_num

theorem mwb1_P2_V20_alt_dR :
    ¬ (|((/- fact mw.det.alt.P2_V20.rlo -/ (207.2227 : ℝ)) - (/- fact mw.det.alt.P2_V20.m -/ (202.5020 : ℝ))) - (/- fact mw.det.alt.P2_V20.dR -/ (0.54 : ℝ)) * (/- fact mw.det.alt.P2_V20.s -/ (8.8143 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.alt.P2_V20.s -/ (8.8143 : ℝ))) := by norm_num [abs_le]

theorem mwb1_P2_Vc_R0_alt :
    ¬ (((/- fact mw.det.alt.P2_Vc_R0.flo -/ (222.8581 : ℝ)) ≤ (/- fact mw.det.alt.P2_Vc_R0.m -/ (229.1496 : ℝ)) ∧ (/- fact mw.det.alt.P2_Vc_R0.m -/ (229.1496 : ℝ)) ≤ (/- fact mw.det.alt.P2_Vc_R0.fhi -/ (240.0346 : ℝ))) ∧ (/- fact mw.det.alt.P2_Vc_R0.m -/ (229.1496 : ℝ)) < (/- fact mw.det.alt.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) ∧ (¬ ((True) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_Vc_R0.s -/ (9.7999 : ℝ)) ≤ ((/- fact mw.det.alt.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) - (/- fact mw.det.alt.P2_Vc_R0.m -/ (229.1496 : ℝ))))) ∧ ¬ ((False) ∧ (((/- fact mw.det.alt.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) - (/- fact mw.det.alt.P2_Vc_R0.m -/ (229.1496 : ℝ))) ≤ (/- fact rule.mwb1.dcons -/ (2 : ℝ)) * (/- fact mw.det.alt.P2_Vc_R0.s -/ (9.7999 : ℝ)))) ∧ ¬ ((False) ∧ ((/- fact rule.mwb1.dexcl -/ (3 : ℝ)) * (/- fact mw.det.alt.P2_Vc_R0.s -/ (9.7999 : ℝ)) ≤ ((/- fact mw.det.alt.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) - (/- fact mw.det.alt.P2_Vc_R0.m -/ (229.1496 : ℝ))))))) := by norm_num

theorem mwb1_P2_Vc_R0_alt_dF :
    ¬ ((/- fact mw.det.alt.P2_Vc_R0.dF -/ (0.00 : ℝ)) = 0) := by norm_num

theorem mwb1_P2_Vc_R0_alt_dR :
    ¬ (|((/- fact mw.det.alt.P2_Vc_R0.rlo -/ (233.9117 : ℝ)) - (/- fact mw.det.alt.P2_Vc_R0.m -/ (229.1496 : ℝ))) - (/- fact mw.det.alt.P2_Vc_R0.dR -/ (0.49 : ℝ)) * (/- fact mw.det.alt.P2_Vc_R0.s -/ (9.7999 : ℝ))| ≤ (0.005 : ℝ) * (/- fact mw.det.alt.P2_Vc_R0.s -/ (9.7999 : ℝ))) := by norm_num [abs_le]

theorem mw_slope_dF_vs_dR_canonical :
    ¬ ((/- fact mw.det.canonical.P2_slope_15_27.5.dF -/ (2.10 : ℝ)) > (/- fact mw.det.canonical.P2_slope_15_27.5.dR -/ (1.75 : ℝ))) := by norm_num

theorem mw_slope_dF_vs_dR_alt :
    ¬ ((/- fact mw.det.alt.P2_slope_15_27.5.dF -/ (2.26 : ℝ)) > (/- fact mw.det.alt.P2_slope_15_27.5.dR -/ (1.75 : ℝ))) := by norm_num

theorem mw_vector_chi2_fitted_halo_vs_formB_canonical :
    ¬ ((/- fact mw.det.canonical.vec.cR -/ (6.06 : ℝ)) < (/- fact mw.det.canonical.vec.cF -/ (7.72 : ℝ))) := by norm_num

theorem mw_vector_chi2_predicted_halo_vs_formB_canonical :
    ¬ ((/- fact mw.lfl1.canonical.vec.best -/ (7.24 : ℝ)) < (/- fact mw.lfl1.canonical.vec.cF -/ (7.72 : ℝ))) := by norm_num

theorem mw_vector_chi2_fitted_halo_vs_formB_alt :
    ¬ ((/- fact mw.det.alt.vec.cR -/ (6.06 : ℝ)) < (/- fact mw.det.alt.vec.cF -/ (7.01 : ℝ))) := by norm_num

theorem mw_vector_chi2_predicted_halo_vs_formB_alt :
    ¬ ((/- fact mw.lfl1.alt.vec.best -/ (7.24 : ℝ)) > (/- fact mw.lfl1.alt.vec.cF -/ (7.01 : ℝ))) := by norm_num

theorem wb_label_canonical :
    ¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact rule.wb.guard -/ (1.23 : ℝ)) ∧ (/- fact wb.canonical.sysraw.b -/ (0.04124999999999912 : ℝ)) < (/- fact wb.canonical.gate_ceiling -/ (0.048 : ℝ)) ∧ ¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact rule.wb.newton -/ (1.000 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.b -/ (0.04124999999999912 : ℝ)) ^ 2)) ≤ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ))) ^ 2) ∧ ¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact wb.canonical.raw.anchor -/ (1.1614 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.b -/ (0.04124999999999912 : ℝ)) ^ 2)) ≤ ((/- fact wb.canonical.raw.anchor -/ (1.1614 : ℝ)) - (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ))) ^ 2) ∧ ¬ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) ≤ (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.b -/ (0.04124999999999912 : ℝ)) ^ 2)) ≤ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) ^ 2)) := by norm_num

theorem wb_robustness_a_canonical :
    ¬ (¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact rule.wb.newton -/ (1.000 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.a -/ (0.02 : ℝ)) ^ 2)) ≤ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ))) ^ 2) ∧ ¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact wb.canonical.raw.anchor -/ (1.1614 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.a -/ (0.02 : ℝ)) ^ 2)) ≤ ((/- fact wb.canonical.raw.anchor -/ (1.1614 : ℝ)) - (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ))) ^ 2) ∧ ¬ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) ≤ (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.a -/ (0.02 : ℝ)) ^ 2)) ≤ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) ^ 2)) := by norm_num

theorem wb_robustness_e_canonical :
    ¬ (¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact rule.wb.newton -/ (1.000 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.e -/ (0.019237398472766138 : ℝ)) ^ 2)) ≤ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ))) ^ 2) ∧ ¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact wb.canonical.raw.anchor -/ (1.1614 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.e -/ (0.019237398472766138 : ℝ)) ^ 2)) ≤ ((/- fact wb.canonical.raw.anchor -/ (1.1614 : ℝ)) - (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ))) ^ 2) ∧ ¬ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) ≤ (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.e -/ (0.019237398472766138 : ℝ)) ^ 2)) ≤ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) ^ 2)) := by norm_num

theorem wb_robustness_g2_canonical :
    ¬ (¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact rule.wb.newton -/ (1.000 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.g2 -/ (0.02216990983204 : ℝ)) ^ 2)) ≤ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ))) ^ 2) ∧ ¬ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ≤ (/- fact wb.canonical.raw.anchor -/ (1.1614 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.g2 -/ (0.02216990983204 : ℝ)) ^ 2)) ≤ ((/- fact wb.canonical.raw.anchor -/ (1.1614 : ℝ)) - (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ))) ^ 2) ∧ ¬ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) ≤ (/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.canonical.raw.sigma_fit -/ (0.0475 : ℝ)) ^ 2 + (/- fact wb.canonical.sysraw.g2 -/ (0.02216990983204 : ℝ)) ^ 2)) ≤ ((/- fact wb.canonical.raw.gamma -/ (1.1375 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) ^ 2)) := by norm_num

theorem wb_label_alt :
    ¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact rule.wb.guard -/ (1.23 : ℝ)) ∧ (/- fact wb.alt.sysraw.b -/ (0.02999999999999936 : ℝ)) < (/- fact wb.alt.gate_ceiling -/ (0.058 : ℝ)) ∧ ¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact rule.wb.newton -/ (1.000 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.b -/ (0.02999999999999936 : ℝ)) ^ 2)) ≤ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ))) ^ 2) ∧ ¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact wb.alt.raw.anchor -/ (1.1917 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.b -/ (0.02999999999999936 : ℝ)) ^ 2)) ≤ ((/- fact wb.alt.raw.anchor -/ (1.1917 : ℝ)) - (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ))) ^ 2) ∧ ¬ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) ≤ (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.b -/ (0.02999999999999936 : ℝ)) ^ 2)) ≤ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) ^ 2)) := by norm_num

theorem wb_robustness_a_alt :
    ¬ (¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact rule.wb.newton -/ (1.000 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.a -/ (0.02 : ℝ)) ^ 2)) ≤ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ))) ^ 2) ∧ ¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact wb.alt.raw.anchor -/ (1.1917 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.a -/ (0.02 : ℝ)) ^ 2)) ≤ ((/- fact wb.alt.raw.anchor -/ (1.1917 : ℝ)) - (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ))) ^ 2) ∧ ¬ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) ≤ (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.a -/ (0.02 : ℝ)) ^ 2)) ≤ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) ^ 2)) := by norm_num

theorem wb_robustness_e_alt :
    ¬ (¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact rule.wb.newton -/ (1.000 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.e -/ (0.013817913720360397 : ℝ)) ^ 2)) ≤ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ))) ^ 2) ∧ ¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact wb.alt.raw.anchor -/ (1.1917 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.e -/ (0.013817913720360397 : ℝ)) ^ 2)) ≤ ((/- fact wb.alt.raw.anchor -/ (1.1917 : ℝ)) - (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ))) ^ 2) ∧ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) ≤ (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.e -/ (0.013817913720360397 : ℝ)) ^ 2)) ≤ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) ^ 2)) := by norm_num

theorem wb_robustness_g2_alt :
    ¬ (¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact rule.wb.newton -/ (1.000 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.g2 -/ (0.021937857868149686 : ℝ)) ^ 2)) ≤ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ))) ^ 2) ∧ ¬ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ≤ (/- fact wb.alt.raw.anchor -/ (1.1917 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.g2 -/ (0.021937857868149686 : ℝ)) ^ 2)) ≤ ((/- fact wb.alt.raw.anchor -/ (1.1917 : ℝ)) - (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ))) ^ 2) ∧ ¬ ((/- fact rule.wb.newton -/ (1.000 : ℝ)) ≤ (/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) ∧ ((/- fact wb.k -/ (3.0 : ℝ)) ^ 2 * ((/- fact wb.alt.raw.sigma_fit -/ (0.0487 : ℝ)) ^ 2 + (/- fact wb.alt.sysraw.g2 -/ (0.021937857868149686 : ℝ)) ^ 2)) ≤ ((/- fact wb.alt.raw.gamma -/ (1.1575 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) ^ 2)) := by norm_num

theorem wb_R_label :
    ¬ (¬ ((/- fact rule.wb.rkill -/ (0.01 : ℝ)) ≤ (/- fact wb.R.rawR -/ (1.10325668267963 : ℝ)) - 1 ∧ (/- fact rule.wb.rkk -/ (3.0 : ℝ)) * (/- fact wb.R.rawsigma -/ (0.15904889727419658 : ℝ)) ≤ (/- fact wb.R.rawR -/ (1.10325668267963 : ℝ)) - 1) ∧ ¬ (|(/- fact wb.R.rawR -/ (1.10325668267963 : ℝ)) - 1| < (/- fact rule.wb.rcons -/ (0.01 : ℝ)) ∧ (/- fact rule.wb.rkc -/ (2.0 : ℝ)) * (/- fact wb.R.rawsigma -/ (0.15904889727419658 : ℝ)) ≤ (/- fact rule.wb.rcons -/ (0.01 : ℝ)))) := by norm_num [abs_lt]

theorem printed_total_sigma_canonical :
    ¬ (((/- fact pr.canonical.st -/ (0.0629 : ℝ)) - (0.00005 : ℝ)) ^ 2 ≤ ((/- fact pr.canonical.sf -/ (0.0475 : ℝ)) ^ 2 + (/- fact pr.canonical.sb -/ (0.04124999999999912 : ℝ)) ^ 2) ∧ ((/- fact pr.canonical.sf -/ (0.0475 : ℝ)) ^ 2 + (/- fact pr.canonical.sb -/ (0.04124999999999912 : ℝ)) ^ 2) ≤ ((/- fact pr.canonical.st -/ (0.0629 : ℝ)) + (0.00005 : ℝ)) ^ 2) := by norm_num

theorem printed_distance_newton_canonical :
    ¬ (|((/- fact pr.canonical.g -/ (1.1375 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) - (/- fact pr.canonical.dN -/ (2.19 : ℝ)) * (/- fact pr.canonical.st -/ (0.0629 : ℝ))| ≤ (0.005 : ℝ) * ((/- fact pr.canonical.st -/ (0.0629 : ℝ)) + (0.00005 : ℝ)) + |(/- fact pr.canonical.dN -/ (2.19 : ℝ))| * (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_distance_anchor_canonical :
    ¬ (|((/- fact pr.canonical.A -/ (1.1614 : ℝ)) - (/- fact pr.canonical.g -/ (1.1375 : ℝ))) - (/- fact pr.canonical.dA -/ (0.38 : ℝ)) * (/- fact pr.canonical.st -/ (0.0629 : ℝ))| ≤ (0.005 : ℝ) * ((/- fact pr.canonical.st -/ (0.0629 : ℝ)) + (0.00005 : ℝ)) + |(/- fact pr.canonical.dA -/ (0.38 : ℝ))| * (0.00005 : ℝ) + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_edge_screened_canonical :
    ¬ (|(/- fact pr.canonical.sc -/ (1.1887 : ℝ)) - ((/- fact rule.wb.newton -/ (1.000 : ℝ)) + (/- fact wb.k -/ (3.0 : ℝ)) * (/- fact pr.canonical.st -/ (0.0629 : ℝ)))| ≤ (0.00005 : ℝ) + (/- fact wb.k -/ (3.0 : ℝ)) * (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_edge_law_first_canonical :
    ¬ (|(/- fact pr.canonical.lf -/ (0.9727 : ℝ)) - ((/- fact pr.canonical.A -/ (1.1614 : ℝ)) - (/- fact wb.k -/ (3.0 : ℝ)) * (/- fact pr.canonical.st -/ (0.0629 : ℝ)))| ≤ (0.00005 : ℝ) + (/- fact wb.k -/ (3.0 : ℝ)) * (0.00005 : ℝ) + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_edge_sub_newton_canonical :
    ¬ (|(/- fact pr.canonical.sn -/ (0.8113 : ℝ)) - ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.k -/ (3.0 : ℝ)) * (/- fact pr.canonical.st -/ (0.0629 : ℝ)))| ≤ (0.00005 : ℝ) + (/- fact wb.k -/ (3.0 : ℝ)) * (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_label_rows_canonical :
    ¬ ((/- fact pr.canonical.lf -/ (0.9727 : ℝ)) < (/- fact pr.canonical.g -/ (1.1375 : ℝ)) ∧ (/- fact pr.canonical.g -/ (1.1375 : ℝ)) < (/- fact pr.canonical.sc -/ (1.1887 : ℝ)) ∧ (/- fact pr.canonical.sn -/ (0.8113 : ℝ)) < (/- fact pr.canonical.g -/ (1.1375 : ℝ))) := by norm_num

theorem printed_total_sigma_alt :
    ¬ (((/- fact pr.alt.st -/ (0.0572 : ℝ)) - (0.00005 : ℝ)) ^ 2 ≤ ((/- fact pr.alt.sf -/ (0.0487 : ℝ)) ^ 2 + (/- fact pr.alt.sb -/ (0.02999999999999936 : ℝ)) ^ 2) ∧ ((/- fact pr.alt.sf -/ (0.0487 : ℝ)) ^ 2 + (/- fact pr.alt.sb -/ (0.02999999999999936 : ℝ)) ^ 2) ≤ ((/- fact pr.alt.st -/ (0.0572 : ℝ)) + (0.00005 : ℝ)) ^ 2) := by norm_num

theorem printed_distance_newton_alt :
    ¬ (|((/- fact pr.alt.g -/ (1.1575 : ℝ)) - (/- fact rule.wb.newton -/ (1.000 : ℝ))) - (/- fact pr.alt.dN -/ (2.75 : ℝ)) * (/- fact pr.alt.st -/ (0.0572 : ℝ))| ≤ (0.005 : ℝ) * ((/- fact pr.alt.st -/ (0.0572 : ℝ)) + (0.00005 : ℝ)) + |(/- fact pr.alt.dN -/ (2.75 : ℝ))| * (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_distance_anchor_alt :
    ¬ (|((/- fact pr.alt.A -/ (1.1917 : ℝ)) - (/- fact pr.alt.g -/ (1.1575 : ℝ))) - (/- fact pr.alt.dA -/ (0.60 : ℝ)) * (/- fact pr.alt.st -/ (0.0572 : ℝ))| ≤ (0.005 : ℝ) * ((/- fact pr.alt.st -/ (0.0572 : ℝ)) + (0.00005 : ℝ)) + |(/- fact pr.alt.dA -/ (0.60 : ℝ))| * (0.00005 : ℝ) + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_edge_screened_alt :
    ¬ (|(/- fact pr.alt.sc -/ (1.1716 : ℝ)) - ((/- fact rule.wb.newton -/ (1.000 : ℝ)) + (/- fact wb.k -/ (3.0 : ℝ)) * (/- fact pr.alt.st -/ (0.0572 : ℝ)))| ≤ (0.00005 : ℝ) + (/- fact wb.k -/ (3.0 : ℝ)) * (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_edge_law_first_alt :
    ¬ (|(/- fact pr.alt.lf -/ (1.0201 : ℝ)) - ((/- fact pr.alt.A -/ (1.1917 : ℝ)) - (/- fact wb.k -/ (3.0 : ℝ)) * (/- fact pr.alt.st -/ (0.0572 : ℝ)))| ≤ (0.00005 : ℝ) + (/- fact wb.k -/ (3.0 : ℝ)) * (0.00005 : ℝ) + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_edge_sub_newton_alt :
    ¬ (|(/- fact pr.alt.sn -/ (0.8284 : ℝ)) - ((/- fact rule.wb.newton -/ (1.000 : ℝ)) - (/- fact wb.k -/ (3.0 : ℝ)) * (/- fact pr.alt.st -/ (0.0572 : ℝ)))| ≤ (0.00005 : ℝ) + (/- fact wb.k -/ (3.0 : ℝ)) * (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_label_rows_alt :
    ¬ ((/- fact pr.alt.lf -/ (1.0201 : ℝ)) < (/- fact pr.alt.g -/ (1.1575 : ℝ)) ∧ (/- fact pr.alt.g -/ (1.1575 : ℝ)) < (/- fact pr.alt.sc -/ (1.1716 : ℝ)) ∧ (/- fact pr.alt.sn -/ (0.8284 : ℝ)) < (/- fact pr.alt.g -/ (1.1575 : ℝ))) := by norm_num

theorem printed_R_kill_line :
    ¬ (|(/- fact pr.R.k -/ (1.477 : ℝ)) - (1 + (/- fact rule.wb.rkk -/ (3.0 : ℝ)) * (/- fact pr.R.s -/ (0.1590 : ℝ)))| ≤ (0.00005 : ℝ) * (/- fact rule.wb.rkk -/ (3.0 : ℝ)) + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem printed_R_below_kill_line :
    ¬ ((/- fact pr.R.R -/ (1.1033 : ℝ)) < (/- fact pr.R.k -/ (1.477 : ℝ))) := by norm_num

end DR4RES1M
