/-
DR4RES1 MUTATE twin: every theorem below is the negation of the certified one, with the same proof; each must fail.
Every number is a fact read from a source file at build time by DR4RES1_generate.py (marked /- fact ID -/);
DR4RES1_audit.py checks each against its source. The certificate shows that each printed label follows from its
printed numbers under the frozen rule (LFL1 criteria section 3; mwb1_score.py label and scalar_label;
dr4_outcome_map.py rows, label and r_label), and the comparisons the note writes in words.
It certifies nothing about the physics, the data, or the scorers' code paths.
Wide-binary part: NOT GENERATED (its result files did not exist at build time).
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

end DR4RES1M
