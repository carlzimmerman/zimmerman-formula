/-
DR4RES1 MUTATE twin: every theorem below is the negation of the certified one, with the same proof; each must fail.
Every number is a fact read from a source file at build time by DR4RES1_generate.py (marked /- fact ID -/);
DR4RES1_audit.py checks each against its source. The certificate shows that each printed label follows from its
printed numbers under the frozen rule (LFL1 criteria section 3; mwb1_score.py label and scalar_label;
dr4_outcome_map.py rows, label and r_label), and the comparisons the note writes in words.
It certifies nothing about the physics, the data, or the scorers' code paths.
EARLY NOTE: the [7(e)] distances only (decision 2026-12-02j).
kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace DR4RES1EM

theorem e7_canonical_ref0 :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.ref0 -/ (1.000 : ℝ))) - (/- fact e7.canonical.d0 -/ (1.36 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.d0 -/ (1.36 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_canonical_ref1 :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.ref1 -/ (1.1614 : ℝ))) - (/- fact e7.canonical.d1 -/ (-1.57 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.d1 -/ (-1.57 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_canonical_ref2 :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.ref2 -/ (1.1814 : ℝ))) - (/- fact e7.canonical.d2 -/ (-1.93 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.d2 -/ (-1.93 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_canonical_ref3 :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.ref3 -/ (1.1917 : ℝ))) - (/- fact e7.canonical.d3 -/ (-2.12 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.d3 -/ (-2.12 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_canonical_ref4 :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.ref4 -/ (1.2267 : ℝ))) - (/- fact e7.canonical.d4 -/ (-2.76 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.d4 -/ (-2.76 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_canonical_ref5 :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.ref5 -/ (1.084 : ℝ))) - (/- fact e7.canonical.d5 -/ (-0.16 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.d5 -/ (-0.16 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_canonical_ref6 :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.ref6 -/ (1.056 : ℝ))) - (/- fact e7.canonical.d6 -/ (0.35 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.d6 -/ (0.35 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_canonical_ref7 :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.ref7 -/ (1.1582 : ℝ))) - (/- fact e7.canonical.d7 -/ (-1.51 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.d7 -/ (-1.51 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_canonical_pref :
    ¬ (|((/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) - (/- fact e7.canonical.pref -/ (1.0000 : ℝ))) - (/- fact e7.canonical.pd -/ (1.36 : ℝ)) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.canonical.raws -/ (0.0550 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.canonical.pd -/ (1.36 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem fit_line_equals_7e_raw_canonical :
    ¬ ((/- fact fit.canonical.g -/ (1.0750 : ℝ)) = (/- fact e7.canonical.rawg -/ (1.0750 : ℝ)) ∧ (/- fact fit.canonical.s -/ (0.0550 : ℝ)) = (/- fact e7.canonical.raws -/ (0.0550 : ℝ))) := by norm_num

theorem e7_alt_ref0 :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.ref0 -/ (1.000 : ℝ))) - (/- fact e7.alt.d0 -/ (1.51 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.d0 -/ (1.51 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_alt_ref1 :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.ref1 -/ (1.1614 : ℝ))) - (/- fact e7.alt.d1 -/ (-1.64 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.d1 -/ (-1.64 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_alt_ref2 :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.ref2 -/ (1.1814 : ℝ))) - (/- fact e7.alt.d2 -/ (-2.03 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.d2 -/ (-2.03 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_alt_ref3 :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.ref3 -/ (1.1917 : ℝ))) - (/- fact e7.alt.d3 -/ (-2.23 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.d3 -/ (-2.23 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_alt_ref4 :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.ref4 -/ (1.2267 : ℝ))) - (/- fact e7.alt.d4 -/ (-2.91 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.d4 -/ (-2.91 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_alt_ref5 :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.ref5 -/ (1.084 : ℝ))) - (/- fact e7.alt.d5 -/ (-0.13 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.d5 -/ (-0.13 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_alt_ref6 :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.ref6 -/ (1.056 : ℝ))) - (/- fact e7.alt.d6 -/ (0.42 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.d6 -/ (0.42 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_alt_ref7 :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.ref7 -/ (1.1582 : ℝ))) - (/- fact e7.alt.d7 -/ (-1.57 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.d7 -/ (-1.57 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem e7_alt_pref :
    ¬ (|((/- fact e7.alt.rawg -/ (1.0775 : ℝ)) - (/- fact e7.alt.pref -/ (1.0000 : ℝ))) - (/- fact e7.alt.pd -/ (1.51 : ℝ)) * (/- fact e7.alt.raws -/ (0.0512 : ℝ))| ≤ (0.005 : ℝ) * (/- fact e7.alt.raws -/ (0.0512 : ℝ)) + (0.00005 : ℝ) * |(/- fact e7.alt.pd -/ (1.51 : ℝ))| + (0.00005 : ℝ)) := by norm_num [abs_le]

theorem fit_line_equals_7e_raw_alt :
    ¬ ((/- fact fit.alt.g -/ (1.0775 : ℝ)) = (/- fact e7.alt.rawg -/ (1.0775 : ℝ)) ∧ (/- fact fit.alt.s -/ (0.0512 : ℝ)) = (/- fact e7.alt.raws -/ (0.0512 : ℝ))) := by norm_num

end DR4RES1EM
