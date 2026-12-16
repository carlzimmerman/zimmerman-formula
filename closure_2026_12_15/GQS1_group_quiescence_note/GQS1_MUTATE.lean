/-
GQS1: Lean certificate for the comparisons the GQS1 note states, and nothing else. Every number is a fact read
by GQS1_build.py from the committed results of QW18-QW29 (marked /- fact ID -/). It certifies nothing about the
physics, the pipeline or the lanes' twins. Information only; kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace GQS1_MUTATE

theorem halfA_over_five :
    ¬ ((5 : ℝ) < (/- fact qw29.zA -/ (9.812182973842962 : ℝ))) := by norm_num [abs_lt]

theorem halfB_over_five :
    ¬ ((5 : ℝ) < (/- fact qw29.zB -/ (11.098191625613902 : ℝ))) := by norm_num [abs_lt]

theorem halves_agree :
    ¬ (|(/- fact qw29.zdiff -/ (-1.5153282833749586 : ℝ))| < 2) := by norm_num [abs_lt]

theorem no_heldout_slope :
    ¬ (|(/- fact qw29.zhold -/ (1.211185796923125 : ℝ))| < 2) := by norm_num [abs_lt]

theorem halfA_positive :
    ¬ ((0 : ℝ) < (/- fact qw29.betaA -/ (0.04941733490241244 : ℝ))) := by norm_num [abs_lt]

theorem halfB_positive :
    ¬ ((0 : ℝ) < (/- fact qw29.betaB -/ (0.060681904879706434 : ℝ))) := by norm_num [abs_lt]

theorem full_model_over_five :
    ¬ ((5 : ℝ) < (/- fact qw27.E.z -/ (14.628277034959646 : ℝ))) := by norm_num [abs_lt]

theorem satellites_over_five :
    ¬ ((5 : ℝ) < (/- fact qw24.sq.z -/ (33.390682255782174 : ℝ))) := by norm_num [abs_lt]

theorem central_negative :
    ¬ ((/- fact qw24.cq.s -/ (-0.013442404459652195 : ℝ)) < 0) := by norm_num [abs_lt]

theorem quiescent_colder :
    ¬ ((/- fact qw28.D.mean -/ (-0.08731241988333782 : ℝ)) < 0 ∧ (/- fact qw28.D.z -/ (-16.582861056999253 : ℝ)) < -5) := by norm_num [abs_lt]

theorem bias_model_survives :
    ¬ ((5 : ℝ) < (/- fact qw28.B.z -/ (13.014679504722748 : ℝ))) := by norm_num [abs_lt]

theorem halo_control_survives :
    ¬ ((5 : ℝ) < (/- fact qw21.halo.z -/ (27.8 : ℝ))) := by norm_num [abs_lt]

theorem mean_residual_positive :
    ¬ ((0 : ℝ) < (/- fact qw18.meanr.c -/ (0.2376 : ℝ)) ∧ (0 : ℝ) < (/- fact qw18.meanr.a -/ (0.217 : ℝ))) := by norm_num [abs_lt]

end GQS1_MUTATE
