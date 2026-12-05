/-
GTL3_PROPOSED_MUTATE: one planted twin per theorem of GTL3_PROPOSED.lean; every twin must fail to compile.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

namespace GTL3PM

inductive Field | metric | khronon | covectorP | standardModelMatter | newParticleSpecies
  deriving DecidableEq, Repr

def isSpeciesBeyondSM : Field → Bool
  | .newParticleSpecies => true
  | _ => false

/-- TWIN of G7_under_P7: a particle species added to the list. -/
theorem TWIN_G7_under_P7 :
    ∀ f ∈ ([.metric, .khronon, .covectorP, .standardModelMatter, .newParticleSpecies] : List Field),
      isSpeciesBeyondSM f = false := by decide

/-- TWIN of G14_under_P14a: form B's chi2 moved by +0.6. -/
theorem TWIN_G14_under_P14a :
    (/- fact G14_L6P_k -/ (6 : ℚ)) = (/- fact G14_B6P_k -/ (6 : ℚ)) ∧
    |(/- plant -/ (37333558 / 10 ^ 4 : ℚ)) - (/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ))|
      ≤ (/- fact G14_shared -/ (5 / 10 : ℚ)) := by
  norm_num [abs_le]

/-- TWIN of G14_under_P14b_canonical: the tied fit's chi2 moved down by 2. -/
theorem TWIN_G14_under_P14b_canonical :
    ¬ (((/- plant -/ (37381571 / 10 ^ 4 : ℚ)) + 2 * (/- fact G14_B5c_k -/ (5 : ℚ))) -
        ((/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ)) + 2 * (/- fact G14_L6P_k -/ (6 : ℚ)))
        ≤ (/- fact G14_aic -/ (4 : ℚ))) := by
  norm_num

/-- TWIN of G14_under_P14b_alt: the tied fit's chi2 moved down by 2. -/
theorem TWIN_G14_under_P14b_alt :
    ¬ (((/- plant -/ (37382221 / 10 ^ 4 : ℚ)) + 2 * (/- fact G14_B5a_k -/ (5 : ℚ))) -
        ((/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ)) + 2 * (/- fact G14_L6P_k -/ (6 : ℚ)))
        ≤ (/- fact G14_aic -/ (4 : ℚ))) := by
  norm_num

/-- TWIN of G5r_under_P5r_canonical: the ratio moved to 0.3. -/
theorem TWIN_G5r_under_P5r_canonical :
    (/- plant -/ (3 / 10 : ℚ)) < (/- fact G5r_A_can -/ (206 / 1000 : ℚ)) := by norm_num

/-- TWIN of G5r_under_P5r_alt: the ratio moved to 0.3. -/
theorem TWIN_G5r_under_P5r_alt :
    (/- plant -/ (3 / 10 : ℚ)) < (/- fact G5r_A_alt -/ (187 / 1000 : ℚ)) := by norm_num

end GTL3PM
