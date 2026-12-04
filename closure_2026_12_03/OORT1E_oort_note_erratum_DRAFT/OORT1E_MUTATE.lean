/-
OORT1E (DRAFT, NOT FILED): Lean certificate for the arithmetic the Oort erratum states, and nothing else.
Every number is a fact read from the lanes' committed files by OORT1E_build.py (marked /- fact ID -/) or a
rounding the erratum prints (marked /- printed ... -/); OORT1E_audit.py checks each against OORT1E_facts.json.
Powers are certified by rational bounds (a^7 < r^3 < b^7), never by floating point.
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace OORT1E

theorem v1_ratio_as_printed :
    ¬ (|((/- fact v1.Bpar -/ (1.4732 : ℝ)) / (/- fact v1.Bperp -/ (1.2598 : ℝ))) - (/- printed d.v1ratio 3 -/ (1.169 : ℝ))| < 0.0005 ∧ (/- printed d.v1ratio 3 -/ (1.169 : ℝ)) = (/- fact v1.ratio -/ (1.169 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem reproduced_ratio_rounds_the_same_canonical :
    ¬ (|(/- fact o1.Bpar.canonical -/ (1.47322 : ℝ)) / (/- fact o1.Bperp.canonical -/ (1.25984 : ℝ)) - (/- fact v1.ratio -/ (1.169 : ℝ))| < 0.0005) := by norm_num [abs_lt, abs_le]

theorem v1_spike_power_three_sevenths_by_bounds :
    ¬ (((/- printed d.v1pow 3 -/ (1.069 : ℝ)) - 0.0005) ^ 7 < ((/- fact v1.Bpar -/ (1.4732 : ℝ)) / (/- fact v1.Bperp -/ (1.2598 : ℝ))) ^ 3 ∧ ((/- fact v1.Bpar -/ (1.4732 : ℝ)) / (/- fact v1.Bperp -/ (1.2598 : ℝ))) ^ 3 < ((/- printed d.v1pow 3 -/ (1.069 : ℝ)) + 0.0005) ^ 7) := by norm_num [abs_lt, abs_le]

theorem v1_geff_seventh_root_by_bounds :
    ¬ (((/- printed d.v1geff 3 -/ (1.057 : ℝ)) - 0.0005) ^ 7 < (/- fact v1.Bpar -/ (1.4732 : ℝ)) ∧ (/- fact v1.Bpar -/ (1.4732 : ℝ)) < ((/- printed d.v1geff 3 -/ (1.057 : ℝ)) + 0.0005) ^ 7 ∧ (1 + ((/- fact v1.geff_pct -/ (6.0 : ℝ)) - 0.5) / 100) ^ 7 < (/- fact v1.Bpar -/ (1.4732 : ℝ)) ∧ (/- fact v1.Bpar -/ (1.4732 : ℝ)) < (1 + ((/- fact v1.geff_pct -/ (6.0 : ℝ)) + 0.5) / 100) ^ 7) := by norm_num [abs_lt, abs_le]

theorem delta_as_printed_canonical :
    ¬ (|1 - ((/- fact o1.Bperp.canonical -/ (1.25984 : ℝ)) / (/- fact o1.Bpar.canonical -/ (1.47322 : ℝ))) ^ 2 - (/- fact o1.delta.canonical -/ (0.2687 : ℝ))| < 0.00005 ∧ (/- printed d.delta.canonical 4 -/ (0.2687 : ℝ)) = (/- fact o1.delta.canonical -/ (0.2687 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem delta_as_printed_alt :
    ¬ (|1 - ((/- fact o1.Bperp.alt -/ (1.33433 : ℝ)) / (/- fact o1.Bpar.alt -/ (1.58535 : ℝ))) ^ 2 - (/- fact o1.delta.alt -/ (0.2916 : ℝ))| < 0.00005 ∧ (/- printed d.delta.alt 4 -/ (0.2916 : ℝ)) = (/- fact o1.delta.alt -/ (0.2916 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem power_gates :
    ¬ ((/- fact jpl.canonical.power -/ (0.091 : ℝ)) < 0.5 ∧ (/- fact jpl.alt.power -/ (0.102 : ℝ)) < 0.5 ∧ (/- fact a1.canonical.power -/ (0.121 : ℝ)) < 0.5 ∧ (/- fact a1.alt.power -/ (0.12 : ℝ)) < 0.5 ∧ (/- fact code2.canonical.power -/ (0.38 : ℝ)) < 0.5 ∧ (/- fact code2.alt.power -/ (0.361 : ℝ)) < 0.5 ∧ 0.5 ≤ (/- fact code.canonical.power -/ (0.62 : ℝ)) ∧ 0.5 ≤ (/- fact code.alt.power -/ (0.618 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem code_newton_and_floor_distances_as_printed :
    ¬ (|((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.VN -/ (0.1036209558562946 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- printed d.code.dN 2 -/ (-2.63 : ℝ))| < 0.005 ∧ |((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.floor -/ (0.06217257351377676 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- printed d.code.dfloor 2 -/ (-0.04 : ℝ))| < 0.005 ∧ |((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.VN -/ (0.1036209558562946 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- fact code.canonical.dN -/ (-2.628716766140044 : ℝ))| < 0.0001) := by norm_num [abs_lt, abs_le]

theorem code_bound_and_interval :
    ¬ (|(/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ)) - (/- fact code.B -/ (0.14060735882778358 : ℝ))| < 0.000001 ∧ |(/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ)) - (/- printed d.code.B 4 -/ (0.1406 : ℝ))| < 0.00005 ∧ |(/- fact code.V -/ (0.06145207979215442 : ℝ)) - ((/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ))) - (/- printed d.code.VmB 4 -/ (-0.0792 : ℝ))| < 0.00005 ∧ |(/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- printed d.code.Vtop 4 -/ (0.0615 : ℝ))| < 0.00005 ∧ (/- fact code.V -/ (0.06145207979215442 : ℝ)) < (/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem code_unscreened_distance_as_printed_canonical :
    ¬ (|((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- printed d.code.canonical.dU 2 -/ (3.53 : ℝ))| < 0.005 ∧ |((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- fact code.canonical.dU -/ (3.5296128624555987 : ℝ))| < 0.0001) := by norm_num [abs_lt, abs_le]

theorem code_interval_contains_unscreened_and_word_undecided_canonical :
    ¬ (((/- fact code.V -/ (0.06145207979215442 : ℝ)) - ((/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ)))) < (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ)) ∧ (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ)) < (/- fact code.V -/ (0.06145207979215442 : ℝ)) ∧ 2 < ((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) ∧ (((/- fact code.V -/ (0.06145207979215442 : ℝ)) - ((/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ)))) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) < 3 ∧ -3 < ((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) ∧ |(((/- fact code.V -/ (0.06145207979215442 : ℝ)) - ((/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ)))) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- fact code.canonical.dU_VB -/ (-5.235546565342882 : ℝ))| < 0.0001) := by norm_num [abs_lt, abs_le]

theorem code_unscreened_distance_as_printed_alt :
    ¬ (|((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- printed d.code.alt.dU 2 -/ (3.59 : ℝ))| < 0.005 ∧ |((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- fact code.alt.dU -/ (3.589083292459745 : ℝ))| < 0.0001) := by norm_num [abs_lt, abs_le]

theorem code_interval_contains_unscreened_and_word_undecided_alt :
    ¬ (((/- fact code.V -/ (0.06145207979215442 : ℝ)) - ((/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ)))) < (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ)) ∧ (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ)) < (/- fact code.V -/ (0.06145207979215442 : ℝ)) ∧ 2 < ((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) ∧ (((/- fact code.V -/ (0.06145207979215442 : ℝ)) - ((/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ)))) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) < 3 ∧ -3 < ((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) ∧ |(((/- fact code.V -/ (0.06145207979215442 : ℝ)) - ((/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) + 2 * (/- fact code.ctrl.sigma -/ (0.034005420070535176 : ℝ)))) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- fact code.alt.dU_VB -/ (-5.176076135338736 : ℝ))| < 0.0001) := by norm_num [abs_lt, abs_le]

theorem o4_deficit_as_printed :
    ¬ (|(((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) - (/- fact o4.T2 -/ (-0.38753316976400054 : ℝ))| < 0.000001 ∧ |(((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) - (/- printed d.o4.T2 4 -/ (-0.3875 : ℝ))| < 0.00005 ∧ |-(((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) * 100 - (/- printed d.o4.pct 0 -/ (39 : ℝ))| < 0.5 ∧ |(/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) * 100 - (/- printed d.o4.pct_sig 0 -/ (7 : ℝ))| < 0.5) := by norm_num [abs_lt, abs_le]

theorem o4_word_deficit_as_large_as_maximal_cell_canonical :
    ¬ ((((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) ≤ (/- fact o4.canonical.Eb -/ (-0.0043 : ℝ)) - 3 * (/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) ∧ (((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) < (/- fact o4.canonical.Ea -/ (-0.4715 : ℝ)) + 3 * (/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) ∧ |((((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) - (/- fact o4.canonical.Eb -/ (-0.0043 : ℝ))) / (/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) - (/- printed d.o4.canonical.dEb 2 -/ (-5.33 : ℝ))| < 0.005 ∧ |((((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) - (/- fact o4.canonical.Ea -/ (-0.4715 : ℝ))) / (/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) - (/- printed o4.canonical.dEa 2 -/ (1.17 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem o4_transfer_information_as_printed_canonical :
    ¬ (|((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.canonical.BT -/ (0.026 : ℝ))) - (/- printed d.o4.VmBT 4 -/ (0.0355 : ℝ))| < 0.00005 ∧ |(((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.canonical.BT -/ (0.026 : ℝ))) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- printed d.o4.canonical.dU 2 -/ (1.91 : ℝ))| < 0.005 ∧ (((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.canonical.BT -/ (0.026 : ℝ))) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) ≤ 2 ∧ |(((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.canonical.BT -/ (0.026 : ℝ))) - (/- fact code.floor -/ (0.06217257351377676 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- printed d.o4.dfloor 2 -/ (-1.67 : ℝ))| < 0.005 ∧ |(((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.canonical.BT -/ (0.026 : ℝ))) - (/- fact code.U.canonical -/ (0.004831370680978986 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- fact o4.canonical.dU_VmBT -/ (1.9088289502715565 : ℝ))| < 0.0001) := by norm_num [abs_lt, abs_le]

theorem o4_word_deficit_as_large_as_maximal_cell_alt :
    ¬ ((((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) ≤ (/- fact o4.alt.Eb -/ (-0.0043 : ℝ)) - 3 * (/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) ∧ (((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) < (/- fact o4.alt.Ea -/ (-0.4752 : ℝ)) + 3 * (/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) ∧ |((((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) - (/- fact o4.alt.Eb -/ (-0.0043 : ℝ))) / (/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) - (/- printed d.o4.alt.dEb 2 -/ (-5.33 : ℝ))| < 0.005 ∧ |((((/- fact o4.O -/ (65.0 : ℝ)) - (/- fact o4.E -/ (106.12819632200132 : ℝ))) / (/- fact o4.E -/ (106.12819632200132 : ℝ))) - (/- fact o4.alt.Ea -/ (-0.4752 : ℝ))) / (/- fact o4.sigma -/ (0.07185291151143856 : ℝ)) - (/- printed o4.alt.dEa 2 -/ (1.22 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem o4_transfer_information_as_printed_alt :
    ¬ (|((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.alt.BT -/ (0.026 : ℝ))) - (/- printed d.o4.VmBT 4 -/ (0.0355 : ℝ))| < 0.00005 ∧ |(((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.alt.BT -/ (0.026 : ℝ))) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- printed d.o4.alt.dU 2 -/ (1.97 : ℝ))| < 0.005 ∧ (((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.alt.BT -/ (0.026 : ℝ))) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) ≤ 2 ∧ |(((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.alt.BT -/ (0.026 : ℝ))) - (/- fact code.floor -/ (0.06217257351377676 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- printed d.o4.dfloor 2 -/ (-1.67 : ℝ))| < 0.005 ∧ |(((/- fact code.V -/ (0.06145207979215442 : ℝ)) - (/- fact o4.alt.BT -/ (0.026 : ℝ))) - (/- fact code.U.alt -/ (0.0038773686277230276 : ℝ))) / (/- fact code.sigma -/ (0.01604162023360932 : ℝ)) - (/- fact o4.alt.dU_VmBT -/ (1.9682993802757027 : ℝ))| < 0.0001) := by norm_num [abs_lt, abs_le]

theorem forward_route_fractions_as_printed :
    ¬ (|(/- fact fwd.U.canonical.frac -/ (0.4627561464376889 : ℝ)) * 100 - (/- printed d.fwd.canonical.pct 0 -/ (46 : ℝ))| < 0.5 ∧ |(/- fact fwd.U.alt.frac -/ (0.591377975597836 : ℝ)) * 100 - (/- printed d.fwd.alt.pct 0 -/ (59 : ℝ))| < 0.5 ∧ (/- fact fwd.newton.frac -/ (0.0 : ℝ)) = 0) := by norm_num [abs_lt, abs_le]

theorem a2_selection_caveat_rounding :
    ¬ (|(/- fact a2.U.none -/ (0.0057 : ℝ)) - 0.006| ≤ 0.0005 ∧ |(/- fact a2.U.plane30 -/ (0.0385 : ℝ)) - 0.04| < 0.005 ∧ (/- fact a2.U.none -/ (0.0057 : ℝ)) < (/- fact a2.U.plane30 -/ (0.0385 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem o3d_transfer_short_of_measured :
    ¬ ((/- fact o3d.maxN -/ (0.024 : ℝ)) < (/- fact code.V -/ (0.06145207979215442 : ℝ)) ∧ (/- fact o3d.maxO -/ (0.054 : ℝ)) < (/- fact code.ctrl.V -/ (0.07259651868671321 : ℝ)) ∧ (/- fact o4.canonical.BT -/ (0.026 : ℝ)) = (/- fact o4.alt.BT -/ (0.026 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem samples_overlap_counts :
    ¬ ((/- fact code.of87 -/ (81.0 : ℝ)) ≤ (/- fact a1.N -/ (87.0 : ℝ)) ∧ (/- fact code.N -/ (261.0 : ℝ)) - (/- fact code.of87 -/ (81.0 : ℝ)) = (/- fact code2.N -/ (180.0 : ℝ)) ∧ (/- fact code.N -/ (261.0 : ℝ)) + (/- fact code.ctrl.N -/ (51.0 : ℝ)) ≤ (/- fact o4.n -/ (369.0 : ℝ))) := by norm_num [abs_lt, abs_le]

end OORT1E
