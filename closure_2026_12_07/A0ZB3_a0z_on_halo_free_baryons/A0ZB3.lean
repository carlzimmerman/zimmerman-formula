/- A0ZB3 primary words (a0zb3.json, reading bD, R199 SED + H2 baryons, nu_std). Units 1e-6 dex (slope: dex per unit z).
Slope: b_ii CI [-656532, 205685]; branch reference slopes F 0, D -47189, E 257764, III 299317, P 122875.
  EXCLUDED iff the reference lies outside the CI.
Level: median r CI upper ends (all lower ends < 0); EXCLUDED BELOW iff upper end < 0.
  F_can -602, F_alt -32058, D_can +131 (lower -168723: NOT EXCLUDED), D_alt -31304, E_can -101889, E_alt -135870,
  III -182295, P_can -36715, P_alt -71979. decide only. Adopts nothing. -/
namespace A0ZB3
def lo : Int := -656532
def hi : Int := 205685
-- slope words
theorem F_slope_not_excluded : lo ≤ 0 ∧ (0 : Int) ≤ hi := by decide
theorem D_slope_not_excluded : lo ≤ -47189 ∧ (-47189 : Int) ≤ hi := by decide
theorem P_slope_not_excluded : lo ≤ 122875 ∧ (122875 : Int) ≤ hi := by decide
theorem E_slope_excluded : hi < (257764 : Int) := by decide
theorem III_slope_excluded : hi < (299317 : Int) := by decide
-- level words
theorem F_can_level_excluded_below : (-602 : Int) < 0 := by decide
theorem F_alt_level_excluded_below : (-32058 : Int) < 0 := by decide
theorem D_can_level_not_excluded : (-168723 : Int) ≤ 0 ∧ (0 : Int) ≤ 131 := by decide
theorem D_alt_level_excluded_below : (-31304 : Int) < 0 := by decide
theorem E_can_level_excluded_below : (-101889 : Int) < 0 := by decide
theorem E_alt_level_excluded_below : (-135870 : Int) < 0 := by decide
theorem III_level_excluded_below : (-182295 : Int) < 0 := by decide
theorem P_can_level_excluded_below : (-36715 : Int) < 0 := by decide
theorem P_alt_level_excluded_below : (-71979 : Int) < 0 := by decide
end A0ZB3
