import QW5CT_Core
namespace QW5.CausticTransport
/-- CONTROL CT2 (must COMPILE): the twin T2 with its mutation undone — the one-shell band
density obeys the exact `N_out w <= m/(4 pi R^3)` of `band_density_divergence`. -/
example : (1 / ((4 * Real.pi / 3) * (1 / 4 : ℝ) ^ 3 * ((1 + (1 / 100)) ^ 3 - 1))) * (1 / 100)
    ≤ 1 / (4 * Real.pi * (1 / 4 : ℝ) ^ 3) :=
  band_density_divergence 1 (1 / 4) (1 / 100) (by norm_num) (by norm_num) (by norm_num)
end QW5.CausticTransport
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
