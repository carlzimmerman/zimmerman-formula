import QW5CT_Core
namespace QW5.CausticTransport
/-- TWIN T2 (must FAIL to compile): treat the one-shell band density as exactly
`m/(4 pi R^3)` at every relative width `w`, i.e. drop the cubic term of the band volume.
The exact law is the inequality of `band_density_divergence`. -/
example (m R w : ℝ) (hm : 0 < m) (hR : 0 < R) (hw : 0 < w) :
    (m / ((4 * Real.pi / 3) * R ^ 3 * ((1 + w) ^ 3 - 1))) * w
      = m / (4 * Real.pi * R ^ 3) := by
  field_simp
  ring
end QW5.CausticTransport
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
