import QW4B7_NovikovKruskal

/-!
# TWIN B (must FAIL to compile)

An atlas covering `r = 0` by fiat: the extended chart's coefficient `Omega` claimed regular
(positive) at `r = 0`. In the Kruskal chart `r = 0` is the hyperbola `U V = 1` where
`Omega = 32*M^3/r * exp(-r/2M)` is `0` (and the curvature `48 M^2/r^6` diverges): no chart covers it.
-/

noncomputable section
namespace QW4B7TwinB

theorem regular_at_origin : 0 < QW4B7.Omega 1 0 := by
  positivity

end QW4B7TwinB

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
