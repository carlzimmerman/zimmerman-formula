# TFX1 frozen criteria: does a torus flux pin the channel area at 8πG₄?

Committed alone, before the graded script. Information only; adopts nothing; frozen v3s κ = ½ stays FITTED; footings never pooled. Follows CWJ1 (closure_2026_12_20/CWJ1_joint_area_sphere_solve, word NO-SELECTION), whose note said the half needs an area-dependent tree term.

## Question

Add to Astra 63's Pauli model (S² × hexagonal T², units 8πG₄ = ħ = 1) a magnetic flux Ψ through the torus (Maxwell field, F′ = g vol_T, Ψ = g·a fixed). Does the joint area and sphere solve now give a = 𝒜/(8πG₄) = 1, i.e. κ_proxy = 1/(2√a) = ½, without tuning a continuous parameter?

## Disclosure

Before this file, in this session: (i) the tree terms were worked out by hand. The sphere flux gives Φ²b/8π and the torus flux 2πΨ²/b, both functions of b = a·h only, so torus flux shifts CWJ1's Casimir constant C → C − 2πΨ². (ii) A ζ(0) count predicted the constant term of the area force after the 1/b term, k(c) = 1/6 − 6c², and a scratch run (lattice N = 150/220, b = 0.04 to 0.01, c = 0 and 0.5) agreed with it (c = 0: 0.198, 0.184, 0.176; c = 0.5: about −1.31 to −1.33). The criteria below were written after these were seen.

## Model

I(a,b) = −4πa + 4πΛa²/b + U(b), with U(b) = Φ²b/8π + 2πΨ²/b + W(b), W = Astra's winding part (pauli.py), R(b) = b W′(b) (Astra's area force). Local terms ρb are absorbed in U.

## Steps

S1 (sympy). Stationarity in (a, b) gives Λ = h/2 and 2πa = b U′(b). PASS if both residuals are 0.

S2 (constant term). Analytic: k(c) = 9/2 + D(0)/2, with D(0) the ζ-regularized tower count: scalars 9 × (−2/3), gravity branches 2 × (−2/3 + 1) + 2 × (−2/3 + 1 − 3), fermions −12 × (c² − 1/6) by Hurwitz ζ (checked by sympy). Expect k = 1/6 − 6c². Numeric: fit R(b) − C/b = k + b(α log b + β) on b ∈ {0.04, 0.03, 0.02, 0.015, 0.01} at (N, levels) = (220, 500) and (260, 600). PASS if the fitted k is within 0.02 of 1/6 − 6c² for c ∈ {0, 0.1, 0.3} at both truncations.

S3 (joint solve). With C_eff = C − 2πΨ², small b, the area condition is 2πa² − k a − C_eff/h = 0, so a = [k + √(k² + 8πC_eff/h)]/(4π). Report: (i) a = 1 ⇔ C_eff = h(2π − k); the relative precision of Ψ² this needs at h = 1e-120; (ii) at exact cancellation a = k/(2π), and the largest value over real c.

WORDS:
- TFX1-SELECTS-HALF if a = 1 holds at a point fixed by the model without tuning a continuous parameter (beyond Λ) to relative precision finer than 1e-10.
- TFX1-NO-SELECTION if a = 1 needs Ψ² tuned to relative precision ≤ 1e-100 at h = 1e-120, and the tuning-free point a = k/(2π) is ≠ 1 for every real c.
- TFX1-NOT-EVALUABLE if S1 or S2 fails.

S4 (mutation twin, `TFX1_MUTATE=1`): the scalar tower weight 9(2n+1) → 10(2n+1). The twin's R(b) − C/b no longer tends to the unmutated k(c); S2 must FAIL (detection).

S5 (Lean, -DwarningAsError=true, standard axioms): (i) 1/6 − 6c² < 2π for every real c; (ii) for a > 0, 2πa² − k a − E = 0 with a = 1 ⇔ E = 2π − k; (iii) κ² = π/(2k) = 1/4 ⇔ k = 2π, and no rational k equals 2π.

## Caveats fixed in advance

W is Astra's on-shell one-loop determinant, used off-shell in Φ and Ψ (background-field approximation). The torus-flux photon's own one-loop modes are not added to W (they would change C and k by rational tower counts; S5(iii) covers any rational k). Higher loops, the global measure and Lorentzian stability stay open.
