# TFX1 result: TFX1-NO-SELECTION

A magnetic flux through the torus, added to Astra 63's Pauli model, does **not** pin the channel area at a = 𝒜/(8πG₄) = 1, so it does not give κ_proxy = ½. It does give something CWJ1 could not: a Planck-scale area fixed by the field content, a = k/(2π) with k = 1/6 − 6c². That area is always below 1/(12π), so its κ_proxy is at least √(3π) ≈ 3.07. Information only; adopts nothing; frozen v3s κ = ½ stays FITTED; footings never pooled. Criteria: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), charter d638260120, committed before the script. The hand algebra and a scratch check of k(c) were seen first, as disclosed there.

## The mechanism

On S² × T² in four dimensions every classically scale-invariant term depends only on b = a·h. That includes both fluxes: the sphere flux gives Φ²b/8π and the torus flux 2πΨ²/b. Only the Einstein term (−4πa, the Gauss–Bonnet integral of the sphere times the torus area) and Λ carry G. Stationarity gives Λ = h/2 and

    2πa = b·U′(b),    U = Φ²b/8π + 2πΨ²/b + W(b).

The one-loop area force has the small-b expansion R(b) = C/b + k + O(b log b), with

    C = (3π/2)·L(2,χ₋₃) = 3.681801         (CWJ1),
    k = 9/2 + D(0)/2 = 1/6 − 6c²           (new: ζ-regularized tower count).

The second line is a ζ(0) count: each sphere scalar tower gives −2/3, the two gravity branches −2/3 + 1 and −2/3 + 1 − 3, and the fermion pair −12(c² − 1/6) by the Hurwitz ζ function. The torus flux shifts C to C_eff = C − 2πΨ². At small b the area condition is then 2πa² − k a − C_eff/h = 0.

- C_eff > 0 (weak torus flux): a ≈ √(C_eff/(2πh)), the CWJ1 regime, a of order 10⁵⁹ and κ of order 10⁻³⁰.
- C_eff = 0 (flux cancels the Casimir term): a = k/(2π), independent of h. This is a genuine Planck-scale area set by field content, the Candelas–Weinberg outcome. Its largest value is 1/(12π) = 0.0265 at c = 0, and positive solutions need |c| < 1/6.
- a = 1 sits on this family only at C_eff = h(2π − k): Ψ² tuned to relative precision 1.7 × 10⁻¹²⁰.

## Why the half cannot come from this class

κ_proxy² = 1/(4a) = π/(2k). Exact ½ needs k = 2π. Every coefficient k from tower counts, zero modes or trace anomalies is rational: here 1/6 at c = 0. So the tuning-free point always has κ² ∈ π·ℚ, never ¼. The Gauss–Bonnet 4π on one side and a rational count on the other leave a stray π. This is the same obstruction as the flagship's "no rational channel count supplies √π" and Astra's ANOMALY note (central charge 24π needed). In TVP the √π comes from a Gaussian moment ratio, √(3π/8). A geometric route would need an equally non-rational source.

## Steps

| Step | Result |
|---|---|
| S1 stationarity (sympy) | Λ = b/(2a) = h/2 and 2πa = bU′(b); residuals 0; PASS |
| S2 constant term | analytic k = 1/6 − 6c² (ζ_S²(0) = −2/3; fermion pair c² − 1/6); fitted k = 0.16667, 0.10667, −0.37331/−0.37333 for c = 0, 0.1, 0.3 at two truncations; PASS |
| S3 joint solve | a = 1 needs Ψ² tuned to 1.7e-120; tuning-free a = 0.026526 (c = 0), κ_proxy = √(3π) = 3.06998 |
| S4 twin (scalar tower 10(2n+1)) | fitted k = 793, S2 FAIL, exit 1: DETECTED |
| S5 Lean `TFX1.lean` | 5 theorems: k < 2π for all real c; tuning-free a < 1; a = 1 ⇔ E = 2π − k; π/(2k) = ¼ ⇔ k = 2π; no rational equals 2π. -DwarningAsError, standard axioms |

The chunked kernel equals Astra's `pauli.model` to 1e-10. The first graded attempt crashed before any number on a spurious BLAS matmul warning under -W error; the line was changed to an explicit sum.

## What would still be open

A tuning-free a = 1 needs k = 2π: an irrational coefficient in front of log b. Rational counts cannot supply it. A sector with a dimensionful coupling (a mass) brings its own free number. So the half cannot come from the channel-area geometry plus rational one-loop data. It needs a non-rational input of the kind TVP's Gaussian supplies. Caveats as in the charter: the on-shell determinant is used off-shell in the fluxes; the torus-flux photon's own modes are not added (they shift C and k by rational amounts, which Lean (iii) covers); higher loops, measure and Lorentzian stability stay open.

## Files

`tfx1.py` (graded; `TFX1_MUTATE=1` twin), `tfx1.out`, `tfx1_MUTATE.out`, `TFX1.lean`, `TFX1_lean.out` (build from `fable_independent_2026/lean_2026` with `lake env lean -DwarningAsError=true`).
