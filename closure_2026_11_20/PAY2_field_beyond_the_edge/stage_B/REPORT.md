# PAY2 stage B: the blind twin's report (verbatim, paths scrubbed)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

**Verdict:** P_G is the minimiser of E among all fields with the same divergence, and it is the only one. None of the 72 tested divergence-free T lowered E. Every dE was positive and grew as amplitude squared, and the first-order term vanishes. Compute took a few seconds. Scripts are in (the session's scratch folder) (blind.py, lin_conv.py). I did not open the repository.

**1. E[P_G]**
E = ∫₀^∞ f(w) r² dr. Inside r_t, w = 2/(s+1) and 1 − w = 4r²/(s+1)², with s = √(1+4r²). Outside r_t, w = X_s/r². Computed with mpmath at 30 digits, split at r_t, and cross-checked with scipy quad (agrees to 1e-12).
- **X_s = 5.41:** r_t = 5.888811425. E = 2.36211218 (inner) + 2.57786080 (outer) = **4.93997299**.
- **X_s = 59.5:** r_t = 59.99791663. E = 29.0299670 + 29.6122892 = **58.6422562**.

P_G is continuous at r_t (M(r_t) = X_s). w tends to 1 at r = 0, but f only diverges like −2 ln r there, so the integral converges.

**2. Method for the perturbations**
- **Fields:** T = curl A with A smooth and compactly supported, using the bump g = (1 − |x−x0|²/R²)⁶ on a ball. Three kinds:
  - K1: A = g·c, so T = ∇g × c.
  - K2: A = g·(c × (x−x0)).
  - K3: the same as K2 with c along the radial direction of x0, which gives a swirling field.
- **Divergence:** checked by finite differences, below 1e-10 everywhere.
- **Placements:** two balls of each type, for both X_s values.
  - (a) inside r_t, at 0.45 r_t and 0.54 r_t.
  - (b) straddling r_t: one centred on r_t, one at 0.97 r_t with radius 0.5 r_t.
  - (c) outside r_t: at 2.5 r_t and 3.35 r_t, with radius between 1.0 and 1.5 r_t.
- **Amplitude:** max|T| = a·|P_G(x0)| with a = ±0.01, ±0.03, ±0.10, ±0.30. That is 6 placements × 3 kinds × 2 X_s = 36 fields, each at 8 amplitudes.
- **Quadrature:** dE = (1/4π)∫[f(|P_G + aT|) − f(|P_G|)] over the ball's bounding cube, with 72³ Gauss–Legendre points. |P| stayed below 1 at every point.

**Table of dE for X_s = 5.41** (a = +0.01 / +0.10 / +0.30; the −a values match to within 1e-3 to 4e-2 relative):

| Placement | K1 | K2 | K3 |
|---|---|---|---|
| (a) | 1.16e-6 / 1.16e-4 / 1.05e-3 | 2.52e-7 / 2.52e-5 / 2.29e-4 | 3.21e-7 / 3.25e-5 / 3.00e-4 |
| (b) | 5.44e-7 / 5.44e-5 / 4.90e-4 | 1.23e-7 / 1.23e-5 / 1.10e-4 | 1.37e-7 / 1.39e-5 / 1.26e-4 |
| (c) | 1.77e-7 / 1.77e-5 / 1.60e-4 | 4.20e-8 / 4.20e-6 / 3.78e-5 | 4.29e-8 / 4.30e-6 / 3.87e-5 |

The second placements of each type are similar. X_s = 59.5 gives the same pattern, with dE from 4.9e-7 to 1.07e-2, all positive. The smallest dE in the whole run is +4.2e-8.

**Linear-term check**
- **Direct first-order term:** ∫ f′(w) r̂·T, computed on its own. It is ≤ 3e-11 for every placement except two straddling ones, where it reached 6e-8 (X_s = 5.41) and 4.9e-7 (X_s = 59.5).
- **Those two are quadrature error, not a real slope.** The kink in w′ at r_t causes them. For the straddling K3 case at X_s = 5.41, the term falls from 6.0e-8 to 7.8e-9 to 1.6e-9 as the grid goes from 72³ to 120³ to 180³.
- **Scaling:** dE(+a) ≈ dE(−a), and dE scales as a². The small odd part at a = 0.3 is the expected cubic term.

**3. Why it is the minimum, and why it is unique**
- **Convex:** f′(w) = w/(1−w) > 0 and f″ = 1/(1−w)² > 0. So P ↦ f(|P|) is strictly convex on |P| < 1. It is strict even across directions, because f is strictly increasing and |·| is strictly convex between non-parallel vectors.
- **Stationary:** the gradient of f(|P|) at P_G is f′(w(r)) r̂, a radial function times r̂. That equals ∇Φ with Φ(r) = ∫ f′ dr, and Φ stays bounded because f′ ~ X_s/r² at large r. So the first variation is ∫∇Φ·T = −∫Φ div T = 0 for every decaying T with div T = 0. This holds across r_t too, because w is continuous there.
- **Conclusion:** a stationary point of a strictly convex functional on the affine set {div P fixed} is its global minimum, and it is unique among admissible fields (|P| < 1, finite E).
- **Key fact:** the result holds whatever M(r) is. Any field that is spherically symmetric, irrotational in this sense and has |P| < 1 is the unique minimiser for its own divergence. The specific M(r) here only sets the source.

**4. Energy-lowering perturbation:** none found, and the argument above rules one out.
