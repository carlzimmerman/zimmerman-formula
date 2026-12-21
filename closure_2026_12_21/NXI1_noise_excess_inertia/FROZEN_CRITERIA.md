# NXI1: vacuum noise inside an inertia rule. Does it fix kappa = 1/2? (frozen criteria, committed alone)

Written 2026-12-21, before any script, Lean file or SPARC number of this lane. Opened on Carl's request (2026-12-21).
kappa: a0 = kappa c sqrt(G rho). **kappa = 1/2 is FITTED and stays FITTED whatever this lane returns.** Footings never pooled:
canonical (rho = dark energy) 9.3603e-11, alt (rho = critical) 1.1312e-10 m/s^2. No dark-matter particle. Adopts nothing.

## 1. The route

| | premise | status |
|---|---|---|
| P1 | The force per unit mass needed to hold an acceleration g is the mean size of the body's acceleration against the vacuum's noise A, less its value at rest: g_N = <\|g + A\|> - <\|A\|>. | **postulate.** Milgrom's 1999 idea (inertia as the excess over the vacuum value), with noise averaged in |
| P2 | A_i = lambda phi_i (natural units), three free, massless, canonically normalised, conformally coupled scalar fields; lambda = 1. | **postulate**; lambda = 1 is a **choice** |
| P3 | De Sitter vacuum state: thermal along a resting worldline at T = hbar H/(2 pi k_B). | textbook, for an exactly de Sitter universe |
| P4 | \|g + A\| is normal ordered against the flat vacuum, so A is Gaussian with variance T^2/12 per component. | standard for free fields; in curved space a finite term proportional to R is open |
| P5 | H^2 = 8 pi G rho/3. | general relativity |

Claim to be certified: a0 = 3 sigma sqrt(pi/2), hence kappa = lambda/2, hence 1/2 at lambda = 1. pi count of kappa^2:
(8 pi/3)(1/4 pi^2)(1/12)(9 pi/2); the odd power that the pi rule (CFG263) forbids for routes with only a0 and H is supplied by the Gaussian mean. hbar and k_B
cancel between P2 and P3. Class declared: `any`. Inputs: G, c, rho, hbar, k_B as symbols. None of the forbidden inputs is used.

## 2. Not blind: everything known before this file

The target was known. The route was found by trying noise laws against it. Values worked by hand or on scratch, all counted as trials (40):

- this law: **1/2**; root mean square in place of mean 0.4607; moment to 0: 0.554; lambda = 2 pi: 3.14; lambda = sqrt(4 pi) (Gaussian field units) 1.77;
  lambda = 4 pi: 6.28; lambda = 4 sqrt(3) pi (the value Unruh's relation itself would give) 10.9; rms = cH/2pi: 1; mean = cH/2pi: 1.085
- number of noise components 1, 2, 4, 5: 0.333, 0.424, 0.566, 0.625; transverse vector field (T^2/18): 0.408; one plane-wave mode 0.318
- noise of fixed size 0.691, or size T: 1.38; the noise that gives the adopted law, at unit coupling: 0.133; gradient of a field in two dimensions 1.25
- noise taken along the body's own accelerated path: 0.497
- alignment law g_N = g <cos>: rms = cH/2pi **1/2**; mean 0.543; component 0.866; three fields 0.25; rms = cH: 3.14. Its extra pull falls at large g, so SHO9 rejects it
- other averages: 1.382, 0.577, 0.724, 0.921, 0.461; two rates 0.461, 2.89; orthogonal noise 0.333, 2.09, 0.26, 1.63; one-way flux 0.25
- the direct de Sitter floor: 5.79 (Milgrom 1999, on record); the two real-universe values of S3 below: 0.14 and 1.5

Two of the 40 are exactly 1/2 and nine lie in 0.47 to 0.71. So a hit of this kind is expected by chance.

Also known: a0 g_N/g^2 = 1 - 0.71 (g/a0)^2 at small g; pull left at strong field 4 a0/(3 pi) = 0.424 a0; the curve lies up to 0.076 dex below the adopted law and the usual relation at equal a0.
SHO7 found a shape number 1.05 +- 0.35 where this curve corresponds to about 2, so **I expect SPARC to lean against this curve**. No SPARC number has been computed for it.

**Prior work.** AG6B's "half-normal cells" (F-2) is exactly the one-component version of P1, with the scale left free; it failed AG6B's SPARC line. AG6A: thermal baths give
kappa >= 5.79. HTE-DYN1 and MOND-DYN2: statistics of g_N + A as the observed pull (a different law, excluded). TVP-1: the same three fields, with a0 *assigned* to their rms.
Here a0 is not assigned; it is the low-acceleration slope of P1.

## 3. What can be earned

- **DERIVED** is out of reach: P1 and P2 are postulates and lambda = 1 is a choice.
- **CONDITIONAL**: the chain is certified in Lean and returns exactly 1/2 at lambda = 1.
- **MISS**: it does not. **VOID**: a forbidden input, a failed control, or a Lean statement that does not say what is claimed.
- Campaign class (KAPPA_CAMPAIGN_RULES, section 4): variants give different values, so the class is **MENU** and never a hit. Rule S3: the route exists only in four dimensions, where a
  canonical field has the dimension of an acceleration; reported as a limit.
- The data word of section 5 is attached. If it is FAILS on both footings, the first line of RESULT.md says that the route is rejected by its own second prediction.

## 4. Option grid for the chance rate (fixed here)

law {mean, rms, alignment} x field {three scalars T^2/12, transverse vector T^2/18} x lambda {1, sqrt(4 pi), 2 pi, 4 sqrt(3) pi} x path {at rest, accelerated with the body} = 48 options, equal weight.
Reported: the share in 0.47 to 0.71 and the share equal to 1/2 (1e-12).

## 5. Second prediction: the rotation-curve shape, no free number

Curve: s = g/sigma, sigma = a0/(3 sqrt(pi/2)), g_N/sigma = sqrt(2/pi) e^(-s^2/2) + (s + 1/s) erf(s/sqrt 2) - 2 sqrt(2/pi). Algebraic relation, no external field, as in SHO7.

- **D1, the record's line** (AG6B A5, unchanged): raw SPARC, a0 at kappa = 1/2; rms <= 0.110 dex with disc mass-to-light in 0.50 to 0.80. Controls: AG6B's K1 and K3 reproduced.
- **D2, primary.** SHO7's likelihood (149 galaxies, 2700 points, nuisances integrated out, fitted fractional floor; code imported with its checksum pinned).
  D = [-2 lnL(this curve)] - [-2 lnL(adopted law x/(1+x))], **both at kappa = 1/2 on the same footing**, floor fitted for each. Error: 2000 paired resamples of whole galaxies.
  Done at stellar mass-to-light centres 0.5 and 0.6; the centre kinder to this curve decides.
  FAILS if D >= 3 sigma; LEANS AGAINST 2 to 3; NOT DISTINGUISHED if |D| < 2 sigma; LEANS FOR / PREFERRED with the signs reversed.
- **D3.** Same with a0 fitted for each curve; the fitted kappa per footing, statistical error from the same resamples, systematic from centre 0.6 against 0.5 and the two floor variants; also set beside SHO15's full budget of 16.4 per cent.
  Reported, no word. The usual relation (SHO7's F1 at a = 1) is printed beside the adopted law in D2 and D3.
- **Data word per footing:** FAILS if D1 fails or D2 says FAILS; PASSES if D1 passes and D2 says NOT DISTINGUISHED or better; otherwise LEANS AGAINST.

## 6. Stress tests of the premises (reported in full, none can improve the word)

- S1 direct floor kept beside the noise: kappa returns to about 5.8.
- S2 friction: a linear coupling lambda m x_i phi_i that would produce this noise also damps every motion at lambda^2 m c^2/(4 pi hbar) (hand value 1e23 per second for a proton). So P1 and P2 have no ordinary dynamics behind them.
- S3 the real universe: the same two-point function along a resting worldline of a universe with matter and Lambda. Hand result: variance (2 a''/a - H^2)/(48 pi^2), which is proportional to Omega_L - 2 Omega_m, so nearly zero today and
  negative in the past; a curvature term that removes the matter part turns kappa into 3/2. To be checked by script.
- S4 noise along the accelerated path: 0.497 in place of 1/2.
- S5 Solar System: perihelion shift from the left-over pull against the record's limits (hand value: thousands of times too large without a screen; the adopted law shares this).
- S6 for any isotropic noise the left-over pull is at least a0/3 (hand proof), so S5 holds for the whole class.

## 7. Lean (pinned Mathlib of `fable_independent_2026/lean_2026`)

Statements are about the actual integrals, not about a closed form put in by hand. To prove, in natural units unless noted:

1. `thermal_variance`: (1/2 pi^2) Int_0^inf k/(e^(k/T) - 1) dk = T^2/12. `worldline_variance`: the de Sitter two-point function less the flat one tends to H^2/(48 pi^2) at coincidence.
2. `class_deep_limit`: for any radial density on three-dimensional space with finite mean size and finite mean inverse size, (<|g+A|> - <|A|>)/g^2 tends to <1/|A|>/3 as g tends to 0.
3. `gauss_*`: normalisation, variance sigma^2 per component, mean size 2 sigma sqrt(2/pi), mean inverse size sqrt(2/pi)/sigma.
4. `newton_limit`, `pull_monotone`, `pull_level`, `level_bound` (left-over pull at least a0/3).
5. `kappa_half`: P1 to P5 with lambda = 1 give a0 = (1/2) c sqrt(G rho), SI constants included; `kappa_lambda`: in general lambda/2, and 1/2 only at lambda = 1.
6. `rms_reading`, `direct_floor`: the two other readings give sqrt(2/(3 pi)) and 2 sqrt(8 pi/3), neither equal to 1/2.

Standard axioms only, no `sorry`. A twin file holds one wrong copy of each main theorem with the same proof; every copy must fail. Lean certifies that conclusions follow from premises, not the premises.

## 8. Controls

- Closed form against direct numerical integration at five values of g/sigma, 1e-10.
- kappa by symbolic algebra with G, c, rho, hbar, k_B, lambda free; must print lambda/2.
- Mutations (separate `_MUTATE` outputs, expected values fixed now): 8 pi G to 4 pi G gives 0.3536; T doubled gives 1; T^2/12 to T^2/6 gives 0.7071; two noise components gives 0.4244.
- SPARC: a mock drawn from this curve must return D < 0 (this curve preferred) and a mock from the adopted law D > 0, 20 mocks each; if either mean has the wrong sign, D2 is NOT EVALUABLE.
- Independent audit by an agent that did not write the lane, before the result is pushed.

## 9. Order of work

This file alone; then script and Lean; then SPARC; then audit; then RESULT.md, one register row (K849 or the next free), commit and push. Departures go into DEPARTURES.md.
