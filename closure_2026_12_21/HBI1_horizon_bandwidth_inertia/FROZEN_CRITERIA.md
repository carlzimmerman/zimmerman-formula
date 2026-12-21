# HBI1: inertia as the part of the horizon's heat a body can follow. Frozen criteria

Written and committed alone, before any script, fit or Lean file of this lane. Second swing after NXI1. Information only; adopts nothing; no gate word moves; **kappa = 1/2 stays FITTED whatever comes out**.
a0 = kappa c sqrt(G rho). Footings are never pooled.

## 1. Question

Can one physical statement give both the size of a0 and the shape of the law, with no number put in? In NXI1 the size rested on a free coupling and the shape failed on SPARC. Here the size of the noise drops out.

## 2. Premises

| | premise | status |
|---|---|---|
| B1 | Newton's pull is g_N = mu g. The share mu is the part of the horizon's noise power that survives averaging over the body's memory | **postulate** |
| B2 | Memory fades by the Doppler factor between then and now: weight (g/c) exp(-g t/c) over the past. For uniform acceleration this factor multiplies over successive times, so the form and the rate are fixed | **postulate**; other memories are listed in section 4 |
| B3 | The noise is what a clock at rest in de Sitter space, in its ground state, can absorb from a free massless field. In flat space this is exactly zero, so nothing is subtracted. For a field of dimension D the spectrum is exp(-pi w/H) \|Gamma(D + i w/H)\|^2 | textbook; **which field** is a choice |
| B4 | H^2 = 8 pi G rho/3 with rho the vacuum energy alone | general relativity |

B3 and B4 hold only for a universe of vacuum energy. So the premises cover the canonical footing only; alt is printed for information.

## 3. What follows (worked by hand before this file)

With y = g/(c H), t = w/H and S(t) the spectrum: mu(y) = [int S y^2/(t^2 + y^2) dt] / [int S dt].

- Small y: mu -> g/a0 with a0 = c H [int S dt]/[(pi/2) S(0)]. Flat rotation curves, v^4 = G M a0.
- Large y: 1 - mu -> (mean t^2)/y^2. The extra pull falls as 1/g, so no screen should be needed near the Sun.

| massless field | D | S(t) | a0/(c H) | kappa |
|---|---|---|---|---|
| scalar | 1 | t/(e^(2 pi t) - 1) | 1/6 | 0.4824 |
| spinor | 3/2 | (t^2 + 1/4)/(e^(2 pi t) + 1) | 0.17748 | 0.5137 |
| light | 2 | t(t^2 + 1)/(e^(2 pi t) - 1) | 11/60 | 0.5306 |
| gravitational waves | 3 | t(t^2 + 1)(t^2 + 4)/(e^(2 pi t) - 1) | 191/1008 | 0.5484 |
| limit of large D | | e^(-pi t) | 2/pi^2 | 0.5865 |

For the scalar mu = 12 y^2 (ln y - psi(y)) - 6 y, psi the digamma function. None of these values is exactly 1/2; kappa^2 is pi times a rational number for the scalar, light and gravitational waves.

## 4. What is already known (this is not blind)

- The target (1/2) and the measured values (SHO15: 0.533 +- 0.087 canonical, 0.441 +- 0.072 alt; CFG493: 0.417 +- 0.095, 0.345 +- 0.078).
- By hand, the scalar law lies within 3.5 % of the usual relation at g/a0 = 0.1, 0.3, 1, 3 and 10. NXI1 showed how the usual relation does on SPARC. So a pass on D1 is expected and is weak evidence.
- **Other memories give other numbers** (scalar): exponential 0.482 (registered); sech^2 0.482; Gaussian exp(-s^2/2) 0.605, exp(-s^2) 0.428; sech or a sharp frequency cut 0.758; flat window of length c/g 0.241; two-sided exponential 0.965;
  the full correlation function of a uniformly accelerated body 1.587. With the field's own amplitude fading (rate D g/c) the table of section 3 becomes 0.482, 0.342, 0.265, 0.183. So by campaign rules this is a **MENU**, never a hit.
- **Other ideas tried by hand in the same sitting** (kappa): conformal-factor noise with the trace-anomaly coupling 1.36, 1.11, 0.86; the same with a mean-direction law 0.55, 0.43; mean-direction law with unit coupling 0.25, with mean square T^2 0.50;
  observers spread over the static patch 13.6, 6.8, 8.7, 4.3; thermal spreads of the noise size 2.76, 2.02, 1.73, 1.38, 1.01, 0.87; two-level and classical dipoles 0.92, 0.46; frame rotation round the thermal circle 2.89, 0.46; one lump per horizon volume 7.6, 3.8;
  temperature differences on the accelerated path 2.89, 1.45; mean noise set to c H 6.8. Together with the memories above about one in five lands in 0.452 to 0.628. **A value of kappa in the window is therefore no evidence.** The shape and the planets are the tests.
- On record and different: K194 (the first moment of the de Sitter correlation diverges; here the zeroth moment over the variance is used, 6/H, finite), TCV1 (correlation time 73 Gyr), Verlinde's c H/6 (CFG117), KCL1, the kernel weights of NONLOCAL1.

## 5. Known failures, stated in advance

1. Stars move on circles. The Doppler factor between two points of an orbit never builds up, so B2 holds literally only for straight-line acceleration. The lane uses the size of g and says so.
2. At g = a0 the memory is c/a0, about 100 Gyr, longer than the age of the universe.
3. With matter included the absorbed noise is not de Sitter's.
4. There is no action. B1 is a statement about bodies, not a field theory.

## 6. Tests and words

Same data, code and rules as NXI1 (`nxi1_sparc.py`, 149 galaxies, pinned inputs), no parameter free unless stated. a0 is fixed at the table's value for each field.

- **D1.** Smallest rms over one common mass-to-light value in 0.50 to 0.80; line 0.110 dex. Canonical decides; alt and AG6B's both-footings rule are printed.
- **D2.** D = -2 lnL(this law) + 2 lnL(adopted law at kappa = 1/2), mass-to-light centres 0.5 and 0.6, error from resampling galaxies. Kinder centre: D > 2 sigma DISFAVOURED; harsher centre: D < -2 sigma PREFERRED; else NOT DISTINGUISHED. Mocks give the distance from "this law is true" and from "the adopted law is true".
- **D3.** kappa fitted with this shape, against the predicted value, with both errors (own, and 16.4 %). More than 2 sigma off with the larger error is a MISS.
- **D4.** Planets with no screen: extra pull and perihelion shift of Earth, Mars, Saturn against the limits used in NXI1. All below the limit is a pass.

**Data word** (canonical): PASSES if D1 passes, D2 is not DISFAVOURED, D3 is not a MISS and D4 passes for all four fields; SPLIT if for some; FAILS if for none.
**Theory word:** CONDITIONAL in every case, because B1 and B2 are postulates; class MENU. Rule S3: only the four-dimensional case is worked, so no claim for general dimension.

## 7. Controls

- 4 pi G in place of 8 pi G: every kappa falls by sqrt 2 (scalar 0.3411). Memory rate 2 g/c: every kappa halves. Boson replaced by fermion statistics in the scalar line: mu/y -> 0, no flat curves.
- SPARC with a0 three times too large must fail D1 and be DISFAVOURED.
- mu computed three ways (spectrum, time average, digamma) must agree to 1e-9.
- Forbidden inputs as in the campaign rules; checks I1 to I8 printed.

## 8. Lean

Main theorems, each with a wrong copy that must fail: the power gain of the exponential memory; multiplicative fading is exponential; 0 < mu < 1; mu strictly increasing; the small-y limit; the bound on 1 - mu; the integrals 1/24, 1/240, 1/504;
a0/(c H) = 1/6, 11/60, 191/1008; one g for each g_N; v^4 -> G M a0; the kappa values with B4; none of them is 1/2, and 1/2 lies between the scalar and the light value; the premises can be met. Standard axioms only.

Independent audit by an agent that did not write the lane. Departures go in DEPARTURES.md.
