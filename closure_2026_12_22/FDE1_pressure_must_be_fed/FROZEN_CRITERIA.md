# FDE1: what does the medium's pressure cost, and can that set it? Frozen criteria

Written and committed alone, before any program or Lean file of this lane. Follows MGE1 (K871, K872), on Carl's request of 2026-12-22 to go after the pressure.
Information only; adopts nothing; no gate word moves; **kappa = 1/2 stays FITTED whatever comes out**. Footings are never pooled.

## 1. Question

MGE1 left one number: a0^2 = 4 pi G P, so kappa^2 = 4 pi P/(rho c^2), P = n k T the heat pressure of the medium. Kappa = 1/2 needs P = rho c^2/(16 pi).
The law wants a0 to stay the same, or to follow the dark energy, while space grows. A gas thins out. So a medium that fills space must be **fed**, and what feeds it must fade. How fast, is that allowed by the expansion data, and can the feeding fix P?

## 2. Premises

| | premise | status |
|---|---|---|
| A1 | MGE1's medium, on its edge, in heat: a0^2 = 4 pi G P | taken over |
| A2 | it fills space evenly and keeps its P (constant, or in step with the dark energy) | the law's own demand, for a medium that is everywhere |
| A3 | general relativity: d rho/dt = -3 H (rho + p/c^2) for everything dark together | textbook |
| A4 | every other dark part (vacuum, floors, whatever holds the pieces) has rho + p/c^2 >= 0 | assumption (null energy condition) |
| A5 | heat follows classical rules, as in MGE1 | taken over |

## 3. What follows (worked by hand before this file)

- A piece moving in d directions carries at least d k T, whatever its mass, because p v <= E and the average of p v is k T per direction. Its height above the floor carries k T more. In every direction in which it is bound the net pressure is zero; in a free direction it is n k T.
- So (energy + pressure) per piece = s k T with **s >= 2** always (a massless bead on a line), **s >= 14/3** for a piece that moves in all three directions and is bound in one, **s >= 5** if it is tied sideways too by springs.
- **1 + w >= s P/(rho_DE c^2)**, w of all dark energy together. Canonical: 1 + w >= s kappa^2/(4 pi). At kappa = 1/2 and s = 2 that is 1/(8 pi) = 0.040. Alt: divide by the dark share 0.685.
- Turned round: kappa <= sqrt(4 pi (1 + w)/s).

## 4. Data, known beforehand (this is not blind)

DESI DR2 (arXiv:2503.14738, Table 5, constant w): with the microwave background -1.055 +- 0.036; plus Pantheon+ -0.995 +- 0.023; plus Union3 -0.997 +- 0.027; plus DES Y5 -0.971 +- 0.021. The four share data and are not independent.
For w0, wa: means and covariances kept in `campaign_fresh_gravity/CFG549_*/cfg549_results.json`.
Measured kappa (LCK3): 0.456 +- 0.053 canonical, 0.377 +- 0.044 alt.

## 5. Tests and words

- **C (cost).** Lean, no unproved step, standard axioms: p v <= E; the average of p v is k T for a relativistic piece; the height average is k T; the bound on 1 + w; the bound on kappa; the numbers at 1/2. Wrong twins must be proved false. A simulation of pieces must give s to 1 % for a massless bead, a massless piece in three directions, and a heavy one.
- **W (expansion).** For kappa = 1/2 and for the measured kappa, for s = 2, 3, 14/3, 5, both footings: distance of the smallest allowed w above each of the four measured values, in their errors. EXCLUDED if above 3 in all four; STRAINED if above 2 in at least two; ALLOWED otherwise.
- **W2 (extra fading allowed).** In the w0, wa plane: lowest d^2 with w(z) >= -1 + x at every z, for x = 0 and for x of each case. The price is the difference. PRICE HIGH if above 4 in at least two of the four sets, else PRICE LOW.
- **F (does feeding fix P?).** Only one rate belongs to the law itself without a new number: a0/c (posited before in CFG360 C4). Solve: dark energy feeds the medium at the rate a0/c, space thins it. Result: kappa today as a pure number for each s. PASS if within 2 errors of the measured kappa **and** a0 in the past stays inside the record's range (STANDING, Z2ETA: a0 proportional to H^eta, eta between 0 and 1.82 at 2 sigma; its KMOS3D arm alone reads -0.51 +- 0.22, so the kindest lower end is -0.95). Eta is read between z = 0 and z = 1. FAIL if the value misses or eta is below -0.95; NOT DECIDED if eta lies between -0.95 and 0. The rate is a posit, so even a PASS is CONDITIONAL, never "derived".
- **Lane word.** PRESSURE HAS A PRICE if C holds; with it the words of W for s = 2 and s = 14/3. PRESSURE FIXED (CONDITIONAL) only if F passes too.

## 6. Guesses, and weaknesses stated in advance

- Guess: s = 2 ALLOWED, s = 14/3 EXCLUDED at 1/2 and STRAINED at the measured value; F FAILS on the past.
- In MGE1's medium a0 is the holding force divided by the charge. If those are constants of nature, a0 cannot grow, and F is a toy in which they adjust.
- If the medium sits only round galaxies, the price falls with the share of space it fills. Then it is a halo, and A2 does not apply.
- A constant w describes the DESI data less well than w0, wa. The w0, wa best fits cross -1, which A4 forbids for any fed medium and for a constant vacuum alike.
- Alt with a0 following the critical density at all times would give the medium a fixed share of everything, also in the early universe. That case is not graded.

## 7. Controls (each must fail or come out wrong)

s = 0 (no price: must be allowed everywhere); a vacuum that does not fade must give 1 + w = 0; the simulation with the floor removed must miss the height energy; the sign of the feeding turned round must give a negative a0.
