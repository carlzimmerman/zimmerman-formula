# SHO28 candidates, round 1

Written before any script of this lane. Not blind: kappa = 1/2, the window and the old values 0.500, 0.544, 0.707 (and KT7's 3.07) are known. An old value that
comes back is not a hit.

## Notation

chi = 1 at zero field (law on), chi = 0 at strong field (Newton). d = 1 - chi. The law part is L = -(1 - P) g^2/(8 pi G) - V, mu = 1 - P.
A fluctuating field psi has mass m = m0 d. If V' = dV/dchi = C d^2 near d = 0 and mu = sigma d, then g/a0 = mu needs

    kappa^2 = 8 pi C/(sigma^3 rho).      (KT5: C = N c_E rho/(4 pi), sigma = n, so kappa^2 = 2 N c_E/n^3)

A candidate must (a) have w = -1, (b) give V' ~ d^2, (c) fix C/rho by a count, (d) be free of hbar, (e) have a healthy covariant action.

## What KT5 to KT7 assume (from their scripts)

| step | assumption |
|---|---|
| KT5, V = -N T m^3/(12 pi) | free (Gaussian) field, classical, equilibrium, static modes only, and **the cut-off terms of the same integral dropped** (dimensional regularisation) |
| KT5, T m0^3 = c_E rho | c_E put in |
| KT6 L1 to L3 | one mode per cell; energy T per mode; m a = d. One field, equilibrium, cell volume fixed while the number of cells grows |
| KT6 Q1 | tests G(0) - G(m^2), that is, after subtracting G(0) by hand |
| KT6 Q3 | p = -F/V: cells created with the volume at fixed T |
| KT7 E1 to E4 | one Gaussian field, given spectrum; E1 uses a comoving static field |
| KT7 "rho + p = T s" | equilibrium, no conserved or created number (no mu n term), F the grand potential |

## Candidates

Worked by hand before writing (disclosed): the general statements in section 2 of RESULT.md in outline; A1 comes out near 0.5 for a square lattice
with sigma = 2 (rough estimate), so A1 is NOT a blind trial; A5 has a constant that is not fixed.

| id | what lies outside KT7's class | statement | what is computed |
|---|---|---|---|
| A1 | dimension: ground state of a field living on sheets (2+1 dimensions) | at T = 0 the energy per area is e2 - hbar c m^3/(12 pi): KT5's cubic term with hbar c/spacing in the place of T. No entropy, so w = -1 along the sheet. Count: one mode per lattice site, m0 a = 1 | rho = zero-point energy per site, C = hbar c/(4 pi a^3): c_E as a pure number; hbar and the sheet spacing cancel? |
| A2 | driven state: number of cells grows with the volume | thermal cells, energy T each, held at fixed density by creation | true pressure against effective pressure; does gravity see w = -1? |
| A3 | several fields | bosons and fermions with masses c_i m0 d; the fields that do not feel the law still count in rho | c_E as a function of the field content |
| A4 | non-Gaussian, interacting | field near a critical point: free energy -f T m^3 with a universal number f in the place of 1/(12 pi) | does the interaction fix c_E? |
| A5 | no fluctuation at all: a condensate | U(psi) = -(r d/2) psi^2 + (b/3) psi^3, psi at its minimum. Static and classical: p = -rho exactly, S = 0, no hbar | V(d), C, what sets rho |
| A6 | constraint (non-dynamical) field | psi without time derivative; its determinant is static like KT5's | what takes the place of T |
| A7 | topological count | energy density of N flux quanta, rho = N^2 e^2/2, w = -1 (repeat of K009, K144, K208, K303) | is a free number left? |
