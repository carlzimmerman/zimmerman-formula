# NO-SELECTION

No ensemble tried has w = -1, the law's linear term and a count that sets its energy, all three. Where the numbers look fixed by a count, one piece of the count's own sum was
removed by hand, and the law does not exist without that removal. With w = -1 the energy is the value of empty space, and the count drops out.
30 trials. kappa = 1/2 stays FITTED. Information only; adopts nothing.

**The general statement as asked is not true word for word.** "w = -1, so the energy is free" needs one more premise: nothing says what empty space weighs. If one
adds that premise (zero energy on the Newtonian side), the energy is fixed, but by the law's shape and not by a count: kappa^2 = 24 pi/sigma^3, sigma free. This is the
offset reading of SHO1 again, 8 pi/kappa^2 = Delta, with Delta = sigma^3/3.

## 1. What KT5 to KT7 assume

Notation: chi = 1 at zero field, d = 1 - chi, L = -(1-P) g^2/(8 pi G) - V, mu = 1 - P = sigma d near zero field, field mass m = m0 d.
If V' = C d^2, then kappa^2 = 8 pi C/(sigma^3 rho) (`kappa_from_cubic`); KT5 has C = N c_E rho/(4 pi) and sigma = n.

| assumption | where |
|---|---|
| free (Gaussian) field | KT5, KT6, KT7 E1 to E4 |
| one field (or N equal copies) | all; N = 2 in KT5 only |
| equilibrium | KT5, KT6, and KT7's rho + p = T s |
| fixed volume per cell, cells added as space grows | KT6 Q3, KT7's rho + p = T s |
| no number term mu n in rho + p | KT7 |
| **the cut-off terms of the sum are dropped** | KT5 by its choice of formula; KT6 Q1 tests G(0) - G(m^2), so G(0) is already removed. Not named as an assumption in either |

## 2. The general statements

**S1. Conserved contents** (`conserved_content_is_empty_value`). Premises: entropy and numbers are conserved, so they thin out as 1/V; p = -d(rho V)/dV;
rho is continuous down to zero content; p = -rho during the whole expansion. Then rho equals its value for the empty state. Neither equilibrium, nor a Gaussian field, nor a single field is
used. If p = -rho holds only for a while, rho is flat for that while, and the link to the empty state needs the extrapolation.

**S2. The empty value is free** (`any_count_ratio`). A constant added to rho keeps p = -rho, and every c_E > 0 is reached with the same law.

**S3. Contents that are created.** From rho + p = T s + mu n:
- with mu n >= 0 and T > 0, w = -1 needs s = 0 (`no_entropy`). Thermal cells are out;
- a fixed energy per cell has rho + p = e n, not zero (`linear_count`);
- if cells come and go freely, mu = 0 and w = -1 is possible with a definite density. KT7's argument misses this case. But if the energy is convex and empty
  space has zero energy, rho <= 0 (`free_cells_wrong_sign`). A true minimum gives the same sign. Positive rho needs a false vacuum, which exists (`false_vacuum_exists`)
  and has a free ratio.

**S4. The law needs a subtraction** (`no_law_without_subtraction`). For a field with coupling m^2(chi) psi^2/2, V' = <psi^2> (m^2)'/2. The mass vanishes at chi = 1, so
(m^2)' <= 0. The field equation needs V' > 0. So no state with <psi^2> >= 0 gives the law: Gaussian or not, one field or many, driven or not. KT5's law comes from
<psi^2> = -T m/(4 pi), which is what is left after the cut-off term is taken away.
- On KT6's own lattice the removed term is 32 times the kept one at m a = 0.1 and 318 times at 0.01.
- A bare term that cancels it must be right to about 1.6e-3 for the law to hold within 10 per cent at 0.1 a0, and 1.6e-4 at 0.01 a0.
- The same sum supplies the energy per cell. Keeping its constant and removing its m^2 term is a choice. Removing both gives c_E = 37.75, near 12 pi, and kappa 3.07 (C4).

**So KT6's "counting works" is too strong:** it also needs the cancelled m^2 term.

## 3. Candidates

| id | what | kappa canonical | alt | killed by |
|---|---|---|---|---|
| A1 square | ground state on sheets (2+1 dimensions), one mode per site, m0 a = 1, sigma = 2 | 0.511 | 0.423 | S4: law only after a selective subtraction; not w = -1 (C5); sigma and cell shape chosen |
| A1 triangular, two readings | same | 0.473, 0.527 | 0.392, 0.436 | same |
| A2 | thermal cells kept at fixed density by creation | none new (0.500 old) | | gravity sees the true pressure, w > 0 |
| A3 | several fields | free | free | fields that do not feel the law change rho only (`spectators_change_count`) |
| A4 | interacting, near a critical point | free | free | a new amplitude, same missing inputs |
| A5 | condensate, U = -(r d/2) psi^2 + (b/3) psi^3 | free | free | gives V = -r^3 d^3/(6 b^2) exactly, w = -1, no hbar; the constant is free |
| A6 | constraint field | free | free | needs a cut-off frequency in place of T |
| A7 | flux quanta | free | free | charge unit; repeat of K144, K208, K303 |
| B1 | A1 with a circular cut-off | 3.07 | 2.54 | MISS |
| B2 | A1 with the m^2 term kept | none | none | S4 |
| **B3** | A5 with zero energy on the Newtonian side, sigma = 2, 3, 4, 5, 6, 7 | 3.07, 1.67, 1.09, 0.777, **0.591**, 0.469 | 2.54, 1.38, 0.898, 0.643, **0.489**, 0.388 | sigma free (`every_kappa`) |
| B4 | creation with its own viscous stress | free | free | viscosity replaces the constant (`driven_every_rho`) |
| B5 | cells that come and go | none | none | rho <= 0 |
| B6 | fields chosen so that the m^2 terms cancel | free | free | the cubic sum still varies (`content_free`); one boson kind with one fermion kind has the wrong sign (`one_pair_wrong_sign`) |
| C1 | false vacuum | free | free | ratio of the couplings |
| C2 | B3 with another shape, (1-d)/(1+4.4 d) | 0.692 | 0.573 | sigma continuous |
| C3 | B3 with sigma fitted to rotation curves | 0.556 (n = 6.25) | 0.469 (n = 7.0) | a fit, not a derivation |
| C4 | constant and m^2 term treated alike | 3.07 | 2.54 | MISS |
| C5 | stress of the sheets themselves | none | none | w = +1/2 in the sheet if carried along, -2/3 on average if fixed in number |
| D1 | sigma from the next term of the adopted law | 0 | 0 | MISS: needs sigma infinite |
| D2 | extra pull that never falls | 0 | 0 | MISS: Delta infinite (SHO2) |
| D3 | cells that relax to their best size | none | none | w = 0: dust |
| D4 | B3 with N interacting fields | as B3 | | amplitude and number drop out (`amplitude_drops_out`) |

**Trials: 30** (A1 three, B3 six, C3 two). Values in the window on at least one footing: seven. A1 was roughly known by hand before it was written down, B3's sigma = 6 too, C2 was a scan
over a free number and C3 is a fit. With about 1 in 7 by chance per trial and choices like these, they are no evidence.

**Repeats and neighbours.** K655 found that sheet stress is not vacuum stress in another setting. K797 cancels several moments with signed weights and leaves the vacuum free, as B6.

## 4. The only form with a law, w = -1 and no hbar: B3

- **Premises:** a condensate or any V = -A d^3, P = chi^n, zero energy at strong field (P1 + P2 of the criteria). A, N, T and hbar drop out. n is free.
- **Law:** g/a0 = n d (1-d)^(-(n-1)/2), mu = 1 - (1-d)^n. It gives sqrt(gN a0) at weak field and Newton at strong field (checked for n = 5, 6, 7).
- **Rotation curves** (KT5's 155 galaxies, its cuts and mass-to-light): best n = 6.25 canonical and 7.0 alt, scatter 0.1684 dex on both; the adopted law with free a0 has 0.1688.
  Both have one free number. n sets a0 as well as the shape, so this is mainly the usual fit of a0 again.
- **Cassini** without a screen, n = 6: 6.4 times the line canonical, 7.1 alt. FAILS. The record's screen passes with a wide margin for the adopted law (quoted, 1.9e-34 s^-2 at
  L* = 24 pc), but it sits in the P.A - W form, and SHO2 shows that this form admits no law with finite Delta. So it cannot be taken over as it stands; no screened value was computed.
- **Health:** x mu rises, so the static law is stable. The extra pull falls at strong field, which is unhealthy for a clock (SHO2 A2). Fails condition (e) in the adopted setting.
- **Prediction that could fail:** at n = 6 the extra pull peaks at 0.55 a0 near g = 2.5 a0 and is 0.37 a0 at 10 a0; the adopted law has 0.91 a0 there.

## 5. What stays open

- A symmetry that removes the m^2 term and keeps the count of the constant. Supersymmetry removes both together. None is known to me; not proved impossible.
- A reason for sigma. It would be a reason for the law's shape, so this is SHO14's question.
- Fields whose squared mass is largest at zero field, or couplings not of the form m^2 psi^2. S4 does not cover these. A5 is one of them (its squared mass is -r d); its constant is still free (S2).
- False vacuum (C1): its lifetime and couplings were not studied.

## 6. Certified and not certified

- `SHO28.lean`: 15 theorems, axioms propext, Classical.choice, Quot.sound only, exit 0. Lean certifies that conclusions follow from premises, not the premises.
- `SHO28_MUTATE.lean`: 15 wrong twins, each has an error of its own, exit 1.
- Not in Lean: the lattice sums, the cubic term of the sheet, C5, D1, D3, D4's critical amplitude, all fits, the step from Delta to the integral in `missing_area` (integration by parts,
  checked numerically for n = 2, 3, 6 and for C2), "a true minimum gives rho <= 0" without convexity (it follows at once from rho(n) <= rho(0) = 0).
- `sho28.py`: 14 of 14, exit 0, runs from any folder, a few seconds. MUTATE keeps the m^2 term: 2 of 15 checks fail, exit 1. It reads the SPARC files already on disk.
- `CANDIDATES.md` (round 1), `CANDIDATES_R2.md` (rounds 2 to 4), `DEPARTURES.md`.
