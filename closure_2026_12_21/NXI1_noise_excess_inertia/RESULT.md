# CONDITIONAL, and it fails its own test where it applies. kappa = lambda/2 follows exactly from the premises (Lean), but 1/2 needs two free choices, lambda = 1 and the flat subtraction. Not a derivation.

**kappa = 1/2 stays FITTED.** The usual covariant subtraction gives a negative variance and no law. The mean in P1 is over imagined universes; no body samples it.
The premises cover only a universe of vacuum energy, so only the canonical footing. There the route's second prediction, the rotation-curve shape, **FAILS** the frozen line by a hair (0.1102 dex, line 0.110), while the
likelihood against the adopted law reads NOT DISTINGUISHED. The stronger evidence came after the audit: the data lie 4.4 / 3.7 sigma from where they would be if this curve were true.
On alt the curve passes the line, but the premises do not reach alt. Campaign class MENU, never a hit; void as a derivation by campaign rule S3, because it works in four dimensions only.
Information only; adopts nothing. Not blind: the target was known, and 40 trial values were worked by hand before the criteria (ba51c0130e).

## 1. The chain

Milgrom's 1999 idea, inertia as the excess over the vacuum, with the vacuum's noise averaged in.

| | premise | status |
|---|---|---|
| P1 | pull = mean size of (acceleration + noise) less mean size of the noise: g_N = <\|g + A\|> - <\|A\|> | postulate |
| P1b | the mean is over imagined copies of the universe | postulate, missing from the criteria, found by the audit |
| P2 | A is three free, massless, canonical, conformally coupled, Gaussian fields with coupling lambda = 1 | postulate; lambda = 1 is a **choice** |
| P3 | temperature T = hbar H/(2 pi k_B) | textbook, for an exactly de Sitter universe |
| P4 | variance T^2/12 per component: what a resting clock reads, less the flat vacuum | a **choice** (the criteria called it standard) |
| P5 | H^2 = 8 pi G rho/3, rho the vacuum energy alone | general relativity |

1. P1 alone, any isotropic noise: at low acceleration g_N = g^2/a0 with a0 = 3/<1/\|A\|>.
2. Gaussian noise: a0 = 3 sigma sqrt(pi/2).
3. P2 to P4: sigma^2 = lambda^2 c^2 H^2/(48 pi^2). hbar and k_B cancel.
4. P5: a0 = (lambda/2) c sqrt(G rho). At lambda = 1, kappa = 1/2.

## 2. Why this is not a derivation

1. **kappa = lambda/2.** Given the other premises, one half says lambda = 1 (`half_iff_unit_coupling`). The free number moved; it did not go away.
2. **The noise level is free too, and the textbook value is negative.** In curved space the variance of a free field is fixed only up to alpha R, with R the curvature scalar and alpha free
   (Hollands and Wald 2001). The route then gives kappa = 12 pi lambda sqrt(alpha) (`kappa_curvature_coefficient`, for lambda = 1); one half fixes only lambda^2 alpha = 1/(576 pi^2). The covariant subtraction gives
   alpha = -1/(288 pi^2): a negative variance, so no law (`covariant_variance`; adiabatic subtraction agrees). For any coupling to curvature other than the conformal one, the flat subtraction itself has no limit (`audit_coupling.out`).
3. **Nothing averages.** The left-over noise takes 73 Gyr to fall to half; after 13.8 Gyr 97 % of it is left. A body sees one fixed noise vector, never the mean. Simulated over 13.8 Gyr, the pull at 0.05 a0
   differs between bodies by 11 times the law's value, and 45 % have the wrong sign (`audit_averaging.out`).
4. **No dynamics.** If the noise couples as an ordinary force, it also damps every motion, at 1e23 per second for a proton.
5. **Empty universe only.** With matter the same reading gives a variance proportional to Omega_L - 2 Omega_m (1+z)^3: kappa today 0.141 canonical, 0.116 alt, and a negative variance before z = 0.028.
6. **Other readings of the same premises give other numbers.** Noise read along the body's own path: 0.497. The horizon's direct floor kept: 5.82. A curvature term that removes the matter part: 3/2.
7. **A chance hit is expected.** Of the 40 hand trials two are exactly 1/2 and nine lie in 0.47 to 0.71. (The 48-option grid gives 1 and 2, but it was fixed after the values were known.)

**General lesson:** any route that takes a0 from the vacuum variance of a free scalar field in curved space inherits the free alpha. (A difference between two states of the same space does not.) SHO28 found the same kind of hole in the older
fluctuating-field routes: their law exists only after a subtraction made by hand.

## 3. The second prediction, SPARC, no free number

| | canonical | alt (not covered by the premises) |
|---|---|---|
| D1, the record's line: rms <= 0.110 dex, mass-to-light 0.50 to 0.80 | 0.1102 at 0.72, **FAIL** | 0.1049 at 0.67, pass |
| adopted law on the same line | 0.1009 at 0.60 | 0.0994 at 0.55 |
| D2, likelihood against the adopted law, mass-to-light centre 0.5 / 0.6 | +2.3 / +1.5 sigma against | +1.1 / +0.1 sigma against |
| D2 word, kinder centre | NOT DISTINGUISHED | NOT DISTINGUISHED |
| distance of the data from "this curve is true" (mocks, added after the audit) | +4.4 / +3.7 sigma | +3.3 / +2.4 sigma |
| distance from "the adopted law is true" | +0.7 / -0.2 sigma | -0.5 / -1.6 sigma |
| D3, kappa fitted for this curve | 0.659 +- 10 %, +2.9 sigma from 1/2 | 0.546 +- 10 %, +0.9 sigma |
| **data word as frozen** | **FAILS** | passes |

- AG6B's own rule asks for D1 on both footings. By it the curve fails, as its one-component version did. The canonical miss is only 0.0002 dex.
- "Not distinguished" does not mean the data cannot tell: they sit where the adopted law puts them, not where this curve would. If the true mass-to-light centre is 0.8, canonical is still 2.6 to 2.9 sigma away and alt drops
  to about 1 (audit; that script is not in the lane).
- With 16.4 % (SHO15's full budget) in place of the lane's 10 %, the D3 distances are +1.7 and +0.5 sigma.
- Solar System: the pull left at strong field, 3.97e-11 / 4.80e-11 m/s^2, turns the planets' perihelia backward 434 to 3792 times more than allowed. The law needs a screen, as the adopted law does.

## 4. Worth keeping, whatever happens to 1/2

- **Every isotropic noise needs a screen near the Sun.** The pull left at strong field is at least a0/3 (`level_bound`; Gaussian 0.424 a0, the adopted law's noise 1.0 a0).
- **The adopted law is itself an excess law.** g_N = g^2/(a0 + g) comes from the noise density 3 a0^3/(pi A (a0 + A)^5) (hand and numbers, not in Lean). It is not
  free-field noise at any coupling: its mean size over its rms is 0.577, a Gaussian has 0.921.

## 5. Prior work

- Milgrom 1999 (astro-ph/9805346): inertia from the temperature excess, a0 = 2 c H or c H (kappa 5.79 or 2.89), no noise average.
- Jordan 2004 (astro-ph/0402384): fluctuations of a counted acceleration quantum, g = sqrt(g_N^2 + a0 g_N), a0 put in by hand. A different law; no vector noise, no link to dark energy.
- In this record: AG6B F-2 is the one-component version of P1 with the scale free; it failed the same line (0.1122 / 0.1063). KS02 has T^2/12 for a canonical field at the de Sitter temperature.
  HTE-DYN1 section 3 has the exact mean of \|g + A\|, used as the observed pull.
- **TVP-1 also gets exactly 1/2 from three such fields, but its noise is 2.17 times larger.** Its noise in P1 gives 1.085; this lane's noise in its rule gives 0.230. The two routes contradict each other.
- Four short searches found no earlier paper with this law. No log was kept, and that is not a proof of novelty.

## 6. Lean

`NXI1.lean`: 26 main theorems, standard axioms only, no `sorry`. The law is treated as an actual integral over three-dimensional space; in `covariant_variance` the two-point function and the subtraction are put in by hand.
`kappa_lambda` is an "if and only if", and `premises_exist` shows the premises can be met. All 26 wrong copies in `NXI1_MUTATE.lean` fail, and `NXI1_TWINS_FALSE.lean` (by the audit) proves every one of them false.
Lean certifies that the conclusion follows from the premises. It does not certify the premises.

## 7. Audit

`AUDIT.md`, two passes by an agent that did not write the lane: CONFIRMED WITH CORRECTIONS. It rebuilt the derivation, the covariant value and the SPARC numbers with its own code, recompiled the Lean file, and proved all 26 wrong
copies false. Its corrections are in this file; `DEPARTURES.md` lists them. The versions named in its second pass are those before these last wording changes.

## 8. Rerun

`nxi1.py` (chain, option grid, stress tests, identity checks), `nxi1_covariant.py` (section 2, point 2), `nxi1_sparc.py` (section 3): `NXI1_MUTATE=1` runs the control of each, which must exit 1. `audit_averaging.py`, `audit_coupling.py`: the audit's own.
`compile.sh` then `check_lean.py` (Lean).
