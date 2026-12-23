**Canonical: MISS. Alt: MISS.** The number fits (kappa 0.461), the law does not: it fails the frozen galaxy line on both footings.

2026-12-22. Route HOT of VAC1. Not blind; not reviewed. Information only; kappa = 1/2, 5.41 and L* stay FITTED.
The word is stretched: kappa itself lies 0.1 and 1.9 errors from LCK3. But L1 fails, so not CONDITIONAL.

## Part 1: the law b = g (1 - exp(-2 pi g/(c H)))

**L1, galaxies: FAIL.** 149 SPARC galaxies, 2,700 points, fixed star masses. Miss in dex; line: at most 0.005 above form B.

| law | canonical | alt |
|---|---|---|
| form B, kappa 1/2 | 0.1359 | 0.1326 |
| **1 + n, rate g/c** | 0.1615 (+0.026) | 0.1474 (+0.015) |

The rate 2 pi g/c (kappa 0.073) misses by 0.21 or more.

The likelihood agrees: worse by 148 and 95 in -2 ln L; with a0 free, by 98.
Why: after the leading term form B adds 1, the heat factor only 1/2.
**Fragile to star masses.** With one common star-mass factor free (added later), heavier stars (25 to 38 per cent) close the gap to 0.004 and 0.001 dex. The likelihood still prefers form B, by 73 and 21.

**L2: does absorbing always cancel the extra making?**
- **Linear field, linear source: always.** Neither heat nor a one-way membrane changes the steady pull. The membrane blocks quanta, not the commutator.
- **A working 1 + n exists.** Let the source make a pair: one warm soft quantum, one cold heavy one. Making goes as (1+n)(1+m), absorbing as n m; the difference is 1 + n + m, and m = 0. Absorbing is blocked because the partner is missing. No feeding is needed. Checked in two ways.
- **But ordinary fields give 1 + 2n.** The crossed process (absorb the soft one, make the heavy one) comes along unless a conserved number forbids it.
- **It does not give gravity.** A heavy partner ends the force at its own Compton length. With both light, the factor is y coth y, y = H r/c. **The rate it dictates is c/r, not g/c**: 4e-11 at 50 kpc.
- **Fed emitter.** An atom in its upper state feels a force with n + 1 (https://arxiv.org/abs/0803.0738); in equilibrium such parts cancel. Paid as recoil, the Sun's pull would cost the Earth its rest energy in 1,600 years.
- **Medium.** If stiffness is the lower level's filling minus the upper's (weight r), then g/b = 1 + (1+r) n and kappa = 0.461 (1+r). Equal levels have r = 1. The level step hbar g/c is put in by hand.

So H3 can be had, but nothing found makes g/c the rate (H1). Such a quantum has a reduced wavelength c^2/g, beyond the horizon for g below 6.3 a0. For nonlinear systems this is a list, not a proof.

**Three repairs, all fail.**
1. r = 1 (1 + 2n): kappa 0.921, 8.8 and 12.4 errors off. Galaxies +0.006 and +0.014.
2. The temperature a held body feels, sqrt(H^2 + g^2/c^2): same kappa, galaxies +0.025 and +0.014.
3. Soft mode damped by the horizon: kappa 0.921, galaxies +0.014 to +0.024.

**L3, the past.** Vacuum horizon: a0 constant. Whole expansion: 1.79 and 3.03 times today's at redshift 1 and 2 (power 1). Both allowed.
**L4, Solar System.** Direct extra at Saturn: exp(-600,000), nothing. The Galaxy's field still gives a quadrupole, 1.7e-26 and 2.3e-26 per s^2 (QUMOND form); measured (1.6 +- 1.8)e-27 (https://arxiv.org/abs/2602.17884). It fails by 9 and 12 errors unless cut off near the Sun; form B fails too. Light bending: not computed; there is no relativistic form.

## Part 2: sharp changes in de Sitter space

Needed: q = H/m from 5.15 to 8.3.

| model | q, full curved space | V | kappa canonical / alt | q, temperature only |
|---|---|---|---|---|
| fermions, 2 dims (stands in for the pairing gap) | e^gamma = 1.781 | 9.52 | 1.63 / 1.35 | 3.56 |
| fermions, 3 dims | 4/pi = 1.273 | 4.86 | 2.27 / 1.88 | 4.53 |
| fermions, 4 dims (published only) | 1 | 3 | 2.89 / 2.40 | - |
| O(N), 3 dims | none: never ordered | - | - | - |
| confining, 3 dims | 0.196 | 0.115 | 14.8 / 12.2 | 0.59 |
| one scalar, quartic | (1.10/lambda)^(1/4) | free | TRADE | - |

**None lands, in either reading.** Full curvature acts earlier than its temperature alone, by 2, 3.6 and 3. This strengthens REL. The confining theory was added knowing by hand that it gives about 0.2.
Sources: fermions https://arxiv.org/abs/hep-th/9711084 (eq. 131); confining https://arxiv.org/abs/1007.3996 and https://arxiv.org/abs/hep-th/9806021, glueball mass recomputed; O(N) https://arxiv.org/abs/1105.4539 (search summary only).
The scalar needs lambda from 2.3e-4 to 1.6e-3.

## Walls

1, 3: pass. 2: pass; kappa^2 = 2/(3 pi), never 1/4. 4: a0 follows H, so an added constant moves both. 5: fails, too slow. 6: passes in equilibrium, fails when fed. 7: 0.461 is old. 8: Solar System fails without a cut.

## Independent prediction

At the Sun's orbit g/b is 1.11 and 1.17, against 1.47 and 1.57 for form B. Not tested here.

## What would change the word

Star masses about 25 per cent higher, from data without dynamics, and a system with a level step hbar g/c for a reason and no crossed process.

## Count and record

11 values: kappa 0.461, 0.073, 0.921; seven q in the table; q = pi, where the O(N) field stops ringing (no transition). One lands: 0.461.
Nearest rows: K163, K528, K074, K347 (number), K552, K563 (occupation), K173, K324, K450 (temperature); BEO1. Nearest outside: https://arxiv.org/abs/1904.08209 (n without stimulated making), https://arxiv.org/abs/astro-ph/9805346 (temperature differences, no mechanism).

## Checks

`hot_l1.py`, `hot_l2.py`, `hot_ds.py`: all pass; each control exits 1. Lean: 15 theorems, 11 altered copies proved false, standard axioms only (`compile.sh`). Only the algebra is certified.

---

## Corrections after review, 2026-12-22

The text above stays as handed in. Where the two differ, this section rules. Review: `../REVIEW_A/REVIEW.md`. Verdict: UPHELD WITH CORRECTIONS.

1. **The word.** MISS does not fit section 3 of the criteria, because kappa = 0.461 lies inside the window. Read: **the number fits, the law fails its frozen galaxy line, and no word of section 3 fits; not CONDITIONAL.**
2. **The galaxy failure is fragile, on alt very much so.** To meet the line of 0.005 dex, both laws at the same stars, 23 per cent heavier stars are enough on canonical and **10 per cent on alt** (not 25 to 38). The lead's own program gives the same. The likelihood still prefers form B, by 73 and 21, with stars free.
3. Against heavier stars: inside 11 kpc of the Milky Way HOT needs 1.30 / 1.21 times the counted star mass (2.9 / 2.0 errors). This was done after the fact, without errors on the speeds: a lean, not a verdict.
4. "Nothing found makes g/c the rate" is wrong. Lifting any mass by its own Compton length costs hbar g/c, whatever the mass. Steps up and down such a ladder in the horizon's heat give this law. But the ladder and its speed limit are put in by hand, and at g = a0 one step is 0.17 of the horizon's width, so it is blurred just where the law matters.
5. Part 2: for a falling expansion rate, curvature makes the change come **later**, not earlier.
