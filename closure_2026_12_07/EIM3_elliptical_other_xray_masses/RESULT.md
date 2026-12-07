# EIM3 RESULT: REPRODUCED. Other X-ray analyses give the same mass as Humphrey+2006 for the three carriers at 8 Re; the elliptical row's outward growth does not come from one team's fit

Criteria 7421006102; departure 1 0db57634cf (PRE-RESULT: single-radius sources compared where they are stated);
inputs 4fd80dc279. Inside the owner's 12-07j look-up scope (other published X-ray profiles of the same seven
galaxies). NOT BLIND: every comparison had been worked by hand while the inputs were being checked.
Canonical / alt, never pooled. kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing.
**G10d stays FAILS; this lane changes no gate word.**

Controls: K0 PASS (EIM2's row K reproduced to 6e-17). K1 PASS (planted +0.200 reads HIGHER, lane word NOT
REPRODUCED). MUTATE: NFW term dropped fails K0 (0.67); word test inverted fails K1; both exit 1. Lean `EIM3.lean`
exit 0, `EIM3_MUTATE.lean` exit 1.

## The word

Delta = log10(M_other / M_H06) at the same angle, line 0.10 dex, primary source by the frozen order.

| carrier | primary source (other team, new data) | where | Delta | word |
|---|---|---|---|---|
| NGC 720 | Babyk et al. 2018 | 10.7 Re (33 kpc) | -0.004 | REPRODUCED |
| NGC 4472 | Babyk et al. 2018 | 8.2 Re (33 kpc) | +0.052 | REPRODUCED |
| NGC 1407 | Babyk et al. 2018 | 10.6 Re (47 kpc) | -0.005 | REPRODUCED |

**LANE WORD: REPRODUCED** (the coordinator's stated expectation was REPRODUCED or MIXED).

All seven at 8 Re: 4 REPRODUCED (NGC 720, 1407, 4125, 4472), 2 HIGHER (NGC 4261 +0.160, same team with new data;
NGC 6482 +0.126), 1 LOWER (NGC 4649 -0.245).

## Beside the primary sources

- NGC 720: Humphrey & Buote 2010 (same team, new deep data) -0.006 / -0.003 / -0.019 at 2 / 4 / 8 Re.
- NGC 4472: Das et al. 2010 +0.123 at 5.8 Re (HIGHER).
- NGC 1407: Zhang et al. 2007 -0.012 at 2 Re, +0.154 at 4 Re, +0.186 at 8 Re (HIGHER); Das et al. 2010 +0.317 at
  5.3 Re (HIGHER; 25 kpc may lie beyond its data); Su et al. 2014's dark matter alone is already +0.091 above H06's
  total at 8 Re (a lower bound). Every secondary source for NGC 1407 reads higher than H06, none lower.
- NGC 4649: Paggi et al. 2017 -0.245 (free abundance) / -0.172 (fixed), Humphrey & Buote 2010 -0.111 / -0.184 at
  2 / 4 Re, Das et al. 2010 -0.039. Two later analyses, one by H06's own team, read well below H06's model near
  25 kpc. That is the one 8 Re point EIM2 found to lie beyond H06's data.

## What it does to the row (information, line 0.15, not a gate word)

At 8 Re, all seven covered, canonical / alt:

- row K (Kroupa): +0.342 -> +0.354 / +0.312 -> +0.325
- row C (EIM1's measured gradients): +0.288 -> +0.300 / +0.260 -> +0.272
- without NGC 4649 (EIM2's six measured points): row C +0.251 -> +0.306 / +0.222 -> +0.278
- per galaxy, row C canonical: 720 +0.59 -> +0.59, 1407 +0.26 -> +0.26, 4125 +0.08 -> +0.09, 4261 +0.08 -> +0.24,
  4472 +0.48 -> +0.53, 4649 +0.51 -> +0.26, 6482 +0.01 -> +0.14.

So the 8 Re mean does not fall when H06 is replaced; it rises slightly, and two of the three galaxies that sat near
the law at 8 Re (NGC 4261, NGC 6482) move up. The 2 Re and 4 Re replaced rows have two galaxies each and are not
informative.

## Limits (read these before quoting the word)

1. **The word rests on one paper and a crude method.** Babyk et al. 2018 use a single-temperature beta-model, print
   masses to one or two digits (a rounding of up to 0.03 dex) with errors near 0.1 dex, extrapolate where the data
   stop short of 5 r_e without flagging it per galaxy, and state the mass at 8 to 11 Re, not at 8 Re. Agreement at
   0.005 dex is closer than the source can support; read it as "within 0.1".
2. **All of these are hydrostatic X-ray masses.** Agreement between them says nothing about whether the gas is in
   equilibrium. Su et al. 2014 name a possible lack of equilibrium as the main problem for NGC 1407.
3. **Seen in passing, out of scope and not graded:** Romanowsky et al. 2009 report that the globular-cluster mass
   profile of NGC 1407 is about 70 % lower than the X-ray result where they overlap, and Das et al. 2010 report X-ray
   circular speeds well above dynamical models for NGC 1407. If a tracer mass that much lower held at 8 Re, NGC 1407
   would move from +0.26 to below the law. This lane could not test that: the 12-07j scope covers X-ray profiles only.
4. No source gave a stellar-population M*/L_K for NGC 720. Humphrey et al. 2011 say their fitted 0.54 is above their
   stellar-population values, the same direction as the table's 0.35.
5. Two reads rest on an agent's reading only (flagged in `eim3_inputs.json`); none is a carrier's primary number.

## Plainly

The suspicion was that the elliptical row hangs on one team's fit. It does not: other X-ray analyses, most on newer
data, give the same or more mass at these radii for six of seven galaxies. What is left untested is the method they
all share. The next check is masses from globular clusters or planetary nebulae for NGC 720, 1407 and 4472.
