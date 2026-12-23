# Circularity audit: where each number for kappa comes from

**No route of this lane has a derived number. In every route that prints a kappa, one premise carries it, and that premise says "kappa = that number" in other words.** Where this is written "proved", the equivalence is in Lean. kappa = 1/2 stays FITTED.

KTN1 PROVER, 2026-12-22. Information only; adopts nothing. Footings never pooled. Read from the authors' pages after BREAKER's reviews. A Lean proof here says that a conclusion follows from premises as written. It never says that a premise is true.

## The test used

Three kinds of premise can put a number in. Each is proved to be kappa under another name, all other premises of the route being kept.

| premise | is the sentence | for 1/2 | theorem |
|---|---|---|---|
| rest energy: rho c^2 = s a0^2/(4 pi G) | kappa = sqrt(4 pi/s) | s = 16 pi | `CLASS` `rest_energy`, `half_is_sixteen_pi`, `s_is_kappa` |
| share: P = q rho c^2, with a0^2 = 4 pi G P | kappa = sqrt(4 pi q) | q = 1/(16 pi) | `ROUTES` `share_is_kappa`, `share_half` |
| rate: a0 = q c sqrt(4 pi G rho) | kappa = q sqrt(4 pi) | q = 1/(2 sqrt(4 pi)) | `ROUTES` `rate_is_kappa` |

This is no surprise: VAC1 IND `same_as_the_answer` proves that any unit-free statement about a0, c, G and rho that leaves one kappa is the sentence "a0 = that number x c sqrt(G rho)". So equivalence alone is not a fault. **The question is only whether the number has a reason that does not come from kappa.** That is the column "reason" below.

## Overview

| route | number for kappa | premise that carries it | equivalent to the answer? | reason for the number | values listed |
|---|---|---|---|---|---|
| OFFSET | none; 13 values, all miss | s | yes, proved | none for the needed size | 13 per footing |
| WILD, LOCK | 5.66 | L6 with L5: width sqrt(4 pi G rho), bell-shaped list | yes, proved | a choice of rate and of list | its table has 16 canonical and 17 alt, repeats included |
| WILD, CELLS | 0.299 / 0.247 | C3 with C4: K^2/(8 pi G), list ends at the Planck pull | yes, proved | a posit and a cut | its table has 16 canonical and 17 alt, repeats included |
| EDGE | none; 17 values from added ties | the added tie; without it f/q is free | yes, proved | none chosen by the author | 17 |
| CHARGE | none; upper limits only | P stays free | not needed | none | 8: three put in, five limits |
| QUANTUM | none; a menu from 0.28 to 63 that covers the window | the cut-off, through s | yes, proved | a choice of cut | 7 per footing |
| ONEMU | none | none | not needed | none | 7 put in as a grid |
| NOGO | none | s, in its theorem 3 | yes, proved | none | 0 |
| HALO | none; a0 put in by hand | none | not needed | none | 0 |

The values are lists, not independent tries: the same number comes back in several routes (3.545 in OFFSET, EDGE, QUANTUM and WILD; 5.01 in OFFSET and WILD; 0.461, 1.447 and 2.05 are old values).

## OFFSET

- **Premises as written.** (p1) the adopted action with W -> W + s a0^2/K. (p2) no other vacuum energy. (p3) a principle for s that names neither kappa, rho_DE nor 16 pi.
- **From where.** p1 is a change to the adopted action, whose own w(0) is 0 (`adopted_silent`). p2 has no reason of its own; section 3 of the page offers one, a scale symmetry, by power counting. p3 is a wish: no principle was found.
- **Carries the number:** p3. Given p1 and p2, s is kappa (`rest_energy`). The page says so.
- **Without p2 nothing is left:** s and Lambda are one number in the full equations (`NOGO` `offset_is_lambda`), so every a0 goes with every s (`every_kappa_with_offset`, `separate_constant`).
- **Other readings:** s = 1/2, 1, 1.11, 3/2, 2, 141 and the huge ones give 5.01, 3.55, 3.36, 2.89, 2.51, 0.298, about 0 (canonical). At 2 c H: 24.3, 11.2, 3.38, 1.11. Two forms reach the window only for a pull tuned to 1.75 to 1.89 c H. BREAKER adds that the rows 1.11 and 141 are not the zero of a real pressure.
- **Put in by hand?** No number near 1/2 is claimed. s = 16 pi would be.

## WILD, LOCK

- **Premises as written.** L1, L2: clocks one light-tick apart. L3: slip rate sqrt((g/c)^2 - k^2). L4: Newton's pull is the mean slip rate times c, a posit. L5: couplings bell-shaped, mean zero. L6: width^2 = 4 pi G rho.
- **Carries the number:** L6 for the rate and L5 for the factor sqrt(8/pi). Together: a0 = sqrt(8/pi) c sqrt(4 pi G rho), which is kappa = 4 sqrt 2 (`rate_is_kappa`, `lock_value`). That the slip average gives the factor was checked by hand by WILD and BREAKER, not in Lean.
- **Other readings:** width set by H 4.62, exponential list 4.51, both 3.69, fast signals 5.66/N with N free.
- **Put in by hand?** Not aimed at 1/2. The number is still a choice of width and list.

## WILD, CELLS

- **Premises as written.** C1: a cell passes the pull beyond its threshold. C2: form B's shape is taken as given. C3: locked energy K^2/(8 pi G), a posit, mean equal to rho c^2. C4: the list ends at the Planck pull.
- **Carries the number:** C3's factor and C4's cut together. The mean of K^2 up to M is proved (`cells_integral`), then kappa^2 = 4 pi/(ln(M/a0) - 3/2) (`cells_value`, for large M). 1/2 is the sentence ln(M/a0) = 16 pi + 3/2 (`cells_half`).
- **hbar has not gone:** it sits in M. The page and BREAKER say so.
- **Other readings:** K^2/(4 pi G) 0.211, K^2/(16 pi G) 0.423, K^2/G 0.060, reduced Planck pull 0.300. The value 0.423 lies inside 2 errors on both footings. It is a factor 2 in a posit and is no evidence.
- **Estimated before the premises were written** (about 0.30). The author says so.
- **Put in by hand:** the factor 1/(8 pi).

**Hand values WILD threw out:** 1/2 from "a source gives most power when the load takes half". The author named it as thought of because of its half. Correct to list it, correct to drop it.

## EDGE

- **Premises as written.** MGE1's medium, a0 = f/q, L = 4 pi G P/a0^2 = 1.
- **Carries the number:** nothing in the route. L = 1 can be met at every kappa (`BOARDS` `edge_any_kappa`). kappa = (f/q)/(c sqrt(G rho)) is the definition of a0.
- **The 17 values** come from a second tie, P or f/q to rho, added one at a time. Each tie is free of units and leaves one kappa, so VAC1's `same_as_the_answer` applies: it is kappa in other words. 0.482 and 0.461 (canonical) and 0.310, 0.289 and 0.461 (alt) fall within 2 errors. The page calls them no evidence. That is right: with 17 tries on two footings some must land.
- **Put in by hand?** No number is claimed. The word TRADE is right.

## CHARGE

- **Premises as written.** A1 one metric. A2 neutral pairs. A3 MGE1's own, with L = 1. A4 rho_m at most rho.
- **Carries the number:** none. P is free below a limit (`BOARDS` `crowding_bound`: an upper limit, met by every smaller kappa).
- **Count:** the page lists 1/2, 0.456 and 0.377 as put in, and five limits (1.10, 0.335, 0.402, 0.277, 0.332). None is a prediction. The limit 0.402 lies near the measured value. Where a limit sits says nothing about kappa.
- **Hidden in A3:** L = 1 is put in when W is written as form B's. BREAKER says the same.

## QUANTUM

- **Premises as written.** N1 a0 only in W. N2 one constant. N3 a cut-off that does not read a0. N4 matter sees only the metric.
- **Carries the number:** none in the no-go. In section 5 the number is s, set by where the cut is drawn; then `rest_energy` applies.
- **Other readings:** 44.5, 38.6, 49.8, 3.55, 63.1, and with cuts 2 pi and 4 pi times higher 1.13 and 0.28 (canonical). The first version said "all miss"; after BREAKER's review the page says that the menu covers the measured window. No member has a reason. The page's own word for this part is TRADE, cut for kappa.
- **Put in by hand?** A cut 9.4 / 8.6 times higher would be 1/2. Nobody claims it.

## ONEMU

- **Premises as written.** The adopted action, round and steady, one mu_K, no stiffness inside, regular from centre to horizon.
- **Carries the number:** none. kappa was put in as a grid of seven values (0.05, 0.1, 0.25, 0.5, 1, 2, 5; 0.456 was planned and not run). Solutions are reported at all of them, for small mu_K. At the adopted mu_K = 1e9 per Mpc there is none at any kappa, by the page's own first point. The scaling of slow fields is proved (`STEADY` `scaling`, `BOARDS` `join_scaling`): only kappa mu_K c/H could ever be fixed, and that would trade kappa for mu_K.
- **Not an input for kappa:** the number 1.485 limits mu_K V/H_L. It holds at every kappa.
- Read from `ONEMU/RESULT.md` at 21:39, which still had two unfilled places (HOLD_PLACEHOLDER, FULL_PLACEHOLDER).

## NOGO and HALO

- NOGO's theorem 3 gives kappa = sqrt(4 pi/s) if Lambda is forbidden. s is kappa, as above. BREAKER limits "a free Lambda leaves kappa free" to empty space, linear growth and slow weak fields. The Lean statements say no more than that either.
- HALO puts a0 in by hand and says so.

## Numbers that turned out to be put in by hand

1. **CELLS' 1/(8 pi)**, a posit. Factor 2 either way moves kappa from 0.21 to 0.42.
2. **LOCK's width and list**, a choice; 3.69 to 5.66.
3. **Every cut-off** in QUANTUM section 5 and in OFFSET's and WILD's Planck rows.
4. **Every second tie** in EDGE's table.
5. **L = 1** in EDGE and CHARGE. It fixes the law's shape, not kappa.

None of them is offered by its author as a derivation. I found no hidden one.

## Older examples, for comparison

- KFP1: its open premise is proved equal to kappa = 1/2 (its own T6e).
- KDL1 C5: reaches 1/2 only with a factor 1/4 supplied.
- VAC1 `same_as_the_answer`: the general form of the test used here.
