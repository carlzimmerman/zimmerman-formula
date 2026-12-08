# JPK1 RESULT: a joint potential-kinetic symbol for the filtered khronon

Criteria da33b280a4 (frozen before any script or number). Fetch record and departures b6fca26048, committed alone
before any number, on Carl's typed GO ("GO, fetch them"). Information only: adopts nothing and changes no gate word (G8
stays as recorded). kappa = 1/2, 5.41 and ell FITTED. Footings are never pooled. Not blind.

## Words

| footing | frozen word | post hoc reading, S1 dropped (no word) |
|---|---|---|
| canonical | **NO JOINT WINDOW IN THIS FAMILY** | a window: 660 of 2,300 cells pass every other row |
| alt | **NO JOINT WINDOW IN THIS FAMILY** | a window: the same 660 cells |

**Why the frozen word is "no window".** The frozen S1 needs SFA1's static law up to a *constant* G rescale (A3).
Stage A's sympy gives, for the covariant delta_alpha |A|^2 term beside the filtered phantom:

    Phi = phi_N (1 + F m F) / (1 - delta_alpha (1 + F m F))

That is a constant rescale only at delta_alpha = 0. Every cell with delta_alpha = 0 then fails H3: the kinetic symbol
k^2 w F^2 goes to zero, so the speed is infinite. No cell passes stages A and B together on either footing.

**Post hoc, labelled as such.** If S1 is dropped, the deviation is a non-constant part delta_alpha m F^2 /
(1 - delta_alpha (1 + m F^2)). At m = nu - 1 for y = 1e-4 this is at most 1.0e-3 inside the window, at delta_alpha =
1e-5. It is 1e-7 at delta_alpha = 1e-9. With S1 dropped, both footings give:

- **Stage B:** 1,530 cells. These are all cells with delta_alpha > 0 and 0 < lambda_s <= 1.8e-4. The lambda_s cap
  is L1, c2 = 2 lambda_s <= 6e-4.
- **Every row together (H1, H2, H3, L1, P1, P2, C1):** 660 cells.
  - delta_alpha from 1e-12 to 1e-5. P1, |alpha_1| = 8 delta_alpha <= 1e-4, sets the top.
  - lambda_s from 1e-12 to 1.8e-4.
  - P2 (|alpha_2| <= 4e-7) cuts the off-diagonal corners: alpha_2 is about -delta_alpha for lambda_s >> delta_alpha,
    and about delta_alpha^2 / lambda_s for lambda_s << delta_alpha. On the diagonal lambda_s = delta_alpha, alpha_2 is
    about 2 delta_alpha^2 and the vacuum khronon speed is c.
- **With the pulsar alpha_2 line (1.6e-9, PROVISIONAL) beside P2:** 424 cells, over the same delta_alpha and lambda_s
  ranges.
- **With the Cherenkov line c_chi >= c (C2, information only):** 508 cells, delta_alpha up to 5.6e-7.
- **Strong-coupling cut-off over the window (BPS 5.14):** Lambda_p runs from 3e10 to 1.1e16 GeV. Reported, not graded.

## What carries it

The **lambda_s K^2 stiffness term**, not the floor, removes the growth on the band.
- **The mechanism.** The khronon's own gradient energy lambda_s c^2 k^2 exceeds |rho~| (2.6e-28 s^-2) once k ell is
  about 3, where the filter starts to bite, for any lambda_s above about 4e-16. Every lambda_s on the grid (>= 1e-12)
  does that. So H1 passes in 2,286 of 2,300 cells.
- **The 14 H1 fails** are the lambda_s = 0 column with delta_alpha < 1.78e-9. That bound is delta_alpha_H (by hand:
  1.5e-9). The unfiltered gain at F = 1 is 7e-4.
- **What the floor does.** It is needed only for H3, the finite speed. With lambda_s > 0 and delta_alpha > 0, sup
  c_chi is finite in every cell. Its group-speed peak sits in the filter's transition (k ell of 2 to 6) and is 1.7 c
  to 2.6 c on the diagonal inside the window.

The by-hand guess (frozen): "STAGE B WINDOW, AWAITING FETCH", carried by delta_alpha over about four decades. Stage C was
fetched and run in the same pass, so that word could not apply. The window the post hoc reading finds is carried by
lambda_s, and the frozen S1 closes it.

## Stage A (sympy, jpk1.py)

- **A1 kinetic:** K_kin = k^2 (F^2 w (1 + delta_alpha) + delta_alpha) / (1 - delta_alpha - F^2 delta_alpha w).
- **A2 potential:** V = rho~ k^2 + lambda_s c^2 k^4.
- **A4 dispersion:** omega^2 = (rho~ + lambda_s c^2 k^2)(1 - delta_alpha - F^2 delta_alpha w) /
  (F^2 w (1 + delta_alpha) + delta_alpha).
- **Map** (D1): alpha = 2 delta_alpha, lambda' = 2 lambda_s, c2 = 2 lambda_s.

| control | result |
|---|---|
| KA1, GMA1 | k^2 w: PASS |
| KA2, SFR1 | k^2 w F^2 and rho~ / (w F^2): PASS |
| KA3, the record's c_s^2 | ratio (1 + 3 lambda'/2) -> 1: PASS at leading order. The missing factor is D1's stated omission. |
| KA4, ROUTE3 | 1 / (1 - alpha/2): PASS |
| KC, transcription | alpha_2 from Blas-Sanctuary eq. 46 equals Jacobson eq. 25 exactly, and BPS 5.34 at first order: PASS |

## Controls, MUTATE, Lean

- Every stage A control passes.
- **MUTATE** (the added terms filtered like W, `jpk1_MUTATE.*`): H1 fails in every cell with delta_alpha and
  lambda_s > 0 on both footings. Both readings give NO JOINT WINDOW, so the mutant bites. As FSY1's D1 said, filtering
  the added terms brings the 1/F growth back.
- **Lean:** `JPK1.lean` exits 0 and `JPK1_MUTATE.lean` exits 1. The certificate re-derives each footing's frozen word
  from the strict cell count (0). The post hoc lines are labelled and certify delta_alpha_H (-8.75 x 1e4) <= the
  window's top (-5.00 x 1e4).

## Limits

- **Frozen-Fourier WKB on SFR1's band**, as in FSY1. The growing modes left at k ell < 0.06 have k r_band < 1, so their
  gain is an overestimate. It is 7e-4 in any case.
- **Background terms of delta_alpha** are not modelled (D4). They are about 6 delta_alpha of |rho~|, below 6e-5 in the
  window.
- **Stage C uses the khronometric formulas of the unfiltered theory.** The filtered C5 is off at Solar System
  wavenumbers (k ell of about 7,000 at 1 AU), so only the added terms act there. The planets' moving-Sun field with the
  filtered term is not computed here (section 8 of the criteria).
- **KA3 holds at leading order only.** The 1/(1 + 3 lambda') mixing factor is omitted. That is under 0.06 % in the
  window.
- **No action is built** past linear order. Strong coupling is reported, not graded.
