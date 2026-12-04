# ESC1 RESULT: the Milky Way escape speed, form B against LambdaCDM's own predicted halo (predictions and a design only)

Criteria `FROZEN_CRITERIA.md` (3bdaeeda5f, committed alone first). Code `esc1.py` -> `esc1.json` / `esc1.out` (792 s);
`esc1_c2_grid.py` -> `esc1_c2_grid.out` (departure D1). Draft design `DESIGN_DRAFT.md` (DRAFT, NOT IN FORCE).
Departures `DEPARTURES.md` (D1, D2). No data scored, nothing fetched, no Gaia DR4 byte read.
Information only; adopts nothing; changes no registered label. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED.

## Word (Q3, per footing, from the two conventions the form B rules allow: r_ta and infinity)

| footing | as frozen | under departure D1 |
|---|---|---|
| canonical | **NO WORD** (check C2 fails on a strict reading) | **NOT SEPARABLE** |
| alt | **NO WORD** (same) | **NOT SEPARABLE** |

- Why NO WORD as frozen: C2 asks for a point mass through ESC1's tabulated inner path. Read through the sealed grid
  (V linear in R) the point mass deviates 2.18e-3, against the 1e-3 line. The integrator itself passes at 2.2e-16 for
  the point mass and the SIS. On the real curve the interpolant moves form B's v_esc(R0) by 1e-4 (under 0.1 km/s).
- Why NOT SEPARABLE under D1: at the Sun, with the R0 set in both bands, form B's census band and the predicted halo's
  band overlap under every convention, the two rule-allowed ones included. The overlaps are 16.6 to 35.9 km/s. No
  measurement error splits overlapping bands.
- The overlap comes from the halo's band: its four masses (0.85-1.38e12), the 0.11 dex concentration scatter and the
  census baryons together span about 100 km/s at the Sun. Form B's census band spans about 35 km/s.

## Q1. Escape speeds (km/s), central [primary band]

Form B central: s = 1 at R0 8.122 kpc. Predicted halo central: M200 1.17e12, c on the relation, s = 1. "Sun" bands
include R0 8.122-8.34 kpc. Full table (5, 8.2, 12, 20, 30 kpc; the variant envelopes) in `esc1.out`.

**At the Sun**

| boundary b | form B canonical | form B alt | predicted halo (footing-free) |
|---|---|---|---|
| 300 kpc | 506.7 [489.8, 520.2] | 523.6 [506.3, 537.5] | 504.0 [450.5, 547.7] |
| 460 kpc | 527.2 [509.6, 541.4] | 543.8 [525.8, 558.4] | 516.3 [461.6, 560.4] |
| 800 kpc (field takeover, EFC1) | 547.8 [529.5, 562.9] | 564.0 [545.2, 579.5] | 528.0 [472.1, 572.4] |
| r_ta (form B's own, about 1,340 kpc) | 561.8 [542.2, 578.1] | 577.6 [557.7, 594.3] | 535.6 [478.6, 580.3] |
| infinity | 584.3 [564.2, 601.3] | 599.6 [579.1, 616.9] | 551.3 [493.2, 595.6] |

- Central form B minus central halo at the Sun: canonical +2.7 / +10.8 / +19.7 / +26.2 / +33.0 km/s, alt +19.6 /
  +27.5 / +36.0 / +42.1 / +48.3 (300, 460, 800 kpc, r_ta, infinity). Form B sits higher at the centre on every
  convention; the gap grows with the boundary because form B holds more mass far out (its share of 59.5 M_b reaches
  about 4.0e12 Msun by r_ta).
- Variant envelopes (information, no word): form B over B2, B2b, B3, RM-phi and the pre-rule-6 cap: canonical at the
  Sun to infinity 554.5-624.1; predicted halo uncontracted 510.9-594.4.
- **Boundary conventions.** 300 and 460 kpc are MW24's; DPR1 gives no reason for them on disk. 800 kpc is where the
  law's own field gives way to the Milky Way's external field (EFC1, the actual-field reading of 2026-11-12); under
  rule 6 the cold mass is set by the layout, not by that field. r_ta (1,299-1,376 kpc over the census band) is the
  turnaround radius of form B's own halo. The rules lay the cold component out to it; beyond it matter recedes with
  the expansion. Infinity counts all the mass the rules define. **No rule names an escape boundary.** The rules allow
  r_ta (the system's own edge) and infinity, and ESC1 frozen-uses those two. The midpoint to M31 is not computed: no M31
  distance is in the repo's files. Note that form B's r_ta lies beyond M31's own position, so for the real Local Group
  any convention past about half the M31 distance is a statement about an isolated Milky Way.
- **Known answer MW24 (C1): PASS.** DPR1's model re-implemented gives 376.4 / 408.3 / 490.0 (canonical) and 393.5 /
  426.9 / 506.9 (alt) km/s from 30 kpc, largest deviation 0.12 %. The adopted form (rule 6 layout, CFG553's M_b
  6.64e10) gives 378 / 405 / 477 and 392 / 418 / 488 from 30 kpc. Rule 6's reference-shaped outer layout lowers the
  to-infinity value by 13-19 km/s against MW24's pre-rule-6 number.
- At 60 kpc the sealed curve and the outer mass differ by -0.7 to -0.9 % in V (178.1 against 176.7 km/s canonical,
  s = 1): the disc against a point baryon mass with simple-form algebra. Reported, not smoothed.

## Q2. The boundary-free part

v_esc(R1)^2 - v_esc(R2)^2 = 2 integral V^2 / R dR, in (km/s)^2, primary bands:

| R1-R2 | form B canonical | form B alt | predicted halo |
|---|---|---|---|
| R0-30 kpc | 106,529-120,585 | 113,476-128,138 | 104,545-151,056 |
| R0-60 kpc | 150,915-169,331 | 161,698-181,055 | 143,688-209,682 |
| 30-60 kpc | 44,385-48,746 | 48,223-52,917 | 39,143-58,626 |

- **Not new information:** these differences. A rotation curve fixes them, and DR4's curve already reads LEVEL
  between the two (LFL1). They also overlap here.
- **New information:** v_esc(60 kpc; b)^2, set by the mass beyond the measured curve and by the boundary. At the Sun it
  is 37-53 % of v_esc^2 for form B and 27-47 % for the halo, rising with b (`esc1.out`).

## Q3. Forecast and reach

- sigma_req = gap / 3 is zero on every convention and footing, because the bands overlap. The 2 % reach floor is
  10.1-12.0 km/s. Information only, no word: an error of about 9-16 km/s (central difference / 3) would split the two
  **central** values on r_ta or infinity. It would not split the bands, because the halo's own spread is far wider.
- **Tail Monte Carlo (error-free, truth 550 km/s, v_cut 300 km/s; `esc1.out`).** sigma(v_esc) in km/s:

| N_tail | k = 1 (k fixed / flat prior) | k = 2.5 (fixed / flat) | k = 4 (fixed / flat) |
|---|---|---|---|
| 100 | 10.0 / 15.2 | 17.1 / 38.9 | 17.9 / 78.7 |
| 300 | 5.7 / 8.7 | 10.2 / 27.4 | 11.4 / 47.9 |
| 1,000 | 2.4 / 4.4 | 5.5 / 13.5 | 6.3 / 21.4 |
| 3,000 | 1.5 / 1.9 | 3.1 / 7.7 | 3.3 / 14.0 |
| 10,000 | 0.7 / 0.9 | 1.6 / 4.0 | 1.8 / 7.3 |

  The prior on the tail's slope k sets the error once k is 2.5 or more: a flat prior costs a factor 2-4 against k
  known. Velocity errors are not simulated. The design's gates G2 and G3 must handle them.
- **What DR4 could reach:** DR4 holds 84,672,577 valid radial velocities (MWD1 PRODUCTS_SCAN). **The number of those
  stars above a Galactocentric 300 km/s is not on disk**, and neither is the fraction with good parallaxes. So the
  reachable error is open. Reaching the 2 % floor (about 11 km/s) needs roughly 300-1,000 tail stars with k known, or
  1,000-3,000 with a broad prior.

## Q4. Design

`DESIGN_DRAFT.md` (DRAFT, NOT IN FORCE). It contains:
- an ADQL selection, written out and not run: valid RV, parallax > 0.2 mas, parallax_over_error > 5, RUWE < 1.4, and a
  server-side Galactocentric speed above 250 km/s in SB1's solar frame;
- the estimator: a tail fit convolved with each star's errors, with a k prior frozen before any velocity is read;
- gates G0-G6: the cut expression against astropy, injection and recovery, a wrong twin with no error convolution,
  frame and distance twins, and a power gate;
- counts and size: an upper bound of 84.7 M rows and about 8.5 GB; the count after the cut is not on disk, so a COUNT
  query runs first; proposed stop 5 M rows;
- a GO line for the owner.

As drafted the measurement is information only: it cannot split the two bands as they stand.

## Checks

C1 MW24 known answer PASS (0.12 %). C2 PASS for the integrator (2.2e-16); the point mass through the sealed grid
2.18e-3, against a 1e-3 line (D1). C3 mutant (cold contribution flipped) moves form B's answer on every convention,
both footings (for example 584 -> v^2 < 0, printed -444): PASS. C4 second path: log-grid trapezoid against adaptive
quad 1.0e-6; uncontracted NFW against the analytic potential 3.3e-5: PASS. C5 copies: LFL1's K1 through ESC1's import
(36 numbers, 0.0); ESC1's halo class against LFL1's halo_V 2.2e-16; XJ1's R_3 99.5 / 99.4 and r_ta 1341.1 / 1341.3 kpc:
PASS. C6 Monte Carlo median within 0.05 %: PASS. Units printed in SI: G 6.674e-11, kpc 3.0857e19 m, Msun 1.989e30 kg;
LFL1's G differs from the SI-derived one by -2.5e-4 (each model keeps its source's G).

## Limits

- Form B's outer mass is a point baryon mass with the layout's simple-form algebra. Its inner curve is the sealed
  disc-plus-nu_mono curve. They join at 60 kpc with a 0.8 % step in V.
- The halo is extended untruncated past r200 for 460 kpc, 800 kpc, r_ta and infinity. Its r_ta convention borrows
  form B's radius so that both are read at the same boundary.
- Bands are census-level (one sigma): stars plus or minus 0.57e10 for both models, and c scatter plus or minus 0.11
  dex for the halo. A two-sigma band would widen the overlap.
- No escape-speed measurement, published or self-built, is used or quoted.

## Needs the owner

- Whether to read C2 strictly (word NO WORD) or under D1 (NOT SEPARABLE). The substance does not change: the bands
  overlap by 17-36 km/s.
- Whether he wants the DR4 design at all, given that it cannot separate the bands. If yes, it needs a new lane with
  frozen criteria and his GO line in chat.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
