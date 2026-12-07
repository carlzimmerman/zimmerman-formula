# CAN1 RESULT: the candidate covariant action S[g, Phi], graded as one action

Full write-up: `README.md`. Criteria `FROZEN_CRITERIA.md` (local 1031709dee, origin d423dc23a7), committed alone
before any number. Departures D1 and D2 (`DEPARTURES.md`) were both pre-result, one a code defect and one a method
change.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. **Adopts nothing.**

## FINAL WORD: FAILS AT 4 (family A first fails at 2, family B at 4; family B also FAILS LOCALLY at 7)

No frozen family of S passes items 1-4 and 7 together.

What it fails on, and how strongly:
- **Item 4** fails on a bounded instability only. It appears only where the clock charge is negative (rho0 < 0), in the
  same class form B already has at M_theta > 1.
- **Item 7** fails only locally, where z_B ~ 1 and x >~ 1e3 (about the inner tens of pc of galaxies). The path average
  for GW170817 is far below the line.
- **Family A** fails Cassini by 3.5-3.9 times the line.

Read past items 4 and 7 (a reading, not a word), family B is form B with a new multiplicative tidal screen in place of
the Pi^6 blend, plus X14's C2. It still needs rules 5 and 6 by hand.

## Per-item words

| item | family A (z = L*^2 \|D a\|) | family B (z = L* \|D a\| / \|a\|) |
|---|---|---|
| 1 static weak limit | **PASSES**: law reproduced (1a), C2 with s = +1 (1b), LAW KEPT on SPARC (max \|Delta\| ~ 1e-11 dex) | **PASSES WITH A SHIFT** (SMALL SHIFT): tercile medians -0.0001 / -0.0018 / -0.0017 dex (canonical), -0.0001 / -0.0019 / -0.0019 (alt); p05 -0.020 / -0.021; tail: innermost dwarf points go Newtonian, max -0.85 / -0.89 dex (CamB, UGC 4305 at R < 0.5 kpc; 4 of 175 galaxies with median <= -0.02) |
| 2 Solar System | **FAILS**: Q2 3.114e-26 / 3.480e-26 (3.46x / 3.87x the 9.0e-27 line), the screen is only ~81 AU (0.010 r_M); tail and alpha1 pass | **PASSES**: Q2 1.47e-30 / 2.00e-30 (1.6e-4 / 2.2e-4 of the line); Mars 1.4e-24 / Saturn 5.3e-23 m/s^2; \|alpha1\| ~ 1e-29; alpha2 carries G9's beta = 0 status; LLR / pulsar BELOW BY >= 10^3 |
| 3 lensing | **PHI = PSI AT O(GM) HOLDS** | **HOLDS** |
| 4 DOF / stability | **FAILS AT 4**: 3 DOF (unitary gauge, structural), NO GHOST, **GRADIENT UNSTABLE (new)**: rho0 < 0 backgrounds go from omega^2 = 0 to < 0; 4c covariant safety NOT DONE | same |
| 5 rule 6 from K(Q) | **NOT PRODUCED (CARRIED)** | same |
| 6 rule 5 (counted once) | **NOT PRODUCED** | same |
| 7 GW speed | **PASSES** (\|c_T - 1\| <= 2e-24) | **FAILS LOCALLY** (max 1.5e-14 / 2.2e-14 vs 7e-16) |

Beside item 2: K(Q) at P9 without rule 6 is JDB1 Case A, BOUNDED: OUTSIDE (about 1e7 over the ephemeris bounds). That
is carried and charged to item 5.

## Checks

- **Controls:** K1-K6 PASS (K2 reproduces CQ2X1's 0.2642 / 0.2221 and 3.114e-26 / 3.480e-26; K3 Newton 1e-13).
- **MUTATE:** symbolic K1 FAILS, exit 1; numeric K2, K3 and K5 FAIL with the words flipped, exit 1.
- **Lean:** `CAN1.lean` exit 0; `CAN1_MUTATE.lean` exit 1.
- **RGR1** (origin 13da374a6a, landed during this lane): C2 FAILS (A-UV) only for rho0 < 0, with a bounded rate. It
  agrees with item 4.
