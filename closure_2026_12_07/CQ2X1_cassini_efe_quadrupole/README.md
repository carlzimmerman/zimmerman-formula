# CQ2X1: the unscreened standing law's Cassini EFE quadrupole, and Neon's pincer, checked on the record

Criteria `FROZEN_CRITERIA.md` (3f2bc12238), committed alone before any number, with `RECORD_CHECK.md`. Not blind:
the record already held the unscreened Q2 (ARA3, f28, DHF24). kappa = 1/2 FITTED. Footings never pooled.
**Adopts nothing.** Form B's gate words are unchanged.

## Words

| footing | standing law \|Q2\| at 1.778e-10 (exact AQUAL) | vs Hees 2014 (3 +- 3)e-27, 1 sigma | frozen word | D1 (post result) |
|---|---|---|---|---|
| canonical | 3.114e-26 s^-2 (S-B: 3.116e-26) | +9.4 sigma, 3.46x the 2-sigma line, 5.99x Park | **GRADER FAILED** (C3 +10.9 % vs a 10 % line; C4 mis-specified) | **FAILS CASSINI, ROBUST TO THE CONTROL MISSES** (2.49x the line after dividing by 1.39) |
| alt | 3.480e-26 s^-2 (S-B: 3.490e-26) | +10.6 sigma, 3.87x, 6.69x Park | **GRADER FAILED** | **FAILS CASSINI, ROBUST** (2.78x) |

The other controls pass: Newton gives 1e-13; ARA3 is reproduced to 2e-4; the deep-MOND direction holds; the grid
ladder agrees to 0.22 %; the second solver agrees to 0.05 % / 0.29 %. The MUTATE twin bites (C2, C3 and K-S1 all
FAIL, exit 1). Lean: `CQ2X1.lean` exit 0; `CQ2X1_MUTATE.lean` exit 1. See `CQ2X1_DEPARTURE_D1_POST_RESULT.md` for D1.

## Neon's claims

- **Standing law at e = 2.03:** we get 3.303e-26 against Neon's 3.33e-26, **REPRODUCED** (-0.8 %). That is +10.0 sigma
  against Neon's +10.1.
- **Saturn:** -6278 mas/cy against Neon's -6322, **REPRODUCED** (-0.7 %). This is the constant a0 tail; alt gives -7587.
  Hees 2014 Eq. 16 gives (0.43 +- 0.43) mas/cy.
- **mu_3 and mu_4 at e = 2.03:** +1.72 and +0.54 sigma against Neon's +1.7 and +0.6, **REPRODUCED**.
  - Neon's y-grid SPARC shift is reproduced too: 0.139 and 0.157 dex.
  - At the primary field on alt, mu_3 and mu_4 FAIL Cassini. The Cassini-safe boundary moves to n = 5 there.
- **Cutoff family:** every member fails, 4.2 to 7.5 times Park (both fields, both footings). This is the record's PROPOSED reading
  (Neon's formula is not on the record): 1 - mu = exp(-(x/u_c)^p)/(1+x), with p = 1 and 2 and u_c = 3, 5, 10.
  - On the Eq. 12 sign that is +6.4 to +12.1 sigma. Neon reported +9 to +11.
  - Q2 is set near r_M, not at the planets. **CONFIRMED.**
- **Pincer on SPD1's grader:** **HOLDS ON THIS GRADER** on both footings. The record's grader is SPD1 `grade_set`,
  with footing a0 fixed and all 175 galaxies; K-S1 reproduces SPD1 / QX11 exactly.
  - Every Cassini-passing member fails G10a (rms <= 0.0660). On S_law:
    - canonical: mu_3 0.0769, mu_4 0.0814, mu_5 0.0839, mu_10 0.0881;
    - alt: mu_5 0.0748, mu_10 0.0786.
  - With the borrowed exact-field T they also fail (S_ex 0.077 to 0.090).
  - This agrees with f28 (profiled a0 and M/L) and DHF24 (8.7 sigma).

## Form B

Form B is screened at u ~ 2 (r ~ r_M ~ 0.04 pc, inside L* = 25 pc; floor 21.7 / 22.9). The "Cassini hedgehog" applies
there, so form B's static limit is not AQUAL. Its own Q2 is 1.9e-34 s^-2: G1 PASSES, the clean label is UNDECIDED on
one float-rounding check (`RECORD_CHECK.md` section 3).

Neon's pincer therefore binds the unscreened law, and every external-field MG theory that keeps the law at r_M. It
does not bind form B as adopted. Form B pays on the record instead:
- G2 wide binaries are Newtonian (FAILS Arm A's band);
- L* is fitted;
- rule 6 holds the cold component out of the Solar System (G0b).

Information outside the pincer: on SPD1's grader the cutoff members with p = 2 move SPARC by less than 0.003 in rms.
They still fail Cassini.

## Files

- Criteria and record check: `FROZEN_CRITERIA.md`, `RECORD_CHECK.md`.
- Main run: `cq2x1.py` → `cq2x1.out`, `cq2x1.json`. MUTATE twin: `cq2x1_MUTATE.*`.
- Departure: `cq2x1_d1.py` → `cq2x1_d1.out`, `cq2x1_d1.json`.
- Lean: `CQ2X1.lean`, `CQ2X1_MUTATE.lean` and their `.out` files.

Run from the repo root:

```bash
OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CQ2X1_cassini_efe_quadrupole/cq2x1.py
```

The main run takes about 3 minutes; `--mutate` takes 13 s.
