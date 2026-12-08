# SWE1 RESULT: the no-go's supply leg in the actual external field

2026-12-08, 15:24 UTC. Criteria frozen and committed alone first (`SWE1_CRITERIA.md`, sha256 2bcda1bc...36fb9). One run.
Not blind. No fetch. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
**Information only. Adopts nothing. Changes no gate word. G0b stays FAILS.**

## Words (as frozen; every control passes)

| | canonical | alt |
|---|---|---|
| W1, supply leg | **SUPPLY WALL DEPENDS ON THE FIELD** | **SUPPLY WALL DEPENDS ON THE FIELD** |
| W2, positivity at 0.02 a0 | **NON-NEGATIVE BUDGET MET** | **NON-NEGATIVE BUDGET MET** |

In plain words. The no-go's route C2 says: even if the law's halo stopped at turnaround, it would need more of the
cold charge (84 to 232 / 92 to 255 M_b) than a galaxy's patch supplies (59.49 / 59.50 M_b). That number was computed
for an isolated galaxy. In an ambient field the law's halo stops growing, and the answer then depends on how strong
that field is:

| actual ambient field | charge inside turnaround, 12 cells (M_b) | against the supply | cells MET of 12 |
|---|---|---|---|
| 0 (isolated; reproduces the record) | 83.6-231.8 / 91.9-254.9 | over, 1.4 to 4.3 times | 0 / 0 |
| 0.01 a0 (low end of the record's range) | 75.3-83.2 / 78.9-83.2 | over by 27-40 % / 33-40 % | 0 / 0 |
| the Milky Way's own, 0.012724 / 0.010529 a0 | 63.9-65.4 / 76.1-79.0 | over by 7.5-9.9 % / 28-33 % | 0 / 0 |
| 0.02 a0 (high end of the record's range) | 41.4-41.6 / 41.5-41.6 | under, uses 70 % of it | 12 / 12 |

The crossing sits at e* = 0.01377 to 0.01399 (canonical) / 0.01384 to 0.01398 (alt) per cell, and at 0.013988 /
0.013986 for the whole halo. That is inside the record's own range for field galaxies, 0.01 to 0.02 a0.

**The law reading.** Route C2 is not a wall of the law itself. It holds or falls with one environmental number, and
at the upper end of the record's own range it is gone with 30 % of the supply to spare, counting positive charge
only (W2: 46.1-56.0 / 47.0-56.9 M_b, at most 94 % / 96 % of the supply).

**The data reading, at equal strength.** At the Milky Way's own measured field, and at the lower end of the range,
the wall stands in every cell on both footings. On the alt footing the Milky Way misses by about 30 %. On canonical
it misses by 7.5 to 9.9 %, which is close but is a miss. The Milky Way's is the only field the record assigns to a
named galaxy, and no cell is MET there.

## What this does not show

1. **G0b is not moved.** Its deciding number is delivery (route C3): with the law on, a seeded patch turns around
   2.0 M_b against 5.78-21.41 / 6.39-23.58 M_b needed inside R_k (CSD1). This lane computes nothing about delivery,
   the key (C5) or the cost of the switch (CKC1 U1).
2. **MET means only demand <= supply.** At 0.02 a0 the halo uses 41.6 of 59.5 M_b. Where the other 17.9 M_b sits,
   and what it does to the field as gravitating dust, is not computed (routes C1 and C4).
3. The clock is taken to stand out to turnaround in the ambient field. Rule 6 as adopted does not say that, and no
   lane on record derives it.
4. x_ta is the record's isolated value; in an ambient field the turnaround radius moves. Not re-solved.
5. One uniform field per galaxy. QUMOND's field equation (form B's six rules state none), point-mass baryons,
   spherical average.
6. The supply rests on the retention 0.0909 (NOGO1 H6), taken as given.
7. Not blind. The by-hand values in the criteria (83.3, 65.4 / 79.1, 41.6; e* about 0.0140; B_+ about 47 to 56)
   came out as written.

## Information rows (no word)

- **Whole halo, X_tot(e) = (1 + e)(5 + 3e)/(3e(2 + e)) - 1:** 252.4 at 0.0033, 166.6 at 0.005, 83.25 at 0.01, 79.07 at
  0.010529, 65.41 at 0.012724, 41.58 at 0.02, 27.70 at 0.03, 16.59 at 0.05 M_b.
- **Under NOGO1's own H3 (polarisation slaved to the total field):** X_H3 = 78.47 at 0.01, 74.52 / 61.65 at the
  Milky Way's field, 39.20 at 0.02; crossing at 0.013186 / 0.013184. Same word on the saturated totals; on canonical
  the Milky Way's miss shrinks to 3.6 % (61.65 against 59.49). The enclosed charge at x_ta is not computed in this form.
- **Negative lobes at 0.02 a0:** B_- = -4.6 to -14.4 / -5.5 to -15.4 M_b inside turnaround; 55 to 58 % of the
  outermost shell's solid angle is negative (far limit 1/sqrt(3) = 57.7 %). These are the lobes SFR1 A4 flagged
  beside G8; this lane only counts them.
- **A coincidence, not a derivation.** For small e the crossing reads e* ~ (5/6)/(X_s + 1): the ambient field at
  which the law's halo equals the cosmic share. That field galaxies sit near it is the known a0-to-Hubble-rate
  coincidence in another form. Nothing here derives it.

## Controls

| id | result |
|---|---|
| K0a | PASS: Q(<60; 0) = 59.5021; 24 cells to 2.2e-16. Weak by construction (at e = 0 the angular integrand is constant); the isolated column reproducing TDK1's 83.6-231.8 / 91.9-254.9 is the real check |
| K0b | PASS: 1 + Q(<110.752; 0.02) = 42.5384327837, EFG1's K1d value, to 1.7e-14 |
| K1 | PASS: far field against X_tot at six (footing, field) pairs, worst 3.1e-15; closed form against nu(e_N)(1 + L/3) - 1 to 4.4e-16 |
| K2 | PASS: volume integral B_+ + B_- against Gauss's law, six cells, worst 2.7e-15 |
| K3 | PASS: far shell's negative fraction against 1/sqrt(3), worst 2.0e-9 |
| K4 | PASS: X_H3 closed form against quadrature, worst 5.7e-15 |
| KP | PASS: planted supply returns e* = 0.015 on both footings |
| MUTATE | BITES: with the Newtonian-source reading (e_N := e, the reading the 2026-11-12 decision replaced) the halo holds 7.85 M_b at 0.01, every cell is MET at every field, and the reading is SUPPLY WALL REMOVED; K0b fails there as it should (6.41 against 42.54). So the word rests on the actual-field reading |
| Lean | `SWE1.lean` 26 theorems, exit 0 (closed forms as exact identities in e = p/q; X_tot(1/100) > 59.5 > X_tot(1/50); saturated e* between 0.01398 and 0.01399; X_tot above the supply at the Milky Way's field on both footings; per-cell tables, counts 0 / 0 / 12, the word logic, W2, every e* between 0.0137 and 0.0140). `SWE1_MUTATE.lean` with the planted X_tot(1/50) > 59.5: exit 1 |

Node doubling changes Q at the cells by at most 2.0e-14; the criteria's formula integrated literally in mu agrees to
1.3e-14.

## Run notes

- Before the run the solver was checked on known answers at an ungraded field (e = 0.04). The first attempt at that
  check hung while building a 40,000-node rule and was stopped; the cross-check was changed to a composite rule
  before any graded number existed. No criterion changed. No departure file.
- Compute: 1.6 s (main), 1.9 s (MUTATE), one thread.

## Files

`SWE1_CRITERIA.md`, `swe1.py`, `swe1.out`, `swe1.json`, `swe1_MUTATE.out`, `swe1_MUTATE.json`, `swe1_make_lean.py`,
`SWE1.lean`, `SWE1_MUTATE.lean`, `SWE1_lean.out`, `SWE1_MUTATE_lean.out`, `RESULT.md`.
