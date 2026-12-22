# SYN1 CANDIDATES: the bare law on the clean lenses

Committed alone, before any new number. Spec: `../FROZEN_CRITERIA.md` (99b687b7d8), sections 1 to 3. Information only; adopts nothing;
moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10), never pooled.

NOT BLIND: every stored number of LIP1, NWT7, NWT12, NWT12R, DCS1 and EFG1 was read first. New here: any baryons-only arm on Li et al.'s
lenses, and any of these arms on KiDS with LEAK.

## Models (enclosed mass, point baryons, z 0.3, as in the harness)

| name | M(<r) |
|---|---|
| B | form B: NWT12's cached tables (rule 6 layout, `R6cX`), nothing rebuilt |
| LAW | M_b/2 + sqrt(M_b^2/4 + M_b a0 r^2/G); no cold part, no supply edge |
| CAP60, CAP100 | LAW + min(uncapped cold, wall x volume), wall 60 or 100 rho_crit0 (NWT7's `core`) |
| DB, "light halo" | LAW + uncapped cold, 5.41 M_b in an NFW halo cut at R200 (DCS1's L-bar) |

The light halo is sized on 6.41 times today's baryons, as if the galaxy had lost none. A galaxy that lost baryons would hold more cold, so this
row is a **lower bound on the cold part**. The caps are cut from the same halo. No heavier halo is run here (lane NWT28 does that).

Arms come from NWT7's own `M3_arm`, executed from its source. Projection is the harness's own, turned into a matrix for speed; it must equal
the harness to 1e-6 on test masses.

**Truncation.** The harness integrates to 100 Mpc, so LAW has no stated edge below that. A spherical shell far outside the radius adds
a nearly flat sheet, which shear does not see. Cuts at 3, 10 and 30 Mpc are printed beside.

## Data and dictionary

- (a) KiDS as graded in G11a: model = lens + neighbours + 0.013 x host, ISO1's recount, KRR1's covariance, 48 points, line 73.68.
- (b) the same model; the data minus NWT12's LEAK profile, LEAK's covariance added (NWT12's `dataK`).
- (c) Li et al.'s 1-Mpc sample, LIP1's estimator (GLS amplitude per group; chi-square on 15 bins with the Hartlap factor). Model = lens + 0.013 x host,
  no neighbours, for every model. Lens masses: LIP1's formula with +0.095 replaced by -0.010 (review's case A; gas scaled with the shift),
  early types +0.15. (c0) the same without the +0.15.

A = data / model in 0.08-0.13, 0.15-0.25, 0.28-0.45, 0.5-1.1, 1.3-2.7 Mpc, each printed with its error (NWT29 will read these).

**Neighbours.** The record's bookkeeping gives a neighbour inside the lens's turnaround radius r_ta its baryons only, and its full halo
outside. That is form B's budget. LAW has no turnaround, so this is borrowed. For KiDS, all models are graded with it, and LAW and form B are also printed
with no neighbour term and with every neighbour carrying its full halo. For (c) there is no neighbour term for any model; its rough size is printed
from KiDS's term, mixed to Li et al.'s mass fractions. Linear adding of law halos is itself an approximation (WEB1).

**External field.** No lens in the record has a measured one. The record uses the Milky Way's all-matter field as a stand-in,
1.191e-12 m/s^2 (0.0127 / 0.0105 a0; WEB1), with 0.003 to 0.05 a0 as the range (EFG1). EFG1's QUMOND average over directions is reused on the law's part, for lens and
host. The graded word is for the isolated law, as frozen. An isolated law is an upper bound on the pull, so the A of LAW with the field on is printed
beside it at 0.005, the stand-in, 0.03 and 0.05 a0.

## Words, per footing

As frozen. (c), with +0.15: LAW ALONE FITS (0.5-1.1 Mpc within 2 sigma of 1 and p >= 0.01) / LAW ALONE BETTER (chi-square below form B's by at least 9) /
NO BETTER / LAW ALONE WORSE (above by at least 9). (b): the same with chi-square <= 73.68 in place of p. FITS is checked first. CAP60, CAP100 and DB get
the same words as information.

## Controls (all must pass before a new number is printed)

1. Form B on (a): 199.1118 / 195.8267 (1e-6). 2. LAW on (a): 127.03 / 95.08, DB 130.68 / 149.11, CAP100 88.79 / 80.01 (0.02).
3. Form B on (c) as LIP1 ran it: 1.004 / 0.994 (1e-3). 4. Form B on (c) at the corrected masses: 1.206 / 1.196 (0.002), chi-square about 50 / 39.
5. Fast projection against the harness (1e-6), and LAW at large radius against its closed form (1 per cent).
6. LEAK with form B and no neighbours: 76.3 / 79.1 (0.1). 7. EFG1's field at zero returns LAW.

MUTATE: the law's part multiplied by 0.5 (baryons kept). The word on (c) must change on at least one footing and the run exits 1.

## Attempts to break a good word (chosen now)

(i) no +0.15; (ii) the review's other mass cases A1, A2, A3 and NWT12's gas rule; (iii) D_l^2 weights (LIP1) and NWT12's D_l^p; (iv) external field;
(v) cuts; (vi) **one free mass shift per model (FITTED, information)**: the smallest chi-square each model can reach and the shift it needs. This separates
shape from amplitude, since a model with more pull can look better only because the assumed masses are low. (vii) LEAK without its error.

## Expected, written now

(c): LAW ALONE BETTER 0.45, FITS 0.15, NO BETTER 0.3, WORSE 0.1. DB or a cap likely has the lowest chi-square on (c) with +0.15. (b): BETTER or FITS 0.5. The web
field should take away much of LAW's gain beyond 0.5 Mpc (0.7). At a free mass shift the gap between models should shrink below 9 (0.5).

Termination line: SYN1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
