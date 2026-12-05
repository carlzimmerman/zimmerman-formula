# FCG1 RESULT: the PROPOSED frame convention against the 45 SPARC group members, on the record's exact G10a grader

2026-12-05. **POST HOC, information only: this lane changes no row word and no gate word, adopts nothing, and the frame
convention stays PROPOSED.** kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt
1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

Criteria `FROZEN_CRITERIA.md` (0516837f30, committed alone first). Departure D1 (1283182cd6, an information-only
diagnostic, committed alone before use). Grader copy and known answer 2855dc4fcb; runs, twins and outputs 0e0a5617f6.

## 1. Known answer: the exact grader is reproduced

`pd1_lib.py` is PD1's `pd1.py` (6bd9621320) lines 1-184, verbatim. `fcg1_ka.out`:

| footing | G10a rms (record) | line (record) | mean | massive rms (line) | KA-G |
|---|---|---|---|---|---|
| canonical | 0.05627 (0.0563) | 0.06605 (0.0660) | +0.0005 | 0.03803 (0.04751) | PASS |
| alt | 0.05583 (0.0558) | 0.06583 (0.0658) | -0.0024 | 0.03265 (0.04260) | PASS |

KA-0: with no member moved, my per-galaxy grader equals PD1's `sparc()` to 1e-17. KA-R: R_3 99.49 / 99.45 kpc and
123.9 / 116.2 kpc. KA-H: HSG2's dwarf class statistics to 0.0005 dex. The grader refits only what PD1 refits: one
Upsilon per galaxy on the 0.30-1.20 grid. The line is the law's rms + 0.010 (and the same for the Vflat >= 250 tail),
with |mean| <= 0.05 on both.

## 2. Words per reading and the RECOMMENDATION (frozen rule)

Cells: host position (brightest member / table-2 group position) x distance (projected / 3-D lower bound / 4/pi
deprojected) x host baryons (central's K light x 0.6 / group mass / 6.41 / group K light x 0.6) x speed (sqrt 3 sigma_V,
50, 300, the host's law speed, sqrt 3 |Delta V_los|) x exact-field term on Newtonian points (dropped / kept) = 180 per
footing. No member's host is hot in any cell.

| reading | canonical | alt | RECOMMENDATION |
|---|---|---|---|
| K (KFR2's text: satellites NOT GRADED) | PASSES, NOT GRADED | PASSES, NOT GRADED | COMPATIBLE (by construction; rests on a case the text leaves ungraded) |
| L-RGD (every system has its own R_3 = R_3(M_b), RGD1's state) | PASSES (0/180) | PASSES (0/180) | COMPATIBLE |
| L-A (own R_3 iff R_3 < r_J with the law halo; all-or-nothing) | FRAGILE (126/180 fail) | FRAGILE (126/180) | FRAGILE |
| L-B (as L-A, baryons-only r_J) | FRAGILE (126/180) | FRAGILE (126/180) | FRAGILE |
| L-PA (proposed: a catalogued galaxy keeps a clock of its own inside min(R_3, r_J(A))) | PASSES (0/180) | PASSES (0/180) | COMPATIBLE |
| L-PB (as L-PA with r_J(B)) | FRAGILE (16/180) | FRAGILE (32/180) | FRAGILE |
| L-ACT (the action alone at linear order: no own clock beyond R_A) | FRAGILE (126/180) | FRAGILE (126/180) | FRAGILE |

- No reading is NOT COMPATIBLE: under every literal reading at least one cell passes on each footing.
- Words flip on host position, distance, host baryons and speed. The exact-field term flips only alt L-PB.
- The 50 km/s speed never fails. At that speed R_A is large, so few points move.
- Host baryons (b), the group mass / 6.41, fails most often: 48/60 cells under L-A, L-B and L-ACT. Host baryons (a)
  fail in 30/60.
- The 4/pi deprojection fails least often: 38/60.
- L-B and L-ACT give the same cells: with baryons alone no member inside its host's R_3 has an R_3 of its own.
- Primary cell (brightest member, projected, group mass / 6.41, sqrt 3 sigma_V, term dropped):
  - L-A: 12 / 13 members move. rms 0.0663 / 0.0684 against 0.0660 / 0.0658; massive tail 0.0517 / 0.0473 against
    0.0475 / 0.0426. FAILS.
  - L-ACT: 16 move. rms 0.0740 / 0.0737. FAILS.
  - L-PB: 5 move. rms 0.0618 / 0.0625. PASSES (canonical), FAILS (alt).

**How the exact grader changes HSG2's numbers.** The effect stays, at a smaller size, and it rests on one galaxy.

- **The rise is smaller.** At HSG2's cell (b) / test A / sqrt 3 sigma_V, HSG2 transferred its rise to PD1's base as
  +0.050 dex. The exact grader gives +0.0100 (canonical) and +0.0126 (alt) on the all-points rms. Two things shrink it:
  - The per-galaxy Upsilon refit absorbs part of the lost boost. Most movers go to the grid's upper edge, 1.20
    (`fcg1_diag.out`).
  - PD1's weights (V / eV)^2 down-weight most of the dwarfs.
- **The words mostly hold.** Most of HSG2's cells read FAILS under L-A and L-B, and 126/180 do here.
- **One galaxy carries every FAIL.** Every failing cell has NGC5985 moved (Vflat 294 km/s, one of the 10 galaxies in the
  Vflat >= 250 tail), and every failing cell trips the massive-tail line. The all-points rms line alone is exceeded in
  only 35 (L-A) and 48 (L-B, L-ACT) of 180 cells (`fcg1_diag.out`, D1).
- **The movers carrying the all-points rise:**

  | mover | share of the law's weighted sum of squares |
  |---|---|
  | NGC5033 | 15-16 % |
  | IC2574 | 11 % |
  | NGC5985 | 10 % |
  | ESO444-G084 | 10 % |
  | UGC07399 | 10 % |
  | UGC08699 | 7-8 % |
  | UGC08550 | 7 % |

  NGC5371 fits slightly better without the boost (-2 %).
- **HSG2's member geometry is right.** Its distances, host R_3, own R_3, r_J and R_A reproduce exactly (`fcg1.out`
  member table).
- **Its approximate grader is where it went wrong.** The quadrature transfer overstated the size of the rise. It did not
  get the sign wrong, and it did not miss the word.

## 3. The direct data test (no convention needed)

On the exact grader, the statistic is the weighted mean law residual of each galaxy's points below 10^-10.5 m/s^2. Each
member is compared with its 10 acceleration-nearest non-members. There are 39 members and 104 non-members with such points.

| footing | D = members - matched non-members | 95 % (bootstrap 2000) | SB-matched D | word |
|---|---|---|---|---|
| canonical | +0.0034 +- 0.0182 dex | [-0.030, +0.041] | +0.0004 | NO DIFFERENCE FOUND |
| alt | +0.0039 +- 0.0186 | [-0.029, +0.043] | +0.0012 | NO DIFFERENCE FOUND |

**Twins:**
- TW-D, a planted removal of the boost beyond R_A in all 45 members, is detected: -0.367 [-0.442, -0.286] canonical,
  -0.421 [-0.496, -0.337] alt.
- TW-S, 200 label shuffles, reads no difference: mean D +0.0008 / +0.0004, and 14 / 13 of 200 intervals exclude 0.

Both PASS.

**Power (the D each reading predicts at the primary cell):**

| reading | predicted D, canonical | predicted D, alt | verdict |
|---|---|---|---|
| L-A | -0.095 | -0.133 | the data disfavour the reading's prediction |
| L-B | -0.140 | -0.161 | the data disfavour the reading's prediction |
| L-ACT | -0.140 | -0.161 | the data disfavour the reading's prediction |
| L-PB | -0.018 | -0.019 | NOT SEPARATED |
| L-PA, L-RGD | +0.003 / +0.004 (no movers) | | NOT SEPARATED |

The predictions of L-A, L-B and L-ACT sit 5-9 bootstrap sd below the measured D. The SPARC group members follow the law
as the non-members do. This agrees with the record's CFG393 cross-check, where satellites sit +0.032 +- 0.027 dex from
the field on the RAR. The test cannot tell L-PB from no change.

## 4. What each reading does to rows that FAIL now (and to row 37): never a rescue

Sources: `fcg1_dwarfs.out`, with MW R_3 99.5 or 123.9 / 116.2 kpc and w 50 or 300 km/s. Class medians are
data minus prediction. "Further" means |median| grows, so the data sit further from the reading's prediction.

| row | record (can. / alt) | L-A | L-B = L-ACT | L-PA | L-PB | L-RGD |
|---|---|---|---|---|---|---|
| 35 MW ultra-faint | +0.634 / +0.592 B FAILS HIGH | +1.138 / +1.000, further | +1.709-1.978 / +1.718-1.951, further | +0.669 / +0.630 (1 moves), slightly further | +0.878 / +0.837, further | unchanged |
| 35 bright M31 | +0.273 / +0.231 FAILS HIGH | +0.387 / +0.343, further | +0.828 / +0.636, further | unchanged | +0.518 / +0.478, further | unchanged |
| 37 MW classical | +0.281 / +0.241 CONSISTENT | +0.404 / +0.241, CONSISTENT | +0.682-1.107 / +0.661-1.098; canonical FAILS HIGH at 123.9 kpc | unchanged | +0.290 / +0.250 | unchanged |
| 37 Coma UDGs, hot host H2 | +0.326 / +0.283 CONSISTENT | 1/9 move, NOT COMPUTED | 9/9: +1.411 / +1.409 FAILS HIGH (XF1) | 0/9, unchanged | 0/9 | 0/9 |
| 36 DF2, DF4, NGC 147, IC 1613 | FAILS | DF2 -> +0.128 not LOW; NGC 147 not LOW at 300 km/s (nearer); FAILS via IC 1613 | same | unchanged, FAILS | unchanged | unchanged |

- **L-A, L-B and L-ACT** fit DF2 and NGC 147 better. They fit the ultra-faints, the bright M31 dwarfs, the MW classical
  dwarfs and the SPARC members worse. No failing row changes its word.
- **L-PA and L-RGD** change nothing: the failing rows stay failing and the passing rows stay passing.
- **L-PA is the reading under which no word moves.** It is reported because the SPARC members' data do not separate from
  it while they do separate from L-A, L-B and L-ACT. It is not reported because it keeps G10a passing.

## 5. Tightened PROPOSED text (not adopted; at most 15 lines)

> **Frame convention (form B), PROPOSED.** (1) The clock is one single-valued time function with no vorticity; around a
> stationary, axisymmetric system it does not co-rotate. (2) Inside the third caustic R_3 of a system slower than v* the
> clock is at rest in that system's frame. (3) A body moving at w through a standing clock carries no static halo of its
> own beyond R_A = 2 G M_b / w^2; inside R_A it is not decided. (4) A body has a standing clock of its own iff it is
> catalogued as a separate galaxy (CFG393's KT2017 match; RB2 / X1's Local Group and Coma lists); its own region is
> r_own = min(R_3(M_b), r_J), with R_3 from RGK1's grid (variant c, z 0) and r_J = d V_f / (sqrt 2 V_h) (RB2's
> rJ_over_r12 for dwarfs). Stars, binaries and star clusters have none. (5) Beyond max(R_A, r_own) such a body moves
> through its host's clock, at its velocity relative to the host. (6) A host faster than v* (Coma, Virgo) has no
> standing clock; its clock falls with the local bulk flow, which is then the host frame in (4)-(5).

| clause | forced by the action, or a choice | rows it decides (canonical / alt) |
|---|---|---|
| (1) | **forced**, exact (KFR1 E1, KA4) | G9 PASSES / PASSES |
| (2) | **a rule** (rule 6). KFR1: whether the host's clock stands is "NOT DETERMINED BY THE ACTION", and at P9 rule 6 holds it | none newly |
| (3) | **forced at linear order** (KFR1 L2, L4: beyond R_A the clock streams past at w); XF1's nonlinear runs sweep 99.9 % of a hosted phantom. Inside R_A it is not determined (KFR1) | G1, G3: the moving-Sun numbers of KFR2 section 5, PASSES / PASSES; G6 PASSES / PASSES (no own region for globulars); G2 FAILS / FAILS, unchanged |
| (4) | **a choice**, a rule like rule 6. At linear order the action streams the clock past a moving body beyond R_A, so this clause holds a satellite's clock against the action, as rule 6 holds the host's at P9. It is operational with tabulated quantities only (catalogue membership, M_b, d, V_f, V_h) | G10a PASSES / PASSES (0/180 cells fail); row 37 MW classical CONSISTENT (0/8 move); row 35 B FAILS HIGH / B FAILS HIGH (1/31 ultra-faint moves, +0.669 / +0.630); row 36 FAILS / FAILS, unchanged |
| (5) | follows from (3) and (4) | as (4) |
| (6) | **a choice** between H1 (untouched) and H2 (the same text's falling-clock sentence; KFR1 F1 gives a falling clock the bulk-flow frame) | row 37 Coma CONSISTENT / CONSISTENT (0/9 UDGs move under (4)); G13 and the Virgo ellipticals of G10d: no number here |

**Plain reading.** Clause (4) is what keeps the hosted galaxies' boost. The SPARC members' data agree with it and
disagree with the action-only reading L-ACT. So the convention can follow the data only by adding a rule beyond what the
action gives. Without that rule, the action, rule 6 and clause (3) predict G10a FRAGILE (126/180) and a member offset of
-0.14 / -0.16 dex, which the data do not show.

Under the owner's standing rule this is a data-decidable choice. By the frozen rule the candidates are L-PA or L-RGD
(COMPATIBLE) over L-A, L-B, L-ACT and L-PB (FRAGILE), with K COMPATIBLE only by declaring the case ungraded. L-RGD applied
literally would also give the Sun an own R_3 of about 23 pc (extrapolated four decades below the grid), against KFR1 and
KFR2's G1 / G3 numbers. It is adopted only by his dated decision.

## 6. Limits

- **NGC5985 decides every FAIL**, through the massive-tail condition. Its membership (projected distance 99 kpc from
  NGC 5982's group) and its host's baryons are catalogue assumptions.
- **Host baryons.** Each bracket is a labelled assumption. (b) moves the most.
- **Distances.**
  - The 3-D lower bound changes the inside / outside word for UGC06923 alone at the primary host (outside at 733 kpc). Individual distance
    errors of 6-14 % are far larger than R_3.
  - The true 3-D distances are not known. "Inside" by projection is an upper bound on the movers.
- **Speeds.** Five stated choices. A member's true orbital speed is not known.
- **The Upsilon grid stops at 1.20.** Many movers sit there, so a wider grid would absorb more of the lost boost. That
  would favour PASSES for the literal readings.
- **The moved points** use g_N on PD1's own Upsilon grid and keep PD1's Newtonian leftover term (negligible). R_A is
  applied point by point.
- **Not computed:**
  - Coma under L-A (a partial moving set).
  - Row 34 (LMC).
  - KiDS / Euclid satellite shares.
  - G10c and G10d (no host list).
  - Any nonlinear core inside R_A.

## Compute and files

One process at a time, `caffeinate -i nice -n 17`, memory at 93 % free.

| script | time |
|---|---|
| `fcg1_ka.py` | 6 s |
| `fcg1.py` | 16 s |
| `fcg1_dwarfs.py` | 6 s |
| `fcg1_diag.py` | under 15 s |

Files: `pd1_lib.py` (copy), `fcg1_ka.py/.out`, `fcg1.py/.out/.json`, `fcg1_dwarfs.py/.out/.json`, `fcg1_diag.py/.out`,
`DEPARTURES.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
