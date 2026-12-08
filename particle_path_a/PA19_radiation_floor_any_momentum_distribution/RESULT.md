PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA19 result: the least radiation any light fermion can carry while filling the clusters

Written 2026-12-08 at about 03:18 UTC (clock read first: 03:17). Stage 2 ran once. Opened under Carl's decision
2026-12-08b. kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted.
**Changes no gate word. Adopts nothing.**

## First line

**NO MOMENTUM DISTRIBUTION MEETS BUDGET AND RADIATION TOGETHER; ROBUST ACROSS CLUSTERS.** Even the cold-packed
fermion (every state filled up to a top momentum, the least energy the Pauli principle allows) needs
Delta N_eff of **0.430 canonical / 0.404 alt** to fill the X-COP clusters at the top of PA18's window, against PA5's
line of 0.3: over it by 1.43 / 1.35. The class is PA5's: halos filled to the fermion's own phase-space ceiling, the
population present when the 0.3 line is read, clusters holding at most the cosmic share.

## What was graded

| | canonical | alt |
|---|---|---|
| window top (PA18, rows G and C) | 8.786 eV | 8.564 eV |
| need per baryon, median of seven clusters | 3.633 | 3.378 |
| thermal supply at the neutrino temperature | 4.225 | 4.118 |
| thermal family needs (PA18, after its result) | 0.818 | 0.768 |
| **F1 floor, any distribution** | **0.430, EXCEEDS (1.43)** | **0.404, EXCEEDS (1.35)** |
| **F2 clusters with their own floor above 0.3** | **7 of 7** (least A2142 0.393) | **7 of 7** (least A2142 0.366) |

The floor is c0 times the thermal family's need, c0 = 0.526361, and it is the same for every number of states and
every largest early occupancy: a fuller sea raises the ceiling, the window moves down in mass as Q^(-1/4), more
particles are needed, and the two effects cancel exactly (control K4, six cases to 1e-12). Packing the fermion cold
roughly halves the radiation of the thermal shape. It does not reach the line.

## Information rows (no word)

- **I1, a thermal shape with a chemical potential** (mu / T = 0, 1, 2, 3, 5, 10, 20, 50, 200): needs 0.818, 0.731,
  0.649, 0.586, 0.513, 0.456, 0.437, 0.431, 0.430 canonical; 0.768, 0.687, 0.610, 0.550, 0.482, 0.429, 0.411, 0.405,
  0.404 alt. It falls to the floor and stops there.
- **I2, halos kept below the ceiling** (a fraction eta of it, by a rule the record does not have): the floor scales
  as eta^(1/3). Half the ceiling gives 0.342 / 0.321. Getting under 0.3 needs eta of at most 0.339 / 0.409.
- **I3, PA5's own alternatives.** sigma = V_c / sqrt(3): 0.351 / 0.330, with 7 of 7 clusters above 0.3 on canonical
  and 6 of 7 on alt (A2142 at 0.299). A degenerate halo shape: 0.780 / 0.732. g_f 4 or 1: unchanged. PA18's other
  top edge with a window (profile D, 9.985 / 9.247 eV, row G): 0.363 / 0.365. Reading (ii) has no window in PA18.
- **I4, at the window's bottom:** 1.045 / 0.981.
- **I5.** The filled sea needs 0.22 to 0.28 particles per photon (92 to 115 per cm^3 today, for Q = 1 and 2), and the Pauli principle
  alone makes it relativistic above 1 + z of about 2.5e4 whatever made it.

## What this does and does not say

- It answers PA18's open limit 3 inside PA5's class: more species, a colder relic, a chemical potential and any
  non-thermal shape all sit at or above 0.40 to 0.43. The light fermion filled to its ceiling has no member that
  passes its own budget row and its own radiation row together.
- It does not cover: (a) fermions made after nucleosynthesis from the decay of a cold parent (that parent is a
  further cold particle, a different class); (b) halos held well below the ceiling, at a third of it or less, which
  needs a rule the record does not have and is no longer "limited only by the Pauli ceiling"; (c) clusters holding
  more than the cosmic share; (d) a radiation line looser than PA5's 0.3: the floor would pass a line at 0.43 /
  0.40 or above. None of these is graded here.
- The margin is a factor 1.35 to 1.43, not a large one. Under PA5's alternative sigma = V_c / sqrt(3) the median
  still exceeds (0.351 / 0.330) but one cluster on alt sits at 0.299.
- Not graded here: cold enough early (NOT EVALUABLE in PA18 for a mixed early universe), the hot share of matter in
  structure, G11a, G13a. Not moved by any dark component: G10c and G2.
- For the closure sheet: the light-fermion completion does not turn a failing row, because it fails a row of its
  own for every momentum distribution in its class. PA18's window (4.5 to 8.8 eV) is never to be quoted without
  this stop beside it.

## Controls and certificate

Stage 1 READY (K1 PA18's json and PA5's formulas reproduced at pinned hashes; K2 integrals and c0 by quadrature; K3
5,000 random admissible occupancies, none below the filled sea; K4 the cancellation in SI). MUTATE (ceiling scaled
by g only) breaks K4. `PA19.lean` exit 0 (floor above the line at the median and for all seven clusters on both
footings, on integers rounded against the claim); `PA19_MUTATE.lean` (planted: the least demanding alt cluster
within the line) exit 1. The Lean file certifies the arithmetic on the tables, not the physics of the class.

By-hand expectation (criteria section 6): right (0.43 / 0.40; least clusters 0.39 / 0.37; one alt cluster just under
0.3 with sigma = V_c / sqrt(3); halos at a third of the ceiling get under).

Departures: none in the graded rows. Row I3's other top edge was read for row G only (rows G and C share every
input of the floor at the primary edge; asserted). Not blind: stated in the criteria.

Files: `CRITERIA.md` (sha256 99c00214a8f54256...), `pa19.py`, `pa19_stage1.out|json`, `pa19_stage1_MUTATE.out`,
`pa19_stage2.out|json`, `pa19_make_lean.py`, `PA19.lean`, `PA19_MUTATE.lean`, `PA19_lean.out`,
`PA19_MUTATE_lean.out`.
