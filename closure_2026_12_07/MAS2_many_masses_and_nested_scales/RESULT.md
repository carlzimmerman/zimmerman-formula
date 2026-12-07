# MAS2 RESULT: more masses, or structure nested across scales: does the extra acceleration grow?

- Criteria `MAS2_CRITERIA.md`, committed alone first (4b64df32cc). Departures, each committed alone before its numbers
  and each POST RESULT: `MAS2_D1.md` (8c94178e6b), `MAS2_D2.md` (712365eb99), `MAS2_D3.md` (083b7b20ce). Not blind.
- Law: QUMOND with nu(y) = 1/2 + sqrt(1/4 + 1/y), **no screen**, isolated. The adopted, screened theory gives **zero**
  inside ~6,000 AU of the Sun and below parsec scales, so none of this applies on Earth or in the Solar System.
- A = max over space of |g - g_N| / a0; in a0 units it is the same on both footings (one number serves both).
- kappa = 1/2 FITTED. Footings never pooled. **Adopts nothing.**

## Verdict, in order of authority

1. **Frozen: Part A s1e4 SATURATES; Part A slog NOT EVALUABLE; Part B GRADER FAILED** (Q3: 2.3307 vs 1.7748).
2. **D1: GRADER FAILED** by its own Q3' (Part A's s1e4 N 32 best: quadrature vs grid 0.0389 at points >= 2 eps from
   every member; line 0.03).
3. **D2: GRID-LIMITED.** On the 34 grid points shared by n 96, 160, 224 the gap falls 0.0425 / 0.0268 / 0.0064; the
   quadrature's own ladders move by <= 0.0005. The failed D1 control belongs to the grid engine.
4. **The D2/D3 reading (beside the two GRADER FAILEDs, never in place of them): SHAPE-AMPLIFIED, MODEST.**
   A_max **3.057 a0** (2.86e-10 m/s^2 canonical, 3.46e-10 alt): MAS1's best motif nested three levels deep at
   lambda 0.03 (216 masses). Part A: s1e4 SATURATES, slog GROWS WITH N (just over the line). Part B: **every
   hierarchy GROWS PER LEVEL**, all six, with no sign of saturation through depth 3 (depth 5 for the pair).

**Plainly:** more masses at one scale buy almost nothing: 2 to 32 masses peak at 1.79 to 2.01 a0. Nesting the same
pattern inside itself does: each level adds about 0.3 a0 (pair) to 0.5-0.6 a0 (MAS1's motif, the ring). Three levels
of MAS1's motif or the ring reach 2.7 to 3.1 a0 (the pair 2.0), and 2.5 to 2.8 a0 even when held 5 softening lengths
outside every mass. The gain is per level, so it grows with the logarithm of the range of scales. If the per-level
gain holds (it does for the pair to depth 5), MAS1's motif needs about 15 levels for 10 a0: 15 to 21 decades of scale.
This is the unscreened law only.

## Part B: nested hierarchies (D3 engine; Q4 <= 0.0004, Q7 <= 0.0002 on every row)

| motif | lambda | A(1) | A(2) | A(3) | per level | word | A_out(3) (>= 5 eps off every mass) |
|---|---|---|---|---|---|---|---|
| pair | 0.1 | 1.3455 | 1.6602 | 1.9721 | +0.315, +0.312 | GROWS PER LEVEL | 1.843 |
| pair | 0.03 | 1.3455 | 1.6776 | 2.0088 | +0.332, +0.331 | GROWS PER LEVEL | 1.889 |
| MAS1 best (6) | 0.1 | 1.8513 | 2.3691 | 2.9114 | +0.518, +0.542 | GROWS PER LEVEL | 2.614 |
| MAS1 best (6) | 0.03 | 1.8513 | 2.4449 | **3.0573** | +0.594, +0.612 | GROWS PER LEVEL | **2.783** |
| ring of 8 | 0.1 | 1.5920 | 2.1300 | 2.6593 | +0.538, +0.529 | GROWS PER LEVEL | 2.458 |
| ring of 8 | 0.03 | 1.5920 | 2.1611 | 2.7291 | +0.569, +0.568 | GROWS PER LEVEL | 2.549 |

Information, beyond the frozen depth: pair depth 4 / 5 = 2.2837 / 2.5954 (lambda 0.1) and 2.3406 / 2.6719 (0.03),
still +0.31 / +0.33 per level. Masses per hierarchy: 6^D, 2^D, 8^D; each level lambda times smaller.

D1's own Part B rows agree where its Q7 passed: mas1best lambda 0.1 1.8504 / 2.3696 / 2.9119 (GROWS PER LEVEL),
pair 1.9721 (0.1, D 3), 1.6776 / 2.0088 (0.03, D 2 / 3). D1's pair words are NOT EVALUABLE (Q7, see below).

**Why it grows (the member picture).** Where the field is strong the law's source is a0 times the field's direction.
A mass's own share of that is radial, a pure gradient that the projection passes unchanged, so close to the mass the
extra field is a0 pointing inward plus a smooth vector C from everything else, and its largest value is a0 + |C|. That
formula matches the search on every D3 row to within 0.007 a0. The direction field has no scale, so each level of a
self-similar hierarchy adds about the same to C.

## Part A: more masses, one scale (D1 quadrature re-read of the frozen best configurations; D2 reading)

| rule | N 2 | N 4 | N 8 | N 16 | N 32 | A(32) - A(8) | word | frozen grid word |
|---|---|---|---|---|---|---|---|---|
| s1e4 | 1.8393 | 1.9673 | 1.9679 | 1.9577 | 1.9797 | +0.0118 | SATURATES | SATURATES |
| slog | 1.8077 | 1.7902 | 1.8983 | 1.8364 | 2.0055 | +0.1072 | GROWS WITH N | NOT EVALUABLE |
| grid n 160 (s1e4 / slog) | 1.733 / 1.664 | 1.790 / 1.702 | 1.761 / 1.772 | 1.753 / 1.677 | 1.754 / 1.766 | | | |

Q4 and Q7 pass on every row (<= 0.0004). The grid values are lower bounds of the sup (the peaks sit 0.003 to 0.14 eps
from a mass centre, inside cores the grid does not resolve). Outside the matter (>= 5 eps) these configurations
reach only 1.32 to 1.46. The configurations were chosen on the grid (as frozen), so these are sups of grid-chosen
arrangements, not of all arrangements. On three slog rows the member picture exceeds the search by up to 0.025
(N 4: 1.815 vs 1.790), so the search reads the sup from below; the words do not change on the member-picture values.

## Controls, mutants, Lean
| control | frozen | D1 | D3 |
|---|---|---|---|
| Q1 lone Plummer (line 1e-3) | 3.64e-5 PASS | 3.64e-5 PASS | 3.64e-5 PASS |
| Q2 Kuzmin (line 1e-2) | 1.70e-3 PASS | 1.70e-3 PASS | carried (no inner cutoff in it) |
| Q3 sup vs grid max (line 0.03) | 0.5559 FAIL | replaced by Q3' | |
| Q3' quadrature vs grid, pointwise, >= 2 eps (line 0.03) | | 0.0169 / 0.0109 PASS; **0.0389 FAIL** (Part A s1e4 N 32) | D2: GRID-LIMITED |
| Q4 quadrature ladder (line 0.01) | <= 0.0002 (pair rows) | <= 0.0004 | <= 0.0004 |
| Q5 grid ladder (line 0.03) | fails at s1e4 N 4, 16; slog N 4, 32 | (replaced by Q4 / Q7 for the re-read) | |
| Q6 exact constructed field (line 1e-2) | | 1.50e-3 PASS (1e-6: 3.7e-2, 1e-7: 0.60, inside the cutoff, information) | 1.50e-3 PASS (1e-8: 3.7e-2, information) |
| Q7 cutoff ladder (line 0.01) | | PASS on Part A and mas1best; **FAIL on pair lambda 0.1 D 1, D 2 (0.41, 0.49)** | <= 0.0002 every row |
| shell-split self-check | | 1.3e-14 | |

- D2 detail: case (iii) gaps 0.0425 / 0.0268 / 0.0064 (n 96 / 160 / 224), quadrature ladders 0.0005; case (i), MAS1
  E0 best (information), 0.0624 / 0.0125 / 0.0053, ladders 0.0002.
- Mutants: frozen MUTATE (kernel sign) Q1 15.7 FAIL as required; D1 cutoff mutant (frozen cutoff on MAS1 E0 best)
  Q7 0.514 FAIL as required, exit 1; **D3 mutant NOT caught** (D1 cutoff, no exclusion, pair lambda 0.1 D 2: with D3's
  extra candidates the search stopped at 1e-4 eps, outside the cutoff, read 1.6603 with Q7 0.0001, exit 0). The catch
  the D3 mutant was meant to show is shown by D1's own pair rows (Q7 0.41, 0.49) and D1's mutant (0.514).
- Lean: `MAS2.lean` exit 0 (frozen Q3 fail, D1 Q3' fail, D1 mutant caught, D2 reading, both Part A words, all six
  Part B words, the D3 mutant not caught, overall MODEST); `MAS2_MUTATE.lean` (overall claimed CAPPED) exit 1.

## Not covered (stated)
As frozen (external field cases; depth beyond 3, except the pair to 5 as information; continuous fractal
distributions; the screened theory; time dependence; tidal anomalies), plus: motifs were not optimised for nesting
(MAS1's motif is its best single-scale arrangement), so faster growth per level may exist; sups are estimated from
below by the search; in-core values depend on the softening only through the null scale eps^3 / m.

## Process notes (stated)
- The frozen mas1best and ring8 Part B jobs were stopped at 20:59 UTC before depth 3 (10 to 35 more hours each).
- D1's own search, with its finer cutoff, walked onto two pair rows' member centres (1.4e-6 and 1.4e-7 eps) and read
  1.7558 and 2.2071; its Q7 caught both (0.41, 0.49). D3 keeps the search 1e-5 eps off every centre.
- The D2 and D3 notes said the D1 run would go on; it was stopped at 21:44 UTC after its mas1best lambda 0.1 depth-3
  row, to free the CPU. Rows printed before the stop stand (`run_mas2_d1.txt`); `mas2_d1.json` holds the blocks up to
  the pair block only.
- At 21:44 UTC a coordinator error (a `pkill` whose trailing arguments were read as extra patterns) killed the first
  D3 run's workers and shell. Its printed rows stand (`run_mas2_d3.txt`); the main process was stopped by PID and the
  unfinished blocks rerun (`run_mas2_d3_c_*.txt`; a first rerun, `run_mas2_d3_b.txt`, was stopped after 2 minutes to split
  the blocks over two processes); the rerun reproduces mas1best lambda 0.1 depth 1 and 2 to 4
  decimals (1.8513, 2.3691). The same error ended other sessions' background shells on this machine; their jobs ran on.
- Seen at commit time, not before: mas1best depth 2 under D1 (2.3696) printed in the output of the command that
  committed the D3 note; s1e4 N 16 (1.9577) printed in the output of the command that committed the D2 note.
