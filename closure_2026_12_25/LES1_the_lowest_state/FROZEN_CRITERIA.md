# LES1 frozen criteria: is the halo on the law the state of least energy?

2026-12-25, on Carl's request. Committed alone with [LES1_Statement.lean](LES1_Statement.lean), before any proof in Lean. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[LCC1](../../closure_2026_12_24/LCC1_calm_charge_in_lean/RESULT.md) proved: where calm charge rests, the law of galaxies holds, for ordinary matter of any shape. Resting is not the same as staying. A pencil on its point rests too. Is the state on the law the lowest one, so that no disturbance can grow? [STA1](../STA1_a_push_that_redshifts/RESULT.md) looked at the clock's ripples in galaxies, by programs. The slow question, calm charge moved about by any amount with gravity answering, was not proved for any shape.

## 2. The argument, by hand

Move calm charge about: the flux P becomes P + Q. Three things change the energy.
1. **To first order nothing,** because push and pull balance at rest.
2. **Beyond first order the push costs** at least 2 pi G m |Q|^2 at each place, m = 1/(1 - D0 + eps), wherever the push at rest is at least the edge of the law (0.08 a0 today).
3. **The moved charge's own gravity gains** at most 2 pi G |Q|^2 summed over space, because gravity answers only to the part of Q without curl.

So the move costs at least 2 pi G (m - 1) times the sum of |Q|^2. With D0 = 0.0741 and eps = 0.003 the margin m - 1 is 0.077, more than nothing as long as **eps < D0**.

**Not new mathematics.** That AQUAL's energy has one lowest state is long known, and FEX1 proved it here for the potential of ordinary matter. What is asked here is the energy of the calm charge itself with its own gravity taken off, which is not a sum of positive parts.

## 3. The targets, in words

| | statement |
|---|---|
| L1 | one place: point 2, for a change of any size |
| L2 | gravity's answer exists, is the only one, and is never stronger than the move: point 3 |
| **L3** | any body, any move that gains nothing to first order: it costs at least the margin |
| **L4** | **a body on the law, ordinary matter of any shape:** moving its calm charge about where it lies costs energy; if eps < D0 only no move costs nothing |
| L5 | the same when charge is also brought to places that held none, if they lie as high or higher |
| L6 | the energy used is the energy: push, charge times potential, half of charge times its own potential; and no charge is made |
| L7 | with motion added, energy of motion never negative: a disturbance that starts with little energy stays small, at any size |

**Altered statements, each to be proved false in Lean:** (F1) L1 below the edge too; (F2) a larger margin than the stated one would do, for some push; (F3) the push wins whatever eps is; (F4) no move gains energy, below the edge too.

## 4. What counts

- **PROVED:** L1 to L7 as frozen, no `sorry`, only Lean's three standard axioms, LCC1's files they rest on compiled again from source at the end, F1 to F4 proved false.
- **PART PROVED,** with the names of those missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.

## 5. Done before this page was committed

[les1_check.py](les1_check.py), [output](les1_check.out), all as stated:
- one place, 400,000 pairs of fluxes: the least gap is 1.0768 of 2 pi G |Q|^2, stated 1.0765; four other choices of D0 and eps agree as well;
- a round body with a limited supply of charge: a search that is told the energy, the supply and the ordinary mass, **not the law**, ends on the law from five different starts, to better than 1e-4; 3,000 other spreads all lie higher;
- a flat galaxy in three dimensions, twelve random moves, gravity answering: all cost energy;
- sabotages: a push of 0.9 of the charge's own pull, places below the edge, and eps above D0 each break it.

The first form of the round search was at fault: it ended with all charge in one thin shell, at a higher energy than a plain smooth spread. It was replaced before this page. This shows the statements to be likely true. It proves nothing.

## 6. What no word here says

- **Not that the theory is right,** nothing about kappa, 5.41, D0, eps, K, q or 900 km/s. It mends none of the three failures on record (small satellites, the Milky Way, galaxies in clusters).
- **It cuts the other way for discs.** A state on the law beside a disc has its cold part lying on the disc. If L4 holds, that is the lowest state there as well, so calm charge that can lose energy has no reason to stay round. That is the [failure on record](../../closure_2026_12_24/FDS1_flat_disc_run_forward), made firmer, not mended.
- **Not that halos get there.** A lowest state is not a road to it. That rests on the runs of lumps and of round bodies.
- **Only above the edge.** Below 0.08 a0 the push is off or weak and calm charge does clump (F4). A move that changes the flux anywhere below the edge is not covered; the curl part of the push's own answer far outside is therefore not covered either.
- **Slow limit only,** for RFM3's action and STA1's alike. The clock's ripples, waves and strong gravity are not here. That energy is kept in time is put into L7, not proved.
- **Ordinary matter is held.** If it answers as well, its own gravity can still make bars, arms and lumps, as it does under any law.
- **No win over ordinary halos,** whose resting states can be stable too.

Expected, written now: L1 0.95, L2 0.9, L3 0.9, L4 0.9, L5 0.8, L6 0.8, L7 0.9.

Termination line: LES1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
