# NCC1 frozen criteria: what does the law of galaxies take, in Einstein's gravity?

2026-12-25, on Carl's request. Committed alone with [NCC1_Statement.lean](NCC1_Statement.lean), before any target is proved. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

Can Lean certify the law of galaxies from Einstein's equations without the law among the premises? What we have does not do that:

- **The certificate of December 11** ([GRAVCERT](../../closure_2026_12_11/GCW1_gravity_certificate_witness/gravcert_src/GRAVCERT.lean), `gravity_certified`) is circular in its main part. The law stands among its premises (`cap`: 1/g_d = 1/g + 1/a0, in [FPC1](../../closure_2026_12_10/FPC1_first_principles_chain/FPC1.lean)), kappa = 1/2 and 5.41 too, and the first thing it proves is its own list of premises.
- **[LCC1](../../closure_2026_12_24/LCC1_calm_charge_in_lean/LCC1_Statement.lean), LCC2 and [LCC8](../LCC8_the_law_from_the_action_on_record/RESULT.md)** are sound: from an action to the law. But the function of the push in that action was chosen so that the law comes out ([record page](../../closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md), section 3), and they hold in the slow limit of the action, not for its exact solutions.

Here the push is **any** function Q, gravity is Einstein's in full, and the question is what about Q the law takes, and what it does not.

## 2. The targets, in words

| | statement |
|---|---|
| G1 | exact, any fluid: v^2 = r N'/N, and where there is fluid push balances pull. Not assumed |
| G2 | any fluid that pushes at least as hard as it weighs: ordinary matter alone makes up g - Q, but for 4 w^2/r |
| **G3** | **the law.** If push and weight agree to first order at weak field and the rest is of second order with size 1/a0 (`Equal`), then v^4 = G M a0 in every exact galaxy, as closely as one likes at weak pull and slow stars |
| G4 | what `Equal` is worth: in everyday gravity as much as the law for ONE mass |
| G5 | what its first half says: there are galaxies whose share of ordinary matter is as small as one likes |
| G6 | a smooth push: Q'(0) = 1 and Q''(0) < 0 is enough, a0 = -2/Q''(0); Q'(0) < 1 gives Kepler's falling speeds |
| G7 | there are such galaxies, for every fluid |
| **G8** | **an exact galaxy with a flat curve**, from the centre out to r = V/(2 a0) |
| G9 | strong pulls: ordinary gravity, if Q/s goes to nothing there |
| G10 | the bend between is put in: any law with g - f(g) never falling can be had |
| G11 | the push on record, D0 and eps included, in exact solutions |
| G12 | the field's energy and stress are what varying the metric in its action gives |
| G13 | a fluid with Q(s) = s rests in any shape, exactly (Majumdar 1947, Papapetrou 1947) |

## 3. What counts

- **PROVED:** G1 to G13 as frozen, no `sorry`, only Lean's three standard axioms, all files compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** (A1) the law without `Equal`; (A2) G2 with no error; (A3) the law with the fluid counted in M; (A4) every smooth fluid has equal strength.

## 4. Done before this page was committed

- [ncc1_known.py](ncc1_known.py) copies the definitions line by line and holds them against answers got by other routes: Schwarzschild, de Sitter, Reissner and Nordstroem, Einstein's cluster of circling stars (1939), Maxwell's stress; then exact galaxies in numbers for six kinds of push. 19 of 19 pass ([output](ncc1_known.out)). With the field's pressure across itself left out 5 fail ([output](ncc1_known_MUTATE.out)). One check failed at first (G2, off by 50 w^2 for one push): that was the grid's rounding where w is nearly 0, seen by moving the cut from 1e-4 to 1e-2, and it now leaves out w < 1e-3. This proves nothing.
- **An independent reader** (an agent on Opus, not told what I expect) attacked the statement twice, by hand and with programs of its own. It found no wrong formula and no false target. **It did find that my first text claimed too much:** it said that no law of galaxies stands among the premises. By G4 `Equal` is worth the law for one mass, and the text now says so. It also missed an exact galaxy with a flat curve; G8 was added for that, and G5 to say what `Equal` assumes.
- While it was reading I began with helping files (curvature of the round metric, stresses, the premises as plain equations). No target was proved.

## 5. What no word here says

- **Not that nature has such a fluid,** nor why its push and its weight should agree. To give the law down to a pull g they must agree to better than g/a0.
- Nothing about the size of a0, kappa = 1/2, 5.41, the threshold, eps, K, q or 900 km/s, nor about the three failures on record (small satellites, the Milky Way, galaxies in clusters).
- **Round bodies at rest only.** Discs, clusters and moving bodies are not here; for other shapes LCC8 has the slow limit.
- **Not that such a body is stable.** With the plain field used here, ripples across a strong field would even outrun light wherever Q bends down (by hand: speed^2 = Q/(s Q')). The action on record has another field, with a clock; at rest the two are alike.
- **Nothing here is new physics.** A push with these two terms stands in Blanchet and Le Tiec's work (2008, 2009), the law is Milgrom's (1983), the cluster Einstein's (1939). What may be new is the proof, and the error bound for exact bodies.
- Lean checks the proofs, not the reading: whoever doubts it should compare `Galaxy` in the statement with a textbook.

Expected, written now: G1 0.95, G2 0.95, G3 0.95, G4 0.95, G5 0.9, G6 0.95, G7 0.9, G8 0.85, G9 0.95, G10 0.95, G11 0.95, G12 0.85, G13 0.9; A1 to A4 false 0.9 each.

Termination line: NCC1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
