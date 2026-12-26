# LCC8 frozen criteria: does the law of galaxies follow from the whole action now on record?

2026-12-25, on Carl's request. Committed alone with [LCC8_Statement.lean](LCC8_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[LCC2](../../closure_2026_12_24/LCC2_from_the_relativistic_action/RESULT.md) proved that the law follows from RFM3's action. Since today another one is on record ([decision](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md)), [STA1](../STA1_a_push_that_redshifts/RESULT.md)'s: P^m D_m y became P^m (D_m y + y a_m), and Q^m D_m kap became Q^m (D_m kap + kap a_m). For it the step from the whole action to the slow one is computer algebra and work by hand. Here it is to be proved.

**Not blind, and the main part is easy.** In a slow galaxy the new term is smaller than the others by the depth of the potential over c^2, so I expect it to drop out of the slow limit; STA1 says the same. What is worth proving beyond that is where the term comes from (V1, V2), what it does to kap (V3), and two things it makes exact at any strength of gravity (V7, V8).

## 2. The targets, in words

| | statement |
|---|---|
| V1 | the changed term from its definition, in any space-time: the clock's acceleration n^k D_k n_m is the slope of ln N along the slice; D_m y + y a_m = D_m(N y)/N; it is the electric part of a potential y n_m; and for a flux in the slice it is P^i d_i(N y)/N |
| V2 | what that is for fields at rest, as it stands in the action below; and sqrt(-g) = N sqrt(h) |
| V3 | kap: varying Q now makes N kap the same everywhere, where RFM3's action made kap so |
| **V4** | **the slow limit** of the action on record is LCC2's slow action, for any two sets of fields at rest that agree outside a ball, all ten parts of the metric free |
| **V5** | **the law of galaxies from the whole action on record,** any shape, eps included, no form of the metric assumed. The slow action is not named: a body is at rest if the limit of the change of the whole action does not change to first order |
| V6 | V5 is not empty: every solution of LCC1 is such a body, and there is one for every pull g at or above the edge with eps (a0 + g) < g |
| **V7** | exact, no limit: the flux starts on calm charge and on nothing else; the clock's rate N does not stand in its law |
| **V8** | exact, no limit: push = pull. Where calm charge rests, (1 + u) times the pull is a0 E(D), at any strength of gravity |
| V9 | a moving bit has the same slow limit as before, so its path is X'' = -grad Phi - f grad y |

LCC2's U1 (gravity's form), U2 (theta) and U3 (streams) hold neither the push nor kap. They stand for this action as they are.

## 3. What counts

- **PROVED:** V1 to V9 as frozen, no `sorry`, only Lean's three standard axioms, the files of LCC1 and LCC2 they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** (F1) the action on record is RFM3's under another name; (F2) V7 for RFM3's action; (F3) V8 for RFM3's action; (F4) kap itself is the same everywhere; (F5) all matter, calm charge too, is the source of the law.

## 4. Done before this page was committed

- [lcc8_known.py](lcc8_known.py) copies the definitions line by line and holds them against answers got by other routes: the acceleration of a clock at rest in Rindler's, Schwarzschild's and de Sitter's space-time and in one with all ten parts free; the slow limit in numbers; STA1's own form of the push, N sqrt(h) F(|D(N y)|/N); V7 and V8 at places in strong gravity. 11 of 11 pass ([output](lcc8_known.out)). With the new term at half strength 3 of 11 fail ([output](lcc8_known_MUTATE.out)); **the slow limit does not notice that**, as section 1 says it cannot. This shows the statements to be likely true. It proves nothing.
- **An independent reader** (an agent on Opus, not told what I expect) held [the statement](LCC8_Statement.lean) against the record page, by hand and with a program of its own. It found no wrong formula and no empty target. Three comments said more than their formulas (V5, V6 and the list of what `act` leaves out); they are put right in the version committed here. It also found what the line above says: V4, V5, V6 and V9 come out the same whatever stands before the new term.

## 5. What no word here says

- Not that the theory is right, and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s, nor about the three failures on record (small satellites, the Milky Way, galaxies in clusters).
- **It does not single out the action.** RFM3's action, or one with half the new term, has the same slow limit and gives the same law. V5 is what the record needs; it is no evidence for the new term.
- **Not that the action is stable.** That small ripples ring rests on [STA1](../STA1_a_push_that_redshifts/RESULT.md)'s two programs, not on Lean.
- **It is a limit of the action, not of its solutions.** That exact solutions lie near the slow ones is not claimed.
- **Fields at rest** in V2 to V8; V9 lets one bit move in fields at rest. Waves, the expanding universe and fields that change in time are not here: LCC3 to LCC6 are for RFM3's action.
- **V8 needs a metric without shift,** a clock at rest with the body, and a flux that is not zero at the place. **V7 and V8 are two of the exact equations, not all of them:** gravity's own are not solved, so there is no exact law of galaxies here.
- **nu and mu are given numbers,** and the threshold D0 is one too. V5 is for an isolated body, nu = 0 and Lambda = 0. How the means over a slice fix them is not treated. That N kap = k may be put back into the action once Q is varied (V3) is by hand.
- The clock's time is used as time; that the action does not depend on coordinates is not proved here. Ordinary matter is dust held at its place.
- Lean checks the proofs, not the reading: `act` was written by hand from the action on the [record page](../../closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md).

Expected, written now: V1 0.9, V2 0.95, V3 0.9, V4 0.95, V5 0.95, V6 0.9, V7 0.85, V8 0.9, V9 0.95.

Termination line: LCC8; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
