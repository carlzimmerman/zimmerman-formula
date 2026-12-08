# OHS1 result: GATE HOLDS ON THE ORACLE SET

Criteria frozen at `592d6659a4`, before any script or number. Tooling only: no
physics result, adopts nothing, changes no gate word.

## The number

0 of 50 oracle constants kept. The oracle labels all 50 as having no known
connection to the constant under test, so the measured false-keep count is 0.
Expected chance keeps for this set: 0.005.

| Lake / reason | Count | Meaning |
|---|---|---|
| lethe / UNIT_DEPENDENT | 22 | The value depends on the unit chosen, so a pure-number formula cannot be tested against it |
| labyrinth / NO_POWER | 16 | The nearest formula agrees, but so do its neighbours and mutants: the value is too loose to tell |
| tartarus / DISAGREES | 12 | The nearest formula is more than 2 sigma from the value |
| mnemosyne / KEPT | 0 | |

Family F1: 23,328 candidates tried, 14,625 distinct positive values.

## Controls (all pass)

| Control | Line | Measured |
|---|---|---|
| Unit tests | all pass | 22 passed |
| K0, 2,000 random targets | kept <= 1.5 % | 0.0 % (0 of 2,000) |
| K1, planted truths, sigma_rel <= 1e-8 | kept >= 90 % | 95.9 % (70 of 73, right member each time) |
| K1b, planted truths, sigma_rel >= 1e-3 | kept <= 5 % | 0.0 % (0 of 74) |
| MUTATE, gate without null and mutation rules, on K0 | kept > 1.5 % and >= 5 x main | 35.3 % against 0.0 % |

The mutant gate, which asks only whether the formula agrees with the value,
also keeps 16 of the 50 oracle constants (`results_MUTATE.json`). Agreement
within a tolerance is close to what the old pipeline's numerical check asked.

## How much power it has

Planted truths kept, by relative uncertainty of the value:

| sigma_rel | 1e-9 to 1e-8 | 1e-8 to 1e-7 | 1e-7 to 1e-6 | 1e-6 to 1e-5 | 1e-5 to 1e-4 | above 1e-4 |
|---|---|---|---|---|---|---|
| kept | 96 % | 91 % | 94 % | 26 % | 4 % | 0 % |

With a family this size, a true relation is confirmed only when the value is
known to about one part in a million or better. Looser than that, the gate
says it cannot tell, which is the correct answer.

## Limits and against-interest notes

- The oracle says "no known connection", so this run shows the gate does not
  keep junk. Only K1 shows it keeps something true, and K1's truths were
  planted from the same family.
- The null test covers the declared family only. A proposer that searches a
  wider or undeclared space is under-counted until that space is declared.
- The source type here was a local fixture, allowed by the criteria for this
  run. The server's default accepts only a fetched source with a stored copy.
- Rule 3 comes before rule 4, so a loose value more than 2 sigma from its
  nearest formula is filed as DISAGREES even where the test had little power
  (for example the 3D percolation threshold). It is not kept either way.
- One entry has value 0 (and a unit, so it is unit-dependent regardless). The
  sigma rule gives 0 for it; a placeholder of 1e-300 was used so the claim
  could be registered.
- The record is tamper-evident (hash chain), not tamper-proof.
- Not blind: see the disclosures in the criteria. No fetch.
