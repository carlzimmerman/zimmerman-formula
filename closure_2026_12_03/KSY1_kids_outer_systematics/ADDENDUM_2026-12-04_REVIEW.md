# KSY1 addendum, 2026-12-04: corrections after an independent review of the KIL1 draft note (no word changes)

**Where the points came from.** The lead session relayed them from
`closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/REVIEW_INDEPENDENT.md` (origin 7cbc8ddd57), findings 1, 2, 3,
6 and 7, and the README items. Each was checked against this lane's files and holds.

**What does not move:**
- the frozen code's word, NO VERDICT;
- T4's word (THE 0.5-1.1 Mpc GAP IS ISOLATION LEAKAGE) and the lane word, both read under the departures;
- G11a's frozen word (FAILS / FAILS);
- the gate counts.

This file corrects how RESULT.md describes them.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## 1. Host-free is not a step of a nested ladder

- RESULT.md says "Four nested lens sets" and "W10 -> f20 -> f30 -> host-free". W10 -> f20 -> f30 is nested: f30 is a
  subset of f20.
- Host-free is a different rule. 24,141 of its 40,667 lenses are not in f30, and 16,324 are not in f20 (counted from
  `cfg96_isoflags.npz` and `hostfree.npz`).

| set | bin 1 | bin 2 | bin 3 | bin 4 | all |
|---|---|---|---|---|---|
| W10 | 50,822 | 41,748 | 43,721 | 45,140 | 181,477 |
| f20 | 18,437 | 20,736 | 24,974 | 28,865 | 93,020 |
| f30 | 8,856 | 12,205 | 16,179 | 20,021 | 57,265 |
| host-free | 2,791 (5.5 % of W10) | 3,824 (9.2 %) | 9,493 (21.7 %) | 24,554 (54.4 %) | 40,667 |

- **Read instead:** the photometric ladder is W10 -> f20 -> f30. Host-free is a separate selection.
- Each Delta in T4 is taken against W10, so the arithmetic stands. The words "step by step" and "nested" do not apply to
  host-free.

## 2. What "host" means here

- RESULT.md says "no photometric host within 230 Mpc", and that 78 % of B21's sample has one. Read "host" as: **a galaxy
  at least 0.3 dex more massive than the lens, in projection within R_h and |dchi| < 230 Mpc.**
  - R_h = min(3 Mpc, sqrt(G M_b / 1e-15 m s^-2)).
  - The cylinder is 460 Mpc deep, far wider than any physical association, so most such "hosts" are chance projections.
- Host-free keeps 5.5 % of bin 1 and 54 % of bin 4. That is the signature of a veto on more massive galaxies in
  projection, which the heaviest lenses rarely have.
- Its lenses carry -2.14e11 Msun of excess neighbour baryons per lens, against +2.78e10 for W10 (ISO1, section 4).
  Host-free selects emptier sight lines.

## 3. A third reading beside the two accounts

RESULT.md gives two readings of the hosted lenses' signal: leaked satellites, or form B's harness under-modelling those
lenses' environment. A third belongs beside them:
- Selecting lenses with no massive galaxy in projection removes mass that would add to the tangential shear at R of
  the order of the veto radius.
- So a lower outer signal around host-free lenses can follow from emptier sight lines in any gravity model.
- The model carries this only through the neighbour term a1, under FBR1 A2's convention:
  - at 0.5-1.1 Mpc, a1 raises the host-free model by 0.023 dex (W10: 0.002);
  - at 1.3-2.7 Mpc, by 0.136 dex (W10: 0.012).
  - Source: HFG1's information script, `closure_2026_12_04/HFG1_host_free_g11a_own_errors/hfg1_info_model.out`.
- T4's word does not separate the three readings.

## 4. How much of the host-free drop is the model

- RESULT.md says the model "moves the other way" (+0.05 dex, "from more counted neighbours"). That is misleading on two
  counts. Each set is graded on its own model, and log A = data / model. A higher host-free model therefore lowers
  log A: it adds to the drop, in the same direction as the data's fall.
- Measured by HFG1's information script, the -0.179 dex splits as follows (canonical / alt):

| part | canonical | alt |
|---|---|---|
| the data, the same model on both data vectors | -0.145 | -0.145 |
| the model, the same data under both models | -0.034 | -0.034 |

- So about 19 % is the model, not "about 0.05".
- **The mechanism is not "more counted neighbours".** Host-free lenses carry a neighbour deficit (section 2). The rise
  comes mostly from the neighbour term's treatment of that deficit (0.021 dex of the 0.034). The rest comes from the
  lens terms, which differ only through the lens masses.

## 5. T2's frozen word

- `ksy1.json` holds T2 = **RANDOM SIGNAL MATTERS** on both footings.
  - Its randoms sat on real source galaxies, so they measured those galaxies' own lensing.
- RANDOM SIGNAL NEGLIGIBLE is the reading with uniform randoms, under D6. The lane itself found D6 after its run.
- RESULT.md's test table should give the frozen word first.

## 6. Numbers

- The host-free drop is -6.84 / -6.83 sigma from `ksy1.json`'s unrounded values. RESULT.md printed 6.9.
- The G1M "gap" in T2 is 1.2045 / 1.1947 Msun/pc^2 in `ksy1.json` and 1.1928 / 1.1816 in `ksy1_t2_d6.json`. These
  differ by about 1 % because each is weighted by its own randoms' inverse covariance: on-galaxy randoms in the frozen
  T2, uniform randoms under D6 (`ksy1_t2_d6.py` line 50 uses the uniform randoms' weights). This is not an error.
  D6 should have said so.

## 7. HFG1's follow-up (origin a002f8b038 for its criteria)

With the measurement's own errors, G11a around host-free lenses still FAILS:
- canonical, on the 0.08-0.13 Mpc group and the chi^2;
- alt, on the chi^2 alone (FRAGILE).

Deepening the host window to 345 and 460 Mpc does not move the 0.5-1.1 Mpc reading: ISOLATION CONVERGED. See that lane's
RESULT.md.
