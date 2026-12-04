# GTL1 RESULT: form B's gate table in Lean. 19 of 36 rows per footing certified, 17 not arithmetic, 0 mismatches; 6 of the 9 PASSES gates carry a certificate with a biting twin

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings. kappa = 1/2 and the share 5.41 are FITTED.
> Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a
> particle. This lane computes no new physics, relabels nothing and adopts nothing. The table still reads 9 PASSES /
> 6 FAILS / 1 NOT DECIDED; nothing here moves a word.

**Record.** Criteria `FROZEN_CRITERIA.md` committed alone first (4026e39d37). Sources read at origin 21899674e4.
Departure D1 (`DEPARTURES.md`): two kinds of untagged literal allowed and checked by the audit.

## Counts (identical on canonical and alt; never pooled)

| lane word | canonical | alt |
|---|---|---|
| CERTIFIED | 19 | 19 |
| NOT AN ARITHMETIC ROW | 17 | 17 |
| MISMATCH | 0 | 0 |
| ledger lines | 36 | 36 |

- **CERTIFIED (19 per footing):**
  - by GTL1 theorems: G1, G2, G3, G4, G6, G9 (alpha2 clause only), G10a, G10b, G10d, G11c, G13a, and the gate words of
    G0, G8, G10, G11, G13 from their sub-row words;
  - with a cited theorem: G11a (FBL1 for the 0.5-1.1 Mpc group, plus GTL1's 1.3-2.7 Mpc clause), G12 (DR4RES1's LFL1
    and MWB1 rows, plus GTL1's gate rule) and G15 (DR4RES1's label UNDECIDED).
- **NOT AN ARITHMETIC ROW (17 per footing):** G0a, G0b, G5, G7, G8a, G8b, G8c, G10c, G11b, G13b, G13c, G13d, G14, and
  outside the gate list R25, R21, R36, RKZ. Why, and which Lean elsewhere covers part of it, is in `LEDGER.md`.
- **MISMATCH: none.** Every quoted word follows from its quoted numbers under its quoted line.
- **NOTES (a quoted number inconsistent with another, the word unchanged):**
  - G1: AX1's "margin >= 2.8e7 (Park)" (`rebuild_2026_10_22/AX1_action_for_law/v3s/README.md:10`) is
    5.2e-27 / 1.86e-34 = 2.796e7, rounded up; from the max 1.9e-34 quoted on the same line it is 2.74e7. TABLE.md
    repeats "the margin is 2.8e7". Either way the row passes by a factor of about 3e7.
  - G10a: the owner decision of 2026-11-09 quotes rms 0.0563 (canonical); CLOSURE_FINAL.md:24 quotes 0.0560 for the
    same row. Both sit below 0.0660.

## Lean

- `GateTable.lean`: 46 theorems with exact rationals in Q (26 on arithmetic rows, 10 gate-word aggregations, 2 G12 rule,
  8 counts). Compiles with exit 0; every theorem uses at most propext, Classical.choice, Quot.sound.
- `GateTable_MUTATE.lean`: 46 twins, each its own declaration; **46 of 46 fail**, each error inside its own twin, no
  stray error (`gtl1_twins.out`).
- Cited, compiled here unchanged (bytes equal to the pin): FBL1.lean and DR4RES1.lean compile; in their `_MUTATE.lean`
  files the twin of each of the 19 cited theorems fails.
- Counts in Lean: `count_passes_*` = 9, `count_fails_*` = 6, `count_notDecided_*` = 1 (TABLE.md's sixteen gate words),
  `count_certified_passes_*` = 6.
- Run: `lean_run.txt` (commands, sha256 of every .lean file, full output).

## Audit

`gtl1_audit.out`: AUDIT PASSES. It checks 202 fact literals, 206 word tags, the untagged numbers, the planted change in
each of the 46 twins, all 105 facts against their pinned lines and sha256, 8 cited theorems' literals, and TABLE.md's
count line. `gtl1_audit_MUTATE.out`: a wrong literal (G10a's rms) and a wrong source line (G1's Q2 line) are both caught.

## The 9 PASSES gates

- **6 carry a certificate with a biting twin:** G1, G3, G4, G6, G9, G12.
  - G9's covers the alpha2 clause only: alpha1's bound is not quoted in the row's sources.
  - G12's numbers are DR4RES1's.
  - G6 passes by construction (the adopted L* is the floor rounded up by 0.02 / 0.05 pc).
- **3 do not:**
  - G5: a derivation (Psi = Phi at O(GM)); its numbers carry no quoted line.
  - G7: a content statement.
  - G14: a pass by construction; the share is fitted to the CMB.

## Smallest margins among the FAILS rows

- G10b canonical: 0.020 over the 0.15 line (0.16 bootstrap sd; ratio 1.13).
- G10d: 0.039 dex (alt) / 0.060 dex (canonical) over the 0.15 dex line.
- G13a: the smallest OTA1 cell sits 1.07 (alt) / 1.08 (canonical) in Z over 2; one cell under 2 changes the word only to
  CELL-DEPENDENT.
- G11a fails three clauses at once; G2 is short by a factor of about 2e4. The full list is in `LEDGER.md`.

## Rows that are not arithmetic (what a certificate would need)

| row | why not | a certificate would need | Lean elsewhere |
|---|---|---|---|
| G0a | a derivation | the covariant field equations and their static reduction | FBC1 (the law's algebra only) |
| G0b | NOT CONSTRUCTIBLE | the no-go's hypotheses as theorems | JCL1, NOGO1 (logic) |
| G5 | a derivation | the O(GM) potentials of v3s | none found |
| G7 | content | - | - |
| G8a | signs of the record's quadratic action | the action | none |
| G8b | a step not run | the non-radial test, then its numbers | none (FBR1: no Lean) |
| G8c | structural | - | SV2_causality, SV2_repair |
| G10c | line not quoted | QX4 / SV4's frozen line | none |
| G11b | carried NO POWER | the instrument's known answers | none |
| G13b-d | carried words | the measurements named in `LEDGER.md` | none |
| G14 | by construction | - | - |
| R25, R21, R36, RKZ | line or uncertainties not quoted | the rows' frozen lines | none |

## Limits

- A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
  data or the code that produced them.
- Several rows quote numbers at L* = 24 pc while the adopted L* is 21.7 / 22.9 pc: G1's Q2, G2's gamma_v - 1 and
  G3's moving-Sun Mars. Only G3's static Mars is rescaled, by TABLE.md's own L*^-2 rule.
- G1's letter asks for g_ext = 1.778e-10 exactly. The quoted runs are not at exactly that value, and C6's
  float-rounding check is open (TABLE.md:40).
- Where one number serves both footings (G2, G3 Mars, G9), both ledger lines carry it, and the source says so.
- G12 and G15 read their numbers from TABLE.md's verbatim excerpts and DR4RES1's literals. The DR4 release folder was
  not opened.
- The chi^2 quantile in G11a's margin (73.68 at 48 dof) was computed here with scipy for the margin only. It is not
  certified.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `gtl1_sources.py` -> `gtl1_facts.json`, `gtl1_build_lean.py` ->
`GateTable.lean` / `GateTable_MUTATE.lean`, `gtl1_lean_run.py` -> `lean_run.txt` / `gtl1_twins.out` / `gtl1_twins.json`,
`gtl1_audit.py` -> `gtl1_audit.out` / `gtl1_audit_MUTATE.out`, `gtl1_margins.py` -> `gtl1_margins.out`, `LEDGER.md`,
`RESULT.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
