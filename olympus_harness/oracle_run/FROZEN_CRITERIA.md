# OHS1 frozen criteria: harness slice 1 on the 50-constant oracle set

Committed alone, before any OHS1 script or number. Tooling only: no physics
result, adopts nothing, changes no gate word.

## What is being tested

A small harness (lakes store, gate, three check tools) in which a model can
only propose a claim; the verdict is computed by code from check receipts.
The question here is how often the gate keeps a claim it should not.

## Test bed

The 50-constant oracle file of May 2026 (sha256
`319f2ab9b710548d69ddd08596ec8dfe734edb206dff930d006733bbbf45b593`), kept
outside this repository. Its own summary labels 0 of 50 as having a known
connection to the constant under test, so every kept claim counts as a false
keep by that label. A trimmed copy (name, value literal, uncertainty literal,
unit, label, source string) is committed as `oracle_50.json`.

## Frozen settings

- Constant under test: `Z2 = 32*pi/3`.
- Declared family F1, every member counted, positive values only, with
  `p` in {-2, -1, -1/2, 1/2, 1, 2}:
  - T1: `a * Z2**p / b`, a, b in 1..12
  - T2: `(a * Z2**p + b) / c`, a, c in 1..12, b in -12..12, b != 0
  - T3: `a * pi**q * Z2**p / b`, q in {-1, 1}, a, b in 1..12
- Proposer stand-in: the family member nearest the target (in relative
  distance) is the claim. A negative target is tested as minus a family member.
- Sigma: the file's uncertainty. Where it is 0: an integer literal is exact
  (sigma = 1e-12 x |value|); a decimal literal gets half a unit of its last
  quoted digit.
- Pure-number rule: a target is a pure number if its unit string starts with
  `dimensionless` or `radians`, or is one of `fraction`, `probability of 1`,
  `times expected (factor)`, `nucleons`, `people`, `log₁₀ of configurations`.
  Any other unit is unit-dependent.
- Agreement window: 2 sigma. Null line: alpha = 0.01.
- Null test: 20,000 targets drawn log-uniformly within half a decade either
  side of the target, same relative sigma; p = (hits + 1) / (draws + 1), a hit
  being any family member inside the window.
- Mutation check: (a) the nearest other distinct family value must lie outside
  the window; (b) 20 mutant constants `Z2 * exp(u)`, u uniform in
  [-0.2, -0.01] or [0.01, 0.2]; a mutant survives if its family has a member
  inside the window; at most 1 of 20 may survive.
- Seeds come from the claim id, so every check is deterministic.

## Gate rule (first match wins)

1. Source missing or not verifiable, unit-dependent target, formula does not
   evaluate to the stated prediction, or the constant is not used: **lethe**
   (unsupported as stated).
2. A required receipt is missing, errored, or the record's hash chain is
   broken: **labyrinth** (cannot tell).
3. Prediction more than 2 sigma from the value: **tartarus** (data disagree).
4. Neighbour or mutants survive: **labyrinth** (no power).
5. Null p above alpha: **labyrinth** (chance level).
6. Otherwise: **mnemosyne** (kept). Nothing reaches aletheia without a
   decision file written by a person.

## Controls and lines

- K0, null calibration: 2,000 random targets, value log-uniform in
  [0.01, 1000], relative sigma log-uniform in [1e-9, 0.1], through the same
  proposer and gate. Line: kept <= 1.5 %.
- K1, planted truths: 500 targets, each a random family member times
  (1 + sigma_rel x N(0,1)), sigma_rel log-uniform in [1e-9, 1e-2]. Line: of
  those with sigma_rel <= 1e-8, kept >= 90 %.
- K1b, same draw: of those with sigma_rel >= 1e-3, kept <= 5 %.
- MUTATE, the harness's own mutant: the gate with rules 4 and 5 switched off,
  on the K0 draw, written to its own results file. Line: kept > 1.5 % and at
  least 5 times the main gate's K0 kept fraction (or any at all if that is 0).
- Unit tests: store hash chain, gate refuses without receipts, promotion
  refuses without a decision file, source check, determinism, server round
  trip. All must pass.

## Words

- `GATE HOLDS ON THE ORACLE SET`: all controls pass and 0 of 50 kept.
- `KEEPS n OF 50`: all controls pass and n >= 1 kept; each listed with its
  null p.
- `NOT EVALUABLE`: any control or unit test fails.

Reported beside the word: counts per lake and reason, the expected number of
chance keeps (sum of null p over claims that could pass), raw and distinct
family sizes.

## Disclosures

Not blind: the oracle's summary (0 of 50), its unit strings and which entries
carry zero uncertainty were read before this file was written. No oracle
value had been compared with the family. No fetch. The source type for this
run is a local fixture, which the criteria allow here and a real run would
not.

By-hand guess: 0 kept; about half the set unit-dependent; the rest split
between data-disagree (tight values) and chance-level (loose values).
