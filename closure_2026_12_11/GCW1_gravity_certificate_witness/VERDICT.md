# GCW1 VERDICT: the gravity certificate rebuilt by a second party and shown non-vacuous

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria `FROZEN_CRITERIA.md` (commit 7c86b3ad62, unchanged). Lean `GCW1.lean`, `GCW1_Axioms.lean`, `twins/`; build
`build_gcw1.sh`; outputs `gcw1_build.out`, `gcw1_axioms.out`, `gcw1_twins.out`, `gcw1_anchors.out` and the same with
`_COPY`; numbers `NUM_RESULT.md`; the trusted base `TRUSTED_BASE.md`.

## The word

**GRAVITY CERTIFICATE REPRODUCED AND NON-VACUOUS** (no suffix).

Lane GRAVCERT's master theorem `gravity_certified (P : GravPremises)` rebuilds from zero compiled files on Lean's three
standard axioms, and its premise structure has a model on the canonical and on the alt footing, so the theorem is a
statement about something. The certificate stays conditional: it is an implication from the premise list, and the
premise list is now known to be consistent.

## R: the rebuild

- Toolchain Lean 4.34.0-rc2 (commit 6a10ac8c22be); Mathlib revision 85e3a25e006c35636f0e53b0e9296caca2685bc0.
- 24 modules in GRAVCERT's own order (FPC1 chain 15, BHS1 5, BHR1, GRAVCERT_Horizon, GRAVCERT_Jstress, GRAVCERT), each
  exit 0. The master module: 0 errors, 0 warnings, peak 5.9 GB.
- `GRAVCERT_Axioms.lean`: 34 declarations (the committed record's 34), all on `[propext, Classical.choice, Quot.sound]`,
  no `sorryAx`. Source scan: no `sorry`, no declared `axiom`, no `native_decide`.
- GRAVCERT's six mutants all fail to compile, at the lines of its committed record, with no import error.
- GRAVCERT's own control K0/K1 (run on a scratch copy, since it writes into its folder): 62/62 pass.

## W: the statements, all proved

- **W1** `gravPremises_nonempty (f : Footing)`: a `GravPremises` with `footing = f`, `X = 541/100`, `Mbh > 0`,
  `Lam ≥ 0`, `B0 > 0`, time set `(t_b, ∞)` with `t_b < 0`, built on FPC1 A16's own model (`fullWitness`: A13's
  dust + Lambda background, the explicit clock).
- **W2** `gravity_certified_nonvacuous (f : Footing)`: for that model all seven blocks of the master hold.
- **W3** `bh_extension_free`: over every `FullPremises` and every `Mbh > 0`, `Lam ≥ 0`, `s² = 1`, `muK ≥ 0`, `gam`,
  and admissible `W`, `F`, `dF0`, a `GravPremises` with exactly these data exists. The black-hole part adds no
  constraint on the chain.
- **W4** `hilbert_canon`, `hilbert_unique_on_chart`: the Einstein expression satisfies the cited premise, and any two
  expressions that satisfy it agree on the chart. The premise names the gravitational Euler-Lagrange expression and
  constrains nothing else.
- **W5** `gravPremises_law_on (f : Footing)`: a model whose `F` is the record's law function `x - log(1 + x)`, which is
  not the zero function (`1 - log 2 ≠ 0`).

Axioms of W1 to W5, the helpers and `GRAVCERT.gravity_certified`: 12 lines, all the standard three. Twins T1 to T4 all
fail to compile (exit 1, no import error). Anchors: 61 files, SHA-256 unchanged across the run.

## Checks by the lead

- `GCW1.lean` read in full (137 lines): the statements are the frozen ones; the proofs are one structure literal
  (`mkGrav`), FPC1's `static_consistent` and `fullWitness`, and GRAVCERT's master applied to the model.
- Own rebuild from zero with the agent's script, in a fresh directory: exit 0; the four outputs equal the agent's run
  of record apart from wall-time and memory lines. No file of GRAVCERT, FPC1, BHS1 or the lakefile changed.
- The final script (D6) was then run from zero in both modes, each exit 0: from GRAVCERT's own folder, and from this
  lane's copy of it. The outputs agree line for line apart from wall times, memory, the source line and the hashes of
  the two redacted logs. The outputs in this folder are from these two runs.

## What a referee should know

- The model is consistent, not calibrated: FPC1's witness uses placeholder numbers (`ρ = m = μ = 1`) and the hole
  `Mbh = 1`, `Lam = 0`.
- `hilbert` is met by the definition of `ELgrav` (W4). Lean does not derive the Einstein expression from the action
  integral; Carroll (4.66) stays cited. `BHChart` is therefore a statement about the Einstein expression that the
  premise names.
- W5 shows the law's function is admissible at the stealth point. It is not a solution with a non-zero law field.
- The black-hole blocks say the equations admit general relativity's black hole with the falling clock; the horizon,
  photon sphere and shadow are general relativity's values.
- Nothing came near a contradiction; no proof of `GravPremises → False` exists in this lane or was found.

## Departures

- D1. Each twin's error sits at the proof step of the planted claim, not on the statement line (as with GRAVCERT's own
  mutants).
- D2. In W3 the law function's binder is `Fl` (the name `F` is the `FullPremises` argument).
- D3. W1's elided conjuncts were written out as listed above.
- D4. W5 also sets `W` to the law function and states `dF0 = 0`; `W` has no record meaning in that choice.
- D5. The anchors also cover the DRV1 sources in the import closure.
- D6. Added by the lead after the run of record: `gravcert_src/`, a copy of GRAVCERT's committed folder
  (`COPY_MANIFEST.md`: 20 files, 18 byte-identical, 2 build logs with absolute paths made repository-relative), and a
  fallback in `build_gcw1.sh` that builds from the copy when the original folder is absent or `GCW1_FROM_COPY=1`.
  Reason: two of GRAVCERT's committed build logs hold absolute paths of the machine that produced them, so that
  lane's commits cannot be published as they stand; with the copy, a clone holds everything the build reads. The
  original folder is not edited.

## Limits (as frozen)

Non-vacuity is consistency, not evidence about nature. The certificate does not derive the action, kappa = 1/2, 5.41 or
L*. The rows the record has open or narrowed (S2b, S12d, S14b, S18 for the held sector) and the DRV1 counts are not
moved. The gate card is untouched: 10 PASS, 4 FAIL, 2 NOT DECIDED, 1 NO-GO.

## Added 2026-12-25: for the law of galaxies this certificate is circular

The law stands among the premises. `cap` in [FPC1](../../closure_2026_12_10/FPC1_first_principles_chain/FPC1.lean) is 1/g_d = 1/g + 1/a0, which is the law itself; kappa = 1/2 (`vac`) and X = 5.41 stand
there too; and the first of the seven conclusions, `PremiseList P`, is the list of premises. [TRUSTED_BASE](TRUSTED_BASE.md) lists `cap` as a postulate, but this page did not say in words what that means: **the certificate is no
proof of the law of galaxies, and should not be quoted as a certificate of gravity.** What it does show stands: the premises do not contradict each other, and what follows from them for the background, the clock and a black hole.
What can be proved from Einstein's equations, and how strong a premise it takes, is in [NCC1](../../closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md). No file that is built here was changed.
