# DRV1 addendum A24: frozen criteria (row S10c-disc: lane GRD1 graded)

Carl's decision (2026-12-27): row S10c-disc gets A9's word PROVED on lane GRD1's proof, with what the proof does not
cover written in the row. Written and committed alone, before any check or edit of A24. Information only: adopts nothing,
changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED; footings never pooled. The criteria of A9 to A23 are
frozen and not edited. No new word.

## 0. Input

- `closure_2026_12_22/GRD1_grid_goes_to_law/GRD1_SPINE_PATCH.md`. Lane criteria d9aa48e0fb, results bbebdc9eda and
  69a23e04f0 (origin).
- Read before this freeze: the patch, the lane's RESULT and DEPARTURES, its Lean statements and its build record. So the
  checks below are not blind; their outcome is expected.
- Not an input, recorded beside: `qwen_4_push/AGENTS_2026_12_11/QW4_GAMMA_LIMIT` (another lattice on boxes; its
  variational part is on paper, not in Lean). Not graded, nothing rests on it.

## 1. Checks (DRV1 runs them with its own script; LEAN_NUM_THREADS=2, two files at a time, low priority)

- **V0 (record).** Every lane file on disk equals origin byte for byte. `GRD1_Statement.lean` equals the copy committed
  before the lane's proofs (d9aa48e0fb). The library modules the lane imports are built from their present sources.
- **V1 (build).** All 39 modules of the lane compiled from source, in the order of their imports, into an empty folder.
  Each exit 0, no `error` line.
- **V2 (axioms).** `#print axioms` from DRV1's own file on every declaration the patch or the row names. Each within
  [propext, Classical.choice, Quot.sound]. The same file states the theorems for form B's own coefficient
  (`SOB1.Box.formBCoef`), so that they are seen to be about this law.
- **V3 (no sorry).** No `sorry`, `admit`, `axiom`, `native_decide` in the code of the lane's files, comments left out.
- **V4 (mutation).** `GRD1_MUTATE.lean` compiled by DRV1 is refused, with its five type mismatches and no other error.
- **V5 (link to the program).** `grd1_code.py` run again on all grids of A10's graded solves: the energy written from the
  Lean definitions equals the program's to 1e-12, and the altered twin (full face volumes) misses that line.
- **V6 (scope).** The hypotheses are read from the Lean statements, and each point of section 2's list from the program's
  source, not from the lane's page.

**Apply rule.** The word changes iff V0 to V5 pass for everything the row cites. A check that fails or cannot run is a
departure, and the row then stays PROVED-DISCRETE. If V6 finds a point that is wrong or missing, the row's text is corrected
and that is recorded as a departure.

## 2. Reading (A9's words, not moved)

A9: PROVED needs Lean on the three standard axioms, "in the continuum", every hypothesis a named postulate "or a stated
scope that is the whole of the step's use". A11 fixed on 10 December what this row still needs for it:
"Gamma-convergence of the lattice energy to SOB1's continuum functional in Lean".

**What is met.**
- For the lattice the graded rows were computed with (A10's rings and layers): Gamma-convergence, both halves
  (`GRD1.gammaToLaw`), to the law's energy on a cylinder, written with SOB1's coefficient (`SOB1.Coef.Pf`). SOB1's own
  functional lives on boxes; the solver's lattice does not, so A11's line is read as met by this theorem.
- Beside it, on SOB1's boxes: every state of nearly least energy of the cube lattice goes to the minimiser of
  `SOB1.Box.aqual_existsUnique` (`GRD1.boxLatticeGoesToLaw`). Gamma-convergence as such is not stated there.

**What is read and not met to the letter.** The scorecard uses single numbers from single runs of the program: a speed in
the disc's plane, a pull at one height. GRD1's scope is narrower than that use in the six points below. A strict reading of
A9's last clause could therefore leave the row at PROVED-DISCRETE. The word PROVED rests on A11's line and on Carl's
decision, with the six points printed in the row. If one of them is later found to move a graded number, the row is graded
again.

1. The program puts its outer wall on the first cell edge beyond a set distance, so the wall moves a little with the grid.
   In the theorem it is fixed.
2. The program's wall values are joined by straight pieces and use the summed cell masses. In the theorem they are one
   fixed function, once continuously differentiable.
3. The weights of the SPARC gas rings are fitted again on each grid. In the theorem the matter is fixed.
4. The program stops on a test of the gradient. The theorem speaks of states whose energy is close to the least. (33 of the
   954 solves missed the program's own test; A10 did not use them.)
5. The theorem gives energy, potential and field in the mean square over the cylinder, with no rate. A single value in the
   plane is not covered. Against this stand numbers only: 8 of the 954 solves repeated with cells half as wide.
6. The walls stay at a finite distance, and the program puts a point mass's potential on them. The field in all of space is
   row S2b's.

## 3. Counts

If the checks pass: PROVED 27, PROVED-DISCRETE 0, COMPLETE-WITH-NUMERICS 1 (S13d), POSTULATE 2 (P14, P16), FITTED 1, OPEN 3
(S2b, S12d, S14b), 34 rows; with S18, 35 rows, OPEN 4. **SPINE CLOSED: NO. SPINE COMPLETE: NO** (S2b, S12d, S14b, S18, and
S13d). No gate word moves. Otherwise the counts stay as they are.

## 4. Where the text goes

- `SPINE.md`: the row in the final table; a pointer in the row of section 1; one line under the counts; a section A24 at
  the end. The dated texts of A1 to A23 are not edited.
- `RESULT.md`: a paragraph at the top, and the addendum's number in the title.
- `POSTULATES.md`: GRD1's hypotheses, as scope and not as a postulate.
- `DEPARTURES.md`: departures of A24, if any.
- In the lane: one dated line in `GRD1_SPINE_PATCH.md`.
- Not touched: rows S2b, S12d, S14b, S18, S13d; the published notes, which quote the spine at their own date.

Hygiene: no edit of a Lean file of GRD1, SOB1, ELV1 or DRV1; explicit-path commits; push by replay.
