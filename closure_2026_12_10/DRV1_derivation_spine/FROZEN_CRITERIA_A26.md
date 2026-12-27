# DRV1 addendum A26: frozen criteria (row S18 graded again: the black hole of action (A))

2026-12-27. Written and committed alone, before any proof, check or edit of A26. Carl asked for the grading; the word
follows from A9's rules and this file, not from a decision. Information only: adopts nothing, changes no gate word.
kappa = 1/2, X = 5.41 and L* stay FITTED; footings never pooled. The criteria of A9 to A25 are frozen and not edited. No
new word.

## 0. Input

- `OPR2_SPINE_PATCH.md` in `closure_2026_12_22/OPR2_black_hole_row/` (criteria 50837e8a2b, result 3138526b07, origin). The
  lane stands on HIL1 (aaad9fd41d), FEQ1 (004c8b7fa8), BHW1 (a7f1094097) and the library folder BHS1.
- Read before this freeze: OPR2's patch, result, criteria and Lean files; the definitions of HIL1, FEQ1 and BHS1 behind
  the word `Stationary`; the patches of BHS1, HIL1 and FEQ1 for this row; action (A) in QX17; A9 to A23's texts on the
  row. **So this is not blind: OPR2 reports its theorem proved.**
- Computed before this freeze, with sympy and outside the repository: the Einstein tensor of the metric of section 1, only
  to see whether J1 is true. As algebra it is. No Lean proof of it had been written.
- A working copy of the modules was being compiled while this was written, only to type-check `drv1_a26_statement.lean`.
  The check V1 compiles everything again after this commit.

## 1. What reading found: "is" says more than was proved

The row says that action (A)'s static, round vacuum solution IS Schwarzschild-de Sitter with the clock on
Painleve-Gullstrand time. OPR2 proved that this configuration is a solution, on all of space but the centre. For "is" it
proved something narrow, and says so: no other flow v(r) on FLAT slices is a solution. Its patch asks DRV1 to accept three
things, or to leave the row OPEN.

| OPR2 asks | answer |
|---|---|
| "is" means "among radial flows on this clock" | **not accepted.** Flat slices belong to the answer, not to the question. The metric has to be free. A25 found a missing link of this kind in row S2b; this one is A26's to prove |
| the clock is part of the row's statement, not derived | half accepted. As "there is such a solution" the clock is part of what is shown, and no premise. As "and there is no other" the old sentence is false: `OPR2.clock_not_forced` gives other clocks on the same hole. The new sentence says so |
| the clause "EHT CONSISTENT, PROVISIONAL bounds" leaves the graded text | accepted. It compares with pictures, with limits quoted from memory. It stays in the row's history as BHS1's information |

`drv1_a26_statement.lean`, committed with this file and not changed after it:

- **J0 `RowInside`**: the lanes' own family of metrics is a part of the one used here.
- **J1 `MetricForced`** (the missing "is"). Take any static, round metric and a static clock of unit rate, written in the
  clock's own coordinates; P = 0 and no multiplier; any connected range of radii. The action is stationary if and only if
  the metric has G^rr = 1 - 2M/r - Lambda r^2/3 for some M, and one constant E is left in the clock.
- **J2 `SameHole`**: what J1 finds is Schwarzschild-de Sitter for every E. Off the horizons its line element is
  -f dt^2 + dr^2/f + r^2 dOmega^2. Horizons included, it is the row's own hole read off the clock E T + h(r).
- **J3 `ClockFree`**: every E > 0 occurs, each with Q = 1, A = 0, no charge current and u.chi = -1.
- **T1 `ClockForced`, T2 `OtherLambda`**: two altered statements, which must be proved FALSE.

## 2. The sentence to be graded

If the checks pass, the row's text becomes, with its limits printed after it:

> Action (A) has a static, round vacuum solution for every M > 0 and Lambda >= 0, on all of space but the centre, with the
> axis, the horizons and the inside in it: Schwarzschild-de Sitter with the clock on Painleve-Gullstrand time (Q = 1, A = 0,
> P = 0, charge 0). With P = 0, no multiplier and a static clock of unit rate, the metric can be no other. The clock can:
> its constant E is not fixed by the equations, and Painleve-Gullstrand time is E = 1. None of these clocks has a universal
> horizon. Light circles only at r = 3M. At Lambda = 0 the shadow's edge is 3 sqrt 3 M, Schwarzschild's.

## 3. Checks (DRV1's own script; low priority, few files at a time)

- **V0 (record).** Every file of OPR2, HIL1, FEQ1 and BHW1, and every source further down the import list, equals origin
  byte for byte. `OPR2_Statement.lean` equals the Lean text printed in OPR2's criteria (origin 50837e8a2b), which came
  before its proofs. `drv1_a26_statement.lean` equals the copy committed with this file.
- **V1 (build).** All modules on OPR2's import list compiled from source into an empty folder, each exit 0 and no `error`
  line. The eight DRV1 modules that OPR2 took ready-made are among them.
- **V2 (axioms).** `#print axioms` on every theorem that the new row text cites. Each within [propext, Classical.choice,
  Quot.sound].
- **V3 (no sorry).** No `sorry`, `admit`, `axiom`, `native_decide` in the code of any of these files, comments left out.
- **V4 (altered statements).** OPR2's four altered files are refused and their four controls accepted. A26's own MUTATE
  file (four altered statements given the true proofs) is refused with four type mismatches and no other error.
- **V5 (the link).** `OPR2.row_S18` has the type `OPR2.RowS18` and `OPR2.clock_not_forced` the type `OPR2.ClockNotForced`,
  with no premise. J0 to J3 are proved as frozen, T1 and T2 proved false.
- **V6 (use).** Every line of the spine's tables that cites S18, or a theorem of BHS1 or OPR2 on the hole, is listed by
  script, and each use is compared with the new sentence and with section 5.
- **V7 (a reader).** One reader who wrote none of it (a) compares the action in Lean (`HIL1.LEH`, `BHS1.A6.Ldens`,
  `FEQ1.dStot`, `FEQ1.MVar`) term by term with action (A) as QX17 writes it, with a program of their own on random fields;
  (b) states J1 again in their own words and definitions; (c) reads the new row text and tries to break it. What the
  reader finds is recorded.

**Apply rule.** The word becomes PROVED iff V0 to V5 pass, V6 finds no use that needs more than the new sentence, and no
error found in V7 stands. Otherwise the row stays OPEN and its text is narrowed to what is proved. A check that fails or
cannot run is a departure.

## 4. A22's checklist for this row, item by item

| item | counts as met iff |
|---|---|
| 1 Hilbert's variation proved in Lean | it is used by OPR2 as a theorem and passes V1 and V2 |
| 2 the class of variations may hold only zero | the class used is smooth, not analytic, and at every point of the chart it has a variation that is not zero there (`OPR2.ClassNotEmpty`) |
| 3, 4 through the bifurcation sphere with another clock, also for Lambda > 0 | not met; judgement (iii) |
| 5 r = 0 and the axis | the axis: inside OPR2's chart. r = 0: judgement (iii) |
| 6 clocks that are not static; the static hole inside a law zone | not met; judgements (iii) and (iv) |

## 5. Judgements made here, before the checks, so that they can be challenged

- **(i) What is assumed.** Action (A) itself (rule 1). It is chosen, not derived. Of W and F only this: W(0) = W'(0) =
  F(0) = 0, F has a slope at 0, and both are continuous near 0. The law's own W and the raw F meet it for every a0 > 0, so
  both footings do (`OPR2.LawQualifies`). Light runs on the metric's null lines (P3).
- **(ii) What is scope.** Static, round, empty of matter; P = 0; no multiplier; a static clock of unit rate; the clock's
  reading and the area radius can serve as coordinates. All but "no multiplier" and the last are the row's own words. J1
  says nothing about clocks of another rate or about P different from 0, and the row must not either.
- **(iii) Where the solution lives.** At r = 0 the curvature diverges: no solution has that point in it. The bifurcation
  sphere and the second outside belong to an eternal hole; this clock cannot reach them (BHS1 A10, proved). A hole made by
  falling matter has neither. No step of the spine uses them, nor a clock around the hole that is not static.
- **(iv) The join is not part of this row.** Near the hole the clock falls; where the law of galaxies holds it has to stand
  still. BHS1 A1 to A3 found no regular static solution of (A) that does both. The old text carried this as an open item.
  It is not settled by A26. It is what P14 puts in by hand (row S12b, a postulate), and row S12d, which is OPEN, needs it
  settled (its note H1 says "S18 OPEN" for it). The new text names it as outside, and A26 says where it is kept. If S12d
  is ever closed without settling it, it has to come back as a row of its own.
- **(v) The action on record since 26 December is another one**, with lanes of its own. The row says nothing about it.
- **(vi) Health.** That the hole is stable is not in the row and not claimed (BHS1: strong-field modes not computed).
- **(vii) A14's second word** ("PROVED MODULO NAMED CLASSICAL THEOREM", used from A19 to A21 for the sub-statement
  S18-chart) stood on a class of variations that holds only zero, as A22 suspected (`HIL1.varOK_trivial`). It is not used
  any more for this row, whatever the outcome here.

## 6. Counts

If PROVED: over 34 rows nothing changes (PROVED 28, PROVED-DISCRETE 0, COMPLETE-WITH-NUMERICS 1, POSTULATE 2, FITTED 1,
OPEN 2: S12d, S14b); with S18, 35 rows, PROVED 29, OPEN 2. **SPINE CLOSED: NO. SPINE COMPLETE: NO.** No gate word moves.
Otherwise the counts stay as they are.

## 7. Where the text goes

`SPINE.md`: the row, one line under the counts, and a section A26 at the end. `RESULT.md`: title and one paragraph.
`POSTULATES.md`: the scope above. `DEPARTURES.md`: a section A26. One dated line each in OPR2's patch, in the S18 parts of
the patches of HIL1, FEQ1 and BHS1 A11, and in CLR1's closing page where it names S18. Dated texts of A1 to A25 are not
edited; the published notes on the hole are not touched. The proofs stay in this folder.
