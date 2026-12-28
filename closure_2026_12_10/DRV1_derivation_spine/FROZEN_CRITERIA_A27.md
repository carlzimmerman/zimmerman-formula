# DRV1 addendum A27: frozen criteria (row S18 graded again: what light does around the hole)

2026-12-27. Written and committed alone, before any proof, check or edit of A27. Carl asked for the proof and for the
grading; the word follows from A9's rules and this file, not from a decision. Information only: adopts nothing, changes no
gate word. kappa = 1/2, X = 5.41 and L* stay FITTED; footings never pooled. The criteria of A9 to A26 are frozen and not
edited. No new word.

## 0. Where this starts

- A26 (result 72167f5f98, origin) left row S18 OPEN, because the last clause of its second sentence, on light rays, is false
  for rays that start between the horizon and r = 3M. For rays from far away Lean had only the sign of (dr/ds)^2.
- **That sentence has a second false clause, which A26 did not see.** It said that the equations leave open one constant
  E > 0, "wherever f = 1 - 2M/r - Lambda r^2/3 is below E^2", and whether the clock falls inward or outward. For Lambda > 0
  and 9 M^2 Lambda < 1 there is one more clock. Its E^2 is the largest value of f; it stands still at the radius where f is
  largest, and falls inward on one side of it and outward on the other. A26's own theorem J1 allows it; the sentence did not.
  Nor did the sentence say that it speaks of round clocks, and there are others. The first reader of A27 found both
  (section 6). The row as it stands prints that clause. **It will be corrected whatever the word is.**
- **A26's rules allowed no third sentence. This is a new grading, not a third try inside A26:** the light part is to be
  PROVED here, for rays as curves, and the row's text keeps saying that two sentences failed before. Whoever thinks a row
  should not be graded again after that has all of it in A26's section.
- **Not blind.** Before this commit light rays were followed numerically in the hole's own coordinates (the programs and
  their output are committed with this file, `drv1_a27_before/`): 180 from far away below and above the edge and with no
  angular momentum, 25 at the edge, 60 that start at r = 3M or nearer. All do what R1 to R3 and R6 say, and the straight line
  along the ray passes the centre at the impact parameter (R5) to 2 parts in 10^7 at 1,000 M and 1 in 10^11 at 100,000 M. (Of
  60 more at the edge that were followed further, 22 left the circle at r = 3M again. It is unstable, and rounding is enough
  to throw a ray off it; that is why the 25 were followed only until they were within 0.001 M of it.) The radial equations
  were worked out by hand.
- **One independent reader read the sentence and the statements in draft, three times, and tried to break them** (section 6).
  That is new: both earlier sentences failed on corners that a reader found only after the freeze.
- **State at this freeze.** Of the statements below nothing has been written in Lean but the statements. A working copy of
  the lanes' modules was compiled to type-check them.

## 1. The statements: `drv1_a27_statement.lean`, committed with this file and not changed after it

A light ray is a curve here: a null geodesic of the hole's own metric (`OPR2.cG`, of which `OPR2.hole_stationary` says that
the action is stationary), on all of space but the centre, in any plane, running to the clock's future. "The whole ray" is
the ray followed as far as it goes: every other ray with the same start is a part of it. Lambda = 0 in R0 to R6.

- **R0 `WholeRays`.** Every start has a whole ray.
- **R1 `FallsIn`, R2 `TurnsRound`, R3 `WindsDown`.** What the whole ray from far away does below, above and at the impact
  parameter 3 sqrt 3 M.
- **R4 `ExactlyIf`.** It comes inside the horizon if and only if the impact parameter is below 3 sqrt 3 M.
- **R5 `ImpactMeaning`.** The impact parameter is angular momentum over energy, stays the same along the ray, and is the
  distance at which the ray would pass the centre if it went straight on from far away.
- **R6 `CloseIn`.** A ray that moves inward at r = 3M or nearer falls to the centre whatever its energy and angular momentum.
- **R7 `Circles`.** Light can circle in the hole's equator at the radius r exactly if r = 3M and 9 M^2 Lambda < 1.
- **C1 `EveryClock`.** Which clocks the hole allows: exactly those whose flow crosses the radii with (dr/dT)^2 = E^2 - f.
- **T4 `OldClause`**, to be proved FALSE: the clause on light that failed in A26, taken at its word.
- **T5 `OldClocks`**, to be proved FALSE: the clause on clocks in the same sentence, taken at its word.

## 2. The sentence to be graded

> Schwarzschild-de Sitter means the round metric -f dt^2 + dr^2/f + r^2 dOmega^2 with f = 1 - 2M/r - Lambda r^2/3, continued
> smoothly across f = 0. For every M > 0 and Lambda >= 0, action (A) has it as a vacuum solution that stays the same while
> its clock runs, at every radius r > 0 and at all times of that clock, with the clock on Painleve-Gullstrand time (Q = 1,
> A = 0, P = 0, charge 0). The axis, the inside and the horizons that this clock crosses, if there are any, are in it. With
> P = 0, no multiplier, no matter and a smooth round clock of unit rate, a smooth round metric that stays the same while the
> clock runs can only be Schwarzschild-de Sitter, with some constant M, which may be zero or negative. The one kind of
> exception, for Lambda > 0, is a space whose area radius is 1/sqrt(Lambda) everywhere.
>
> On Schwarzschild-de Sitter, whatever M and Lambda are, the clock can be another. Under the same conditions, on any
> connected range of radii, every smooth round clock will do whose flow crosses the radii with (dr/dT)^2 = E^2 - f, for one
> constant E > 0, and no other smooth round one (proved off the axis). Painleve-Gullstrand time, which exists where f is at
> most 1, is E = 1. None of these clocks has a universal horizon.
>
> Light runs on the null geodesics of the metric. For M > 0 and Lambda >= 0 it can circle in the hole's equator at r = 3M if
> and only if 9 M^2 Lambda < 1, and at no other radius.
>
> At Lambda = 0, for M > 0 and with the clock on Painleve-Gullstrand time, falling inward, follow light to the clock's
> future. Take a ray from far away: one that is at some moment beyond r = 3M and moving inward. Followed back, every such ray
> comes from infinity. Its impact parameter is the size of its angular momentum over its energy; that is the distance at
> which it would pass the centre if it went straight on from far away. Below 3 sqrt 3 M the ray falls in and ends at the
> centre. Above, its distance from the centre shrinks to a least value, larger than 3M, and then grows without end. At
> exactly 3 sqrt 3 M it comes ever closer to r = 3M and never gets there. A ray that moves inward at r = 3M or nearer falls
> to the centre, whatever its energy and angular momentum.

## 3. Checks (DRV1's own script `drv1_a27_checks.py`; low priority, few files at a time)

- **V0 (record).** As in A26, for the same lanes and modules, for A26's own files, and: `drv1_a27_statement.lean` equals the
  copy committed with this file.
- **V1 (build).** All 73 modules on OPR2's import list compiled again from source into an empty folder, each exit 0 and no
  `error` line; then A26's files and A27's on top.
- **V2 (axioms).** `#print axioms` on every theorem that the new row text cites. Each within [propext, Classical.choice,
  Quot.sound].
- **V3 (no sorry).** No `sorry`, `admit`, `axiom`, `native_decide` in the code of any of these files, comments left out.
- **V4 (altered statements).** A27's own MUTATE file (six altered statements given the true proofs: a ray falls in below
  6 M; it turns outside 4 M; it winds down to 2 M; a ray that moves inward at r = 4M or nearer falls in; light circles if
  9 M^2 Lambda < 2; the clock has E = 1) is refused with six type mismatches and no other error. A26's and OPR2's altered
  files are refused as before.
- **V5 (the link).** R0 to R7 and C1 have the frozen statements as their types, T4 and T5 their negations, with no premise.
  For the older half: the capstone, the clock theorem, J0 to J7 and T1 to T3 as in A26.
- **V6 (use).** Every line of the spine's tables that cites S18 or a theorem on the hole is listed again and compared with
  the new sentence.
- **V7 (a second reader).** A reader who wrote none of it and is not the one of section 6 (a) compares the light rays of the
  Lean text with a program of their own; (b) states R1 to R3 again in their own words and definitions and proves in Lean that
  the two readings say the same, or shows where they differ; (c) reads the new row text and tries to break it, the older half
  too. Everything they find is recorded.

**Apply rule.** The word becomes PROVED iff V0 to V5 pass, V6 finds no use that needs more than the sentence, and no error
found in V7 stands. Otherwise the row stays OPEN and its text is narrowed to what is proved. **This is the only sentence of
A27.** If one of R0 to R7 and C1 cannot be proved, or if the second reader finds the sentence false anywhere, the row stays
OPEN, and DRV1 will not propose this row again. Changes that only make a word clearer are allowed and are listed.

## 4. Judgements made here, before the checks, so that they can be challenged

- **(i)** Section 5 of A26's criteria stands: what is assumed, what is scope, where the solution lives, that the join with a
  region where the law holds is not part of this row, that the action on record is another one, that stability is not
  claimed.
- **(ii) Light runs on the null geodesics of the metric.** That is P3 of the spine, not a result of this row.
- **(iii) The light rays are followed at Lambda = 0 only.** For Lambda > 0 the outside ends at the outer horizon and has no
  "far away". The sentence says nothing about light there but where it can circle.
- **(iv) The clock falls inward.** On the time-reversed hole, whose clock runs outward, light from far away does not get in;
  it reaches the edge of what that clock covers. The sentence names the clock and the direction.
- **(v) "From far away" is a condition at one moment** (beyond r = 3M, moving inward). R1 to R3 show that it is the same as
  having come in from infinity.
- **(vi) A picture of a black hole is not in the sentence.** 3 sqrt 3 M is the edge of the shadow in Schwarzschild's
  metric; what a telescope sees depends on where the light comes from.

## 5. Counts and places

If PROVED: over 34 rows nothing changes (PROVED 28, PROVED-DISCRETE 0, COMPLETE-WITH-NUMERICS 1, POSTULATE 2, FITTED 1, OPEN
2: S12d, S14b); with S18, 35 rows, PROVED 29, OPEN 2. **SPINE CLOSED: NO. SPINE COMPLETE: NO.** No gate word moves.
Otherwise the counts stay as they are.

`SPINE.md`: the row, one line under the counts, and a section A27 at the end. `RESULT.md`: title and one paragraph.
`POSTULATES.md`: the scope. `DEPARTURES.md`: a section A27. One dated line each in the patches of OPR2, HIL1, FEQ1 and BHS1
A11 and in CLR1's closing page, where A26 left one. Dated texts of A1 to A26 are not edited; the published notes on the hole
are not touched. The proofs stay in this folder.

## 6. What the first reader found, before this freeze

An AI agent that wrote none of this read the sentence of section 2 and the Lean statements in draft, three times, with the
older Lean statements behind the first half, and tried to break them. They did not open the spine or earlier readers'
findings. They wrote their own metric, connection and integrator and followed 298 random rays, also from close to the turning
point, and checked R7 on 19,206 random cases (`drv1_a27_before/reader/`). **On R0 to R7, C1, T4 and T5 they found nothing
wrong.** On the sentence they found two false clauses and three gaps, all outside the part on light at Lambda = 0:

| pass | point | class | done |
|---|---|---|---|
| 1 | clocks: "wherever f is below E^2 ... inward or outward" leaves out the clock that stands still where f is largest (Lambda > 0) | ERROR | the clause says (dr/dT)^2 = E^2 - f now; C1 states it, T5 refutes the old one |
| 1 | "with the clock falling inward" while R0 to R6 are about E = 1 | GAP | the light part names Painleve-Gullstrand time |
| 1 | other clocks are proved off the axis only | GAP | said in the sentence |
| 1 | "turns round once" can be read as going round the hole once | WORDING | "shrinks to a least value ... and then grows without end" |
| 1 | "from far away" also covers a lamp at r = 4M | WORDING | "followed back, every such ray comes from infinity" |
| 1 | "whatever its impact parameter" where the energy may be zero or negative | WORDING | "whatever its energy and angular momentum" |
| 1 | "light ray" is not defined | WORDING | null geodesic, to the clock's future |
| 1 | circling light needs 9 M^2 Lambda < 1 | WORDING | in the sentence, and R7 states it |
| 2 | clocks: "and no other" is false for clocks that are not round, such as T' = E T + h(r) + k theta | ERROR | "round clock"; C1's comment says that `gS` holds round clocks only |
| 2 | "can only be" is proved for a round clock | GAP | "a round clock of unit rate" |
| 2 | circling light: no range for Lambda | GAP | "for M > 0 and Lambda >= 0" |
| 2 | clocks: no range for M and Lambda, nor for the radii | WORDING | said |
| 2 | "clock's future" used before a clock is named | WORDING | moved |
| 2 | C1's comment should say "round" | WORDING | done |
| 3 | the clock has to be smooth too (a kink at the largest f) | GAP | "smooth round clock" |
| 3 | what f does in the metric is not said | WORDING | line element given |
| 3 | "all of space but the centre" against the fully extended hole | WORDING | "at every radius r > 0 and at all times of that clock" |
| 3 | an angular momentum with a sign | WORDING | "the size of" |
| 3 | Painleve-Gullstrand time exists only where f <= 1 | WORDING | said |

DRV1 checked both counterexamples with its own algebra: for the first, E^2 - f = Lambda (r - a)^2 (r + 2a)/(3r) with
a^3 = 3M/Lambda; for the second, (dr/dT')^2 = E^2 - f (1 + k^2/r^2). So the clause on clocks in A26's second sentence, and in
the row as it stands, was wrong in two ways: it left one round clock out, and it did not say that it speaks of round clocks.
