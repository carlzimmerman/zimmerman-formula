**The black hole of row S18 is now proved in Lean to solve the action's equations on all of space but the centre, in one
theorem with no cited premise. The row can close only if the falling clock is taken as given; the equations do not force
it.**

**The word: PART DONE, by the letter.** All ten statements P1 to P10 and `row_S18` are proved exactly as frozen, both twins
are proved false, all four altered files are refused. The criteria also ask that every earlier lane compile again from
source, and one does not: the main file of QW5_S18_PHI, an unfinished lane, gives errors. Nothing here uses that file.

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No data enter. The
row's word belongs to the spine's own lane (DRV1); proposed text is in `OPR2_SPINE_PATCH.md`.

## In plain words

The theory's action has a black hole solution: Einstein's own hole, with the theory's clock falling through it freely.
Row S18 of the derivation spine says so but was never closed. Reading every lane that worked on it, three things were
missing that nobody had listed:

1. **The poles.** Every earlier proof used the angles theta and phi and left out the line where sin(theta) = 0. A round
   hole should be a solution on the whole sphere.
2. **The theory's own function W.** The earlier proofs ask for a W that is continuous everywhere. The W written in the
   action blows up where the acceleration reaches a0, so those proofs did not cover the theory itself, only a stand-in.
3. **"Is".** The row says the solution IS this hole. The earlier proofs show that the hole is a solution, not that the
   equations leave no other choice.

This lane proves the first two in Lean in full, and the third in a narrow form. It puts the row in one theorem,
`OPR2.row_S18`, with no cited premise:

- On one map (ordinary x, y, z with the falling clock's time) that holds **all of space but the centre**, for M > 0 and
  Lambda >= 0, the total action does not change to first order under any smooth local change of the metric, the clock, P
  and lambda. Poles, horizons and the inside of the hole are in it.
- It holds for the action's own W and raw stiffness F, and for any others that are continuous near 0 with
  W(0) = W'(0) = F(0) = 0.
- With the clock kept on Painleve-Gullstrand time, **only** v^2 = 2M/r + Lambda r^2/3 works. No other smooth static flow
  does.
- No universal horizon. Light circles only at r = 3M. For Lambda = 0 the shadow edge is 3 sqrt 3 M, read off the
  metric's own light rays.
- The set of changes tried is not empty at any point, a point on the axis at the horizon included.

Two altered versions are proved **false**: the wrong Lambda in the action, and a clock running at twice the rate. Four
altered files are refused by Lean; the same four, unaltered, compile.

**One finding against a loose reading of the row.** The clock is not forced. `OPR2.clock_not_forced` proves that on the
same hole there is, for every E >= 1, another static clock E T + h(r), smooth through the horizon, that is stationary
too. So "the solution is this hole with this clock" is true only with the clock given. BHS1 had this by hand (its D7).

## The checklist, item by item

Every theorem named below was compiled from source on 22 December with exit code 0 and rests only on propext,
Classical.choice and Quot.sound; see `opr2_build.txt` and `opr2_axioms.txt`. Eight modules further down the import list
were taken compiled from lane OPR3 (`DEPARTURES.md`, 2). "Class" says whether the set of variations holds something other than zero.

| item | settled by | class | scope | still missing |
|---|---|---|---|---|
| 1 Hilbert's variation as a theorem, not a citation | `HIL1.hilbert_variation` (HIL1_Main); with matter `FEQ1.field_equations` | smooth, not empty (`variation_nontrivial`, `mvar_nontrivial`) | any smooth background | nothing |
| 2 the action stationary on a class that is not only zero | BHS1's class holds only zero (`HIL1.varOK_trivial`, `NVA1`'s `varOKH_trivial`). Repaired: `HIL1.total_action_stationary`, `BHW1.wide_total_stationary`, `QW4S18.total_stationary_pg`; now `OPR2.hole_stationary` | not empty, horizon and axis included (`OPR2.class_not_empty`) | the earlier ones: off the axis, W continuous everywhere. OPR2: all of r > 0, f < 1, W continuous near 0 | nothing |
| 3 through the bifurcation sphere, Lambda = 0 | this clock cannot reach it: `BHS1H.A10.no_limit_Tp`, `no_limit_Tm`, `QW4S18.bifurcation_excluded_from_pg_scope`; no unit-rate static clock there: `QW4B7`'s `no_unit_rate_clock`, `static_clock_gradient_zero` | not a variation statement | the exclusion only | the Novikov clock and its field equations through the sphere (on paper only) |
| 4 the same for Lambda > 0 | horizons and surface gravities: `QW5B7L.exists_two_roots`, `xi_zero_iff`, `no_unit_rate_clock` | not a variation statement | the static facts only | the extension itself |
| 5a the axis | `OPR2.cartesian_hole`, `chart_is_all_but_centre`, `hole_stationary` | not empty on the axis | whole spheres | nothing |
| 5b r = 0 | outside every chart (`QW4S18.origin_not_in_pgChart`, `chart_is_all_but_centre`) | | an exclusion | nothing can be proved there: it is the singularity |
| 6 clocks that are not static | nothing | | | all of it |

**A file not to cite:** `QW5S18PHI.lean` (theorem `stealth_action_stationary_pg`) does not compile. The lane was cut off
before it was built, and its lemmas ask for analytic functions where its class gives smooth ones. Its second file, with
the witness, compiles.

## Does the row as written need items 3 to 6?

**Narrow reading: no.** The row's sentence fixes the configuration: static, spherical, vacuum, "with the clock on
Painleve-Gullstrand time (Q = 1, A = 0, P = 0, charge 0)". Item 6 is about clocks that are not static. Items 3 and 4 are
about a different clock, because this one has no limit at the bifurcation sphere (proved). r = 0 belongs to no solution.
Rule A9 asks that every hypothesis be a named postulate or a stated scope that is the whole of the step's use. The
clause after "vacuum solution" is such a scope, in the row's own words. The axis is **not** extra: the row says spherical.

**Wide reading: yes.** Checklist A22 lists them, and the row's cell itself says "Open items: a static hole inside a law
zone ...; non-static clocks untested". If "the static vacuum solution" is meant as the whole extended space, or as every
clock the action allows, the row is not shown, and with the clocks of `clock_not_forced` it is false as a uniqueness claim.

**This lane finds the narrow reading right**, on three conditions: the clock is written as an input; "is" is read as "among
radial flows on this clock", since uniqueness among all static spherical metrics is not proved; and the clause "EHT
CONSISTENT, PROVISIONAL bounds" leaves the graded text, since no proof can carry a comparison with an image. On that
reading nothing is left to prove. The checklist's items 3, 4 and 6 are then questions of their own. DRV1 decides.

## What stays open

- The extension through the bifurcation sphere with another clock, for Lambda = 0 and Lambda > 0 (items 3, 4).
- Clocks that are not static (item 6), and which clock nature would pick among the stationary ones.
- A static hole inside a law zone (the row's cell: no regular solution known).
- Stability of the hole. Nothing here speaks to it.
- Whether the action has other static holes with A not zero, P not zero or a flow that is not radial.

## Weak points

- **The converse is narrow.** It is shown among flows v(r) on a flat space with this clock, not among all static
  spherical metrics (no free lapse, no free spatial curvature), and on the angular chart.
- W and F may be anything smooth enough near 0, so the hole does not test the law: at P = 0 the law's own part of the
  action is silent. This is Einstein's hole in the theory, not a prediction that differs from Einstein's.
- "Stationary" means the first-order change of the action difference is zero for variations with compact support inside
  the chart. Boundary terms at infinity, at r = 0 and at the cosmological horizon are not treated.
- The shadow statement says that an inward ray never meets a turning point exactly when b < 3 sqrt 3 M (Lambda = 0). It
  does not solve the ray's path.
- No second reader has checked the Lean statements against the action. The definitions are those of BHS1, HIL1 and FEQ1.
- The criteria were not blind: the seven lanes had been read first. The statements were fixed before the proofs and did
  not change (`DEPARTURES.md`).

## Files

`FROZEN_CRITERIA.md` (committed alone, 04f72f0eff), `OPR2_Statement.lean` (the statements), `OPR2_Flow.lean` (curvature of
a falling flat space), `OPR2_Local.lean` (field equations for the action's own W; unit-rate clocks), `OPR2_Cart.lean` (the
missing piece), `OPR2_Orbits.lean` (converse, light), `OPR2_Main.lean` (capstone, false twins), `OPR2_Clock.lean` (other
clocks), `twins/`, `build_opr2.py`, `opr2_need.txt`, `opr2_build.txt`, `opr2_axioms.txt`, `DEPARTURES.md`,
`OPR2_SPINE_PATCH.md`.
