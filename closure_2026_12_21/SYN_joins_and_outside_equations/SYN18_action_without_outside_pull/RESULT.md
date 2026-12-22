# SYN18 RESULT: an action with no outside pull built in can be written, and it FAILS on the pull toward the Milky Way's own disc

| | canonical | alt |
|---|---|---|
| **Word by the frozen rules** | **NO ACTION** (R2 misses its line) | **NO ACTION** (R2 misses its line) |
| **Word after the fact** (R2b and R9 for R2, DEPARTURES D1) | **ACTION FOUND (AT REST), FAILS A ROW: R5, the vertical pull** | the same |
| R5, pull toward the plane 1.1 kpc above the Sun; measured 66.4 +- 2.2 | 80.8 at best, **6.5 errors** too strong | 86.4 at best, **9.1 errors** |

2026-12-22. Information only; adopts nothing; moves no gate word. Rules `../FROZEN_CRITERIA_SYN18.md` (c284db1160, alone, first). kappa = 1/2, 5.41 and L* FITTED. Footings graded apart, never pooled. Blind repeat: agrees.

## In plain words

Form B's rules say a galaxy's law takes no notice of an even pull from outside. Its action does take notice, and real discs are against that (SYN15). So: is there an action that contains the rule?

**Yes, on paper.** Split the pull into sizes, let the law act on each size by itself, and add the sizes up. An even pull has no size, so it drops out. One mass on its own still gives the galaxy law exactly, bodies fall as they should, forces balance, and nothing new is fitted. It passes the rotation curves (narrowly), the star clusters, the dwarfs and the planets.

**The Milky Way says no.** The thin layer of stars and gas around the Sun sits in the Galaxy's own strong sideways pull. This law cannot tell that pull from a neighbour's, drops it as well, and treats the layer as if it were alone in space. Then the pull toward the disc comes out far too strong: 81 to 100 against a measured 66.4 (canonical).

**What is learned.** The law must *not* feel a neighbour's pull, and the layer at the Sun *must* feel its own galaxy's. Distance and size alone do not tell those two apart in any version tried. Form B's rules do it by reading each galaxy as one whole object. So the missing action needs something that marks out a bound object, not a filter on sizes.

## The law

g_l is the pull with all sizes but l filtered out: g_l = P_l grad(phi), filter sqrt2 (kl)^2 exp(-(kl)^2/2), which kills an even pull and an even tide.

- **Form A** (one potential): div{ grad phi - sum over l >= L* of P_l[(1 - mu_s(|g_l|/a0)) g_l] } = 4 pi G rho. It comes from an energy that is strictly convex (R1), so its rest state is unique.
- **Form Q** (quasi-linear): the same with nu_s acting on Newton's filtered pull.
- mu_s and nu_s are fixed completely by asking for g^2/(a0 + g) = g_N around one point mass. No new number. **The filter's shape is a choice.** Sizes below L* carry no law; that takes the place of form B's stiffness.

## Row by row

| row | canonical | alt |
|---|---|---|
| R1 one point mass gives the law; form A convex | PASS (3.6e-5 Q, 4.4e-4 A; line 2e-3) | the same |
| **R2 no outside pull** (line: 1 per cent from ten body sizes on) | **MISSES**: 7.2 per cent at 10, 1.1 at 30, 0.13 at 100 | the same |
| R2b, after the fact: the change dies with distance | PASS, narrowly (steepness 1.504 to 1.76; line 1.5) | the same |
| R3 forces, free fall, balance | PASS (within 0.04 per cent of the two-body formula; test-body fall within 0.7) | the same |
| R4 rotation curves, G10a's grader | PASS **[FRAGILE]**: rms 0.0615, line 0.0660 | PASS **[FRAGILE]**: 0.0621, line 0.0658 |
| **R5 vertical pull at the Sun** | **EXCLUDED**: 80.8, 84.8, 96.3, 100.1 on the four rows | **EXCLUDED**: 86.4, 90.5, 102.5, 106.2 |
| R6 star clusters, least L* | PASS: 51 pc (Q), 31 pc (A); line 90 | PASS: 55 pc (Q), 32 pc (A) |
| R7 dwarfs, no class worse than in SYN17 | PASS (three classes fail high, as before) | PASS (the same) |
| R8 planets | PASS: stretch below 8e-28 per s^2, line 5.2e-27 | PASS: below 9.1e-28 |
| R9 host's own field at a tenth of its distance | 0.035 of the full effect (line 0.1) | the same |

R2 is not an outside pull. An outside pull changes a body by 77 to 90 per cent at *every* distance; here the change falls off with distance, because two neighbours share the largest sizes. The line was badly set by me and stays missed.

## The row that decides (R5)

- **The number is firm.** The blind repeat gets the extra pull above a plain disc as 37.50 / 42.39 against 37.54 / 42.44 here. With the law switched off the program returns Newton's pull to 0.3 per cent.
- **The filter does not matter.** The second filter gives 83.7 / 89.6 at best. Close to the plane the disc acts as a wide flat sheet; the law for such a sheet alone gives 83.9 / 89.9. Eight filter shapes give 0.94 to 1.02 of a sheet's extra pull (`syn18_sheet.out`, after the fact). The Sun allows at most 0.77.
- **A sibling lane has the same trouble.** BLW (`closure_2026_12_22/BLW_window_law`, in progress elsewhere) lets the law act on the mass inside balls of every size. By hand its sheet value is pi/(2 sqrt2) = 1.11, and its own table prints 85.1 / 91.4 on the same lightest row. That is its number, not graded here.
- **It rests on how much ordinary matter lies near the Sun.** The lightest row has 44.3 Msun/pc^2. Canonical would come within 3 errors at about 38, alt at about 34 (`syn18_column.out`, after the fact). The count the record uses is 47.1 +- 3.4 (McKee and others 2015).
- **The action's own field has a milder form of the same trouble**: 2.0 / 3.9 errors at its nearest row (RKZ2). The round reading of form B's rules passes (0.0 / 0.0).
- This is an argument for this family of laws, not a proof for every possible one.

## Also against it (no vote)

On SHO39's discs with real beams (111 clean galaxies, 1,960 points) this law fits **worse** than the plain round relation by 145 in 2 ln L (3.5 errors) and worse than the action's own field by 56 (4.0 errors). Freed, the size of its disc effect comes out -0.01 +- 0.13, where the law needs 1. With all 114 galaxies it is still worse, by 106 (1.9 errors) and 69 (3.9 errors).

## Notes on theory, not votes

**T1, why it has to be non-local** (hand proof, algebra checked in `syn18_T1.py`). Take any local law with second-order equations that does not notice an even pull. Around one mass it involves only p = phi'/r and r p', so all masses share one curve p(r/r0). Newton close in then forces a flat speed with V^2 ~ M^(2/3). The galaxy law needs V^2 ~ M^(1/2). So no such law exists, and the filter over sizes is one way round it.

**T2, the relativistic form** (a sketch). In form B's action put one polarisation per size in place of the single one, each coupled to the filtered acceleration of the clock on its own time slices, and let sizes start at L* in place of the stiffness. The even background has no gradient, so expansion is untouched. **Not shown:** health in time, moving bodies, rules 5 and 6, growth of structure, lensing beyond leading order. With R5 failed there is no reason to work these out.

**Prior art.** Five searches found no published action of this kind. Milgrom's GQUMOND (arXiv:2305.01589) is the nearest and, as read, keeps the outside pull. BLW7 reports known mathematics close to its own version. So: not found, never "new".

## Checks

- Blind repeat (`repeat/`, a separate program that did not open this one): both law functions, 18 disc points, six cases of R2, three of R3 and R5's number, all within 0.8 per cent (line 3), `syn18_compare.out`. **Not repeated blind:** R4, R6, R7 and form A's disc runs.
- MUTATE (the law read at one point) fails R2 as it must, by 100 per cent.
- G10a's grader returns its stored rms for the action's own field. Finer grids move R5 by 0.1 per cent, R6's speeds by at most 0.4, form A by 0.1.
- Forms A and Q differ by at most 0.013 dex on ideal discs (line 0.03), so R4 was not repeated for form A.
- The second filter keeps R4's word: rms 0.0626 / 0.0638 (PASS, still within 10 per cent of the line). It also keeps R5's.
- R6 and R7 were not run with the second filter, so their words are for the frozen filter only.
