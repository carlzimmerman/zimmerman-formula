# RGT2 RESULT: form B-G (SFA1's Gaussian filter action at ell = 6.978 kAU), all gates, information only

**FORM B-G TALLY, each footing (canonical and alt read the same words): 6 PASSES (G1, G2, G3, G7, G12, G14) / 5 FAILS
(G0, G6, G10, G11, G13) / 2 NOT DECIDED (G15, G16) / 4 NOT GRADED FOR THIS COMPLETION (G4, G5, G8, G9). Against form
B's 10 / 5 / 2, G2 and G6 trade places (G2 FAILS -> PASSES, AT THE EDGE and POST HOC; G6 PASSES -> FAILS), and G4, G5,
G8, G9 wait on the relativistic lift (SFR1). Information only: adopts nothing, changes no gate word; form B's sheet
stays; Carl is not asked to adopt form B-G.**

Criteria: `RGT2_CRITERIA.md` (origin f62157f86e), committed alone before any script or number; not blind. kappa = 1/2,
5.41 and ell FITTED. Footings never pooled. Compare RGT1 (e86e295837): form B-T read 4 / 7 / 2 / 4.

## After SFR1 (landed on origin as babb31f6f7 while this lane was grading; a reading beside, not the graded tally)

SFR1 lifts the filter into C5 (khronon-QUMOND). Its words are G4, G5 and G9 PASSES on both footings, and G8 NOT
EVALUABLE as frozen (two controls failed), with UNSTABLE beside for every member: no ghost, but unfiltered negative
charge grows as exp(k^2 ell^2/2). Read with SFR1's words, form B-G is **9 PASSES (G1, G2, G3, G4, G5, G7, G9, G12, G14)
/ 5 FAILS / 2 NOT DECIDED / 1 NOT EVALUABLE (G8, UNSTABLE beside)** on each footing. G0a (one covariant action) is not
in SFR1's words. G0 FAILS on G0b either way.

## The squeeze, plainly

Any screen short enough to let the wide binaries through leaves the outer globular clusters unscreened. The filter's
total width is 0.048 pc (9.87 kAU). Pal 4 is about 700 times larger (r_h 23 pc), so the filter is 1 to within 7e-4
there, and Pal 4 reads PAL1's unscreened column: NEWTON PREFERRED. L* = 25 pc was long enough to screen Pal 4 and too
long for the binaries. This length passes the binaries and leaves Pal 4 unscreened. On this record G2 and G6 cannot
both pass with a single length. P4R1's justified corner (Pal 4 FORM B CONSISTENT, Delta -0.92 / -0.62) is the one
reading that would lift G6, so G6's FAILS is FRAGILE.

## Rows (canonical / alt)

| row | form B | form B-G | deciding number | beside |
|---|---|---|---|---|
| G1 Cassini (Park) | PASSES | **PASSES / PASSES** | Q2 0.262 / 0.307 x Park (0.152 / 0.177 x Hees), the action's own row; no screen function, so no S' term | - |
| G2 wide binaries | FAILS | **PASSES / PASSES** | bins chi2 12.40 / 13.11 (line 14.07); 4 populations 1.1631 / 1.2250; 16 populations 1.1670 +- 0.0049 / 1.2028 +- 0.0054 (bands 1.1614-1.1814 / 1.1917-1.2267) | **AT THE EDGE** (canonical 0.0017 above the floor on 4; alt chi2 > 13 and 0.0017 under the top), **POST HOC** (ell searched on a grid after the rows were seen), **ONE DRAW** of sixteen populations; Newton + flat offset fits the bins better (5.14) |
| G3 planets, PPN | PASSES | **PASSES / PASSES** | Saturn 0.681 / 0.832 of its line; Newtonian-limit PPN 7.3e-11 / 8.9e-11 | metric gamma, beta wait on SFR1 |
| G6 outer globulars | PASSES | **FAILS / FAILS** | Pal 4 NEWTON PREFERRED, Delta >= 15.05 / 17.04 (filter bound 7.4e-4) | FRAGILE (P4R1 corner); Pal 14 NOT EVALUABLE (TIDES) |
| G10a SPARC | PASSES | **PASSES / PASSES** | SFA1 R5 bound 7.35e-6 (line 1e-4); rms 0.0563 / 0.0558 (line 0.0660) stands | G10 parent FAILS via G10c |
| G16 MW vertical field | NOT DECIDED | **NOT DECIDED (by Carl's decision 12-07n)** | filter change at the disc <= 2.3e-7 | exact-field FAILS beside |
| G0a, G4, G5, G8, G9 | PASSES | **NOT GRADED FOR THIS COMPLETION** | graded before SFR1's result was on origin; SFR1 (babb31f6f7) reads G4, G5, G9 PASSES, G8 NOT EVALUABLE (UNSTABLE beside); see the section above | G8 beside: SFA1's non-relativistic health HEALTHY under its D2 (printed NOT HEALTHY as frozen) |
| G0 | FAILS | **FAILS** | G0b (rule 6's charge) | - |
| G7, G10, G11, G12, G13, G14, G15 | as form B | **as form B** | filter change at kpc ~(0.048 pc / kpc)^2 ~ 2e-9 | - |

GQS1's instability is about a screen function's key. This action has none (SFA1 H3a: contact speed zero), so GQS1's
line does not apply to it.

## Controls

- **C_SFA1 PASS:** this lane's re-run of SFA1's pinned code reproduces `sfa1_a1.json` at k = 108 on both footings:
  max relative difference 0 (line 1e-9), with S4_each and EXT_each identical. KR: peak 2.99 GB (line 3.5), nice 15,
  one thread.
- **C_planted_Newton FAIL as frozen** (it gates no word; see D1). At ell 1e3 kAU the chi2 reads 27.633 / 27.597
  (frozen 27.67 +- 0.05: canonical in, alt 0.073 off) and the pooled estimator reads 0.9925 / 1.0150. The frozen
  reference 1.0019 / 1.0100 was the wrong row: it is CW1's N under SFA1's pipe_K2. Canonical equals TWR1's S = 0 row
  (0.9925) exactly.
- **MUTATE PASS:** at ell 8.66 kAU the canonical four-population estimator reads 1.1306, outside the band, so G2 flips.
  Alt reads 1.1900, also outside.
- **Lean:** `RGT2.lean` exit 0 (touched-row words and both tallies); `RGT2_MUTATE.lean` exit 1.

## Limits

Post hoc length, at the edge on both footings, one sixteen-population draw. Non-relativistic only. ell is fitted and
the kernel is chosen. Rows carried from form B were not re-run (only bounded). G12's LEVEL margin was not re-run.

Files: `rgt2_sfa1.py` (+ `.out` / `.json`; `--d1` -> `rgt2_sfa1_d1.*`), `rgt2_grade.py` (+ `.out` / `.json`),
`RGT2.lean`, `RGT2_MUTATE.lean`, `*_lean.out`, `DEPARTURES.md`. Run logs are git-ignored.

kappa = 1/2, 5.41 and ell FITTED. Information only. Changes no gate word. Adopts nothing.
