# MBF13 DEPARTURES

2026-12-22. Departures from `CANDIDATES.md` (eb9422bd86), from the addendum (78611373ba) and from its erratum
(294aee6ebb). No frozen line was changed after the fact.

**D0 (not a departure; recorded for clarity).** The lead sent the erratum
`../FROZEN_CRITERIA_SUM_RULE_ERRATUM_2026-12-22.md` before `CANDIDATES.md` was committed, so the plan already contains
both of its readings:
- the literal line: k = B^-1/2 with B = 1.0425 / 1.0601;
- the corrected identification, flagged POST HOC: k = 1/gamma_v, i.e. B = gamma_v^2 = 1.0868 / 1.1238.

The per-R0 printout it asks for is also in the plan. So it is not an erratum received mid-lane.

**D1. The first scorer run failed its own order check K0; the check was rewritten and the run repeated.**
- The cause: K0 compared each band's `at_s` with a linear interpolation of the matching s-curve on the 1 kpc grid at
  R0 = 8.122 kpc, against a 0.05 km/s line. The interpolation differs from the sealed scalar `Vc_R0` by 0.08 km/s.
- The fix: K0 now compares the bands P2_Vc_R0, P2_V20, P5_V50 and P2_slope_15_22 with each s-curve's own sealed scalars,
  at 1e-9. They agree exactly, so the order is the one MWB1 uses.
- Because K0 failed, the first run set every door word to NOT EVALUABLE.
- Apart from the K0 line, the door words and the failed-check line, its output is identical to the final run (checked by
  diff). It is kept as `mbf13_g12_firstrun_K0.out` / `.json`.
- Nothing else was changed between the runs.

**D2. The frozen C6 / C8 formula for the Newtonian flux was a first-order expansion; the exact form was used and printed.**
- CANDIDATES wrote the far-zone Newton flux as 4 pi K (3 + 2L)/(3 sqrt(1 + L)), and the angle average as
  (3 + 2L)/(3 mu_e (1 + L)).
- The exact flux of dphi = -K/sqrt(x^2 + y^2 + z^2/(1 + L)) is 4 pi K asin(k)/k, with k = sqrt(L/(1 + L)). The script
  checks this by quadrature at five values of L (agreement better than 1e-9). The two agree to first order in L only:
  1.0486 against 1.0606 at L = 0.345.
- The printed angle average and left-behind monopole use the exact form, M_b [asin(k)/(k mu_e sqrt(1 + L)) - B].
- At the Sun's place this gives -0.146 / -0.115 M_b (canonical) and -0.173 / -0.137 M_b (alt).
- By the frozen rule C6 and C8 are printed beside the word and cannot turn it, so no word depends on this.

**D3. The Lean pair was completed in a second commit.**
- The first commit (d5db6088bf) lacked two things the plan lists:
  - the C5 linear-stress identity as a ring identity;
  - three mutant kinds (product B for a held host, A = g, the inside inequality reversed).
- They were added and both files recompiled (8fd7bbca7d): 23 theorems, EXIT 0; 6 mutants, all fail, EXIT 1.
- The plan's "wrong words" mutant is two false door statements (Brooks on alt literal, Dillamore at B = 1).

**D4. Check K4 is inside K2.** CANDIDATES lists K4 (slope bands unchanged for constant k) apart from K2. In the script
K2 also checks every slope band against the sealed value plus the log-log slope of k, which is zero for constant k. So K4
is not printed on a separate line.

**D5. The Sun-place 1/mu_e values were also run through the scorer.** CANDIDATES marked them as information. They were
run like the other B values and printed. They change no door word: the door words use B_min only.
