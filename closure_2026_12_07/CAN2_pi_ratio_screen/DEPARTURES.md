# CAN2 departures

## D1 (PRE-RESULT, an arithmetic slip in a definition; committed alone before any script or number)

Section 4b of the frozen criteria defines theta_eff(k) = 2 < sin^2 s(L* k |tan(k x)|) > and says it tends to 2 at
L* k >> 1. Those two statements disagree: with s -> 1 the average < sin^2 > is 1/2, so the written formula tends to 1.

The intent stated in the same paragraph is "theta = 2 s, plane-wave averaged", measured against disp's theta = 1
(form B's F = Pi^2/2). For dP = eps cos(k x), the averaged energy is gamma_L eps^2 k^2 < sin^2 s > for the candidate
and gamma_L eps^2 k^2 < sin^2 > / 2 = gamma_L eps^2 k^2 / 4 at theta = 1. So the consistent definition is

    theta_eff(k) = 4 < sin^2(phi) s(L* k |tan(phi)|) >,   phi uniform on a period,

which tends to 2 at L* k >> 1 (the criteria's limit, and theta = 2 s at s = 1).

The 4b word is a sign test (omega^2 < 0 where form B has omega^2 >= 0) and a bounded / unbounded test. A positive
factor of 2 in theta changes neither, only the printed rate. No line, threshold or word definition moves.

## D2 (POST-RESULT, the symbolic MUTATE twin only; no word of the lane changes)

**What happened.** After the primary symbolic and numeric runs had printed every word, the first symbolic MUTATE run
crashed in item 7 (`NotImplementedError` inside sympy's `series`). Its output is kept, with paths shortened, as
`can2_symbolic_MUTATE_run1_defect.out`. The crash came from the mutated tidal-norm term: `christ` inverted the metric
with `gm.inv()`, which sympy could not expand in eps.

**The fix (code only):**
- `christ` now takes the exact inverse already built for the wave (`gmi`);
- `second_order` falls back to Taylor coefficients by differentiation where sympy's `series` refuses.

Neither path is reached by the primary (unmutated) run. That run was re-executed with the final code, and its `.out`
is identical to the first run's apart from the timing line.

**Result of the fixed twin:** the mutated principal coefficient is nonzero for both polarizations (7a FAILS), 7b also
fails, item 7 flips to FAILS LOCALLY, exit 1, as the criteria require. A crash is not a word flip, so the twin had to be
fixed and re-run.
