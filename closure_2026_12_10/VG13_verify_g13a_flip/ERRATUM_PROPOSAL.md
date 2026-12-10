# VG13 erratum proposal (for Carl's decision; nothing here is adopted)

2026-12-10. A proposal only. It changes no gate word and no committed record file. Every number is from
`vg13.json` (see `RESULT.md`).

## E1. The record's `at_bins` floor (F1 `f1_cluster_cores.py`, copied into K1, M2, X70, X73 and other kernels)

**Defect.** `at_bins(ds) = exp(interp(log RC, log RF, log(max(ds, 1e-30))))` replaces any negative DeltaSigma
sample with 1e-30 before a log interpolation. DeltaSigma is a signed quantity. It is negative wherever the
azimuthally averaged Sigma rises with R:
- inside a shell;
- inside a compensating deficit;
- inside the offset radius of a miscentred profile.

**Proposed text.** "For any model DeltaSigma that can change sign (compensated, shell-like or miscentred profiles),
the bin value is read by signed linear interpolation in log R, `interp(log RC, log RF, ds)`, or by direct evaluation
at RC. The log-floored form is valid only where DeltaSigma > 0 at every RF sample bracketing RC."

**Effect on the record.** None on any word:
- the S1 template's OUTER / MID / INNER band sums move by -2.3e-4 / -9e-5 / +2e-4, at most about 0.002 in Z;
- G13a stays +4.41 / +4.07;
- measured data were never floored.

**Effect on counterfactuals.** Lanes that grade compensated responses through `at_bins` under-read the outer
response by about 2.5 % (JLS1 (e2), MULTICOMB, G11R2, G13A_CONV), which moves Z_out by about +0.05. Signed
re-reads of those lanes are information, not record words.

## E2. G13A_CONV (deepseek_push) analytic shell

`g13aconv.py` `shell_dsig`: for r1 < R <= r2 the cumulative projected mass must read
`C/3 [(r2^3 - (r2^2 - R^2)^1.5) - r1^3]`. The code omits `- r1^3`. Its deciding "exact" row (+1.812 / +1.802) is
therefore wrong; the correct analytic shell reads +2.005 / +1.950. LANDING_2026_12_10 section 1 inherits the error.

## E3. G11R2 / G13A_CONV feasibility

- JLS1's frozen cluster budget is S1's cold density plus 5.41 rho_b(z). G11R2 and G13A_CONV use rho_b at z = 0.
- The S1 cut is at 3 Mpc, not at 3 R500.
- The r^-2 continuation is not the stored profile's own tail (r^-3 beyond 2.2 R500) and not the record's uncut tail
  (GC2 2.78).

Under the frozen rule A_max = 0.175, so A = 0.39 / 0.35 is infeasible.

## E4. The card

LANDING_2026_12_10's "adoption" and 11/4/2 are not on record as a decision. The latest dated tally (Carl's decision
2026-12-10) is form B 10 PASSES / 4 FAILS (G2, G10c, G11a, G13a) / 2 NOT DECIDED / 1 NO-GO. VG13 finds no reason to
change it:
- with the signed definition and the claimed A, G13a canonical reads +2.009;
- A could be re-tuned to 0.391 / 0.344 to sit on the line, but that is a fit with no margin;
- that A is infeasible under the frozen cold budget;
- G-MID-T3 moves further outside the line.

**For Carl's decision:** adopt E1 as a grader erratum that changes no word, or leave the record as it is.
