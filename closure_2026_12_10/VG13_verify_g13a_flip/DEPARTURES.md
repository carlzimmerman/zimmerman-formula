# VG13 departures (append-only; each written before the run that uses it)

All three were written after the first full run of `vg13.py` (exit 0, 74 s) and before the second run. Numbers seen
in the first run: everything printed in its log (K2, K0, routes, K1, floor counts, MUTATE, feasibility, side keys,
words). None of the departures changes a frozen line, route, statistic or word rule.

## D1. K2's own-projection tolerance missed at 3000 nodes: grid raised to 8000 nodes

First run: `K2_own_matches_analytic` read 1.7e-4 against the frozen 1e-4 (bin 5: -0.6608 vs -0.6610 Msun/pc^2). The
trapezoid error near the shell edges' square-root kinks scales as h^1.5. The own grid is raised from 3000 to 8000 log
nodes (256 phi nodes unchanged). The deciding route's Z moved by < 1e-3 in the first run's convergence check
(`K2_own_mis_converged` 1.5e-4 relative against 8000 nodes / 1024 phi). If K2 still misses at 8000 nodes the miss is
reported, not hidden.

## D2. K1's "exact" row cannot be reproduced by a correct analytic shell: a K1b replica of G13A_CONV's formula is added

First run: my analytic shell (`own_exact`) reads +2.004670 / +1.949916, not G13A_CONV's +1.812360 / +1.801646, while
my floor and signed routes reproduce G13A_CONV to 1.6e-5. Reading `g13aconv.py`'s `shell_dsig`: for r1 < R <= r2 its
`cum(R)` is `C/3 (r2^3 - (r2^2 - R^2)^1.5)`, which omits `- C/3 r1^3` (the hollow centre). A brute-force numerical
integral (scratch check) agrees with the formula that keeps the term. K1's exact row is therefore restated as **K1b**:
a replica of G13A_CONV's formula with the term omitted must reproduce +1.812 / +1.802 to 0.002 (this identifies the
bug), and the correct formula must agree with my numerical own projection at d = 0 to 1e-3 in Z. The frozen K1 rows
for `own_exact` stay in the log as FAIL with this reason.

## D3. Feasibility: the C3 continuation read the float-noise tail; and the mean density's redshift is stated

First run: C3 (r^-2 continuation) printed values identical to C0. Cause: the last "positive" density of the cut S1
profile was float noise in the cumulative mass beyond 3 Mpc, so the continuation began at 30 Mpc. Fixed: the
continuation starts at the last radius where the density exceeds 1e-6 of its maximum (the same threshold G13A_CONV
uses). Second, JLS1's frozen text reads "the mean cold density 5.41 rho_b(z)"; the criteria print both z = 0 and the
cluster z. The verdict line is reported for both; the deciding one is JLS1's wording, rho_b at the cluster z
(physical radii). In the first run both C0 readings were below A_dec (0.052 and 0.175), so this choice does not
change the word.

## D4. Floor diagnostics at A = 0 made explicit

First run printed "positive -> floor inert at A = 0" next to a negative minimum (-2.4 Msun/pc^2) of the S1 DeltaSigma
on the RF grid; that label was a hard-coded string and wrong. The second run locates the negative samples (radius,
cluster offset) and measures what the floor does to S1 and to an NFW at the eight graded bins and in the OUTER and
MID band sums, so the statement "the floor does / does not touch the record's own A = 0 word" rests on a number.

## D5. INNER band added to the A = 0 floor diagnostic (written after run 2, before run 3)

Run 2 showed the floor changes the S1 template by up to 100 % at bins 0-1 for some miscentred clusters (signed DS < 0
for R below the offset). The A = 0 diagnostic now also prints the INNER band sum (bins 0-2) on M3 and on all
clusters, so the erratum can state the floor's reach on the record's own inner keys. Nothing else changes; run 3
must reproduce run 2's deciding numbers exactly.
