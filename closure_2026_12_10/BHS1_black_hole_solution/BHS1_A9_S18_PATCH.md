# BHS1 A9 — proposed patch for DRV1 row S18 (NOT APPLIED; DRV1 owns its files)

Append to S18's reason, after the A8 locator text:

> **Chart domain (BHS1 A9):** extended through the horizon.
> - The A5-A8 chain is re-proved in Lean on UH = {r > 0, f < 1}, off the axis, in `BHS1/H/*.lean`. This covers
>   `sds_einstein`, `stealth_covariant`, the A6 variations and `stealth_action_stationary`.
> - A5-A8's 0 < f sat only in the domain definition, and no proof read it.
> - UH contains the black-hole horizon f = 0 and the interior f < 0, down to r -> 0 (r = 0 excluded). For Lam > 0
>   it also contains the cosmological horizon and the region beyond it.
> - f = 1, where the PG shift vanishes, is the only excluded level. It occurs only where 2M/r + Lam r^2/3 = 0.
> - The clock: Q = 1 and n.n = -1 at every chart point, and g_TT = -f.
>   - s = +1: the clock falls inward, with n^r < -1 inside.
>   - s = -1: the time reverse.
>   - One chart covers one branch of each horizon.
> - The cited premise is unchanged: `HilbertIntegrated`, Carroll gr-qc/9712019v1 (4.66).
> - Checks: 32/32 standard axioms, zero sorry; the MUTATE twin fails; K0 sympy holds at f = 0 and f < 0 points for
>   both s.

Word for DRV1 to weigh: S18 EXTENDED THROUGH THE HORIZON (modulo Carroll 4.66).

Counts: this patch changes no count. S18's status word is DRV1's to set.
