# Independent BTFR reproduction

This is a **post-result** implementation check, not a blind pre-registered lane. It was written
after reading `empirical_btfr/RESULT.md`. It independently parses the SPARC tables, recomputes
chi-square at the reported parameters, and uses differential evolution plus a Nelder-Mead
polish rather than the first lane's L-BFGS-B.

Command:

```
python3 -B ergo_1_push/empirical_btfr_check/check_btfr.py
```

| footing | kernel | reported chi² | direct recomputation | independent optimizer |
|---|---|---:|---:|---:|
| canonical | form B | 42577.58497338652 | 42577.58497338653 | 42577.5849733872 |
| canonical | a0-line | 46923.71472515461 | 46923.71472515462 | 46923.71472520103 |
| alternative | form B | 41571.19084279622 | 41571.190842796226 | 41571.19084282477 |
| alternative | a0-line | 43911.60440725737 | 43911.60440725738 | 43911.60440734902 |

Independent parameters agree to the reported precision. `Delta` values:

```
canonical:    direct 4346.129751768094   optimizer 4346.129751813831
alternative:  direct 2340.4135644611524 optimizer 2340.4135645242495
```

The sample is independently recovered as 93 galaxies and 2062 rows. The optimizer's tiny
chi-square differences (`<1e-8`) are numerical convergence noise. This verifies the arithmetic
and optimization, not the physical adequacy of the baryonic model or error budget.
