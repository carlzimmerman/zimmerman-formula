# AGENTS_2026_12_19_D7_CLUSTER — D7 (cluster sign reversal), data test

**Status: D7 stays OPEN — named datum, not in hand.** The record's 153 baseline galaxies
contain exactly one dense-environment sample (UMa, n = 26) and zero members of Virgo, Fornax
or A1367. The UMa slope reproduces the record row (`-0.0832 +- 0.0584`, i.e. `-1.42 sigma`),
which is a `-3.48 sigma` *difference* from the field slope but is not a 3-sigma reversal.

Information only; adopts nothing; moves no gate word. No existing file is touched.

## Files

| file | what it is |
|---|---|
| `d7_membership.py` | builds `d7_membership.csv` from the SPARC master + published catalogues (Tully 1988 groups, VCC, FCC, NED); per-row source string |
| `d7_membership.csv` | 153 rows: `name, fD, D_Mpc, Q, logSBeff, env_class, t88_group, note, source` |
| `d7_slopes.py` | form-B `a0_eff` per galaxy, slope vs `log SBeff` per environment, bootstraps, contrasts, power numbers |
| `d7_results.json` | every number the memo quotes |
| `d7_pergalaxy.csv` | 153 rows: `name, env_class, Q, log10_SBeff, log10_a0eff, a0_eff_m_s2` |
| `D7_memo.md` | the memo: census, slopes, robustness, 2026 literature, verdict |

## Reproduce

```sh
cd deepseek_push/AGENTS_2026_12_19_D7_CLUSTER
python3 d7_membership.py     # -> d7_membership.csv
python3 d7_slopes.py         # -> d7_results.json, d7_pergalaxy.csv + printed table
```

Requires only numpy (no scipy, no network — the catalogue columns are baked into
`d7_membership.csv` and the script).

## Headline numbers

```
all 153                      +0.1312 +- 0.0345   (+3.80 sigma)   [record: +0.1312 +- 0.0345]
UMa (f_D=4, n=26)            -0.0832 +- 0.0584   (-1.42 sigma)   [record: -0.083 +- 0.059]
UMa, Q=1 (n=14)              -0.1518 +- 0.0689   (-2.20 sigma)
Virgo / Fornax / A1367         n = 0 / 0 / 0      not computable (1 A1367-region outskirt, 1 Coma outskirt)
field (n=64)                 +0.1822 +- 0.0560   (+3.25 sigma)
UMa complex (31, mixed D)    +0.0353 +- 0.0711   (+0.50 sigma)   <- reversal does NOT survive widening
UMa - non-UMa                -0.2450 +- 0.0704   (-3.48 sigma)
UMa level offset, fixed sl.  -0.0612 +- 0.0708 dex (-0.86 sigma)
n needed for a 3-sigma reversal, at UMa's slope and scatter:  ~115
```

## Method / provenance

* Estimator identical to R1/R3: `a0_eff/a0 = y R nu (R nu - 1)` with `y = gbar/a0`,
  `R = gobs/g_B`, `nu = (1+sqrt(1+4/y))/2`. Footing-blind by construction (max relative
  difference between footings: `4.8e-7`), so nothing is pooled.
* Membership: `f_D = 4` in SPARC Table 1 (Lelli+2016 note 2) for UMa; Tully 1988 group ids
  (VizieR VII/145) for groups; VCC (Binggeli+1985) and FCC (Ferguson 1989) for Virgo/Fornax;
  NED cz for the two cluster-outskirt objects.
* Cluster centres used for the projection column: M87 (Virgo), NGC 1399 (Fornax),
  A1367, NGC 4874 (Coma), UMa.
