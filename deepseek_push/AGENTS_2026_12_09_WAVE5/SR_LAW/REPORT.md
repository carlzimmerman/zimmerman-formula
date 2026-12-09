# SR_LAW (2026-12-09): no compact function of the recorded features reconciles the 105 with SPARC

**Lane word: NO-GO (canonical), NO-GO (alt) — over the stated grammar.**

The grammar is finite and pre-registered (section 3): operators `+ - * /`, unary `square exp log`
(plus `sigmoid` in one diagnostic run), `maxsize <= 25`, `<= 4` fitted constants, six features on
record for **both** samples, PySR with L1 (and one L2) loss, seven fits over three hold-out splits
and both footings, 114 printed expressions of which 111 are valid on the data.

**The answer in one line.** The grammar has no trouble finding functions that separate the 105
from SPARC (80 of 111 reach the brief's test AUC >= 0.80; 71 put the 105 median past the -0.10
line), and 25 of them keep all four graded SPARC medians inside their record CIs — but **not one**
keeps G10a. The cheapest correction that reaches the line injects **0.0787 dex** of rms into SPARC
against the **0.0344** the quadrature budget allows; the cheapest correction anywhere injects
**0.0695** (2.02x the budget), and it is a zero-constant expression that collapses under a change of
the velocity unit (section 7a). Under the direct reading of G10a, the best corrected SPARC rms is
**0.0951** against the 0.0660 line. **The 105 are separable; they are not separable for free.**

TEST lane. Adopts nothing. Changes no gate word. **G10c remains FAILS / FAILS.** kappa = 1/2 and
5.41 FITTED; not theory closed. Footings canonical / alt, never pooled. No download; every input is
a committed lane read-only.

Run (in this order, all deterministic):

```
python3 -B srdata.py            # the per-object table and the baselines
python3 -B sr_budget.py         # the rms budget and the single-key interval frontier
python3 -B sr_ceiling.py        # the grammar-independent ceiling of the feature set
python3 -B sr_law_fit.py --run r1   # ... r2 ... r7  (7 PySR fits, ~2-3 min each)
python3 -B sr_law_eval.py       # grade every expression, write front_all.csv
python3 -B sr_detail.py --all   # the detail sheet for each run's best admissible expression
python3 -B sr_numbers.py        # assemble numbers.json and best50.csv
python3 -B sr_law_checks.py     # K1-K9
python3 -B sr_law_checks.py --mutate
```

Files: `srdata.py` (table), `sr_law_fit.py` (PySR), `sr_law_eval.py` (acceptance), `sr_budget.py`,
`sr_ceiling.py`, `sr_detail.py`, `sr_numbers.py`, `sr_law_checks.py`; outputs `numbers.json`,
`front_all.csv`, `best50.csv`, `best50.md`, `budget.txt/json`, `ceiling.json`, `checks.txt`,
`checks_MUTATE.txt`, `front_<run>.csv`, `fit_<run>.json`, `mask_<run>.npy`, `detail_<run>.txt`.

---

## 0. The answer in one table

| criterion | what it asks | how many of 111 valid expressions pass |
|---|---|---|
| A1 | hold-out test AUC >= 0.80, "is a 105" vs SPARC faint (raw orientation) | **80** |
| A2 | median separation >= 0.50 dex (of the 0.647) | **40** |
| A3 | SPARC faint median after correction inside its record CI | **36** |
| A3b | *all four* graded SPARC medians inside their CIs (reported, not in the brief) | **26** |
| A4 | G10a: sqrt(0.0563^2 + rms_add^2) <= 0.0660 | **0** |
| A5 | <= 4 fitted constants | **90** |
| A6 | no transition narrower than 0.20 dex | **104** |
| A7 | *the 105 median reaches the -0.10 line* (reported, not in the brief) | **71** |
| **all of A1-A6** | the brief's acceptance | **0** |
| **all of A1-A7** | plus the G10c statement | **0** |

25 expressions pass A1 + A2 + A3 + A3b simultaneously: the medians of both samples can be put
where they are wanted. The cheapest of those 25 still injects **0.0941 dex** of rms into SPARC
(g10a 0.1097). **A4 is the wall, and it is not close.**

---

## 1. The table, and the baselines it reproduces

Per object: `Delta = log10(g_obs) - log10(g_bar nu(g_bar/a0))`, one row per object. The 105 rows
are HIW1's committed per-row `D_B_can_central` / `D_N_central` (`hiw1_table.csv`), i.e. exactly the
chain G10c graded; the SPARC rows are `keydata.py`'s `load_sparc()` + `sparc_row_pred()` imported
verbatim (outer three tabulated radii, Q < 3, i >= 30 deg).

| chain | canonical | alt | record |
|---|---|---|---|
| 105 HUDs (row by row) | **-0.6466** | **-0.6862** | -0.647 / -0.686 |
| SPARC all (n 153) | **-0.0031** | -0.0404 | -0.003 |
| SPARC i >= 60 (n 87) | +0.0171 | -0.0183 | +0.017 |
| SPARC i >= 60 & faint quartile (n 17) | **-0.0685** | -0.1057 | -0.068 |
| SPARC i >= 60 & gas-rich (n 31) | +0.0171 | -0.0192 | +0.017 |
| SPARC i >= 60 & gas-rich & faint (n 23) | -0.0131 | -0.0504 | -0.013 |

Every number in that table is reproduced by `srdata.py` from the committed loaders; the record
values are G10C_KEY's / G10C_BIAS's. The cross-check against keydata's simpler point-mass chain is
reported too: its median is -0.6982 against HIW1's -0.6466, with a maximum row difference of 0.452
dex, which is why the **HIW1 row** is the response and the loader is only a cross-check.

Two statistics that matter below and are **not** the same number:

* the rms of `Delta` over the 153 SPARC rows on this chain is **0.1399** (canonical);
* G10a's graded SPARC rms is **0.0563** against a **0.0660** line.

G10C_KEY already recorded that these are different statistics. The acceptance is written against
the graded one, so the budget for a correction is the quadrature one:
`sqrt(0.0660^2 - 0.0563^2) = 0.0344 dex`. The direct rms of the corrected `Delta` over the 153
rows is also reported for every expression, so a reader who rejects the quadrature reading can
still read the answer (section 4).

---

## 2. The features: what is on record, and what the brief asks for that is not

The brief lists `log10 g_bar, log10 Sigma_b, log10 j_b, f_gas, log10 M_b, log10 R, log10 sigma_v
if on record, log10 sSFR/age/colour if on record, environment/companions if on record`. Checked
against the committed catalogues:

| feature | on record for the 105? | on record for SPARC? | used |
|---|---|---|---|
| log10 g_bar | yes (UDP1/HIW1 point-mass field at 3 r_h) | yes (mean of the outer-3 baryonic field) | **yes** |
| log10 Sigma_b | yes (`M_b/(2 pi r_h^2)`) | yes (`M_b/(2 pi Reff^2)`) | **yes** |
| log10 j_b | yes (`V_obs r_h`, W50-derived V) | yes (`V(r_h) Reff`) | **yes** |
| f_gas | yes | yes | **yes** |
| log10 M_b | yes | yes | **yes** |
| log10 R | yes (the radius the row is measured at, 3 r_h) | yes (mean of the outer-3 tabulated radii) | **yes** |
| log10 sigma_v | **no** — only the HI width W50, a rotation measure | **no** | no |
| log10 sSFR / age | **no** | **no** | no |
| colour | g-r exists for the 105 only | **no** (SPARC Table 1 carries no colour) | no |
| environment / companions | **no committed per-object value** | **no** | no |

The wider features are not merely absent, they are unusable: a feature present for one sample and
missing for the other classifies the samples by missingness (a perfect AUC by construction). So the
grammar is the six features that are on record on both sides. `log10 R_eff` (r_h vs Reff) and
`log10 V_rot` are carried as **diagnostics only**: `R_eff` because the HUD row is measured at 3
r_half while the SPARC row is measured at ~8 R_eff, so a key on it is a key on the radial sampling;
`V_rot` because for the 105 it is the same W50 that enters `Delta`.

**The three keys reproduce G10C_KEY's AUCs exactly** (folded, 105 vs SPARC all / vs faint):
`f_gas` 0.908 / 0.713, `Sigma_b` 0.870 / 0.672, `j_b` 0.796 / 0.519. That is the check that the
table is the same table.

Feature quartiles (5/25/50/75/95) and single-key AUC (folded):

| feature | 105 | SPARC all | SPARC faint | AUC all | AUC faint |
|---|---|---|---|---|---|
| log10 g_bar | -2.00 -1.86 **-1.61** -1.44 -1.17 | -1.65 -1.39 -1.18 -0.91 -0.29 | -1.80 -1.49 **-1.44** -1.30 -0.91 | 0.858 | 0.714 |
| log10 Sigma_b | 0.01 0.15 **0.40** 0.57 0.84 | 0.33 0.64 1.06 1.59 2.10 | 0.10 0.34 **0.58** 0.89 1.82 | 0.870 | 0.672 |
| log10 j_b | 1.50 1.74 **1.98** 2.17 2.41 | 1.41 2.13 2.48 2.89 3.34 | 1.16 1.46 **1.98** 2.32 2.60 | 0.796 | 0.519 |
| f_gas | 0.71 0.79 **0.84** 0.89 0.93 | 0.07 0.19 0.44 0.68 0.85 | 0.24 0.70 **0.77** 0.84 0.93 | 0.908 | 0.713 |
| log10 M_b | 0.70 1.03 **1.17** 1.33 1.56 | 0.32 1.22 1.79 2.66 3.27 | -0.26 0.41 **0.83** 1.28 2.09 | 0.743 | 0.663 |
| log10 R_meas | 0.73 0.84 **0.95** 1.07 1.24 | -0.16 0.28 0.49 0.66 0.98 | 0.18 0.41 **0.73** 1.03 1.16 | 0.595 | 0.704 |
| *log10 R_eff* (diagnostic) | 0.26 0.36 **0.48** 0.59 0.76 | -0.23 -0.01 0.15 0.50 0.59 | -0.23 -0.01 **0.15** 0.50 0.59 | 0.503 | **0.756** |
| *log10 V_rot* (diagnostic) | 0.18 0.32 **0.48** 0.62 0.80 | 0.50 0.86 1.02 1.25 1.42 | 0.16 0.58 **0.74** 0.82 1.19 | 0.930 | 0.738 |

**A caution that this lane had to fix.** In a first build, `log10 R` was taken as `3 r_h` for the
HUDs against `R_eff` for SPARC. That single choice makes `R` a **perfect** classifier (AUC 1.000
against the faint quartile, a gap of 0.14 dex between the samples' ranges), and every flexible
classifier in `sr_ceiling.py` scored 1.000 on it. It is theatre of exactly the kind the brief
bans: a key on which radius convention each sample's residual was measured at. With the
likes-for-like radius (3 r_h vs the SPARC outer-3 mean) the same variable scores 0.704, in line
with every other key. The primary grammar uses the like-for-like radius; `R_eff` is kept as the
named diagnostic.

---

## 3. The grammar, the split, the physical form, the acceptance

**Grammar (pre-registered).** `Delta = F(features)`; operators `+ - * /`; unary `square exp log`;
`maxsize <= 25`; `<= 4` fitted constants (post-filtered from the printed expression); PySR 1.5.9
with `temp_equation_file=True`, `deterministic=True`, `parallelism='serial'`,
`niterations=150`, `populations=28`, `population_size=27`. Loss L1 in r1-r5 and r7 (L1 is the
median regression that matches the gate's median statistic and the heavy tail of the 105), L2 in
r6 as the loss sensitivity. r7 adds the brief's `sigmoid` so that a hard step is *expressible* and
A6 has something to reject.

**Features.** `x0 = log10(g_bar/1e-10 m s^-2)`, `x1 = log10(Sigma_b/1e7 Msun kpc^-2)`,
`x2 = log10(j_b/kpc km s^-1)`, `x3 = f_gas`, `x4 = log10(M_b/1e8 Msun)`,
`x5 = log10(R_meas/kpc)`. These round normalisations are fixed by hand; they are **not** fitted
constants and are not counted as such (a parent re-running the script sees them in `srdata.py`).

**Physical form.** `S = clip(exp(F), 0, 1)` and
`Delta_new = Delta + log10( nu / (1 + S (nu - 1)) )`. With `S = (10^F nu - 1)/(nu - 1)` this is
exactly `Delta_new = Delta - F` whenever `-log10(nu) <= F <= 0`, so the fitted `F` *is* the
residual correction, `S >= 0` is the statement that the law cannot go below Newtonian, and
`S <= 1` is the statement that the key cannot exceed 1. Both bounds are checked on every row.

**Hold-out.** By sample: half the 105 (52 fit / 53 test) and half of the 153 SPARC rows (76/77),
stratified so that the faint quartile splits 8/9 and the gas-rich subset in proportion. Three
independent splits (0, 1, 2) are fitted; test rows are never seen by the fit. The three fits on
split 0 differ only in what they are allowed to see: r1 canonical 6 features, r2 alt 6 features,
r5 canonical 8 features (adds `R_eff`, `V_rot`), r6 canonical 6 features L2, r7 canonical 6
features + sigmoid.

**Acceptance (fixed before the fits were graded).**

```
A1  hold-out test AUC >= 0.80, "is a 105" vs SPARC faint, raw orientation (the 105 must be
    the suppressed side, because the physical form has S <= 1)
A2  median separation >= 0.50 dex = median(F over the 105) - median(F over the faint quartile)
A3  SPARC faint median after the correction inside its record CI [-0.235, +0.032] (canonical)
A4  G10a: sqrt(0.0563^2 + rms_add^2) <= 0.0660, rms_add over the 153 SPARC rows
A5  <= 4 fitted constants
A6  no transition narrower than 0.20 dex in any continuous key (theatre rule)
A7  (reported) the 105 median reaches -0.10
A3b (reported) all four graded SPARC medians inside their CIs
```

`AUC` is computed raw, not folded: the physical form only suppresses, so a function whose 105 side
is the *high* side is not a candidate no matter how well it separates.

---

## 4. The result

111 valid printed expressions from seven fits (114 total; 3 are undefined on 1-2 rows because PySR
prints `log` with a protected argument and sympy does not, and are excluded). Counts are in section
0. **No expression passes A1-A6, on either footing.**

The list below is the 12 highest test-AUC expressions with <= 4 constants. `105 after` and `faint
after` are the sample medians of `Delta_new`; `g10a` is the quadrature rms; `rms add` is the
displacement rms over the 153.

| run | nodes | nC | test AUC | train AUC | sep | 105 after | faint after | all after | g10a | rms add |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| r2 alt | 18 | 6 | 0.979 | 0.887 | +0.576 | -0.030 | -0.002 | +0.033 | 0.1359 | 0.1237 |
| r5 | 7 | **0** | 0.973 | 0.899 | +0.365 | **-0.111** | +0.035 | +0.019 | 0.0895 | 0.0695 |
| r2 alt | 17 | 5 | 0.973 | 0.877 | +0.524 | -0.058 | -0.006 | +0.021 | 0.1387 | 0.1268 |
| r7 | 20 | 4 | 0.971 | 0.892 | +0.385 | -0.058 | +0.053 | +0.039 | 0.1096 | 0.0940 |
| r7 | 18 | 3 | 0.971 | 0.894 | +0.390 | -0.056 | +0.054 | +0.039 | 0.1087 | 0.0930 |
| r6 L2 | 9 | 1 | 0.971 | 0.933 | +0.429 | **-0.100** | +0.034 | +0.064 | 0.1278 | 0.1148 |
| r5 | 6 | **0** | 0.969 | 0.882 | +0.414 | -0.019 | +0.035 | +0.030 | 0.1052 | 0.0888 |
| r2 alt | 13 | 3 | 0.962 | 0.875 | +0.509 | -0.037 | -0.008 | +0.026 | 0.1516 | 0.1408 |
| r2 alt | 15 | 4 | 0.958 | 0.875 | +0.509 | -0.032 | +0.006 | +0.032 | 0.1561 | 0.1456 |
| r2 alt | 11 | 2 | 0.956 | 0.942 | +0.510 | -0.047 | +0.004 | +0.069 | 0.1653 | 0.1554 |
| r1 | 20 | 4 | 0.948 | 0.774 | +0.392 | -0.059 | +0.061 | +0.044 | 0.1470 | 0.1358 |
| r5 | 15 | 4 | 0.943 | 0.873 | +0.530 | +0.002 | -0.008 | +0.021 | 0.1184 | 0.1042 |

Read the `g10a` column against 0.0660. **Every row is above 0.0895.** The best is r5's
zero-constant expression at 0.0895: 36 % above the line and 2.02x the allowed quadrature add — and
section 7a shows that expression is a unit artefact, so the best expression with any content is
0.1062 (r4).

The three tables below are the result seen from three sides.

**(a) Reaching the line is cheap.** 71 of 111 expressions put the 105 median past -0.10; the
cheapest of them injects `rms_add = 0.0787` (2.29x the budget) and displaces at least 19 of the 153
SPARC rows by more than 0.10 dex.

**(b) Keeping SPARC's medians is possible.** 25 expressions satisfy A1, A2, A3 and A3b together —
the 105 at the line, the faint quartile inside its CI, and all four graded SPARC medians inside
theirs. The cheapest of those 25 injects `rms_add = 0.0941` (2.73x the budget): the SPARC *median*
survives, the SPARC *sample* does not.

**The alt footing.** One fit (r2, split 0, six features, L1); its 13 expressions are graded
against the alt band (shifted by the baseline offset). Its best g10a is **0.1359** and its best
expression fails A3 by 0.003 and A4 by 3.6x on the allowed add. No alt expression passes A4 either.
The alt footing is one split, not three, and that is stated as a limit, not a result.

**(c) The cost is always paid in scatter.** The smallest `rms_add` anywhere in the 111 is 0.0695
(the unit artefact of section 7a); the smallest among the expressions that reach the line is
0.0787; the smallest among the A1-A3b passers is 0.0941.
Against 0.0344. On the direct reading of G10a (rms of `Delta_new` over the 153 rows, baseline
0.1399), the best value anywhere is 0.0951 against a 0.0660 line. **Both readings fail, and the
quadrature reading fails by 2x.**

---

## 5. Why: the rms budget is two rows

`sr_budget.py` writes the arithmetic out. G10a's graded rms 0.0563 against a 0.0660 line leaves
0.0344 dex in quadrature over the 153 SPARC rows, i.e. a total squared displacement of **0.1815**.
That permits:

| displacement per row | rows that may move |
|---|--:|
| 0.10 dex | 18.2 |
| 0.15 | 8.1 |
| 0.20 | 4.5 |
| 0.25 | 2.9 |
| 0.30 | 2.0 |
| 0.40 | 1.1 |
| **0.55** | **0.60** |
| 0.65 | 0.43 |

The 105 needs its median moved by 0.547 dex, so **at least 53 rows must move by >= 0.547**. If
those rows were in SPARC, not one could move that far: the budget allows 0.60 rows at 0.55 dex.
Any working key must therefore miss SPARC almost completely, and the exhaustive interval search
over every monotone single key (the same search as G10C_KEY §4, recomputed here on this table)
says what that costs:

| key | 53/105 suppressed costs |
|---|---|
| f_gas | 3/17 faint, 6/31 gas-rich |
| Sigma_b | 5/17, 8/31 |
| j_b | 2/17, 7/31 |
| R_meas | **1/17**, 10/31 |
| R_eff (diagnostic) | 2/17, 11/31 |
| M_b | **1/17**, 6/31 |
| g_bar | 2/17, 5/31 |
| V_rot (diagnostic) | 2/17, 2/31 |

Even the two best single keys take one faint row with them, and one row at 0.55 dex is already
0.044 of rms — **above the 0.0344 budget on its own**. A multi-feature expression has to beat the
interval frontier on both counts at once: catch >= 53 of the 105, catch ~0 of 153 SPARC, and never
displace a caught SPARC row by more than ~0.2 dex. The 111 expressions say how close that came:
the best missed the rms budget by 2.02x, and it displaced 25 SPARC rows by more than 0.10 dex, 12
of them in the faint quartile.

The displacement is not concentrated in the faint end for every candidate, which is worth stating
because it is what "destroying SPARC" means in practice:

| expression | rms_add | of which the 17 faint rows | of which the other 136 | rows > 0.10 dex (faint / other) |
|---|--:|--:|--:|---|
| r5 `x5*(log(x7)*square(x3))` | 0.0695 | 46 % | 54 % | 12 / 13 |
| r4 `(x1+3.2887)+((x4*-3.6257-4.3299)/x2)` | 0.0901 | 23 % | 77 % | 4 / 30 |

One candidate spends the faint quartile, the other spends ordinary SPARC discs. Neither leaves
SPARC a sample.

---

## 6. The grammar-independent ceiling: the features do carry the signal

A no-go over a grammar is only useful if it is not simply "the grammar was too small". So
`sr_ceiling.py` fits flexible classifiers to the label "is a 105" against SPARC's faint quartile
(105 vs 17) and against SPARC all (105 vs 153), with repeated stratified 5-fold CV (20 repeats,
100 folds):

| model | 6 features vs faint | 6 features vs all | 6 + V_rot vs faint |
|---|--:|--:|--:|
| logistic regression | 0.923 +- 0.084 | 0.994 +- 0.008 | 0.954 +- 0.063 |
| logistic, C = 0.1 | 0.856 +- 0.121 | 0.972 +- 0.021 | 0.920 +- 0.088 |
| gradient boosting | 0.885 +- 0.129 | 0.989 +- 0.010 | 0.937 +- 0.100 |
| random forest | 0.911 +- 0.117 | 0.991 +- 0.010 | 0.964 +- 0.047 |
| RBF-SVM | **0.990 +- 0.020** | 0.998 +- 0.004 | 0.991 +- 0.020 |
| k-NN (k = 7) | 0.896 +- 0.113 | 0.997 +- 0.003 | 0.967 +- 0.067 |
| best single feature | 0.756 (R_eff, diagnostic) | 0.908 (f_gas) | 0.738 (V_rot) |

So the features **do** contain enough information to separate the 105 from the faint quartile at
AUC ~0.9-0.99: the failure is not "no signal exists". It is that the signal, expressed as a
*compact* function with <= 4 constants, is not a function that can be applied to SPARC without
moving its scatter. Two things follow and both matter for the word:

1. The brief's A1 (AUC >= 0.8) is **not** the binding criterion, and a future proposal that only
   reports an AUC has not answered the question.
2. A1 is reachable by the grammar (80/111), so the no-go is specifically a **compactness-plus-rms**
   no-go, not an information no-go. That is a narrower statement than "no function can exist", and
   it is the one the numbers support.

The CV numbers with 17 negatives are unstable (SD up to 0.13 across folds, and 3-4 positives per
fold); they are quoted as a ceiling, not as a classifier anyone should believe.

---

## 7. The near-misses, in full

**(a) The zero-constant expression, r5.** `F = x5 * (log(x7) * square(x3))` in the grammar's
symbols is

```
F = log10(R_meas/kpc) * ln(V_rot/10 km s^-1) * f_gas^2          (no fitted constant at all)
```

7 nodes, 0 constants, transition widths 1.38 dex (R), 0.99 (V), 0.52 (f_gas) — nothing sharp, so
A6 passes. Test AUC **0.973**, train 0.899, separation 0.365 dex, 105 median **-0.111** (past the
line), faint median **+0.035** (outside its upper CI bound of +0.032 by 0.003), SPARC all +0.019
(inside), gas-rich +0.117 (outside +0.084), G10a **0.0895** (line 0.0660), 25 SPARC rows moved
> 0.10 dex, one by > 0.25. It is the closest thing in the whole search — and it is not a candidate.

It fails the unit test that a zero-constant expression has to pass. `x7` is `log10(V/10 km s^-1)`,
so the inner `log` is `ln(log10(V/10 km s^-1))`; the 10 km/s scale is where that logarithm changes
sign. Re-evaluating the same algebraic form with V normalised by 1 km s^-1 (x7 -> x7 + 1) moves the
AUC from **0.946 to 0.380** and the suppression to nothing (`rms_add` 0.0021); normalised by
100 km s^-1 it is undefined on 178 of 258 rows (`checks.txt` K9). A zero-constant expression has
nothing to absorb a unit choice, so the 10 km/s scale is acting as a **hidden fitted parameter**:
the expression is not parameter-free, it borrows the normalisation. Read as physics, it says the
105 are suppressed where `log10(V/10 km/s) < 1` with a coefficient that diverges as V -> 10 km/s —
a pole at a round number. It is a numerical coincidence of the declared units, not a law. (For the
105, `V_rot` is also the W50-derived speed that enters `Delta` itself, so even a surviving version
would be partly self-referential.)

**(b) The best 6-feature expression, r4.** `F = (x1 + 3.2886841) + ((x4 * -3.6257102 +
-4.3299174) / x2)`, i.e. `A + (B M_b)/j_b` in the normalised variables: 11 nodes, 3 constants,
test AUC 0.939, train 0.988, separation 0.742 dex, 105 median **+0.018**, faint median -0.013
(inside), all +0.038 (outside +0.031), rms_add 0.0901, G10a 0.1062, 34 SPARC rows moved > 0.10
(30 of them outside the faint quartile). Its `B M_b / j_b` term is `B M_b / (V r_h)` ∝ `Sigma_b/V`
— the same gas-rich/low-surface-density family G10C_KEY found, arriving from the other direction.

**(c) The alt footing, r2.** The best alt expression (18 nodes, 6 constants) puts the 105 at
-0.030 and the faint at -0.002 against an alt band of [-0.272, -0.005] — **outside by 0.003** —
with rms_add 0.1237 and G10a 0.1359. It fails A3 by three thousandths and A4 by 2.1x on the
line (3.6x the allowed add). That is the
alt-footing answer: the same shape, the same wall.

Whatever the grammar finds, it converges on functions that are steep in `j_b`, `M_b`, `R` or
`f_gas` — i.e. on the *same* variables G10C_KEY tested — and it reaches the 105's line while
displacing tens of SPARC rows. There is no new physical variable in the six that the key scan had
not already used; what is new is that the *combinations* can reach AUC 0.97 while still failing the
distribution.

---

## 8. What would have to be true for a hit

Falsifiable, for any future proposal, with the numbers of this lane:

1. **Test AUC >= 0.80 is not enough** (80 of 111 here). The binding number is
   `rms_add <= 0.0344` over SPARC at fixed 105 correction >= 0.547 dex on 53 rows. No expression
   here got below 0.0787 while reaching the line.
2. **It must displace at most ~2 SPARC rows by 0.3 dex, or ~0.6 by 0.55 dex.** The best candidate
   displaces 25 rows by > 0.10 dex and 12 faint rows by more than that.
3. **It must be wider than 0.20 dex in every key** — but a wide key in these features moves more
   SPARC rows, not fewer. A6 and A4 pull in opposite directions, and that is the whole no-go.
4. **It must not be a radius convention.** `3 r_h` against `Reff` (the first build's `log10 R`)
   is a perfect classifier, AUC 1.000, and is exactly the theatre the brief bans; the like-for-like
   radius scores 0.704 and the half-light radius 0.756.
5. **It must not be self-referential.** `V_rot` for the 105 is W50-derived; a key on it is partly
   a key on the measurement that produces `Delta`.

Nothing in the six on-record features satisfies 1-5. The door that remains is the one NOGO2 named
and HISTKEY is testing: a non-instantaneous, formation/history key. This lane adds that even a
*flexible* function of the instantaneous features separates the samples (CV AUC 0.92-0.99), so the
question is no longer "is there information" but "is there a physical variable that does this work
without paying G10a" — and on the record's six variables the answer is no.

---

## 9. Checks

| check | result |
|---|---|
| K1 | S = 1 is the identity: max abs(D_new - D) = 0.0e+00, both footings | PASS |
| K2 | S = 0 is Newtonian: max abs(D_new - log10(g_obs/g_N)) = 0.0e+00 over all rows; max abs(D + log10 nu - HIW1 D_N) = 1.1e-16 over the 105 | PASS |
| K3 | planted F = Delta: the 105 median lands on +0.000000; 156/258 rows are recoverable (0 < S_need <= 1) and recover to 1.1e-16, 102 are not (S_need > 1 or < 0) | PASS |
| K4 | constant F = -3 (clipped to S = 0) drives the 105 to the Newtonian floor +0.1902 | PASS |
| K5 | the best expression's S is inside [0,1] on every row, both footings (95/258 rows clipped, S median 0.202 on the 105 and 0.679 on the faint quartile) | PASS |
| K6 | every hold-out is 52/53 HUD, 76/77 SPARC, 8/9 faint, disjoint; seven masks | PASS |
| K7 | the printed equation (what the lane grades) reproduces PySR's own `sympy_format` to 5.8e-15 relative over 107 expressions on 50 random points | PASS |
| K8 | determinism: r3 re-fitted from scratch reproduces the same 16-expression Pareto front and the same losses bit for bit (`determinism_r3.log`) | PASS |
| K9 | the zero-constant expressions under a x10 change of each log-feature's unit: `x5*log(x7)*x3^2` AUC 0.946 -> 0.380 (V/10 -> V/1) and undefined at V/100; `log(x7)*(x3*x5)` 0.934 -> 0.417 | the near-miss is a unit artefact |
| M1 | `--mutate` makes `corrected()` forget the transmission: K2 fails (1.17 dex) and K3 fails (-0.6466), K1 still passes | BITES |

---

## 10. Limits

* **The no-go is over the stated grammar.** Operators `+ - * / square exp log` (plus `sigmoid` in
  r7), `maxsize <= 25`, `<= 4` constants, six features. A different operator set (trigonometric,
  min/max, conditional) or a richer feature set is not excluded. What is excluded is the class the
  brief asked about: a compact function of the recorded features.
* **The response is the committed per-row residual**, not a re-fit of the rotation curve. The 105
  rows carry HIW1's chain (W50, statistical inclination, point-mass at 3 r_h); the SPARC rows carry
  keydata's outer-three-radius chain. Both are the chains G10c and G10a graded, which is the point,
  but the systematic caveats of those chains (G10C_DISP: V from W50 overstates by 1.19; G10C_BIAS:
  tilts are inert) are inherited, not re-tested.
* **G10a is applied as a quadrature budget**, not re-graded. This chain's own rms is 0.1399 and
  G10a's is 0.0563, so the direct reading cannot be applied to this chain at all; both readings are
  reported and both fail.
* **The CI carried to the alt footing** is shifted by the baseline offset, G10C_KEY's convention.
  The alt record CIs are not printed anywhere.
* **AUC on 8-9 held-out faint rows is noisy**; the three split fits and the CV ceiling in section 6
  are there to say so. The pass/fail word does not rest on one AUC: it rests on A4, which is 2x
  outside the budget for every expression in every run.
* **Not blind.** G10C_KEY, G10C_BIAS, G10C_DISP, HIW1 and UDP1's numbers were known. The grammar,
  the six features, the split rule and the six criteria were fixed before the fits were graded; the
  addition of r7 (sigmoid) and of the `R_eff`/`V_rot` diagnostics was decided before r7 was run and
  is reported as diagnostics.
* **Normalisation scales.** The features are logarithms of dimensionful quantities divided by
  round constants (1e-10 m s^-2, 1e7 Msun kpc^-2, 1 kpc km s^-1, 1e8 Msun, 1 kpc, 10 km s^-1). An
  expression with fitted constants is expressed in those units and can absorb the choice; a
  zero-constant expression cannot, and K9 shows both high-AUC zero-constant expressions collapsing
  under a x10 change of the velocity unit. Any expression containing `log(x_j)` on a log-feature
  (a log of a log) is unit-dependent in form for the same reason; four of the expressions in this
  front contain one. Read "0 fitted constants" accordingly.
* **No new data, no network.** Two footings never pooled. kappa = 1/2 and 5.41 FITTED.

---

## 11. The best 50 (by hold-out test AUC)

`best50.csv` / `best50.md` hold the machine-readable table; all 111 valid expressions are in
`front_all.csv`. Columns as in section 4; `w_min` is the narrowest transition in dex.

| # | run | nodes | nC | test AUC | train AUC | sep | 105 after | faint after | all after | g10a | rms add | w_min | expression |
|--:|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|---|
| 1 | r2 | 18 | 6 | 0.979 | 0.887 | +0.576 | -0.030 | -0.002 | +0.033 | 0.1359 | 0.1237 | 1.52 | `(((square(-0.8120228 - (((x4 + 1.3562222) * 0.9207163) / x2))...` |
| 2 | r5 | 7 | 0 | 0.973 | 0.899 | +0.365 | -0.111 | +0.035 | +0.019 | 0.0895 | 0.0695 | 0.52 | `x5 * (log(x7) * square(x3))` |
| 3 | r2 | 17 | 5 | 0.973 | 0.877 | +0.524 | -0.058 | -0.006 | +0.021 | 0.1387 | 0.1268 | 1.09 | `((square(square(((x4 + 1.3798032) / x2) - -0.680222) / 2.8701...` |
| 4 | r7 | 20 | 4 | 0.971 | 0.892 | +0.385 | -0.058 | +0.053 | +0.039 | 0.1096 | 0.0940 | 0.64 | `log((x2 + (0.011428665 - x5)) * 0.6193219) * ((x4 + ((x3 * (3...` |
| 5 | r7 | 18 | 3 | 0.971 | 0.894 | +0.390 | -0.056 | +0.054 | +0.039 | 0.1087 | 0.0930 | 0.64 | `((x3 * (3.703581 - x2)) + ((x4 - x1) + -1.0636022)) * log((x2...` |
| 6 | r6 | 9 | 1 | 0.971 | 0.933 | +0.429 | -0.100 | +0.034 | +0.064 | 0.1278 | 0.1148 | 0.64 | `(((x2 + -1.8378667) - x4) + x1) * x3` |
| 7 | r5 | 6 | 0 | 0.969 | 0.882 | +0.414 | -0.019 | +0.035 | +0.030 | 0.1052 | 0.0888 | 0.64 | `log(x7) * (x3 * x5)` |
| 8 | r7 | 22 | 3 | 0.964 | 0.865 | +0.418 | -0.040 | +0.046 | +0.046 | 0.1232 | 0.1096 | 0.52 | `((square(x3) - x1) + ((x4 + 0.7173643) - x5)) * log((sigmoid(...` |
| 9 | r2 | 13 | 3 | 0.962 | 0.875 | +0.509 | -0.037 | -0.008 | +0.026 | 0.1516 | 0.1408 | 0.81 | `(square(square((x4 + 1.3678603) / x2) / 1.5667602) - x1) * -0...` |
| 10 | r7 | 9 | 1 | 0.960 | 0.889 | +0.374 | -0.052 | +0.136 | +0.116 | 0.1787 | 0.1696 | 1.64 | `log((sigmoid(x1) * x2) - (0.51708055 * x4))` |
| 11 | r7 | 25 | 5 | 0.960 | 0.846 | +0.378 | -0.037 | +0.094 | +0.045 | 0.1261 | 0.1128 | 0.64 | `log(((exp(x0) * -1.0207435) + (x2 - x5)) * 0.82885593) * ((x4...` |
| 12 | r2 | 15 | 4 | 0.958 | 0.875 | +0.509 | -0.032 | +0.006 | +0.032 | 0.1561 | 0.1456 | 0.85 | `((square(square((x4 + 1.4501386) / (x2 - -0.0670758))) / 2.41...` |
| 13 | r2 | 11 | 2 | 0.956 | 0.942 | +0.510 | -0.047 | +0.004 | +0.069 | 0.1653 | 0.1554 | 0.81 | `((square(x4 / square(x2)) / 0.06765118) - x1) * -0.6519068` |
| 14 | r7 | 23 | 4 | 0.956 | 0.863 | +0.418 | -0.033 | +0.056 | +0.044 | 0.1315 | 0.1188 | 0.64 | `log(((x2 + (exp(x0) * -0.9724622)) - x5) * 0.8177563) * (((-0...` |
| 15 | r6 | 22 | 5 | 0.952 | 0.856 | +0.589 | -0.005 | +0.003 | +0.029 | 0.1182 | 0.1039 | 0.52 | `(x1 + (6.393241 + square(x3))) * ((-19.22817 / ((x2 + ((x2 + ...` |
| 16 | r1 | 22 | 5 | 0.952 | 0.781 | +0.464 | -0.057 | +0.038 | +0.035 | 0.1388 | 0.1268 | 0.64 | `(((x1 + -1.5613673) * x3) / (((x5 + 0.9882384) - x4) / square...` |
| 17 | r6 | 21 | 5 | 0.950 | 0.853 | +0.584 | -0.006 | +0.004 | +0.030 | 0.1187 | 0.1045 | 0.64 | `((-19.206913 / ((((x2 + x1) + 10.031446) + x2) - (x4 * 1.5480...` |
| 18 | r7 | 21 | 2 | 0.950 | 0.812 | +0.382 | -0.045 | +0.094 | +0.034 | 0.1328 | 0.1202 | 0.64 | `log(((x2 + (sigmoid(x0) * -0.9049197)) - x5) * 0.7917105) * (...` |
| 19 | r1 | 20 | 4 | 0.948 | 0.774 | +0.392 | -0.059 | +0.061 | +0.044 | 0.1470 | 0.1358 | 0.64 | `x3 * ((x1 + -1.515588) / ((x5 + (0.9735543 - x4)) / square(((...` |
| 20 | r6 | 19 | 5 | 0.945 | 0.851 | +0.578 | -0.004 | +0.005 | +0.033 | 0.1217 | 0.1079 | 1.84 | `(x1 + 6.467068) * ((-19.259691 / ((x2 + ((x2 + x1) + 9.462375...` |
| 21 | r6 | 25 | 5 | 0.943 | 0.851 | +0.582 | -0.004 | +0.005 | +0.031 | 0.1226 | 0.1089 | 0.64 | `((-19.298306 / ((((x2 + 9.647614) + x2) + x1) - (x4 * 1.54266...` |
| 22 | r6 | 24 | 5 | 0.943 | 0.858 | +0.572 | -0.008 | +0.011 | +0.032 | 0.1241 | 0.1106 | 0.64 | `(((x2 * square(x1)) * x3) + 6.625043) * ((-19.318834 / (x2 + ...` |
| 23 | r6 | 23 | 5 | 0.943 | 0.853 | +0.594 | +0.000 | +0.002 | +0.029 | 0.1192 | 0.1051 | 0.64 | `((x4 * (x3 * x1)) + 6.4546895) * ((-19.25575 / ((x2 + (x2 + 9...` |
| 24 | r5 | 15 | 4 | 0.943 | 0.873 | +0.530 | +0.002 | -0.008 | +0.021 | 0.1184 | 0.1042 | 0.64 | `(x7 / 0.5405662) + (((x0 * -0.6174619) + ((x3 * -0.12386766) ...` |
| 25 | r6 | 11 | 2 | 0.943 | 0.861 | +0.676 | +0.017 | -0.010 | +0.030 | 0.1178 | 0.1034 | 1.87 | `(((x2 + x2) + x1) - (x4 * 1.5761441)) + -3.155026` |
| 26 | r4 | 11 | 3 | 0.939 | 0.988 | +0.742 | +0.018 | -0.013 | +0.038 | 0.1062 | 0.0901 | 1.66 | `(x1 - -3.2886841) + (((x4 * -3.6257102) + -4.3299174) / x2)` |
| 27 | r6 | 13 | 4 | 0.939 | 0.849 | +0.578 | +0.000 | +0.000 | +0.031 | 0.1209 | 0.1070 | 1.87 | `(x1 + (((x2 * 1.3055329) + (-2.104346 - x4)) / 0.63049567)) *...` |
| 28 | r1 | 18 | 3 | 0.939 | 0.781 | +0.359 | -0.074 | +0.073 | +0.042 | 0.1273 | 0.1141 | 0.64 | `((x1 + -1.5301807) * x3) / (((x2 - x4) + 0.55636835) / square...` |
| 29 | r5 | 9 | 3 | 0.937 | 0.858 | +0.560 | -0.008 | +0.005 | +0.028 | 0.1204 | 0.1064 | 1.09 | `(x7 / 0.59047866) + ((x4 * -0.45721924) + -0.8884181)` |
| 30 | r5 | 17 | 4 | 0.935 | 0.865 | +0.547 | -0.005 | -0.003 | +0.024 | 0.1201 | 0.1061 | 0.64 | `((x1 * x3) * -0.078370795) + (((x0 * -0.5842606) + (-1.495564...` |
| 31 | r5 | 19 | 4 | 0.935 | 0.868 | +0.544 | -0.002 | -0.001 | +0.018 | 0.1204 | 0.1064 | 0.53 | `(x7 / 0.52549756) + (exp(square(x3) * (x1 * -0.115236364)) + ...` |
| 32 | r5 | 18 | 4 | 0.935 | 0.868 | +0.545 | -0.004 | -0.002 | +0.018 | 0.1192 | 0.1051 | 0.52 | `((((x1 * -0.09604148) * square(x3)) + -1.498166) + ((x0 * -0....` |
| 33 | r7 | 14 | 2 | 0.933 | 0.844 | +0.353 | -0.082 | +0.035 | +0.043 | 0.1094 | 0.0938 | 1.35 | `(((x4 + 2.0754342) - x2) - x1) * log((x2 - x5) * 0.5738927)` |
| 34 | r7 | 16 | 3 | 0.933 | 0.841 | +0.397 | -0.082 | +0.011 | +0.031 | 0.0968 | 0.0787 | 0.88 | `(log((x2 - x5) * 0.5431255) * (((x4 - x2) - x1) + 2.1546488))...` |
| 35 | r5 | 24 | 5 | 0.933 | 0.868 | +0.541 | -0.009 | +0.000 | +0.020 | 0.1195 | 0.1054 | 0.53 | `((x0 * -0.5924258) + (x7 / 0.52707434)) + ((exp((square(x1 * ...` |
| 36 | r6 | 7 | 1 | 0.929 | 0.904 | +0.511 | -0.028 | +0.035 | +0.097 | 0.1791 | 0.1701 | 1.87 | `((x2 - x4) + -1.7827091) + x1` |
| 37 | r5 | 22 | 4 | 0.927 | 0.863 | +0.552 | -0.006 | +0.001 | +0.027 | 0.1240 | 0.1105 | 0.53 | `(x0 * -0.6128233) + (((x7 / 0.5163006) + (-2.5646741 - x5)) +...` |
| 38 | r5 | 8 | 2 | 0.927 | 0.837 | +0.437 | -0.067 | +0.035 | +0.033 | 0.1175 | 0.1031 | 1.03 | `log(((x4 * -0.2374284) + x7) + 0.38748536)` |
| 39 | r5 | 5 | 0 | 0.925 | 0.690 | +0.317 | -0.103 | +0.205 | +0.033 | 0.1573 | 0.1469 | 0.52 | `log(x7) * square(x3)` |
| 40 | r5 | 11 | 3 | 0.920 | 0.863 | +0.569 | -0.006 | +0.000 | +0.021 | 0.1189 | 0.1047 | 1.09 | `(((x7 / 0.5210377) + (x0 * -0.6042704)) + -1.5567219) - x5` |
| 41 | r5 | 13 | 4 | 0.916 | 0.853 | +0.543 | -0.007 | +0.000 | +0.017 | 0.1201 | 0.1060 | 1.09 | `((x0 * -0.586658) + ((-1.5920043 - x5) + (x7 * 1.9684514))) /...` |
| 42 | r1 | 12 | 2 | 0.914 | 0.752 | +0.265 | -0.066 | +0.179 | +0.069 | 0.1615 | 0.1513 | 0.52 | `(x1 + -1.569671) / square((x5 - x2) * (1.2582021 / x3))` |
| 43 | r2 | 10 | 2 | 0.914 | 0.851 | +0.215 | -0.109 | +0.176 | +0.066 | 0.1850 | 0.1763 | 1.38 | `(x5 * (1.7789315 - x1)) * (log(x2) - 1.0748341)` |
| 44 | r3 | 7 | 1 | 0.910 | 0.947 | +0.511 | -0.050 | +0.035 | +0.085 | 0.1663 | 0.1565 | 1.87 | `((x2 + x1) - x4) - 1.761123` |
| 45 | r1 | 15 | 3 | 0.908 | 0.736 | +0.407 | -0.073 | +0.064 | +0.035 | 0.1397 | 0.1278 | 0.52 | `(x1 + -1.5310726) / (2.9393663 / square(x3 * (square(x5 - x2)...` |
| 46 | r4 | 24 | 5 | 0.908 | 0.952 | +0.563 | -0.010 | +0.001 | +0.023 | 0.1124 | 0.0972 | 0.64 | `(((x4 + (exp(x0) + (x3 + x2))) * (((x1 + ((-1.4832882 * x4) +...` |
| 47 | r1 | 11 | 1 | 0.908 | 0.800 | +0.318 | -0.054 | +0.201 | +0.051 | 0.1618 | 0.1517 | 0.34 | `(x1 + -1.559087) / square((x5 - x2) / square(x3))` |
| 48 | r1 | 17 | 4 | 0.906 | 0.743 | +0.389 | -0.070 | +0.038 | +0.031 | 0.1383 | 0.1263 | 0.77 | `(x1 + -1.5293819) / (2.7778404 / square(-0.2672676 - (x3 * (s...` |
| 49 | r4 | 21 | 5 | 0.904 | 0.950 | +0.563 | -0.011 | +0.000 | +0.025 | 0.1103 | 0.0949 | 0.64 | `((((x1 + -3.239091) + (x4 * -1.5194162)) / x2) - -1.9780633) ...` |
| 50 | r7 | 8 | 1 | 0.904 | 0.721 | +0.333 | -0.082 | +0.140 | +0.085 | 0.2481 | 0.2416 | 0.64 | `log((x2 * 0.7588734) - x5) * x3` |
