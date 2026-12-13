# FROZEN_CRITERIA — QW10_G13A_THEORY

Lane `qwen_4_push/AGENTS_2026_12_12/QW10_G13A_THEORY`, qwen_4_push wave 2026-12-12.
This file is committed **ALONE**, pathspec-only, through a private `GIT_INDEX_FILE`
(`write-tree` / `commit-tree` / `update-ref` CAS), before the lane contains any script, number,
`.out`, `.json`, twin or control. No threshold, test, word or acceptance rule below may move after
this commit; every deviation is a `DEPARTURES.md` entry (D1..Dn). **Adopts nothing; changes no gate
word.** `kappa = 1/2`, the share `5.41` and `L*` are **FITTED**. Footings are never pooled.

## 1 · The frozen question

`QW9_G13A_SHEAR_READING` (criteria `190454f247`, wording `d2726c7334`; report `32ba15ea39`) found G13a's **shape PASSES**
and its **level FAILS**: the independent HSC-SSP (Okabe et al. 2025, `ESH1`) stack over the same
eRASS1 cluster population puts the outer shear at **+0.239236 / +0.251875 dex** above form B in
the LEVEL statistic `L_out` (2-3 Mpc), at `Z_out` **+8.597556 / +9.051771** (canonical, f\* 0.034,
h 0.672 / h 0.686; `closure_2026_11_19/ESH1_erass1_independent_shear_outer/esh1_results.json`,
`HZ_combined.formB`). The record's own KiDS-1000 stack shows the same thing in its own bin
(PREREG §1; `ESH1` criteria §"Question": "+0.24 dex above form B in the 2.06-3 Mpc bin").

**The question.** Decompose that offset **under the record's own outer-shear formula**. Test, one at
a time and with the record's own values, the four candidate normalizations the dispatch names —
(i) the fitted **5.41** share, (ii) the **member-fraction** convention (`M3 = 109 of 326`),
(iii) the **projection / h-cell** convention, (iv) the **outer-profile continuation** — and decide:

- **`OFFSET-EXPLAINED`** — at least one variant is *one identifiable normalization whose value the
  record already fixes* and it reduces `|L_out|` to the frozen closure bar (§6) in **both** h cells;
- **`OFFSET-IRREDUCIBLE`** — no such variant exists; the word is printed with the exact
  decomposition (§7) and the residual, and the normalization the data would need is named.

The lane word is one of those two, exactly. Beside it, always: the **gate word, unchanged — G13a
stays `FAILS`** — and the like-for-like word, unchanged (`CANNOT BE DECIDED`, PREREG §1(c)).

## 2 · What is taken as given (read-only, not re-derived)

| statement | source (path, pin) |
|---|---|
| G13a's registered decider: ZN4's `G-OUT-M3` Z, `\|Z\| <= 2` in both h cells | `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` `c80879dc2c` §1(b) |
| form B's cold share `= 5.41 x the measured baryons` | PREREG §1(d); `BRIEF.md` |
| `5.41` is a FITTED free initial condition (not derived) | `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` `481a170ed3` |
| the record's own stack reads the same outer excess: `+0.24 dex` in 2.06-3 Mpc | `ESH1` `FROZEN_CRITERIA.md` `768a59bc5b` §"Question" |
| the shape passes, the level fails: `L_out +0.239236/+0.251875`, `Z +8.597556/+9.051771` | `ESH1` `esh1_results.json` (`HZ_combined.formB`), both `768a59bc5b` |
| KiDS-1000 G-OUT-M3 label `+4.408134 / +4.073681` (f\* 0.034, gas +0.005) | `rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json`, criteria `85c7c0652c` |
| the theory-side routes are exhausted (`alpha_req 0.75/0.60 > alpha_hold 0.15/0.30`, `f_need 1.84/2.03 > 1`) | `qwen_4_push/AGENTS_2026_12_12/QW5_CLUSTER_U_DYN/REPORT.md` `2589cd6c97` |
| eRASS1's own gas scale is measured: `+0.005 +- 0.017` dex; X-COP's `+0.111` is over 5 SE away | `rebuild_2026_10_22/GS4_pointed_gas_offset/README.md` `05008dbd16` |
| the formula's route: `OCS1`'s `formb_profile`, used read-only by `ESH1` as "form B" | `closure_2026_11_19/OCS1_independent_outer_cluster_shear/ocs1_formb.py` `4e011ca167` |

**Arrival check (PREREG §0.1), stated before any number.** No D13-B dataset arrives with this lane:
no network, no fetch, no new data, no simulation. Every number is a re-reading of committed files.
The lane therefore cannot discharge PREREG §0.1 for any dataset and cannot move a gate word.

## 3 · The formula, written out (the record's own outer-shear formula)

Executed from the record's text, read-only, exactly as `ESH1` executes it:

```
Mb(r)      = _gc2_ext(Mg500, R500, z, Mbt_cut)      # X73 GC2: beta-model gas, r^-2.7774425603108597 beyond R500
                                                      # to the self-consistent r_ta, stars (1 + f*) in the tail too
r_ta       = r_ta_com(M_bt) / (1 + z)                 # X30: (3 (Om/Ob) Mb / (4 pi DTA rho_m))^(1/3), DTA = 5.55
Mfair      = X * M_bt                                 # X = NAT_RRAT = (NAT_OM - NAT_OB)/NAT_OB
M_c(r)     = f_c * M200_fs * m(r/R200_fs)             # r <= x_edge R200_fs ; f_c = X/(1+X) ; ZN4 native shapes
M_c(r>re)  = Me + 4 pi rho_e re^3 (y^(3-gam)-1)/(3-gam),  y = r/re   # tail solved so M_c(r_ta) = Mfair
M_tot      = Mb + M_c
Sigma(R)   = project_floor(dM_tot/dr / 4 pi r^2)       # X2, LOS to r_max = 30 Mpc (F1 grid)
DeltaSigma = dsig_from_sig(Sigma)                     # F1: <Sigma>(<R) - Sigma(R)
model      = q * DeltaSigma(q r) / (1 - Lz * Sigma(q r))   # q = DM(z,h)/(1+z) / DA_lcdm(z); reduced shear
```

The chain's fixed numbers (`x73_all_measured.py` `080f83b751`): `NAT_OM 0.2976016`, `NAT_h
0.6856427`, `NAT_wb 0.0223081`, `NAT_OB = NAT_wb/NAT_h^2 = 0.04745334918697359`,
**`X = NAT_RRAT = 5.271456179571295`**, `f_c = 0.840522...`, `f* in {0.034, 0.0615}`, gas scale
`+0.005` (GS4) in the primary, `h in {0.672, 0.686}`, footings canonical `9.3603e-11` and alt
`1.1312e-10 m/s^2`.

**Footings.** In the chain's `fs` mode the cluster prediction does not take the footing (`ESH1`
KA3/`footing_alt_vs_canonical_maxrel` < 1e-6, `OCS1`'s own note). The lane re-verifies that
(max rel |d| <= 1e-6) and, if it holds, prints both footings as **identical, never pooled**; if it
does not hold, every number is computed and printed per footing.

## 4 · The statistic and the graded cells (frozen)

`ESH1`'s own statistic, unchanged (`esh1_grade.py`, `stat()` / `comb()`):

```
L  = log10( sum w d / sum w p ),  w = 1/sigma^2, over the OUTER band  1.9 <= r <= 3.05 h70^-1 Mpc
sL = sqrt(1/sum w) / (sum w d / sum w) / ln 10
Z  = sum w (d - p) / sqrt(sum w)
```

per cluster set (H_z1, H_z2, H_z3 = the three published z bins, 26/20/17 clusters; H_all63), per
f\*, per h, stacked with the record's lens weights `W = n_bg <Sigma_cr^-1>^2 / D_A^2` over the
members the data use (the `NOGAS` rule of `ESH1` A1: the one cluster with no catalogue gas mass is
out of every model stack).

- **Primary cell: H-Z combined** (inverse-variance mean of the three z bins), canonical, f\* 0.034,
  h 0.672: **`L0 = +0.239235924`**, `sL = 0.027826037`, `Z0 = +8.597556`. The h 0.686 cell gives
  `L0 = +0.251874910`.
- **Secondary (always printed):** `H_all63` (`+0.233668380 / +0.246083832`), each z bin, f\* 0.0615,
  and the alt footing.
- **Closure bar (frozen):** `|L_out| <= 2 sL = 0.055652074` in **both** h cells of the primary cell.
  This is `ESH1`'s own level word `PASSES` (`word()`: `|Z| <= 2`), read at the primary f\*.

## 5 · The four candidate normalizations, and the exact variants

Each variant changes **one** quantity and nothing else. Every "record-fixed" value is named with
its file and pin. Nothing below is fitted, tuned or chosen post hoc; where the alternative is a
bracket the record itself prints, it is labelled a bracket.

**V1 — the fitted 5.41 share.** The chain carries `X = NAT_RRAT = 5.271456...` in two places
(`Mfair = X M_bt` at `r_ta`; `f_c = X/(1+X)` at `R200`). Variant: `X := 5.41`, the record's FITTED
share, in both places.
`V1` record value: **5.41** (`CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`).

**V2 — the member-fraction convention (`M3 = 109 of 326`).** The G13a key is the top `MGAS500`
tercile of X7's 326 eRASS1 clusters (109 members; tercile edge `1.73e13 Msun`). The HSC data are
not published per tercile, so the member test is read **on the record's own G13a cells**, where both
the 109-member and the 326-member stacks exist (`ZN4`: `G-OUT-M3` vs `G-OUT-Mall`), and its
magnitude is the tercile-trend mismatch
`dM = log10(meas/pred)|M3 - log10(meas/pred)|Mall`. `dM` enters §7 as a **shift** with its sign;
it cannot close the offset if `dM >= 0`. Record value: the tercile cut (2/3 quantile of
`MGAS500`), `X7` `x7_analysis_results.json` `b1a2ffcb6b`.

**V3 — the projection / h-cell convention.** Five one-at-a-time variants, each the record's own
implemented alternative:
- `V3h`: the other graded h cell (h 0.686; both cells are graded — the span, not a choice);
- `V3rs`: reduced shear **off** (`ESH1`'s own bracket `no_reduced_shear`);
- `V3los`: the LOS projection truncated at **3.5 Mpc** instead of the F1 grid's 30 Mpc
  (`F1`'s native `RF` grid; `OCS1` widened it to 12 Mpc, the integral runs to `RG[-1] = 30`);
- `V3misc`: the record's own off-centering smoothing `offset_floor` switched **on**, at a bounded
  miscentering `d = 0.3 Mpc` (X30 applies it with `dmpc = radians(off_deg) DM/(1+z)`; `ESH1`'s
  forward model omits it — the bracket measures the omission);
- `V3q`: the h-cell distance conversion **off** (`q := 1`, model evaluated at the data's numeric
  h70^-1 radius). This is `ESH1`'s MUTATE-1 class; it is **not** a record-permitted convention and
  is reported as a unit-convention *sensitivity*, excluded from the envelope of §6.

**V4 — the outer-profile continuation.** Five one-at-a-time variants of the `r > x_edge R200`
branch of `M_c`:
- `V4tail` (baseline): the record's solved-`gam` tail (§3);
- `V4notail`: `M_c` held constant beyond `x_edge R200` (`ZN1`'s own `zn1_notail` variant);
- `V4native`: `rho_c ~ r^-2.65` continued from `x_edge R200` to `r_ta` (the native slope the zooms
  measure past `R200`: 2.65-2.68, `ZN1` README `a768caf5bc`), no re-closure;
- `V4iso`: `rho_c ~ r^-2` continued from `x_edge R200` to `r_ta`, no re-closure;
- `V4track`: the record's **word** normalization — "the cold share is `X x` the measured baryons" —
  applied at every radius: `M_c(r) = X M_b(r)` for `r >= R200` (continuous at `R200`, where
  `M_c = X M_b(<R200)` by construction, and at `r_ta`, where it equals `Mfair`);
- `V4track541`: the same with `X = 5.41`.

**MAXFAV (report only, not a qualifying variant).** All four conventions set simultaneously to
their most favourable **record-permitted** values: `V1` (X 5.41) + `V4track541` + h 0.672 +
`V3misc` on + `V3los` 3.5 + `V3rs` off. `V3q` and any gas-scale change are excluded.

**Reported beside, not one of the four (the record's own gas lever, for honesty):** the variant
`Vg111` sets the gas scale to X-COP's `+0.111` (the record's own bracket, `GS4` K3) and `Vg005s`
sets it to `+0.005 + 0.017` (GS4's measured value + 1 SE). These are **input measurements, not
normalizations of the formula**, and `GS4` measures eRASS1's gas at `+0.005 +- 0.017`, so `+0.111`
is excluded at over 5 SE for this population; they are printed to bound what the largest available
lever could do, and they enter no word.

## 6 · The decision rule (frozen)

A variant **QUALIFIES** iff all three hold:

1. it is **one** named change of one quantity in §3 (§5 variants; `MAXFAV` never qualifies);
2. the value it uses is **already printed in a committed record file** (pin named in §5), not
   chosen, fitted or tuned here; and
3. it reduces `|L_out|` to **<= 2 sL = 0.055652074** in **both** h cells of the primary cell.

`L_out(variant)` is the same `ESH1` statistic (`esh1_grade.py`, `768a59bc5b`), recomputed with the variant on the same members and
weights. `dL = L_out(variant) - L0` (negative = toward closure).

| outcome | lane word |
|---|---|
| at least one variant QUALIFIES | **`OFFSET-EXPLAINED`**, and the lane prints the variant, the closed `L_out`/`Z_out` in both h cells, the implied required normalization and the recomputed row reading (§8) |
| no variant QUALIFIES | **`OFFSET-IRREDUCIBLE`**, with the exact decomposition of §7 and the residual after the most favourable single variant **and** after `MAXFAV`, each in dex and in `sigma_L` |
| a variant closes but uses a value not on the record (e.g. `V3q`) | **`OFFSET-IRREDUCIBLE`** (rule 2 fails), with the closing value named as *not record-fixed* |
| `MAXFAV` closes but no single variant does | **`OFFSET-IRREDUCIBLE`** (rule 1 fails: not *one* normalization), with the two levers that would be needed, named and sized |

## 7 · The exact decomposition (frozen form)

Every number in dex, additive, on the primary cell; the same table printed for the secondary sets.

```
L0                          = +0.239236   (baseline: the record's chain, X = 5.271456)
dL(V1)                      = 5.41 share
dL(V2) = dM                 = member-fraction shift (record's own G13a cells; signed)
dL(V3h), dL(V3rs), dL(V3los), dL(V3misc), dL(V3q)     = projection / h-cell
dL(V4tail)=0 (baseline), dL(V4notail), dL(V4native), dL(V4iso), dL(V4track), dL(V4track541)
residual(best single)       = L0 + min_k dL(k)                      (k over qualifying-family variants)
residual(MAXFAV)            = L_out(MAXFAV)
F_req                       = 10^L0                                  (the factor the model's outer DS needs)
F_record table              = every multiplicative record-fixed factor available to the formula
                              (5.41/5.271456, (1+5.41)/(1+5.271456), 10^(+0.005+0.017), 10^(+0.111),
                               1.034/1.0615, 0.686/0.672, the tracking factor 6.2715/4.883 at 3 Mpc,
                               ... each with its file and pin); F_req against each, ratio and dex gap
X_req                       = the share X that would close the offset under (a) the native shape and
                              (b) the tracking shape, from the measured dL/dlnX (finite differences
                              at X = 5.271456, 5.41, 7.0), each against 5.41 and 5.271456
```

An exact decomposition means: `L0 + sum of the dL along any path` reproduces the path endpoint to
`1e-12`; the `F_req` identity `10^L0 x p = d` holds to `1e-12`; and `X_req` reproduces its target
`L_out` to `1e-9` when re-run.

## 8 · The recomputed row reading (only if a variant QUALIFIES)

If a variant QUALIFIES, the lane recomputes the G13a reading under it and prints, beside the word:
the variant's model outer-band amplitude factor `F_c` on the M3-like members (41 of the 63),
`pred' = 1 + (pred - 1) F_c`, `Z' = (meas - pred')/s` on the record's own `G-OUT-M3` cells
(`meas 1.559642/1.517748`, `pred 1.040287/1.021575`, `s 0.117817/0.121800`), and the word that
`|Z'| <= 2` in both cells would read. This mapping is **provisional** (cross-sample, first order in
the boost normalization); the exact grader recomputation is named as the open step, and **no gate
word is written** either way. If no variant QUALIFIES, this section is not reached and the lane
prints `F_req` and the shortfall in `Z_out` instead.

## 9 · Controls (each must PASS) and twins (each must FAIL on content)

| id | control | bar |
|---|---|---|
| **K0** | the lane's harness reproduces `ESH1`'s committed H-Z combined level and `Z` at f\* 0.034, both h cells, and the four per-set cells | `1e-9` absolute on `L_out`, `sL`, `Z`; a miss is a HALT |
| **K1** | the record's G13a cells recompute from their own `meas`, `pred`, `s` (`Z = (meas-pred)/s`), and `dM` (§5 V2) from `ZN4`'s committed JSON | `1e-9` |
| **K2** | each variant is one substitution: the substitution list of each variant differs from the baseline's by exactly one named item | exact |
| **K3** | the decomposition algebra: every path sums, the `F_req` identity, and `X_req`'s re-run | `1e-12` / `1e-9` |
| **K4** | the footing check: `fs` mode alt vs canonical max relative profile difference | `<= 1e-6`, else per footing |
| **K5** | the share sensitivity is smooth and finite: `dL/dlnX` at three points agrees within 10 %, and `L_out` is monotone in `X` | 10 % |
| **K6** | the record's own tercile trend recomputes (`M3` vs `Mall`, model and data) from `ZN4`'s JSON | `1e-9` on each store, and the printed `dM` |
| **K7** | byte copy and no-op re-save of the results JSON re-read through the full checker | `CHECKER PASS` on both |

| twin | false content that must be caught (exit 1) |
|---|---|
| **T1** | a results file asserting the 5.41 share **closes** the offset (`\|L(V1)\| <= 0.055652`) |
| **T2** | a results file asserting the baseline reproduces the data level (`\|L0\| <= 0.055652`) |
| **T3** | a results file with the member-fraction shift's sign flipped and its size set to `-0.200` |
| **T4** | a results file with one cluster's outer-band `DeltaSigma` array permuted among clusters |
| **T5** | a results file asserting the required factor `F_req` **is** a record-fixed value |
| **T6** | a results file with the share sensitivity `dL/dlnX` sign flipped |

A twin that passes means these criteria are wrong: it is stated in `DEPARTURES.md` **first** and the
word is not claimed. Every twin is a *mutated results file* run through `qw10_check.py`, which
recomputes `L`, `sL`, `Z` from the stored `(R, d, s, p)` of every cell, the decomposition, the
factor table and the word rule; nothing is compared only to itself.

## 10 · What this lane does not do

- It writes **no gate word**; G13a stays `FAILS`; no row's word moves. `OFFSET-EXPLAINED` /
  `OFFSET-IRREDUCIBLE` are this lane's words about *the formula's normalization*, not the framework's.
- It adopts nothing, fits nothing, retunes nothing (`5.41`, `kappa`, `L*`, `f*`, the gas scale, the
  slope, the native shapes and the tail rule all stay as the record froze them).
- It does not pool footings, does not average them, and does not use `a0` on the cluster path
  (the chain's `fs` mode does not take it).
- It does not edit any record file, any other lane, or any lakefile; all record code is exec'd
  read-only from its own text.
- It names the open steps it leaves: §8's exact grader recomputation if a variant ever qualifies;
  the D13-B datum itself (`PREREG` §1(a), `QW9` §7 item 1); and the two same-sign data-side
  readings (`KiDS-1000`, `HSC-SSP`) that make the offset a property of the data, not of one survey.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
