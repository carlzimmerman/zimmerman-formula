# QW10_G13A_THEORY · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW10_G13A_THEORY`, qwen_4_push wave 2026-12-12.
Frozen criteria: `FROZEN_CRITERIA.md`, committed **ALONE** first, pathspec-only through a private
`GIT_INDEX_FILE` (`write-tree` / `commit-tree` / `update-ref` CAS), commit **31155124ad**, before
the lane contained any script, number, `.out`, `.json`, twin or control. Branch `main`.
`kappa = 1/2`, the share `5.41` and `L*` are **FITTED**. Footings read side by side, never pooled
(on this formula they are identical by construction — the chain's `fs` mode does not take the
footing — and that is verified, not assumed: max relative profile difference **0.00e+00**).
**Information only: adopts nothing; changes no gate word.** No network; nothing fetched; nothing
deleted; every number below is printed by a committed script and captured in a committed `.out`.

## 1 · The answer

**Lane word: `OFFSET-IRREDUCIBLE`.**

The **+0.239236 / +0.251875 dex** level offset between the independent HSC-SSP stack and form B
(canonical, f\* 0.034, h 0.672 / 0.686; `L_out`, 1.9-3.05 Mpc; `Z_out` **+8.597556 / +9.051771**)
is **not one identifiable normalization with a record-fixed value**. Under the record's own
outer-shear formula, the four candidate normalizations the dispatch names move it by, at most, one
value each:

| candidate normalization | its record-fixed alternative | effect on `L_out` | closes? |
|---|---|---|---|
| **V1 the fitted 5.41 share** | `X = 5.41` in place of the chain's `NAT_RRAT = 5.271456` (both places) | **−0.011443** dex | no (lands at +0.227792, Z +8.19) |
| **V2 the member fraction (`M3 = 109 of 326`)** | the 326-member stack (`G-OUT-Mall`) | **−0.013647** dex, the *wrong* way: the offset is 0.0136 dex **larger** on the 326-member stack (and the model reproduces the tercile trend itself to 0.0136 dex) | no |
| **V3 the projection / h-cell convention** | the other h cell, LOS 3.5 Mpc, `offset_floor` on, reduced shear off; `q` two-sided | h span **+0.012639**; best single **−0.003672** (LOS 3.5 Mpc); `q:=1` **+0.041108**, `q:=1/q` **+0.082384** | no |
| **V4 the outer-profile continuation** | fair-share tracking at 5.41 (the record's own words, "5.41 x the measured baryons") | **−0.056867** dex; every tail-only continuation (none / r^-2.65 / r^-2) moves it by **≤ 0.0003** | no |

The joint envelope of **all four** conventions at their most favourable **record-permitted**
values (`MAXFAV`) reads **+0.183123** — **6.58 σ_L**, 3.3× the closure bar. Adding the record's
largest gas-scale bracket (X-COP's `+0.111`, which `GS4` measures at `+0.005 ± 0.017` for this
population — excluded at over 5 SE) still reads **+0.076603**, **2.75 σ_L**, outside `|Z| <= 2`.
The formula's own share would have to be **X ≈ 8.23** to reach the bar in both h cells (**9.33**
for a zero offset; **7.44** with fair-share tracking; per cell, 7.995 / 8.227 native and
7.212 / 7.435 tracking) against the **FITTED 5.41** and the chain's **5.271456**. No record-fixed value equals the required amplitude factor: the model's outer
ΔΣ needs **F_req = 1.734746**, and the largest multiplicative factor any record-fixed input can
supply to this formula is **1.291219** (X-COP's gas scale), a gap of **×1.3435 = +0.1282 dex**.

Beside the word, unmoved: **G13a stays `FAILS`** (`|Z| = 4.408134 / 4.073681`), the like-for-like
word stays **`CANNOT BE DECIDED`** (PREREG §1(c)), and the row needs the **D13-B** datum
(`QW9` §7 item 1), not a re-normalization.

**The diagnosis in one sentence.** The offset is a **level, not a shape**: form B's absolute outer
ΔΣ is too low by 1.613× in the anchor band (0.5-1.4 Mpc, `L_anc` **+0.207760**, Z **+10.23**) and
1.735× in the outer band (1.9-3.05 Mpc), the cold component supplies **81.9 %** of the model's
ΔΣ there, and the only lever with the right sign and size is the cold share — whose record-fixed
value is 5.41, not the 8.0 the data would need.

## 2 · The formula and the bar (what was computed, exactly)

Executed read-only from the record's own text (`OCS1`'s `ocs1_formb.py`, `4e011ca167`, which execs
F1's constants, X2's projection, X73's GC2 gas tail, ZN1/ZN3's `zn1_fn` on ZN4's shapes and OTA1's
wrapper): baryons + the ZN1 cold profile, Newtonian lensing, `DeltaSigma = <Sigma>(<R) - Sigma(R)`,
`q`-converted to the data's units, reduced shear, stacked with `ESH1`'s own lens weights over
`ESH1`'s own members (`esh1_grade.py`, `768a59bc5b`; the one cluster with no catalogue gas mass is
out of every model stack). The statistic is `ESH1`'s own `L_out = log10(sum w d / sum w p)` with
`w = 1/sigma^2` over 1.9-3.05 h70^-1 Mpc, combined over the three published z bins by inverse
variance. 63 eRASS1 clusters (41 in M3's gas range), 2 h cells, 2 f\* cells, 17 variants (one baseline, the four families as 14 one-change variants, two gas brackets, one
share-sensitivity point, two envelopes), **272 computed cells** (every variant at both f\* cells,
both h cells, four cluster sets).

**K0 (control).** The harness reproduces `ESH1`'s committed cells and combined level **exactly**:
max |d| = **0.00e+00** over the four sets × two h cells and both combined cells
(`+0.239235924 / +0.251874910`, `sL 0.027826037`, `Z +8.597556 / +9.051771`). The closure bar is
therefore, verbatim, `ESH1`'s own `|Z| <= 2`: **|L| <= 0.055652074** in both h cells.

## 3 · The four families, with their numbers (primary cell, H-Z combined, canonical, f\* 0.034)

Full table in `qw10_decomp.out` / `QW10_G13A_THEORY_results.json`; every row is one substitution
and the checker re-derives `L`, `sL`, `Z` from each cell's own `(R, d, s, p)`.

| variant | what changes | `L_out` (h 0.672) | `Z` | dL | `L_out` (h 0.686) |
|---|---|---|---|---|---|
| BASE | the record's chain as frozen | **+0.239236** | +8.60 | — | +0.251875 |
| V1 | `X := 5.41` (the FITTED share) | +0.227792 | +8.19 | −0.011443 | +0.240541 |
| V3q | `q := 1` (unit convention; **not** record-permitted) | +0.280344 | +10.07 | +0.041108 | +0.280344 |
| V3qi | `q := 1/q` (the two-sided bound, D1) | +0.321620 | +11.56 | +0.082384 | +0.308965 |
| V3los | LOS projection 3.5 Mpc instead of 30 | +0.235564 | +8.47 | −0.003672 | +0.248603 |
| V3misc | `offset_floor` on at d = 0.3 Mpc | +0.243506 | +8.75 | +0.004270 | +0.256266 |
| V3rs | reduced shear off | +0.240736 | +8.65 | +0.001500 | +0.253333 |
| V4notail | cold mass flat beyond `x_edge R200` | +0.238945 | +8.59 | −0.000291 | +0.251591 |
| V4native | cold `rho ~ r^-2.65` to `r_ta` | +0.238957 | +8.59 | −0.000279 | +0.251602 |
| V4iso | cold `rho ~ r^-2` to `r_ta` | +0.238957 | +8.59 | −0.000279 | +0.251602 |
| V4track | `M_c = X M_b(r)` for `r >= R200`, X = 5.271456 | +0.191971 | +6.90 | −0.047265 | +0.205334 |
| **V4track541** | the record's word: **5.41 x the measured baryons at every radius** | **+0.182369** | +6.55 | **−0.056867** | +0.195813 |
| Vg005s | gas `+0.005 + 0.017` (GS4 + 1 SE) | +0.218549 | +7.85 | −0.020687 | +0.231205 |
| Vg111 | gas `+0.111` (X-COP's, excluded by GS4) | +0.112890 | +4.06 | −0.126346 | +0.125722 |
| VX7 | share `X = 7.0` (sensitivity point, §7) | +0.114296 | +4.11 | −0.124940 | +0.127096 |
| MAXFAV | all four conventions, most favourable record-permitted | +0.183123 | +6.58 | −0.056113 | +0.197479 |
| MAXFAVg111 | MAXFAV + X-COP's gas | +0.076603 | +2.75 | −0.162633 | +0.090964 |

**Beside, at f\* 0.0615.** The same cells: BASE **+0.225321 / +0.238048** (Z +8.10 / +8.55; it
reproduces `ESH1`'s committed f\* 0.0615 cells too), V1 **+0.214005 / +0.226601** (dL −0.011316),
V4track541 **+0.170923 / +0.184324** (dL −0.054398), MAXFAV **+0.171679 / +0.186022**. The variant
responses are the same to 0.002 dex at both f\*, as they must be: f\* enters as a common factor on
the baryon profile and moves the baseline by −0.0137 dex.

**V1, the fitted share, in detail.** The chain carries `NAT_RRAT = (NAT_OM - NAT_OB)/NAT_OB =
5.271456179571295` (X73's native background, `x73_all_measured.py` `080f83b751`), in two places:
`Mfair = X M_bt` at `r_ta` and `f_c = X/(1+X)` at `R200`. The record's FITTED share is **5.41**
(`CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`, `481a170ed3`; `BRIEF.md` `393f0a9049`). Swapping
it in **reduces the offset by 0.011443 dex** — the arithmetic of `log10(5.41/5.271456) = 0.011269`
times the measured response `dL/dlog10 X = −1.01497` — leaving **+0.227792** (Z +8.19). It is a
real, one-line, record-fixed correction and it is 21× too small.

**V2, the member fraction, in detail.** The HSC data are not published per tercile, so the member
test is read where the record has both member sets: `ZN4`'s own `G-OUT-M3` and `G-OUT-Mall`
(f\* 0.034, gas +0.005). `log10(meas/pred)` is **+0.175872** on M3 and **+0.189519** on all 326
(h 0.672; −0.013647 dex), so switching the member convention to the full sample makes the offset
**larger**, and the *tercile trend itself* is reproduced by the model: data **+0.153434** vs model
**+0.167081** dex (h 0.672; +0.140520 vs +0.166858 at h 0.686). The 109-of-326 selection is not the
source; it is, to 0.014 dex, already in the formula.

**V3, the projection / h-cell convention, in detail.** The two graded h cells differ by
**0.012639 dex** and **both** are far outside the bar; the LOS truncation moves it 0.0037; the
record's off-centering smoothing (which `ESH1`'s forward model omits) moves it +0.0043; reduced
shear +0.0015. The h-cell distance conversion is **not** a free convention: `q := 1` moves the
offset to +0.280 and `q := 1/q` to +0.322 — **both worse** than the record's own `q`, so the
record's conversion is already the most favourable member of this family. The projection
quadrature itself is converged far below the offset: 20 → 200 LOS nodes changes ΔΣ at the two data
radii by ≤ 5.6 % on one cluster (0.024 dex) and by 0.08 % in the band median
(`qw10_projconv.out`), so 73.5 % cannot be a quadrature artefact.

**V4, the outer-profile continuation, in detail — the sharpest null.** Beyond `x_edge R200`
(~2.2 R200) the continuation is **irrelevant** to this statistic: no tail, the native `r^-2.65`
slope, and an isothermal `r^-2` all move `L_out` by **≤ 0.0003 dex**, because ΔΣ at 1.9-3.05 Mpc is
dominated by the projected inner mass, not by the outer tail. What does matter is the profile
*between* R200 and `x_edge R200`: the record's own **word** normalization — "the cold share is
5.41 x the measured baryons" — imposed at every radius (continuous at R200 by construction and at
`r_ta`, where it equals `Mfair`) moves the offset by **−0.056867** dex, the largest single
record-fixed effect found, and still lands at **+0.182369** (Z +6.55). It is a quarter of the miss (0.0569 of 0.2392).
The reason is visible per cluster: at 2.5 Mpc the record's cold profile carries
`M_c/M_b = 4.227 [3.410, 4.715]` = **0.802 x X**, not `X`; tracking restores it to `X` and raises
the cold-band amplitude by `F_c = 1.1976 [1.0707, 1.4530]`.

## 4 · The exact decomposition

Additive in dex along a path of computed cells (so the sum is exact, `L0 + sum = endpoint` to
`1.4e-17`), primary cell:

```
L0 (BASE, the record's chain, X = 5.271456)                        +0.239236
  -> V1 (the FITTED share 5.41)                                   -0.011443
  -> MAXFAV (all four conventions at their most favourable
             record-permitted values: x 5.41, fair-share tracking,
             miscentering on, LOS 3.5 Mpc, no reduced shear)       -0.044669
  -> MAXFAVg111 (+ X-COP's gas scale +0.111, which GS4 excludes)   -0.106520
                                                          --------
  sum                                                              -0.162633
  endpoint (residual after the most generous admissible + one
  inadmissible lever)                                              +0.076603 = +2.75 sigma_L
```

and the per-family maxima (best single value each, from the table):

```
share                 -0.011443     (V1: 5.41)
member-fraction        0.000000     (the wrong way: the 326-member stack reads 0.013647 larger)
projection / h-cell   -0.003672     (V3los);  h span +0.012639;  q both sides WORSE
continuation          -0.056867     (V4track541); tail-only <= 0.0003
```

The joint envelope `MAXFAV` at **+0.183123** (6.58 σ_L) is the binding statement: **not one, not
two, but all four conventions together** still leave the offset at 3.3× the closure bar. Only the
seventh lever — the gas scale at X-COP's `+0.111`, a value `GS4` measures at `+0.005 ± 0.017` for
the same population — brings it to +0.076603, and still not inside `|Z| <= 2`.

## 5 · The normalization the data would need, against every record-fixed value

`F_req = 10^L0 = 1.734746` on the model's outer ΔΣ. The record-fixed multiplicative factors
available to this formula, each with its source (`qw10_decomp.out`):

| record-fixed factor | value | gap to `F_req` |
|---|---|---|
| fitted share 5.41 / chain 5.271456 | 1.0263 | ×1.6903 (+0.2280 dex) |
| (1+5.41)/(1+5.271456), the R200-side | 1.0221 | ×1.6973 (+0.2297) |
| 10^(+0.005), GS4's measured eRASS1 gas | 1.0116 | ×1.7149 (+0.2342) |
| 10^(+0.022), GS4 measured + 1 SE | 1.0520 | ×1.6491 (+0.2172) |
| 10^(+0.092), ZN3's hydrostatic-free gas | 1.2359 | ×1.4036 (+0.1472) |
| 10^(+0.111), X-COP's gas (GS4 excludes) | **1.2912** | ×1.3435 (**+0.1282**) |
| 1.0615/1.034, the two f\* cells | 1.0266 | ×1.6898 (+0.2278) |
| 0.686/0.672, the two h cells | 1.0208 | ×1.6993 (+0.2303) |

**No record-fixed value comes within 0.128 dex of the requirement, and the largest one is the very
gas scale the record's own measurement excludes.** In share units: `dL/dlog10 X = −1.01497` per
decade (agreement of two finite differences **0.14 %**), so the bar needs **X = 8.227** and a zero
offset **X = 9.334** under the native shape (per cell 7.995 / 8.227 and 9.071 / 9.334), or
**X = 7.435** with fair-share tracking (per cell 7.212 / 7.435; zero offset 8.436) — against
**5.41** FITTED and **5.271456** in the chain. In mass terms the model's outer amplitude must rise
by 1.735 (74 %), where the cold component already supplies 81.9 % of it.

## 6 · What the row would read — and what it does not read

Under the largest record-fixed normalization (`V4track541`) the level still reads **+0.182369 /
+0.195813** (Z +6.55 / +7.04), so the row would still **FAILS**. On the grader side the required
rise is smaller in ratio but not in kind: `|Z| <= 2` needs the model's outer amplitude
**×1.2727** at h 0.672 (`pred >= 1.324007` against `1.040287`) and **×1.2472** at h 0.686
(`1.274149` against `1.021575`) — i.e. **8.04× / 12.71×** on the grader's excess `pred - 1`.
**This lane prints no mapped `|Z|`**: the grader's denominator is the law-lensed baryon profile
with the record's EFE table, which this lane does not build, and the frozen §8 branch is not
reached because no variant qualifies. That exact recomputation is the named open step.

## 7 · Controls, twins, machinery

- **Checker `qw10_check.py`: PASS, 11/11** (`qw10_check.out`; the suite including twins and controls is
  `qw10_check_suite.out`). C1 every cell's `L`, `sL`, `Z`
  rebuilt from its own `(R,d,s,p)` (max |d| 0.00e+00); C2 the H-Z combination rebuilt from the three
  z bins (0.00e+00); C3 the `dL` column and the `closes` flags; C4 `F_req = 10^L0`, the best
  record-fixed factor and the dex column; C5 the share sensitivity smooth (0.14 %) and `X_req`;
  C6 the path sums to its endpoint; C7 K0 against `ESH1`'s committed cells (0.00e+00); C8 K1
  `Z = (meas-pred)/s` and `dM` from the ratios; C9 the word follows the frozen rule; C10 one
  substitution per variant (V4track541 = the word statement), the footing check (0.00e+00) and the
  tercile trend; C11 the chain's share **is** the record's `NAT_RRAT` and every input sha256
  matches.
- **Twins 6/6 FAIL on content** (`twins/`, `qw10_check_suite.out`): T1 "the 5.41 share closes it";
  T2 "the baseline reproduces the data level"; T3 "the member convention explains it" (dM forced to
  −0.200 with the sign flipped); T4 one cell's outer-band model points permuted; T5 "`F_req` is a
  record-fixed value"; T6 the share sensitivity sign flipped. Each is a *content* mutation caught
  by recomputation, not by comparison to itself.
- **Controls 3/3 PASS** (`controls/`): byte copy, no-op re-save, key re-ordering — each read through
  the full checker, exit 0.
- **Machinery.** No network. One thread per job (`OMP_NUM_THREADS=1`, `OMP`-family pinned);
  `PYTHONHASHSEED=0`; `nice -n 10`. Wall, measured: chain **259-371 s** (17 variants × 2 f\* × 2 h × 4
  sets, 272 cells, 63 clusters; warm/cold), decomposition < 1 s, checker ~ 5 s (it re-imports the
  record's module to pin `NAT_RRAT`), suite ~ 90 s, quadrature probe ~ 2 s. Peak RSS (chain,
  `/usr/bin/time -l`) **348 MB**. **The chain is deterministic**: a full re-run wrote a
  byte-identical `qw10_cells.json` (sha256 `3a6021545dfd1354...`).
  Every printed number is in a committed `.out` and in `QW10_G13A_THEORY_results.json`, which also
  carries the sha256 of every input and each cell's own `(R, d, s, p)`.
- **Departures** (`DEPARTURES.md`, D1-D6) and **sources** (`SOURCES.md`, every record file with its
  commit pin; §9's sibling lane is listed there too).

## 8 · What this lane does not say, and the open steps it names

**Does not say:**
- that form B passes G13a — it does not; the row stays **`FAILS`** at 4.41 / 4.07;
- that the offset is a *mechanism* miss — it is a **level** miss of the absolute outer amplitude
  (1.61-1.74×) at fixed shape; the shape passes (`A = +0.027862`, `Z_A = +0.808`, H-Z combined,
  `ESH1`);
- that any single record-fixed normalization was left untested — the four families were exhausted at
  the record's own values, plus the two-sided `q`, plus the record's two gas brackets;
- that the required normalization is impossible for the record *in principle* — only that **no
  value the record fixes** equals it (X ≈ 8.0-9.1 against 5.41; `F_req` 1.735 against 1.291).

**Open steps, named exactly:**
1. **D13-B** (unchanged, `QW9` §7 item 1): the survey-team stacked outer ΔΣ for the same 326 eRASS1
   clusters (M3 = 109) with a covariance. Nothing here substitutes for it; if it lands and reads
   high with respect to form B, this lane's numbers say what the formula would need.
2. **The exact grader recomputation under a future qualifying normalization** (`FROZEN_CRITERIA` §8):
   the G13a `pred` rebuilt with the law-lensed baryon baseline and the record's EFE table, which this
   lane does not build.
3. **The cold share's value as the live question.** This lane measures the response
   (`dL/dlog10 X = −1.01497`, 0.14 % smooth) and the requirement (X ≈ 8.2-9.3; §9). Whether any
   *record* route could fix the share that high is a different lane's question; the record's own
   decision already reads 5.41 as a free FITTED initial condition
   (`CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`).
4. **Where the level actually goes wrong**: the offset is present already in the anchor band
   (0.5-1.4 Mpc, +0.207760, Z +10.23), where the cold share is still near the fair share and the
   continuum is well tested — so a baryon-mass or `Sigma_crit` systematic (the record's `GS4`
   ±0.017 on the gas, the stellar `f*`, the HSC `Sigma_crit` calibration) and not the outer
   continuation is where a one-lever answer would have to come from. Form B's side uses no
   hydrostatic mass, so `(1-b)` cannot move it (PREREG §1(d)).

## 9 · Reconciliation with the sibling lane `QW12_SHARE_NINE` (landed after this lane's freeze)

`QW12_SHARE_NINE` (criteria `9434b31f12`) read this lane's `qw10_chain.py` and `qw10_cells.json`
from the working tree before this lane's result commit and re-ran the share as a scan, with a K3
identity that reads this lane's `L0` exactly. Its independent numbers agree with this lane's, cell
for cell: at `X = 5.41` it reads native **+0.228 / +0.241** and tracking **+0.182 / +0.196** (this
lane: +0.227792 / +0.240541 and +0.182369 / +0.195813); at `X = 8.0` native **+0.056 / +0.070**
(FAILS both cells) and tracking **+0.034 / +0.047** (PASSES); at `X = 8.9683` native
**+0.007 / +0.020** (PASSES). **So the bar is crossed between X = 8.0 and X = 8.97 in the native
shape**, which brackets this lane's extrapolated `X_req = 8.227`; and the tracking crossing below
8.0 brackets `7.435`. No number in either lane moves.

Its reading beside, attributed and not adopted here: at those shares the CMB's `omega_cdm` fails
G14 (Delta chi2 +900 to +5450 against a line of 6.18), G11a gets worse, and G0b's delivery stays
39x short — i.e. **the share is not available as a one-lever fix**, which is what this lane's
`OFFSET-IRREDUCIBLE` says from the normalization side.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
