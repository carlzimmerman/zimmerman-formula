# FROZEN_CRITERIA — QW11_MONKEY_REPIN

Lane `qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN`, qwen_4_push wave 2026-12-12.
This file is committed **ALONE**, pathspec-only, through a private `GIT_INDEX_FILE`
(`write-tree` / `commit-tree` / `update-ref` CAS), before the lane contains any script,
data table, config, candidate row, number, `.out` or `.json`. No threshold, test, target row,
word or acceptance rule below may move after this commit; every deviation is a
`DEPARTURES.md` entry (D1..Dn). **Adopts nothing; changes no gate word.** `kappa = 1/2`,
the share `5.41` and `L*` are **FITTED**. Footings are never pooled; every number below is
per footing. No network except localhost Ollama; in session 1 Ollama is not called (D1).
Nothing in `QW_MONKEY_LAB/` is edited: the live engines (`click/click_engine_v2.py`,
`action/action_engine.py`), their `state.pkl` and the run dirs `action_runs/a1`,
`click_runs/main`, `click_runs_v2/v2` stay untouched. The pinned successor copies live in
this lane; only the two NEW run dirs `QW_MONKEY_LAB/click_runs_v3/` and
`QW_MONKEY_LAB/action_runs/a2/` are created.

## 1 · Footings, kernel, and the identification control

The lab's `qwenlib.py` pins `A0_CAN = 9.3619e-11`, `A0_ALT = 1.1279e-10`
(`qwen_4_push/QW_MONKEY_LAB/AUDIT_2026_12_13.md` defect 1). The record's footings are:

| footing | `a0` [m s^-2] | source |
|---|---|---|
| canonical | **`9.360324825027975e-11`** | `closure_2026_11_10/CLS2…/FROZEN_CRITERIA.md` §44; `QW8_KERNEL_ATTR/FROZEN_CRITERIA.md` §32 |
| alt | **`1.1312035414413022e-10`** | same two files |

Pinned successor constants: exactly those two, used by every number in this lane. Kernel:
**form B** (`mu = sqrt(z)/(1+sqrt(z))`, `nu(y) = (1 + sqrt(1 + 4/y))/2`), the record's closing
law (`QW8_DR4_KERNEL/REPORT.md` §3 row K-AQUAL). `G = 6.6743e-11`, `MSUN = 1.989e30`,
`AU = 1.495978707e11` (qwenlib values, unchanged).

**Identification control (pre-registered, reproduced by `pinned/build_data_v3.py`).** The
record's frozen EFE asymptote `gamma_v` (`QW8_BAND_TOP/REPORT.md` §1: `1.177377080` /
`1.212800198`, from `QW8_EFE_ASYMPTOTE` W1, `w = 1/3`) computed from the tensor
`gamma_v = sqrt((B_par + 2 B_perp)/3)`, `B_par = nu_e`, `B_perp = nu_e/sqrt(1+L0)`, at
`x_e = 1.9 a0_can/a0_f`, must read `1.177377080` / `1.212800198` on the footings above to
`<= 1e-9`, and must read `1.177371121` / `1.212584087` at the banks' rounded footings
(`9.36e-11` / `1.13e-10`). The record's printed number therefore *identifies* these footings;
the stale pair is excluded by the same control.

## 2 · Target data (frozen): the record's gates, not the lab's stale rows

The v2 tables are `click/data_mmr1.json` (`closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json`,
258 rows per footing) + `click/data_g2_g10c.json` (HUD-G10c 105 rows and one WB-G2 row).
`pinned/data_v3.json` is built from those files only; no row is invented, no value is
re-measured, no data file outside `click/` is read. Row per footing, with the six v2
variables (`lMb, lSig, lyN, lVb, lrta, lz1`) and `fg` from `click/data_v2_gas.json` carried
unchanged (`fg` flags preserved: SPARC/HUD measured, SLACS/WB stated, G13a/KiDS/X-COP one
flagged family constant `0.5`).

| family | v2 rows | v3 rows | treatment |
|---|---|---|---|
| SPARC | 153 | **153** | kept; the control family |
| SLACS | 70 | **70** | kept |
| X-COP | 12 | **12** | kept |
| KiDS-ISO | 12 | **12** | kept (G11a's isolated control) |
| KiDS-G11a | 8 | **8** | kept |
| G13a | 3 | **1** | **replaced** (below) |
| HUD-G10c | 105 | **105** | kept; mean log10 R `-0.3917381` / `-0.4297343` |
| G2 | 1 | **2** | **replaced by the band** (below) |
| **total** | 364 | **363** | |

**2a · G13a — the independent HSC level.** The three stale rows `G-OUT-M1/M2/M3` (mean
log10 R `-0.0241` can / `-0.0629` alt, audit defect 2) are **removed**. They are the
KiDS-1000 rows the audit rejects as the target. The record's G13a datum is the independent
HSC-SSP (ESH1, Okabe+2025) level on the same eRASS1 clusters:
**`+0.239 ± 0.028` dex (Z `+8.598`) canonical / `+0.252 ± 0.028` dex (Z `+9.052`) alt above
form B**, shape `A = +0.028 ± 0.034` dex (Z `+0.81` / `+0.79`) **PASSES**
(`QW9_G13A_SHEAR_READING/REPORT.md` §3 table; `WAVE5_STATUS`).

- **One row**, because the datum is one level. `y = +0.239` (can) / `+0.252` (alt),
  `sig = 0.028` (the printed error; computed Z `8.536` / `9.000`, i.e. within 0.06 of the
  printed Z — a control, not a new number). `log10 R = y`.
- **Feature vector** = the record's own `G-OUT-M3` row (the OUTER bin 2.06-3.0 Mpc, eRASS1
  clusters): `Mb_tot`, `Sigma_b`, `yN`, `V_b`, `r_over_rta`, `z`, `fg` as stored. **Stated
  approximation:** the HSC stack holds 63 eRASS1 clusters in the gas range, the M3 stack 109;
  the row's x-vector is the record's row for the same bin and class, not a new measurement.
- The **shape** datum (passes) is recorded in `data_v3.json` metadata and is **not** scored
  as a row (it is a difference of bins, not an absolute level).
- Because one row cannot be split three ways, **G13a is never sealed**; it is graded by its
  own frozen level test (§4c). G13a's gate word stays **FAILS / FAILS**.

**2b · G2 — the band, not one row.** The single `RAW2_A1_pooled_7416` row (`R` `0.959266` can
/ `0.943427` alt, `sig` `0.048` / `0.043`) is a **measurement** and is not the gate. The
gate is Amendment 10's band on the framework's `gamma_v`:
**`[1.1614, 1.1814]` canonical / `[1.1917, 1.2267]` alt** (`qwenlib.GAMMA_BAND_CAN/ALT`;
`QW8_BAND_TOP` §1 "registered K-ROUTEA band"; `QW8_BAND_KAQUAL` §1). In the lab's construction
`R = (gamma/anchor)^2`, `anchor` = the band floor (`gamma_hat + 0.38/0.60 sigma_b`), so band
membership is exactly

    1 <= R <= R_hi,   R_hi = (top/floor)^2 = 1.034737741 (can) / 1.059602201 (alt).

- **Two rows** with the record WB row's feature vector: `R_lo = 1.0` and `R_hi` as above,
  each `sig = log10(R_hi)/2` = `0.007415145` (can) / `0.012571426` (alt) dex, so that the
  frozen score `1 + ((log10 R - centre)/half)^2` is `1..2` inside the band and `>2` outside.
  Two rows `< 3` ⇒ **G2 is never sealed**; graded by its own frozen band test (§4d).
- **Information, not the gate:** the DR4 measurement `g = 1.1375 ± 0.0475` can /
  `1.1575 ± 0.0487` alt, `sigma_b = 0.06291` / `0.05720`, `z_N = +2.186` / `+2.754`,
  `z_A = +0.380` / `+0.598`, label **UNDECIDED** (`QW8_DR4_KERNEL` §1); and the record's own
  sealed wide-binary prediction is the screened **null** `gamma_r - 1 ≈ 2e-5` at 20 kAU
  (`IMPOSSIBILITY_SCOPE_2026_12_13.md` §2 G2). G2's gate word stays **FAILS / FAILS**.

**2c · Controls the build must reproduce (bars frozen here).**

| id | control | frozen value | bar |
|---|---|---|---|
| C1 | `gamma_v` at §1 footings | `1.177377080` / `1.212800198` | `1e-9` |
| C2 | `yN_can/yN_alt` on the 255 rows with identical `Mb/Sigma/Vb` | `0.827466407` (vs `a0_can/a0_alt` `0.827466011`) | `1e-6`; stale ratio `0.830029` fails it |
| C3 | implied `a0_can` from `R·yN·a0·nu_B(yN)` cross-footing, median | `9.360329e-11` | `1e-6` rel |
| C4 | stale G13a rows mean log10 R (removed rows) | `-0.0241` / `-0.0629` | `1e-3` |
| C5 | HUD-G10c mean log10 R | `-0.3917381` / `-0.4297343` | `1e-6` |
| C6 | SPARC law-alone `chi2/n` (`sigma^2 = sig^2 + 0.1^2`) | `1.428164` / `1.516738` | `1e-5` |
| C7 | form B's own `gamma_v` inside the G2 band | inside, band `chi2` `1.360531` / `1.045217` | `1e-5` |

C6 fixes the SPARC control line for this lane: the record's `0.0660` dex is G10a's
**exact-field rms** (`QW7_RAR_EVIDENCE` D1) on a different estimator (the MMR1 SPARC rows have
rms `0.1440978` / `0.1498937` dex); grading the MMR1 rows against `0.0660` would be a category
error. The control is the record's own law on these rows, and "no regression" means
`chi2(candidate) <= chi2(law)` on SPARC, both footings (§5).

## 3 · Scoring (frozen, verbatim from the lab's criteria)

`log10 R = a + b f(x)`, `(a, b)` by weighted least squares on the search half; per family
`chi2/n` with `sigma^2 = sig^2 + SINT^2`, `SINT = 0.10` dex; families weigh equally;
complexity `+0.01` per formula node; lower is better. One formula per (target, footing); no
scaling is allowed on the sealed half. The null population evolves on ratios shuffled
**within each family** (fixed permutation per footing, new seed).

## 4 · The click rule (frozen, exact — the audit's defect 3 closed)

On **each** footing separately, for the candidate with `(a, b)` frozen from that footing's
search half, and with **no wall**:

    (A) sealed < law_alone                 (the law is R = 1, a = b = 0, NOT fitted)
    (B) sealed < family_means              (per family: the search-half weighted mean of y,
                                            applied to the sealed rows; no free parameter)
    (C) sealed < 0.8 * null_SEALED         (the null population's best genome, with its own
                                            (a, b) from its shuffled search half, scored on
                                            the sealed rows with the within-family shuffle
                                            applied; if it cannot be computed the test FAILS)
    (D) every family |z_k| <= 2,  z_k = mean(r_k) * sqrt(n_k) on the sealed rows,
                                            r = (y - a - b f)/sigma

(a) A **sealable** family has `>= 3` rows; one third of its rows are sealed at run creation
with the run's seed and are never scored in the search.
(b) A **non-sealable** family (`< 3` rows) cannot enter (A)-(D); its own frozen datum test
substitutes: **G13a** `|(pred - level)/0.028| <= 2`; **G2** `1 <= R_pred <= R_hi`. The
sealed quantities in (A)-(C) are computed over the sealable families of the target only.
(c) A target's click = (A)-(D) on every sealable family of the target **and** the datum test
on every non-sealable family of the target, on **BOTH** footings.
(d) A click is a **CANDIDATE for a frozen lane, never a result**. No gate word moves.

## 5 · Gates-passed key (the spec's second key, `05_MONKEY_V2_FOR_17` §2)

Gates, frozen: **G13a** (level), **G2** (band), **G10c** (`HUD-G10c`), **G11a**
(`KiDS-G11a` + `KiDS-ISO`), **CENTRES** (`SLACS` + `X-COP`). A gate is **passed** iff its
families' §4 tests pass on **both** footings with the candidate's `(a, b)` from its own
target's search half. Ranking of candidates: **(1)** gates passed (0-5, higher first);
**(2)** SPARC no-regression (`chi2(SPARC) <= chi2(law on SPARC)` on both footings);
**(3)** the worse-footing search `chi2`. Off-target gate cards are out-of-sample by
construction and are printed with that flag.

## 6 · Runs (new dirs, new seeds, frozen before launch)

| run | dir | engine | seed | pop | session-1 bound |
|---|---|---|---|---|---|
| `v3` | `QW_MONKEY_LAB/click_runs_v3/` | `pinned/click_engine_v3.py` | **`20261215`** | 200 | 20 000 generations |
| `a2` | `QW_MONKEY_LAB/action_runs/a2/` | `pinned/action_engine_v3.py` | **`20261216`** | 60 | 12 generations |

Both seeds are new and distinct from the live runs (`20261213`, `20261214`); the sealed third
is therefore a **new** third and no v2/a1 selection is reused. Both runs are resumable with
the same command. Report: `pinned/click_report_v3.py --run v3` (reads only
`hall_of_fame.jsonl` + `state.pkl`) and `pinned/action_report_v3.py --run a2`.

## 7 · Words

- **RE-PINNED** if the pinned package builds, C1-C7 pass, both new runs launch, save and
  report, and the report grades every candidate by §4/§5 with no fabricated number.
- **BLOCKED** only with the exact obstruction named (file, missing datum, failing control).
- A click is a **CANDIDATE for a frozen lane, never a result**; no gate word changes.

## 8 · Twins (must fail on content) and controls (must reproduce the record)

Twins, each of which the grader must **reject**: T1 a formula that passes (B) and (D) but
fails (A) `sealed < law` (the exact v2 gap — v2's report would call it a click); T2 a formula
that passes (A), (B), (D) but fails (C) `sealed < 0.8 null_sealed`; T3 a formula that reaches
the G13a level but breaks SPARC (gates-passed must not reward it); T4 a formula that sits in
the G2 band but fails G13a; T5 the stale G13a three-row target read as a click (must not be a
click on the record's datum); T6 a formula that only separates families by redshift (the
known artifact class) must not pass (B). Controls, each of which must **reproduce**: C1-C7
above, plus C8 the law (`R = 1`) as a genome scores `sealed == law_alone` exactly on every
target/footing, and C9 the pinned engine's per-generation accounting (evals) is monotone and
is printed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
