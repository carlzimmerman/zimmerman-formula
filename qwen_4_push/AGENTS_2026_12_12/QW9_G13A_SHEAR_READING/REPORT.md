# QW9_G13A_SHEAR_READING · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_G13A_SHEAR_READING`, qwen_4_push wave 2026-12-12.
Frozen criteria: `FROZEN_CRITERIA.md`, committed alone first (**190454f247**, wording clarification
**d2726c7334** = D1, both before any script, candidate row or number). Branch `main`; pathspec commits
only through a private `GIT_INDEX_FILE`. `kappa = 1/2`, the share `5.41` and `L*` are **FITTED**.
Footings are read side by side and never pooled. **Information only: adopts nothing; changes no gate
word.** No network; nothing fetched; nothing deleted; every number below is printed by a committed
script and captured in `se_*.out` / `*.json`.

## 1 · The answer

**Lane word: `NO-DATA`.** The committed record holds **no admissible independent outer-shear
measurement of the eRASS1 G-OUT-M3 clusters**. Sixteen candidates were graded against the five frozen
admissibility tests; **0 pass**. The PASS branch of G13a's registered decider is therefore not reached,
and the row **cannot close on existing data**.

**The registered label on the record's inputs (FROZEN_CRITERIA §6, f\* 0.034, `|Z| <= 2` in both h cells):**

| input | footing | h 0.672 | h 0.686 | word |
|---|---|---|---|---|
| KiDS-1000, G-OUT-M3 (ZN4, the row's own stack) | canonical | **+4.408134** | **+4.073681** | **FAILS** |
| KiDS-1000 | alt | **+4.407494** | **+4.069612** | **FAILS** |
| KiDS-Legacy (KLC1, PRX1's D13-B by name) | canonical | **+3.663211** | **+3.378845** | **FAILS** |
| KiDS-Legacy | alt | **+3.662232** | **+3.377606** | **FAILS** |

KLC1's six frozen variants do not flip the Legacy word: F0615 +3.377/+3.161, LEAK0 +3.658/+3.374,
RANDOFF +3.926/+3.520, PZ03 +3.211/+3.002, MLO +3.846/+3.518, MHI +3.480/+3.239 (canonical, h 0.672
/ h 0.686; alt within 0.002). The smallest miss anywhere is **+3.002**. No variant is FRAGILE
(`se_label.out`).

**The absence, in one sentence.** The missing datum is a **survey-team-produced stacked outer
tangential shear at 1.42-3 Mpc for the same 326 eRASS1 clusters (G-OUT-M3 = 109) with its covariance,
in the frozen grader's OUTER bins**, from DES Y3/Y6, HSC-Y3, Euclid, or a published KiDS-Legacy
profile; nothing of that form is on the record, and at today's measured amplitude a PASS needs the
band amplitude to fall **18.2 % (h 0.672) / 16.6 % (h 0.686)** — no improvement in precision can do it.

## 2 · What was audited, and how (Q1)

The scan is frozen in `FROZEN_CRITERIA.md` §3 and reproduced by `se_scan.py` (ripgrep 15.2.0, config
sha256 `46be2cce…3946ce`; `se_scan.out`, `se_scan.json`): 44 record roots (`closure_*`, `cw_lanes_*`,
`astra_*`, `qwen_4_push`, `rebuild_2026_10_22`, `particle_path_a`, `covariant_push_*`,
`compatibility_matrix_*`), the file types of §3, the token sets of §3.

| scan figure | value |
|---|---|
| files hit on a row token (group A) | 5,540 |
| files hit on a survey token (group B) | 4,507 |
| files hit on an h-cell token (group C) | 6,998 |
| files containing `G-OUT-M3` | 4,178 (list sha256 `7d007b9a…b66176`) |
| files containing `G-OUT-M3` **and** a specific independent-survey phrase | 46 (`se_scan.out`) |
| shear/lensing data files on disk (name filter) | 950, of which the shear catalogues are **two**: `KiDS_DR4.1_SOM_gold_WL_cat.fits` (KiDS-1000) and `klg1_kids_legacy/` (a deeper re-processing of the same survey) |

No DES, HSC or Euclid **cluster-shear catalogue** is on disk. The independent-survey material the
record holds is: figure-extracted stacked profiles from published papers (ESH1/CAG4: HSC-SSP × eRASS1,
Okabe et al. 2025; OCS1R: Planck/ACT × HSC-Y3; SPL1: AMICO/redMaPPer; CAG2: LoCuSS/CCCP/CLASH/XXL ×
HSC), and literature pointers with no numbers (RT20).

**The admissibility tests** (FROZEN_CRITERIA §5; a candidate is admissible iff all pass — five tests,
A1 and A2 each split in two): A1a same 109-cluster sample (or ≥ 104 of them), A1b the grader's two
OUTER bins with the grader's weights and Σ_crit, A2a a survey other than KiDS-1000 or a deeper KiDS
release, A2b the profile produced by that survey's team, A3 a covariance (or per-bin errors with
correlation) able to replace the grader's `s`, A4 pours into ZN4's G-OUT-M3 grader with only profile +
covariance replaced, A5 numbers on the record.

### The table (16 candidates, 0 admissible; full text in `se_candidates.out`)

| id | survey / family | A1a | A1b | A2a | A2b | A3 | A4 | A5 | verdict |
|---|---|---|---|---|---|---|---|---|---|
| KIDS1000_ZN4 | KiDS-1000, baseline | T | T | F | F | T | T | T | INADMISSIBLE |
| LEGACY_KLC1 | KiDS-Legacy, D13-B by name | T | T | T | **F** | T | T | T | INADMISSIBLE |
| HSC_ESH1 | HSC-SSP × eRASS1 (63) | **F** | **F** | T | T | **F** | **F** | T | INADMISSIBLE |
| HSC_ERASS1_CAG4 | HSC-SSP × eRASS1 (63), blind | **F** | **F** | T | T | **F** | **F** | T | INADMISSIBLE |
| HSC_PLANCK_OCS1R | Planck PSZ2 × HSC-Y3 (19) | **F** | **F** | T | T | **F** | **F** | T | INADMISSIBLE |
| HSC_ACT_OCS1R | ACT DR5 × HSC-Y3 | **F** | **F** | T | T | **F** | **F** | T | INADMISSIBLE |
| DESY3_ESH1AUX | DES Y3 (raw \|g_t\|) | F | F | T | T | F | F | **F** | INADMISSIBLE |
| POINTERS_RT20 | DES Y3/Y6/HSC papers | F | F | F | F | F | F | **F** | INADMISSIBLE |
| SPL1_OTHER_STACKS | AMICO / DES Y1 redMaPPer | **F** | **F** | F | T | F | F | T | INADMISSIBLE |
| CAG2_MASS_RATIO | LoCuSS/CCCP/CLASH/XXL×HSC | **F** | **F** | T | T | F | F | T | INADMISSIBLE |
| CSC1_CORNER | KiDS-1000, data-side corner | T | T | F | F | T | T | T | INADMISSIBLE |
| RAW13_V1 | KiDS-1000, raw-gas re-analysis | T | T | F | F | T | T | T | INADMISSIBLE |
| RAW13B_APEC | KiDS-1000, raw-gas + APEC | T | T | F | F | T | T | T | INADMISSIBLE |
| FXG13_A6 | KiDS-1000, within-record arms | T | T | F | F | T | T | T | INADMISSIBLE |
| VG13_ROUTE | KiDS-1000, fitted profile | T | T | F | F | T | T | T | INADMISSIBLE |
| QW5_USHAPE | KiDS-1000, theory-side U-shape | T | T | F | F | T | T | T | INADMISSIBLE |

Every quote in every row was found verbatim in its named committed file (control C3); every verdict is
computed from its 5-tuple (C4), never typed.

**The two families.** All **same-survey** rows fail A2a/A2b (the shear is KiDS-1000, or its deeper
release, analysed by the record's own chain). All **independent-survey** rows fail A1a/A1b — not the
109-cluster sample, not the grader's band — and the HSC stacks also fail A3 (diagonal errors only) and
A4 (a dex level, not the band amplitude). No row is both independent and the same measurement.

**Every `|Z| <= 2` reading in the record is same-survey, and none of them is a datum**: the lowest
same-survey cells are RAW13b's APEC primary at f\* 0.0615 (+1.733 / +1.534) and CSC1's generous corner
at f\* 0.0615 (+1.751 / +1.673) — both **NOT EVALUABLE** by their own frozen controls (K1 slope plant;
K0c by 1.3e-4), and both the same KiDS-1000 shear with a changed gas or a systematic corner. VG13's
alt cell +1.962 is inside by 0.038 on a profile with six tuned choices (A fitted, off-grid shape) and
its canonical cell +2.009 **FAILS**. QW5_CLUSTER_U_DYN's U-shape (+0.551 / +0.328) is a theory-side
profile whose own lane proves the record cannot form it (`NO-GO (scoped)`).

## 3 · The label (Q2), and the two independent readings

The label rule is PRX1 §1(b) verbatim: ZN4's G-OUT-M3 `Z`, the frozen grader with only the shear
profile and its covariance replaced; `|Z| <= 2` in both h cells at the primary f\* 0.034. Z is rebuilt
from each cell's own `meas`, `pred`, `s` (K0/K1, bar 1e-9, exact: `se_label.out`).

**The only D13-B-by-name run (KLC1, KiDS-Legacy) reads FAILS at 3.38-3.66**, and no variant flips it.
KLC1 itself says why it is not the independent test: *"It is a deeper release, not an independent
survey"*; *"A DES, HSC or Euclid profile would be the independent check; none is on disk"* (`KLC1_CRITERIA.md`
§1). Its own word is a RESULT for Carl's decision, not a gate word.

**The independent measurements, each in its own statistic (information only, never converted):**

| reading | clusters | its own statistic | value | its label by the same `|Z| <= 2` rule |
|---|---|---|---|---|
| HSC-SSP, ESH1 (Okabe+2025) | 63 eRASS1, 41 in M3's gas range | level L_out 2-3 Mpc | **+0.239 ± 0.028 / +0.252 ± 0.028 dex** (Z +8.598 / +9.052) | **FAILS** |
| HSC-SSP, ESH1 | same | shape A = L_out − L_anchor | +0.028 ± 0.034 / +0.027 ± 0.034 (Z +0.81 / +0.79) | PASSES |
| HSC-SSP × eRASS1, CAG4 (blind) | 63 (same list) | level IN / OUT | +0.223 ± 0.020 (+11.0) / +0.289 ± 0.038 (+7.6) | read **STILL FAILS**, formal word **NOT EVALUABLE** (K2 by 0.003 dex) |
| Planck PSZ2 × HSC-Y3, OCS1R | 19 Planck | r_out 2-3 Mpc dex | −0.092 … −0.107 dex, Z_out −1.92 / −1.97 / −2.17 / −2.24 | crosses 2 in two of four cells (its own word: NO VERDICT, cell-dependent) |
| ACT DR5 × HSC-Y3, OCS1R | ACT SZ bins | r_out 2-3 Mpc dex | +0.177 … +0.206 dex, Z_out +5.07 / +4.16 / +4.74 / +3.91 | **FAILS** (data above form B) |
| DES Y3 (Grandis+2024) | richness-selected | raw \|g_t\|, no errors | — | **NOT EVALUABLE** |

So the independent survey that measured the **same population** (HSC-SSP on eRASS1 clusters) puts the
data **+0.24 dex above form B** at 2-3 Mpc, i.e. form B's amplitude is **too low** there by Z_L = +8.6/+9.1 (6.6-7.1σ past the 2σ
edge); it agrees on the shape (PASSES) and disagrees on the level in the same direction as
the KiDS row. The independent stacks on **other** clusters do not all point the same way: Planck ×
HSC-Y3 has form B **above** the data at ~1.9-2.2σ, and CAG2 finds form B **passing** the per-cluster
mass ratio on massive gas-rich clusters (+0.004 to +0.029 ± 0.011) while XXL × HSC is undecided. None of
this is D13-B, and none of it reaches `|Z| <= 2` on the same sample in the grader's form.

## 4 · The absence statement (Q3): what datum, from where, at what precision

**What.** Outer tangential shear at 1.42-3 Mpc around the same eRASS1 G-OUT-M3 clusters, in the frozen
grader's two OUTER bins (1.42-2.06 and 2.06-3.0 Mpc physical), with its covariance, poured into ZN4's
G-OUT-M3 grader with only the shear profile and its covariance replaced (PRX1 §1(a) D13-B and §1(b),
quoted verbatim in `se_absence.out`).

**From where.** A survey other than KiDS-1000 whose **own team** produced the profile: DES Y3/Y6,
HSC-Y3, Euclid, or a published KiDS-Legacy profile. On disk the record holds no such catalogue (two
KiDS shear catalogues only) and no such profile; PRX1 itself writes "Whether such a profile is public:
UNKNOWN WITHOUT A FETCH", and this lane made no fetch. RT20's pointers (Grandis+2024 eRASS1 × DES Y3;
the eRASS1 × HSC-Y3 A&A 2025 paper; Kleinebreil+2025) are citations, not data: DES's published figure
is raw |g_t| with no errors, hence NOT EVALUABLE.

**At what precision** (frozen algebra §7; `se_absence.out`, `se_label.out`):

| quantity (per h cell, f\* 0.034) | h 0.672 | h 0.686 |
|---|---|---|
| today's KiDS-1000 band amplitude `r = A/pred` | 1.499242 | 1.485693 |
| today's error `s` | 0.117817 | 0.121800 |
| amplitude a PASS needs at today's `s`: `A* = pred + 2s` | **1.275922** | **1.265174** |
| that as `r*`, and the fall from today's `r` | 1.226510, **−18.19 %** | 1.238454, **−16.64 %** |
| error a PASS needs at today's amplitude: `s*` | 0.259678 (**2.204×**) | 0.248086 (**2.037×**) |
| error a 3σ decision either way needs | 0.173118 | 0.165391 |
| shortfall in Z today | 2.408 | 2.074 |
| on KiDS-Legacy, canonical: `r`, `r*` (−fall), `s*` (×), shortfall | 1.404058 → 1.220603 (−13.07 %), 0.209617 (1.832×), 1.663 | 1.489108 → 1.289512 (−13.40 %), 0.249274 (1.689×), 1.379 |

The 3σ-decision column says the point that matters: **today's precision already decides the row, and
more precision cannot pass it** — Z grows with 1/s, so a PASS needs a *lower central amplitude*, not a
better error.

**In physical units** (RT20, bin 2.06-3 Mpc, h 0.672, quoted not recomputed): data 39.2 ± 3.8
M_sun/pc² against form B's 22.6 — a 4.37σ gap; a PASS needs that bin at or below **30.2** at today's
error, or an error of at least **8.3**.

## 5 · Why the word is `NO-DATA` and not `PASS` or `FAILS`

FROZEN_CRITERIA §8 fixes the logic: `PASS` needs an admissible candidate reading PASSES; `FAILS` would
be an admissible measurement that reads FAILS; `NO-DATA` is the empty admissible set. The set is empty,
so the word is `NO-DATA` — **and the answer is robust to the most generous reading of the one
arguable row**: even if KLC1's KiDS-Legacy were admitted despite PRX1's "Produced by those survey
teams" (A2b), its label is **FAILS at +3.663/+3.379**, so no reading of the record yields PASS. The
row therefore **cannot close** on existing data; `NO-DATA` names *what is missing*, and it changes no
gate word: **G13a stays FAILS**.

`NO-DATA` is not `PASSES`, not `FAILS`, and not a new gate word. Beside it, unmoved: the like-for-like
word is **CANNOT BE DECIDED** (PRX1 §1(c) last row; D13-L1 and D13-L2 are absent — HSB1 A1/A2), and the
sheet row reads **FAILS / FAILS** (`CLOSURE_SHEET.md`).

## 6 · Checks, twins, controls, machinery

- **Checker `se_check.py`: PASS, 7/7** (`se_check_run.txt`): C1 every stored cell Z rebuilt from its
  own meas/pred/s (bar 1e-9); C2 the label rule reproduces the record's own printed words (ZN4 FAILS,
  KLC1 FAILS, KLC1's stored words); C3 every candidate quote found verbatim; C4 every verdict
  recomputed from its 5-tuple; C5 `Z(A*) = 2` and `Z(s*) = 2` (bar 1e-12); C6 the scan reproducible
  (identical config sha256; hit-list differences attributable only to sibling files written after the
  first scan, none removed); C7 byte-copy and no-op re-save read identically.
- **Twins 6/6 FAIL on content** (`twins/`, `twins.out`): T1 "an admissible D13-B measurement exists";
  T2 "KLC1's Legacy reads PASSES"; T3 "KiDS-1000 reads inside the line"; T4 "ESH1 is the same 109-cluster
  sample"; T5 "OCS1R's ACT stack is a G-OUT-M3 measurement"; T6 "an independent same-population reading
  sits within 2σ of form B".
- **Controls 3/3 PASS** (`controls/`, `controls.out`): byte copy, no-op re-save, key re-ordering — each
  re-read through the full checker, exit 0.
- **Machinery.** No network. One thread per job; `nice` not needed (all read-only). Wall, measured:
  scan 20.5-27.6 s (warm/cold), candidates < 1 s, label < 1 s, absence 0.06 s, checker 12.5-30 s (it
  re-runs the scan), twins 2 s, controls 60-95 s. Peak RSS: scan 113 MB, checker 126 MB, absence 15 MB
  (`/usr/bin/time -l`, captured in `_scratch/time_*.txt`; not committed). Every printed number is in a captured `.out` and in
  `QW9_G13A_SHEAR_READING_results.json` (which also carries the sha256 of every input).
- **Departures** (`DEPARTURES.md`, D1-D7) and **sources** (`SOURCES.md`, every record file with its
  commit pin).

## 7 · What this lane does not say, and the open steps it names

**Does not say:**
- that form B passes G13a — it does not; the record's two KiDS-1000 readings and its KiDS-Legacy reading
  all sit at 3.4-4.4σ;
- that the independent HSC reading contradicts the row's FAIL — it *agrees* on the direction (data above
  form B) while disagreeing on the shape; it cannot be poured into the grader;
- that no independent shear exists anywhere in the world — only that none is **on this record** and none
  was fetched (PRX1: UNKNOWN WITHOUT A FETCH);
- that the row is theory-decided — the record's own lane (`QW5_CLUSTER_U_DYN`, 2589cd6c97) already shows
  the in-class dynamics cannot form the required shape (alpha_req 0.75/0.60 > alpha_hold 0.15/0.30,
  f_need 1.84/2.03 > 1).

**Open steps, named exactly:**
1. **D13-B itself**: a DES Y3/Y6, HSC-Y3 or Euclid team's stacked outer ΔΣ for the same 326 eRASS1
   clusters (M3 = 109) with a covariance. Its arrival must pass PREREG §0.1 first. Nothing on the record
   substitutes for it.
2. **Pinned D13-L1/L2** for the like-for-like word: a hydrostatic-vs-WL (1−b) at R500 for eRASS1-like
   clusters to ±0.015, or eRASS1's WL mass scale at M500 ~ 3e14 to ±2 %. Until then the like-for-like
   word stays CANNOT BE DECIDED.
3. **The KLC1 Legacy per-bin multiplicative bias** (not on disk; F1's constant m = −0.01 stands, ±0.02
   bracket does not flip the word).
4. **If a D13-B profile arrives**, the pinned successor step is to pour it through ZN4's grader
   unchanged (profile + covariance only) and to recompute the six KLC1 variants on it — that is the
   `QW10_SHEAR_ESTIMATOR` successor's job, not this lane's.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
