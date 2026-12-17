# DEPARTURES — QW11_MONKEY_REPIN

Every deviation from `FROZEN_CRITERIA.md` (committed alone at `3f28ee7407`) is here, with the
reason and its effect on the words. No threshold, target row or gate word moves without an
entry. Adopts nothing; changes no gate word.

## D1 · Absolute gates are graded RAW; the datum rows are never training rows

**What froze.** §4's preamble said the candidate's `(a, b)` are "frozen from that footing's
search half", and §4b wrote the datum tests as `(pred - level)/0.028` and `1 <= R_pred <= R_hi`
without saying whether `pred` carries the `(a, b)` rescaling.

**What was found before any run** (twins T3/T4, `pinned/twins.py`). With the rescaled `pred`:

1. **Circular.** A single-datum family's row is always in the search half, so it would sit
   inside the very fit that produces `pred` at that row. A genome could match the datum by
   construction.
2. **Shiftable (flatters).** The free offset `a` lets ANY genome reach an absolute level
   (`a` alone sets the mean), so a "G13a pass" would be a statement about the fitted offset, not
   about the genome. That is the same class of false positive the audit named in v2.

**What v3 does instead.** The datum tests (§4b) and the SPARC no-regression control (§5) use
the genome's **raw output** (`a = 0, b = 1`) — the record's gates are absolute numbers
(`Z 8.6`; `[1.1614, 1.1814]`), so they are graded absolutely. The sealed tests (§4A-D) keep the
lab's frozen `(a, b)` convention unchanged. In addition, the datum rows (G13a's row, G2's two
rows) are **excluded from the search half** used for the `(a, b)` fit (`grading.Tab.train`), so
no datum is ever fitted; the datum is graded out-of-sample by construction.

**Effect on the words.** None. It makes a click HARDER (no genome can buy a gate with an
offset). Twin T3 (flat `+0.239` dex: reaches G13a, regresses SPARC, chi2 5.779 vs law 1.428) and
T4 (the law: inside the G2 band, `z = -8.5` on the G13a level) are rejected, as they must be.

## D2 · Qwen 4 is off in session 1

Ollama is carrying the two LIVE processes (`click_runs_v2/v2`, `action_runs/a1`); the live
action criteria's own D2 records 10 of a1's first 10 calls timing out while v2 shared Ollama.
Session 1 of both new runs is therefore pure evolution (`--no-qwen`), which is also what makes
the run counts reproducible without a model in the loop. Both runs are resumable with Qwen on
(`--qwen-every 3 --model qwen4:latest`), and the Qwen path is exercised by the same code that v2
uses (unchanged). No number in this lane depends on a Qwen call.

## D3 · An out-of-sample gate card refits `(a, b)` on the other footing

A click genome is discovered per `(target, footing)`. To grade a genome on a gate whose families
were not in its own target, `grade_entry` refits `(a, b)` on that footing's own search half for
the same genome (`ab_refit_other_footing` is stored in every entry). Without this refit the
other-footing card would either be absent or would carry a fit that footing never made. The
candidate's OWN target entry is always graded with its own footing's fit. Flagged
`out_of_sample` in the card.

## D4 · The null's sealed score on the other footing uses the same null genome, refit

The engine tracks one null population per `target|footing`. For the out-of-sample card on the
other footing there is no second null genome, so the same null genome's `(a, b)` is refit on
that footing's **shuffled** search half (never on unshuffled data). The candidate's own
footing always uses its own null population's own fit. A null whose sealed score cannot be
computed is a FAIL (`null_sealed = None`), never a pass — the live a1 engine's
`null_sealed[f] is None or ...` loophole is removed.

## D5 · The SPARC control line is the record's law on the MMR1 rows (1.428164 / 1.516738), not 0.0660

The dispatch and the spec name "SPARC 0.0660". That number is G10a's **exact-field rms**
(`QW7_RAR_EVIDENCE` D1: "E1's frozen line (0.0660 dex) is G10a's exact-field grader"), computed
on a different estimator. The MMR1 SPARC rows in this lane's tables have rms
`0.1440978` / `0.1498937` dex and a law-alone `chi2/n` of `1.428164` / `1.516738` (C6). Grading
those rows against `0.0660` would be a category error, so "no regression" is
`chi2(candidate, raw) <= chi2(law)` on both footings — the record's own law on these rows.
Recorded in FROZEN_CRITERIA §2c before the run.

## D6 · The G13a row's feature vector is the record's G-OUT-M3 row

The datum is a level (+0.239/+0.252 dex), not a new measurement, so it needs an x-vector. The
lane uses the record's own `G-OUT-M3` row — the same OUTER bin (2.06-3.0 Mpc), the same eRASS1
cluster class. **Stated approximation:** the HSC ESH1 stack holds 63 eRASS1 clusters in the gas
range, the M3 stack 109; no attempt is made to rescale masses. No feature is invented; the
alternative (dropping the row's features and grading a level with no x) would make the formula
space unable to reach it at all.

## D7 · What v3 does NOT implement, and why

The spec (`05_MONKEY_V2_FOR_17.md`) also names `lgext/lconc/lage`, a law-search population,
islands and no-go tagging. None is in v3:

- `lgext` (external field) and `lage` (formation epoch): the record has **no per-row values** for
  most families; `CRITERIA_V2.md` §1 already froze that adding them "would mean inventing data".
  `lconc`: the record's rows carry `Sigma_b`, `Mb_tot`, `r/r_ta` but no per-row `r_eff/r_d`; a
  constructed proxy would be a new column masquerading as data. **Not added.** The variable set
  stays v2's seven (`lMb lSig lyN lVb lrta lz1 fg`).
- law-search population, islands (multi-seed migration), no-go class tagging: architectural
  features whose data (per-point rotation curves; the proved class predicates) are not on this
  lane's frozen table. They are named here as the successor's remaining items, not silently
  dropped. This lane delivers the dispatch's (1)-(4): pinned engine/config, record gate data,
  the exact click rule with the sealed null, and fresh graded runs.

## D8 · The G2 band's closed floor: a 1e-9 numerical tolerance, and what it means

The band is closed at `R = 1` (gamma = floor). The click engine's genomes are analytic, so the
law's own raw prediction is exactly `0` (C8) and sits on the floor. The ACTION engine's
prediction goes through a 64-step bisection, so its raw prediction at the WB row is `-1e-12`,
which the strict `0 <= x` test read as *outside* the band: the first a2 entries therefore stored
`G2: false` for form-B-like laws. Fixed: the band test is `-1e-9 <= x <= log10(R_hi) + 1e-9`
(`grading.datum_tests`); the action report re-grades every stored entry from its `F` string with
the current code and prints both the re-graded and the stored count.

**Consequence, stated plainly:** any genome whose raw output is 0 at the WB row (`z = 0` there,
so `lz1 = 0`, `lrta`, `fg = 0` …) lands on the band floor and passes G2. The record's own law
does exactly that. A G2 pass is therefore NOT evidence that a genome fixes anything: it is
reported as one gate out of five, and the record's gate word stays FAILS/FAILS because the
framework's own sealed binary prediction is the screened null (`gamma_r - 1 ≈ 2e-5`), which is
far outside the band on the low side. The click requires ALL five gates plus the sealed rule.

## D9 · A sibling commit swept five of this lane's pinned files mid-build (disclosed)

`5c980f4410` ("qwen_4_push: commit the outstanding Qwen 4 folder work …", 15:23:04) swept
`pinned/build_data_v3.py`, `click_engine_v3.py`, `data_v3.json`, `grading.py`,
`qwenlib_pinned.py` as they stood at 15:23, through the shared index (the hazard `QW9_G13A`
D9 describes). **The freeze is intact:** `FROZEN_CRITERIA.md` was committed ALONE at
`3f28ee7407` (15:20:57), two minutes before the sweep, and that commit is an ancestor of the
sweep; no script, data table or number precedes it. The swept files are superseded by
`ffd19a9177` (15:26:32), which carries the final package and `DEPARTURES.md`. No file content,
number, target row or word differs between the swept snapshot and the final commit in any way
that changes a result (the later versions add D1's gate-row exclusion, D8's tolerance and the
report code).

## D10 · Session-1 lengths (both runs stopped cleanly, resumable)

FROZEN_CRITERIA §6 bounds session 1 at 20 000 (click) and 12 (action) generations; the two runs
were stopped with their `STOP` files, which the engines honour at the next generation boundary,
after **7 690 generations / 3 076 000 formulas** (`v3`) and **63 generations / 7 560 genomes**
(`a2`). Both saved their `state.pkl`; the same command resumes them
(`--run v3 --pop 200 --seed 20261215 --no-qwen` / `--run a2 --pop 60 --seed 20261216 --no-qwen`).
The `STOP` files are removed by the engine on the next start (its own designed behaviour). The
action bound was raised from 12 to 120 before launch because the measured cost was ~4-10 s per
generation, not the ~90 s the live a1 run averaged while sharing Ollama.

## D14 · `sealed_rule` scored (A)-(C) on the full family rows, not the sealed rows (2026-12-17)

Found by DeepSeek (`deepseek_push/AGENTS_2026_12_15_MONKEY/CLICK_CANDIDATE_G11A_2026_12_17.md`),
logged at Carl's request. In `pinned/grading.py`, `sealed_rule` sets `ms = {k: masks[k]}` (the
FULL family masks) and computes the candidate's `sealed` score, `law_alone` and `null_sealed`
on them. FROZEN_CRITERIA §4 scores all three "on the sealed rows", as the module docstring
says and as v2 did. Tests (B) `family_means` and (D) `family_z` already used `masks & split`.
So (A)-(C) compared a number that includes the search rows, where `(a, b)` were fitted, with a
(B) bar set on the sealed rows: a tilt toward passing. The G13a and G2 datum tests do not use
these quantities and are unaffected.

**Correction (adjudicated reading):** `ms = {k: masks[k] & split}` for `sealed`, `law_alone`
and `null_sealed`. The pinned files stay untouched (live engines import them); the corrected
rule lives in `regrade_d14.py`, which swaps `grading.sealed_rule` in its own process only.

**Re-grade** (`regrade_d14.py` -> `regrade_d14.json`, `regrade_d14.out`, report
`REGRADE_D14.md`): 340 distinct hall entries in 18 runs (v3-v21; v15 has no hall), each graded
under both readings with identical inputs (the run's current best null genome per key).
Own-footing passes **43 -> 1**; both-footing clicks **0 -> 0**; gate-card passes G2 91 -> 91,
G13a 23 -> 23, **G11a 1 -> 0**. The lab's first one-footing pass (MONKEY_V16, v8 G11a|canonical
gen 745,125 and its four variants) **does not survive**: corrected sealed 1.017 vs law 0.887 and
family-mean 0.799 (A and B fail). One early v3 entry gains a canonical own-footing pass
(`min(lz1, neg(lrta))`, sealed 0.712) and fails on alt: no click. C1/C2 (click_ga.py) pass both
readings, but were selected on the sealed rows and are not candidates (audit
`CLICK_CANDIDATE_G11A_AUDIT_2026_12_17.md`). No gate word moves.

**From now on:** any hall entry, report or candidate is read under the corrected rule. Engines
still running on the pinned grading write full-row `sealed` numbers into their halls; re-grade
before quoting.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
