# QW6_DR4_COMPANION · FROZEN CRITERIA (committed alone, before any script, number, results JSON or capture exists in this folder)

Lane QW6_DR4_COMPANION, wave 2026-12-12. The parent's question, in four parts:

1. Reproduce the record's registered DR4 wide-binary statistic (gamma-hat, sigma) from the stored DR4 material, as the
   control.
2. Apply the multiplicity correction in the Devine tiers — companion fraction **18.2 % (Tier 0) -> 5.0 % (Tier 1)**, plus a
   **RUWE-linked screen** — using the record's own frozen estimator, and compute gamma-hat and the **TOTAL sigma including
   the systematic floor** under each tier.
3. Say whether the companion correction moves the statistic **toward or away** from the frozen band
   **[1.1614, 1.1814] canonical / [1.1917, 1.2267] alt**, and by how much.
4. **The decisive number:** can sigma_b fall from **0.0412** to **<= 0.020** with DR4 multiplicity / epoch data? Give the
   arithmetic and the required companion-model precision. Then the verdict: **SIGMA_B BREAKABLE (numbers) /
   NOT BREAKABLE (the exact blocker) / DATUM GAP (the missing table, named)**.

This lane is **information only**. It adopts nothing, changes no gate word, re-derives no gate, and states no theory
verdict. kappa = 1/2, the share 5.41 and L* are FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt
a0 = 1.1312e-10 m/s^2, reported separately everywhere. No network; every input is a file on disk. No fabricated numbers;
a negative result is a deliverable.

## 0. Why this question exists in the record

G2's only future is retirement (QW5_G2_PATH; QW5_G8_SHAPE's NO-GO closed the shape route). The retirement rule is
registered: D15 lands **LAW_FIRST_EXCLUDED** iff `anchor - gamma_hat >= 3 sigma_b` (PRX1 §2, G2-R adopted 2026-12-09b).
QW5_G2_PATH §2.4(3) printed that on canonical the required `sigma_b` for *any* label (<= 0.0269 / 0.0320) sits below the
canonical systematic floor 0.0412, so **no sample size alone closes the band**. The live question — this lane's — is
whether the *companion / multiplicity* content of DR4 is the thing that brings the floor down, i.e. whether the
G2-retirement gate is data-reachable at all.

## 1. Scope (frozen)

IN:
1. The control: the record's registered statistic recomputed from the stored DR4 catalogue by the record's own frozen
   estimator and estimator invocation (C1-C5 in §5).
2. A tier table T0 / T0R / T1 / T1R: gamma-hat, sigma_fit, sigma_sys(b), total sigma_b, the band gap, the law-first gap,
   per footing, from frozen inputs only.
3. The sigma_b arithmetic: what (b) is *defined* as, which rung drives it, and what the companion route can and cannot
   move (the common-mode lemma, §3.6).
4. A bracketed direction statement against the frozen band, with every measured route to a companion correction that is
   on disk (DP2's frozen mock response, TWV1's catalogue vetoes, DLC1's cross-catalogue Tier 1 realisation).
5. Twins (content-failing) and controls (passing), and the verdict word from §7.

OUT (named, not attempted here):
- Any new fit to a new parameter, any new screen, any new length, any re-registration of the ladder; any change to
  sigma_sys definitions (a)/(b)/(e)/(g2); any re-running of the release-day chain; any DR5/D15 construction (no such
  data on disk, and no network is used).
- Any regrading of G2, G15, G1, G3, G6, G8, R or any other gate; any claim that the data favour or disfavour the
  framework; any adoption; any Lean (this lane states no theorem and builds nothing).

## 2. Read-only inputs (every path repo-relative; pins resolved in SOURCES.md at run time)

Stored DR4 material (the release lane, `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/`):
- `wide_binaries_dr4.csv` — the registered primary catalogue, 7,416 pairs, sha256 `43badf73ec687097…`; columns
  `sep_kAU, v_perp_kms, M1_msun, M2_msun, d_pc, l_gal, b_gal, pa_deg, source_id1, source_id2, R_chance`.
- `pairs_dr4.csv` — the same 7,416 pairs in the pair-table form, sha256 `ee5e2920fef0da6e…`; the pipeline's
  `--catalog` input format.
- `nss_off_rung_dr4.csv` — the NSS-off probe catalogue (7,909 pairs at s < 30 kAU), the third ladder entry.
- `stage_A_nss0.npz` — per-star stage-A rows with `source_id` and `ruwe` (the RUWE join; sha256 `2bc0ea72…`).
- `sigma_sys_dr4.json` / `sigma_sys_dr4.out` — the ladder fits and sigma_sys definitions (a)/(b)/(e)/(g2).
- `outcome_map_dr4.out` / `.json`, `pipeline_dr4.log`, `pipeline_dr4_fitlines.out`, `seed_sweep_manifest_dr4_g50.json`.
- The frozen estimator: `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`, sha256 `7c884e0e0a4cb9cb…` (imported
  read-only; run unchanged through its own `--catalog` path, as `dr4_release_day.sh` step O9 ran it).
- The frozen model: `campaign_fresh_gravity/CFG943_dr4_readiness/cfg943_model_medians.npz`, sha256 `497992dbf53f69cb…`
  (241-point grid x 8 bins, `can_med/can_sig/alt_med/alt_sig`), used by DP2 and quoted as the frozen master model.

Record lanes (read-only):
- `dr4_push_2026_11_05/DP2_n_forecast_triples/` — `FROZEN_CRITERIA.md` (line 61 is the frozen edge protocol), `README.md`,
  `dp2_triples_K300.out`, `dp2_triples.out`: the record's own measured **triple-contamination response** of the frozen
  estimator (information only by owner D8).
- `dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md`, `RELEASE_DAY_RUNBOOK_DR4.md`, `dp3_sigma_sys.py`.
- `dr4_push_2026_11_05/DP4_parallel_q1/`, `DP5_dr4_fetchers/` — read for the fetch/route facts only; no number of theirs
  enters a tier.
- `closure_2026_12_02/TWV1_hidden_triple_veto_variant/` — `RESULT.md`, `FROZEN_CRITERIA.md`, `results/a1_R1.csv.fit.json`,
  `a1_R2.csv.fit.json`: the **within-catalogue** multiplicity work already on disk (19 DR4 multiple-star tables; RUWE
  < 1.15; the IPD cut).
- `closure_2026_12_08/DLC1_devine_catalogue_like_for_like/RESULT.md`, `DLC3_devine_low_latitude_pairs/RESULT.md` — the
  cross-catalogue realisation of Devine's Tier 1 through our estimator.
- `closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md` — the 250-500 pc replication (1.0525 / 1.0450), read as the
  distance-shell comparison.
- `closure_2026_12_02/DR4RES1_results_deposit/ledger/LEDGER_DR4RES1.md`, `closure_2026_12_08/PRX1_open_row_preregistration/
  PREREG_OPEN_ROWS.md` §2(b), `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/FROZEN_CRITERIA.md` §3 and §2.4.
- `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`; `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` §3, §10.

Nothing else is read. No file outside this lane is written.

## 3. Definitions (the record's own, frozen here)

### 3.1 The registered statistic (the control's target)

Per footing: `gamma-hat`, `sigma_fit`, `sigma_sys(b)`, `sigma_b = sqrt(sigma_fit^2 + sigma_sys(b)^2)`; the registered
values are canonical **1.1375 / 0.0475 / 0.04125 / 0.0629** and alt **1.1575 / 0.0487 / 0.0300 / 0.0572**
(`pipeline_dr4.log`; `sigma_sys_dr4.json`; `outcome_map_dr4.out`). The estimator is the frozen pipeline's
`bin_medians(boot=200)` + `fit_gamma` on `GRID = arange(0.90, 1.5001, 0.0025)` (§3.4).

### 3.2 The frozen band (G2's line, not this lane's to re-calibrate)

Canonical **[1.1614, 1.1814]**, alt **[1.1917, 1.2267]** (`FREEZE.md` row G2; FXG2 §1; QW5_G2_PATH §1.2). The band is a
*forecast*, not a measurement. This lane measures the distance to its floor and nothing else.

### 3.3 The registered 3-sigma lines (frozen, quoted not moved)

`LAW_FIRST_EXCLUDED` iff `anchor - gamma_hat >= 3 sigma_b`; `SCREENED_EXCLUDED` iff `gamma_hat - 1 >= 3 sigma_b`;
`BOTH_EXCLUDED` if both; else `UNDECIDED`; no verdict at `gamma_hat > 1.23` or `gamma_hat <= 1 - 3 sigma_b`
(PRX1 §2; `outcome_map_dr4.out` prints the edges it derives: law-first **0.9727 canonical / 1.0201 alt**).

### 3.4 The record's own frozen estimator (the only estimator this lane uses)

`wide_binary_pipeline.py` sha256 `7c884e0e…`, run unchanged through its own `--catalog` path with its default seed
20261216 (exactly the release-day O9 invocation). One construction per process: the 3,000,000-pair master population,
the two model-median grids, then `run_fit` = `bin_medians(boot=200)` + `fit_gamma` (kappa anchored on the
high-acceleration bins, profiled over the deep bins). Every tier number must be printed by that code path or by
arithmetic on its printed output; no re-implementation of the estimator is admissible evidence.

### 3.5 The multiplicity correction, in Devine's tiers

- **Tier 0** = the registered sample as measured: hidden companion fraction **f_t = 0.182** (Devine 2026 Tier 0
  `f_triple = 18.2 +- 0.7 %`), registered RUWE < 1.4 cut, NSS screen as built (0 flagged pairs by construction).
- **Tier 1** = **f_t = 0.050** (Devine Tier 1 `5.0 +- 0.4 %`), i.e. the multiplicity catalogues applied.
- **The frozen response function** is DP2's recorded mock-triple table at **N_cat = 8,600, K = 300**
  (`dp2_triples_K300.out`), the record's own estimator on its own replica sky:
  `c(f_t) = gamma_off(f_t) - gamma_off(0)`, linear between the frozen nodes f_t in {0, 0.05, 0.10, 0.20, 0.30}
  (canonical c = 0 / +0.0068 / +0.0127 / +0.0223 / +0.0423; alt c = 0 / +0.0066 / +0.0132 / +0.0233 / +0.0421).
  The tier difference is **Delta_c = c(0.182) - c(0.050)**.
- **RUWE-linked screen** = `ruwe < 1.15` on **both** components, joined by `source_id` from `stage_A_nss0.npz`
  (TWV1's R1 definition, the record's own). It is measured two ways: (i) as the registered pipeline fit of the kept
  subset (T0R), and (ii) multiplied into the tier as `Delta_RUWE x (0.050 / 0.182)` when carried into Tier 1R, with the
  unatttenuated value printed beside it (the double-counting bracket).
- **The additive-contamination assumption (A-add).** Subtracting Delta_c from the measured gamma-hat assumes the
  triples' contribution is additive and signal-independent, which is the construction of DP2's model. It is stated as an
  assumption, not as a measurement of these 7,416 pairs.

### 3.6 sigma_sys(b), and the common-mode lemma

The record's own definition, frozen (`dp3_sigma_sys.py`): the ladder rungs are `R_chance < 0.001`, `3 <= s < 20 kAU`,
and the NSS-off probe (s < 30 kAU, seed-mean entry per owner decision 11-05c), and
**`(b) = max(0.020, 0.5 x (max - min of {base, rungs, NSS-off}))`**; `(a) = 0.020`; `(e)` the delete-one jackknife;
`(g2) = sqrt(0.020^2 + sigma_build^2)`.
**Lemma (common-mode):** a correction that shifts every ladder entry by the same amount leaves `max - min` unchanged,
so `(b)` is invariant under any *uniform* companion correction. Only a *differential* (per-rung) companion content can
move `(b)`. This lane tests the differential part by measuring each rung with and without the RUWE screen.

### 3.7 The words this lane may issue

`REPRODUCED` (control only) / `MEASURED` (a number from frozen inputs) / `TOWARD` / `AWAY` (with a signed distance) /
`SIGMA_B BREAKABLE (numbers)` / `NOT BREAKABLE (the exact blocker)` / `DATUM GAP (the missing table, named)` /
`NOT EVALUATED`. The lane issues **no** gate word and **no** theory verdict.

## 4. The decisions this lane must reach, mechanically

- **D1 (control).** C1-C5 all PASS -> the control is REPRODUCED; any failure is reported, never repaired.
- **D2 (tier table).** For each tier and footing print: N, gamma-hat, sigma_fit, sigma_sys(b), sigma_b, the band floor,
  `floor - gamma_hat`, the law-first edge `anchor - 3 sigma_b`, and `anchor - gamma_hat` in units of sigma_b.
- **D3 (direction).** Sign of `gamma_hat(tier) - gamma_hat(T0)` per footing, with the band floor as the reference; word
  `TOWARD` iff the gap `floor - gamma_hat` shrinks, `AWAY` iff it grows, and the exact amount.
- **D4 (the decisive number).** Compute, per footing: (i) the spread and `(b)` the record's own way; (ii) the largest
  rung shift and the reduction it must suffer for `(b) <= 0.020` (`spread <= 0.040`); (iii) the total-sigma consequence
  `sigma_b = hypot(sigma_fit, 0.020)`; (iv) the sigma_b actually required for a LAW_FIRST_EXCLUDED landing at the
  measured central value, `(anchor - gamma_hat)/3`, and at a Newton-valued sky, `(anchor - 1)/3`; (v) the N that
  sigma_fit alone would need; (vi) the required companion-model precision, defined as: the per-rung response must be
  known to better than **half** the target `sigma_b` (<= 0.010), and must reproduce the record's own contamination
  probes to <= 0.020 in gamma units, else the correction cannot be certified at the target.
- **D5 (verdict).** `SIGMA_B BREAKABLE (numbers)` iff the arithmetic of D4 shows a route from the stored data with
  `(b) <= 0.020` and a landing; `DATUM GAP` iff a named table that does not exist is the sole blocker; `NOT BREAKABLE`
  otherwise, with the exact blocker named (the quantity, its value, its driver, and the size of the change needed).

## 5. Checks (each PASS/FAIL, each printed with its source)

- **C1 (the control that must compile).** `python3 -B wide_binary_pipeline.py --catalog pairs_dr4.csv` prints
  `catalog [a0 canonical] gamma_inf = 1.1375 +- 0.0475` and `catalog [a0 alt footing] gamma_inf = 1.1575 +- 0.0487`.
  PASS iff both strings reproduce to 1e-4. This is the record's own gamma-hat reproduced, on the record's own sample.
- **C2.** `sigma_b = hypot(sigma_fit, sigma_sys(b))` recomputes 0.0629 / 0.0572 from the printed terms (1e-9).
- **C3.** The ladder reproduces `(b) = 0.04125 / 0.0300` from `sigma_sys_dr4.json`'s own fits and the seed-mean
  NSS-off entry (1e-9), and `(b) = max(0.020, 0.5 x spread)` is confirmed as the definition in force.
- **C4.** The outcome map's law-first edges 0.9727 / 1.0201 and screened edges 1.1887 / 1.1716 recompute from
  anchor and sigma_b (1e-9).
- **C5 (determinism).** Two passes of the tier arithmetic return identical sha256 over the number vector.

## 6. Twins (each must FAIL on content, exit 1) and controls (each must pass, exit 0)

Twins:
- **T1 multiplicity dropped** — Tier 1 set equal to Tier 0 (Delta_c = 0). The tier check must fire.
- **T2 companion fraction doubled** — f_t = 0.364, outside the frozen interpolation domain {0, 0.30}. Must fire.
- **T3 footings swapped** — canonical numbers reported as alt. Must fire on the footing check.
- **T4 a sigma_b break asserted** — `(b) = 0.020` with the R_chance rung still at +0.0825. Must fire.
- **T5 retirement claimed** — `LAW_FIRST_EXCLUDED` at today's gamma-hat and sigma_b. Must fire.
- **T6 the band floor moved** — floor set to 1.1375 so the statistic is "in band". Must fire.

Controls:
- **C1a** the genuine claim set passes every check (including C1-C5).
- **C2a** an independent parse of `pipeline_dr4.log`'s two fit lines (regex over the captured log, not the claims table)
  returns the same gamma-hat, sigma_fit and the same band-membership bits.
- **C3a** the empty claim set is rejected (no vacuous pass).
- **C4a** the twin harness is deterministic (identical sha256 across two passes).

## 7. Failure rules

- A twin that passes means the criteria are wrong: say so in DEPARTURES.md; do not widen the twin.
- A control that fails stops the tier table: report the failing check; never repair the record.
- Any number that disagrees with its committed source is reported as a contradiction, with the owner lane named; it is
  not repaired here.
- No number enters the report without a rerunnable script and a captured `.out`.
- The lane never edits a record file, never changes a gate word, and never adopts anything.

## 8. By-hand guess (written before any script or number exists in this folder)

- **D1:** C1 PASS — the stored pair table is the registered catalogue and the frozen pipeline is deterministic; the two
  fit lines should reproduce exactly.
- **D2:** T0 canonical 1.1375 / sigma_b 0.0629; alt 1.1575 / 0.0572. T0R (RUWE < 1.15) about 1.1300 / 1.1375 with
  sigma_b about 0.0629 / 0.0560. T1 gamma-hat about 1.1237 / 1.1426 (Delta_c about 0.0138 / 0.0149), sigma_b about
  0.0629 / 0.0568. T1R a further 0.002-0.007 down on canonical and 0.006-0.020 on alt.
- **D3:** **AWAY** on both footings, by Delta_c (about 0.014 canonical / 0.015 alt), i.e. the gap to the band floor
  grows from 0.0239 to about 0.0377 canonical and from 0.0342 to about 0.0491 alt.
- **D4:** `(b)` is a *spread*; the canonical spread is 0.0825 and its driver is the `R_chance < 0.001` rung (+0.0825),
  not the NSS-off entry (+0.0018 over base). A uniform companion correction cancels in the spread; the differential
  part measured by the RUWE screen is about -0.010 per rung, i.e. 4x too small to matter. `(b) <= 0.020` needs the
  spread <= 0.040, i.e. the R_chance rung's +0.0825 cut by about half. Even at `(b) = 0.020`, total sigma_b = 0.0515,
  which is 1.9x the 0.0269 "any label" line and 6.5x the 0.0080 that a landing at the measured central value needs.
- **D5:** **NOT BREAKABLE**, with the blocker named as the R_chance rung and the common-mode lemma; a datum gap exists
  (per-pair hidden-companion labels on the 7,416 DR4 pairs) but it is not the sole blocker.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
