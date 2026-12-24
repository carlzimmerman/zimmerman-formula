# QW6_DR4_COMPANION — the G2 retirement gate: the record's frozen DR4 statistic under the Devine multiplicity tiers, and whether sigma_b can fall to 0.020

**Checked again on 2026-12-23 ([WBM1](../../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** the direction split does not stand: it was made in two sky frames; in one frame it is zero.

Lane QW6_DR4_COMPANION, wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed alone first (`0ed5993037`), before any
script, number or capture existed in this folder. **Information only: adopts nothing, changes no gate word.** kappa = 1/2;
the share 5.41 and L* are FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.
No network. Every number below is printed by `scripts/qw6_audit.py` into `QW6_AUDIT.out` and
`QW6_DR4_COMPANION_results.json`, or by `scripts/qw6_twins.py` into `QW6_TWINS.out`, or is a committed record number
quoted with its file (SOURCES.md).

## Words

| item | word | the number that carries it |
|---|---|---|
| **the control** | **REPRODUCED** | 1.1375 ± 0.0475 canonical / 1.1575 ± 0.0487 alt, exactly, from the stored 7,416-pair catalogue by the record's own pipeline (A1) |
| **the tier table** | **MEASURED** | T0 / T0R / T1 / T1R per footing, table §2; no tier issues a label |
| **direction vs the band** | **AWAY**, both footings | T1 +0.0138 canonical / +0.0149 alt; T1R +0.0158 / +0.0204 in the gap to the band floor |
| **sigma_b from multiplicity / epoch data** | **NOT BREAKABLE — the exact blocker is the R_chance < 0.001 rung and the common-mode structure of (b)** | the differential RUWE screen inside every rung *raises* (b) by +0.0100 / +0.0100; the R_chance rung is +0.0800 / +0.0600 |
| **the 3 sigma_b landing** | **NOT REACHABLE at the measured central value; REACHABLE only for a Newton-valued sky** | needs sigma_b ≤ 0.00797 canonical / 0.01140 alt at the measured value; ≤ 0.0538 / 0.0639 at gamma = 1.000 |
| **the floor itself** | **0.0200 is already on record — on the 250-500 pc shell, not by multiplicity** | DR4CS1: sigma_sys(b) 0.0200, sigma_tot 0.0365, 13,111 pairs; the anchor rule applied post hoc reads 2.984 sigma canonical (0.02 sigma short) / 3.62-3.92 alt |

No gate word is issued or changed. G2 stays FAILS, G15 stays NOT DECIDED, the adopted tally stays 10 / 4 / 2 / 1.

## 1. The control: the record's own statistic, reproduced

The stored DR4 material contains the registered catalogue (`wide_binaries_dr4.csv`, 7,416 pairs, sha256 `43badf73…`), the
pair table (`pairs_dr4.csv`), the NSS-off rung, the per-star stage-A rows (RUWE), the ladder JSON, and the outcome map.
**No pair-level table is missing**; the lane therefore reran the estimator instead of quoting summary statistics.

The estimator is the record's own `wide_binary_pipeline.py` (sha256 `7c884e0e…`), launched exactly as
`dr4_release_day.sh` step O9 launched it (`--catalog`, default seed 20261216) and read-only. On the stored catalogue it
prints, character for character, the registered lines:

| footing | reproduced | registered (`pipeline_dr4.log`) | chi2/bin | bins | kappa |
|---|---|---|---|---|---|
| canonical | **1.1375 ± 0.0475** | 1.1375 ± 0.0475 | 1.16 | 6 | 0.9932 |
| alt | **1.1575 ± 0.0487** | 1.1575 ± 0.0487 | 0.39 | 7 | 0.9872 |

The anisotropy lines reproduce too (+0.2075 ± 0.0885 / +0.1075 ± 0.0911, PRE-DECLARED SIGN POSITIVE). With
`sigma_sys(b) = 0.04125 / 0.0300` (`sigma_sys_dr4.json`) the total is `sigma_b = 0.0629 / 0.0572` (A2), the ladder
reproduces `(b) = max(0.020, 0.5 × spread)` = **0.04125 / 0.0300** from its own fits (A3: spreads 0.0825 / 0.0600), and
the outcome map's edges reproduce: law-first **0.9727 / 1.0201**, screened **1.1887 / 1.1716** (A4). Both labels are
**UNDECIDED**.

**One finding about the material itself (D1).** The pair table cannot reproduce the registered *alt* line: its
`l_gal, b_gal, pa_deg` columns are empty, the pipeline's anisotropy split declines, and the two bootstrap draws that
would have run before the alt fit shift it by one grid step (**1.1550 ± 0.0450** instead of 1.1575 ± 0.0487). The
canonical line is unaffected. The control is therefore run on the primary catalogue; the pair table alone is
insufficient for a byte-faithful control. Reported, not repaired.

## 2. The Devine tiers: gamma-hat and the total sigma

The companion response is the record's only frozen `f_t → gamma` mapping: DP2's mock-triple table at N_cat = 8,600,
K = 300 (`dp2_triples_K300.out`; information only by owner D8). Its nodes are
c = 0 / +0.0068 / +0.0127 / +0.0223 / +0.0423 canonical and 0 / +0.0066 / +0.0132 / +0.0233 / +0.0421 alt at
f_t = 0 / 0.05 / 0.10 / 0.20 / 0.30. Linear interpolation gives c(0.182) = **0.02057 / 0.02148**,
c(0.050) = **0.00680 / 0.00660**, so **Delta_c = 0.01377 canonical / 0.01488 alt** (A6).
The RUWE-linked screen is `ruwe < 1.15` on both components, joined by `source_id` from `stage_A_nss0.npz`; its kept
subset (7,193 pairs) is **byte-identical to TWV1's R1** (sha16 `14d077d8b9f9ff84`) and reproduces TWV1's fit exactly:
**1.1300 ± 0.0475 / 1.1375 ± 0.0450**.

| tier | what | N | canonical gamma / sigma_fit / (b) / sigma_b | alt gamma / sigma_fit / (b) / sigma_b |
|---|---|---|---|---|
| **T0** | registered, f_t = 0.182 embedded | 7,416 | **1.1375** / 0.0475 / 0.04125 / **0.0629** | **1.1575** / 0.0487 / 0.03000 / **0.0572** |
| **T0R** | + RUWE < 1.15 both | 7,193 | **1.1300** / 0.0475 / 0.04125 / **0.0629** | **1.1375** / 0.0450 / 0.03000 / **0.0541** |
| **T1** | f_t = 0.050, DP2 response | 7,416 | **1.1237** / 0.0475 / 0.04125 / **0.0629** | **1.1426** / 0.0487 / 0.03000 / **0.0572** |
| **T1R** | T1 + RUWE screen carried at 0.050/0.182 | 7,193 | **1.1217** / 0.0475 / 0.04125 / **0.0629** | **1.1371** / 0.0450 / 0.03000 / **0.0541** |

Every tier: label **UNDECIDED**, law-first edge 0.9727 canonical / 1.0201-1.0295 alt, `(anchor-gamma)/sigma_b`
0.38 -> 0.63 canonical and 0.60 -> 1.01 alt. The T1R unattentuated bracket (no double-counting correction) is
**1.1162-1.1217 canonical / 1.1226-1.1371 alt**; both ends give the same words.

**Why sigma_b is unchanged in T1 and not in T0R.** `(b)` is *half the spread of the ladder entries* (§3). A correction
that shifts every entry by the same amount cancels in a spread: the common-mode lemma, checked algebraically at two
test shifts (A9) and true for the DP2 response applied catalogue-wide (A-add, D3). The RUWE screen is *not* common-mode:
it changes N, so sigma_fit moves (alt 0.0487 -> 0.0450), and sigma_b follows.

## 3. Direction: away from the frozen band, by 0.014-0.020

The band is a forecast, floor **1.1614 canonical / 1.1917 alt**. The measured value sits **0.0239 / 0.0342 below the
floor**; every companion correction on record moves it further down:

| tier | canonical gap floor-gamma | change | alt gap floor-gamma | change | word |
|---|---|---|---|---|---|
| T0 | +0.0239 | — | +0.0342 | — | — |
| T0R | +0.0314 | **+0.0075** | +0.0542 | **+0.0200** | **AWAY** |
| T1 | +0.0377 | **+0.0138** | +0.0491 | **+0.0149** | **AWAY** |
| T1R | +0.0397 | **+0.0158** | +0.0546 | **+0.0204** | **AWAY** |

So the companion correction **moves the statistic away from the band, not toward it**, and the size of the move is
0.0138 / 0.0149 at the Devine fraction step and 0.0158 / 0.0204 with the RUWE screen as well. The gap grows from
0.0239 to 0.0397 canonical (a factor 1.66) and from 0.0342 to 0.0546 alt (a factor 1.60).

The one measured fact pointing the other way is a *sample swap*, not a correction of this sample: DLC1's application of
Devine's Tier 1 selection to the pairs *inside our domain* reads 1.1700 ± 0.0500 / 1.1625 ± 0.0525 (4,132 pairs, 79 %
already ours) — **0.7 sigma from our 1.1375**, i.e. consistent with no move and if anything toward the band. The record's
own word for it is HIS ESTIMATOR CARRIES THE DIFFERENCE; 62 % of his pairs lie outside 2-30 kAU and are not tested. This
lane's T0R/T1/T1R rows are within-catalogue corrections and do not reproduce it (D8).

## 4. The decisive number: can sigma_b fall from 0.0412 to 0.020?

**The definition is a spread, and the spread's driver is not a companion effect.** `(b) = max(0.020, 0.5 × (max - min
of {base, R_chance < 0.001, 3-20 kAU, NSS-off seed-mean}))`. Re-fitting every rung with the frozen estimator on the
stored tables (A8) gives, canonical: base **1.1375**, R_chance **1.2175**, 3-20 kAU **1.1850**, NSS-off seed-mean
**1.1393** -> spread **0.0800**, `(b)` = **0.04000** (registered 0.04125); alt: **1.1575 / 1.2175 / 1.1900 / 1.1628**
-> spread **0.0600**, `(b)` = **0.03000** (registered 0.0300). The largest rung is `R_chance < 0.001`, at
**+0.0800 canonical / +0.0600 alt** over base; the NSS-off entry is +0.0018 / +0.0053.

**The arithmetic of the target.** `(b) ≤ 0.020` requires **spread ≤ 0.040**, i.e. every rung shift ≤ 0.040. That is a
**50.0 % cut of the R_chance rung on canonical, 33.3 % on alt** (A14). Without the R_chance rung the spread is 0.0475
canonical (still > 0.040, because the 3-20 kAU rung reads 0.0475 here) and 0.0325 alt (`(b)` = 0.0200 exactly).

**The companion route cannot do it — it goes the wrong way.** Applied inside *every* rung, the RUWE < 1.15 screen gives
per-rung shifts canonical **-0.0075 (base) / +0.0150 (R_chance) / -0.0350 (3-20) / -0.0075 (NSS-off)** and alt
**-0.0200 / 0.0000 / -0.0250 / -0.0100** (A10). Because the shifts are differential and of both signs, the spread
**widens**: 0.1025 canonical -> `(b)` = **0.05125**, 0.0800 alt -> `(b)` = **0.04000**. A companion screen raises the
floor by **+0.0100 on both footings**, against a required **-0.0213 / -0.0100**. That is the exact blocker:

> **(b) is a spread over ladder rungs; multiplicity/epoch data enter it only differentially, and the differential part
> measured here is +0.0100 (the wrong sign and the wrong size); the 0.0412 value is set by the R_chance < 0.001 rung, a
> selection/asymptote-refit effect (the rung removes 817 pairs, 62.4 % of them beyond 10 kAU, and moves gamma-hat UP by
> 0.080), which no companion catalogue can remove.**

**And even a broken floor is not a landing.** At `(b) = 0.020` the total is
`sigma_b = hypot(0.0475, 0.020) = 0.0515 canonical / hypot(0.0487, 0.020) = 0.0526 alt`, so `3 sigma_b = 0.1546 /
0.1579` against `anchor - gamma_hat = 0.0239 / 0.0342` — **6.47x / 4.62x too large** (A11). A landing at the *measured*
central value needs `sigma_b <= 0.00797 canonical / 0.01140 alt`; at today's sigma_fit that needs **263,635 / 135,337
pairs** (35.5x / 18.2x the DR4 sample), and after the Devine fraction step 106,111 / 65,709 (14.3x / 8.9x). A landing
for a **Newton-valued sky** needs `sigma_b <= 0.0538 / 0.0639`, i.e. `sigma_sys(b) <= 0.02526 / 0.04137`: canonical
would just meet it at `(b) = 0.020` (3.13 sigma at gamma = 1.000, 3.01 at the pipeline's own Newton mean 1.0065),
**alt already meets it today** (3.35 sigma at gamma = 1.000 with `sigma_b = 0.0572`) — the alt gate is not
sigma-limited at all; it is central-value-limited.

**The required companion-model precision.** To certify `(b) <= 0.020` by a companion correction, the per-rung response
would have to be known to **0.010 in gamma (half the target sigma_b)** and account for a **0.0400 / 0.0200 cut**. The
record's only frozen model gives **0.0206 at f_t = 0.182** (canonical), 0.0127 at 0.10 and 0.0423 at 0.30, and it misses
the record's own contamination probes by **0.062** (DR3 NSS-off +0.075 at f_t = 0.10) and **0.170** (the IPD-removed
pairs read 1.2125, an upper bound that includes blends). So the model is **6.2x / 17x** less accurate than the target
demands, and its total response at the Devine fraction (0.0206) is **half** the 0.0400 cut that would be needed — even a
perfect model of this size cannot halve the spread (A12).

**Two honest cross-checks against the answer.**
1. *The floor is not a physical bound.* The 250-500 pc shell (DR4CS1, 13,111 pairs, its own frozen criteria) already
records **sigma_sys(b) = 0.0200** and **sigma_tot = 0.0365**. Applying the G15 anchor rule there **post hoc** gives
`(1.1614 - 1.0525)/0.0365 =` **2.984 sigma canonical — 0.02 sigma short of a landing** (the edge is 1.0519, it reads
1.0525) — and **3.62-3.92 sigma alt**, i.e. past the line. That sample is not D15 and its own registered word is
UNDECIDED; it is information only (D6). But it proves the point: **at DR4 precision the floor is not what blocks a
landing; the central value is**, and on canonical the shell sits a hair's breadth from 3 sigma.
2. *The most aggressive imported correction still does not land at today's floor.* Devine's own collapse
alpha_grav 0.367 -> 0.076 (factor **0.2071**) applied to our gamma-1 gives **1.0285 canonical / 1.0326 alt**; at
today's sigma_b that is **2.11 / 2.78 sigma — UNDECIDED**; only at `(b) = 0.020` does alt cross (3.02, canonical
2.58) (A13). Even a 4.8x imported companion collapse needs the floor broken first.

## 5. Verdict

**NOT BREAKABLE (the exact blocker).** DR4 multiplicity / epoch data cannot bring `sigma_sys(b)` from 0.0412 to
≤ 0.020 on the registered sample. The blocker is not a missing model: it is the **structure of `(b)`** — a spread over
ladder rungs whose maximum is `R_chance < 0.001` at +0.0800 canonical / +0.0600 alt, a selection effect that removes
11 % of the pairs and thins the deep bins; companion corrections are common-mode in that spread (cancelling exactly, A9)
and their measured differential part is **+0.0100 the wrong way** (A10). A named **datum gap** exists and is secondary:
per-pair hidden-companion labels on the 7,416 DR4 pairs (which pairs host a triple, at what fraction per rung) — DP2's
`f_t` is a mock parameter, not a label — and the registered post-DR4 sample D15. Labels could at most explain part of
a rung's shift; on the measured ladder, removing the R_chance rung outright still leaves `(b) = 0.0238 canonical`
(A14), so the labels alone would not reach 0.020 either.

The **landing** is a separate, stricter question, and its answer is: at the measured central value, **no**; at a
Newton-valued sky, **yes on alt today and yes on canonical only with the floor broken to ≤ 0.0253**. The gate is
central-value-limited on both footings; on canonical it is both floor- and central-value-limited.

## 6. Checks, twins, controls, files

- **Checks: 30/30 PASS** (`QW6_AUDIT.out`): the control (2), sigma_b arithmetic (2), the ladder and (b) (2 + 2
  rung-level), the edges and labels (4), the tiers (2), the response function (2), direction (2), the common-mode lemma
  (4), the differential screen (2), the model precision (1), the Devine cross-check (1), the shell what-if (1) and the
  PRX1 table gap (1). A11 and A14 carry no check: they are pure arithmetic, printed for the reader.
- **Twins: 6/6 caught** (`QW6_TWINS.out`): T1 multiplicity dropped (Delta_c = 0), T2 companion fraction doubled
  (f_t = 0.364), T3 footings swapped, T4 a sigma_b break asserted at (b) = 0.020, T5 a retirement landing claimed,
  T6 the band floor moved to the statistic. Each exits 1 on content; the first three are the parent's named twins.
- **Controls: 5/5 pass**: C1a the genuine claim vector (36/36), C2a an independent regex parse of `pipeline_dr4.log`
  (1.1375/0.0475, 1.1575/0.0487), C3a the empty claim set is rejected (no vacuous pass), C4a determinism (identical
  sha16 over two passes), plus C5a sigma_b by a second arithmetic path.
- **Captures**: `captures/base.out` (the control) and the seven subset runs `ruwe115`, `rchance001`, `sep3_20`,
  `nss_off`, `ruwe115_rchance001`, `ruwe115_sep3_20`, `nss_off_ruwe115` — each the pipeline's whole stdout.
- **Files**: `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`; `scripts/qw6_subsets.py`,
  `scripts/qw6_fits.py`, `scripts/qw6_audit.py`, `scripts/qw6_twins.py`; `QW6_DR4_COMPANION_fits.json`,
  `QW6_DR4_COMPANION_results.json`, `QW6_DR4_COMPANION_twins.json`, `QW6_AUDIT.out`, `QW6_TWINS.out`; `captures/`;
  `twins/T1-T6/` and `twins/controls/C1a-C5a/` (each a `case.json` + `run.out` with the exit code); `_scratch/`
  (untracked: subsets, logs, timings). Peak RSS 4.2 GB, single-threaded, one process at a time.
- **No Lean.** This lane states no theorem; its "REPRODUCED" is the exact fit line of the record's own code on the
  record's own catalogue.

## 7. Remaining open steps, named

1. **The R_chance rung** — the only quantity that can move `(b)` to 0.020 on canonical. It needs a registered
   explanation of why the `R_chance < 0.001` post-filter raises gamma-hat by 0.080 (the record's own post hoc note
   suggests an asymptote refit on fewer deep pairs; untested). That is an estimator/selection question, not a
   companion-data question.
2. **The 3-20 kAU rung's reproducibility** — it reads 1.1675 in the record's 1e6-master ladder and 1.1850 in the
   pipeline's 3e6-master fit (delta 0.0175, A8b). Until that is resolved, even the "drop R_chance" route to 0.020 is
   not reproducible at the 0.02 level.
3. **Per-pair companion labels on the 7,416 DR4 pairs** (the named datum gap) — the input that would let the
   differential contamination be measured instead of modelled. It would not break the floor by itself but would settle
   whether the R_chance rung's shift is companion-driven.
4. **PRX1's sigma table** — add the law-first-at-the-measured-value row, `(anchor - gamma_hat)/3 = 0.00797 / 0.01140`
   (3.38x / 2.81x tighter than the printed any-label line). Owner lane PRX1 (D6).
5. **D15** — unchanged: a registered post-DR4 (DR5) sample is still the only data-facing route to G2 retirement, and
   the alt footing shows that if such a sample landed at Newton with today's alt precision the label would already
   cross. Nothing in this lane substitutes for it.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
