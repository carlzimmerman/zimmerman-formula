# QW9_G10C_HI_READING · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_G10C_HI_READING/`. Criteria `FROZEN_CRITERIA.md` committed **alone** at
`f7480c52f6`, before any script, number or `.out` existed in the folder. Runs of record:
`scripts/qw9_audit.py` → `qw9_audit.out` + `QW9_G10C_HI_READING_results.json` (203 s in the committed run, one
process, output bit-identical across reruns);
`twins/qw9_twins.py` → `qw9_twins.out` + `qw9_twins.json`. Departures D1–D12 in `DEPARTURES.md`; every input
pinned in `SOURCES.md` and by sha256 in the run output.

Information only: adopts nothing, changes no gate word, edits no record file, edits no sibling lane. kappa = 1/2,
the share 5.41 and L* are FITTED. Footings never pooled. No network. Every number below is printed by a
committed script.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.

## 1 · The word

**NO-DATA.** D10c's deciding datum is **absent** from the record, on two independent counts:

| test | measured | D10c's requirement | verdict |
|---|---|---|---|
| HUDs of the 105 with a resolved 2-D HI inclination **and** a ≥2-node curve (strict) | **10** | ≥ 12 | SHORT by 2 |
| the same with ≥1 node (permissive) | **11** | ≥ 12 | SHORT by 1 |
| AGC 114905's measured inclination | **PRESENT** (31 ± 2 deg, MP2024; 32 ± 3, MP2022; 35.7 ± 5.7 and 37.7 [30, 44] from the cubes) | present | PASS |
| AGC 114905's **measured** distance | **ABSENT** — 78.7 Mpc is a flow distance; no primary (TRGB/Cepheid/SBF/SN/maser) distance exists (TRG1) | measured distance | FAIL |

So the row closes **NO-DATA**, not PASS and not a re-grade. G10c's gate word is untouched: FXG10's **NO ROUTE /
FAILS** and the 10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO tally stand.

The SLACS central fraction is **not this row's line** and is not graded here (QW7_G10C_IMF_CEILING's 30.214 % /
30.559 % Salpeter against 31.0 %, and the unrelated 7.42826 C_l mis-scale, are named only so the two halves of
G10c are not confused).

## 2 · The exact absence statement

> The record does not hold D10c's deciding datum. It holds resolved 2-D HI interferometric velocity fields with
> kinematic inclinations and rotation-curve nodes for exactly **ten** HUDs of the 105 — **AGC 122966, 219533,
> 229110, 238764, 248937, 248945, 334315, 748738, 749251, 749290** (Gault+2021's eleven public VLA cubes, ten of
> them rows of the 105; fitted on record twice, RHC1 v1 and FMX1 v5b) — and for one further HUD only as a two-ring
> ROT-ONLY outer-ring speed (**AGC 748816**). D10c requires at least twelve. The shortfall is two objects on the
> strict reading and one on the permissive reading. No twelfth HUD's resolved 2-D HI inclination or curve exists
> anywhere in the record: Gault+2021's twelfth target has no cube in the public eleven and its paper gives velocity
> maps with no tabulated speeds (whether that twelfth target is itself a row of the 105 is not stated in the record); the VLA programme 17A-210 that observed ten further HUDs has a frozen criteria
> file and no measurement (its `out/` holds only the K0 control on AGC 114905's existing cube); HIP1's sixteen
> targets are frozen before any resolved data exist for them; and every other resolved-HI dataset in the record
> is not a row of the 105, not a rotation curve, or has no velocity at all. AGC 114905's measured inclination is
> present; its distance is a flow value, not a measured one.

**The exact sources of the shortfall**, named so the next wave can close it:

1. **Gault+2021's twelfth target.** The archive's `HIimages.tar.gz` (Carl's own browser download, 170,950,807 B,
   sha256 `8a8ad6ab…`) holds **11** reduced cubes, not 12; the paper's own tables give velocity maps and
   inclinations but **no tabulated speeds** (HRC1's frozen limit: "Gault+2021 (velocity maps, no speeds)"), and
   the record never names the twelfth target.
2. **VLA 17A-210's ten further HUDs** (AGC 198596, 229110, 238764, 248937, 248945, 334315, 748738, 749251,
   749290, 122966). `closure_2026_12_10/RAW_CUBE2_17a210_huds/` holds a committed `FROZEN_CRITERIA.md` only;
   the scripts, `eb_list.csv`, `NRAO_REQUESTS_FOR_CARL.md` and `out/` are **untracked**, and `out/` holds one
   file — the K0 control on AGC 114905's existing C+D cube. No per-galaxy inclination or curve exists (the
   NRAO calibrated measurement sets were never restored: that needs Carl's request).
3. **HIP1's sixteen targets** (of a ranked 97, with 8 reserves): frozen at `90c9a012ef` **before any resolved HI
   data exist for them**; its own README says counting them as D10c "is Carl's separate decision".
4. **Everything else** in the record is inadmissible under a named test — §3.

## 3 · The inventory, and why each non-admissible dataset is not admissible

The full table is `qw9_audit.out` §1 (one row per candidate object, A1–A5 per row). The classes:

| dataset | objects | verdict | why |
|---|---|---|---|
| Gault+2021 cubes, FMX1 v5b fits | 11 cubes (10 of the 105 + AGC 114905) | **ADMISSIBLE**, 10 of the 105 | interferometric cubes, 15–18″ beams, 3.9 km/s channels; kinematic 3-D fits give i and two velocity nodes; flow distances on record |
| MP2019 / MP2020 published rows | 6 (5 are the same objects as the cubes) | **ADMISSIBLE** (same five objects, different reduction) | 3-D Barolo, per-object i and flat-part V |
| Shi+2021 AGC 242019 per-ring table | 1, seven rings | **A1 fails** | an FRD1/FRIDA object, not one of the 105 (QW4_A4's partition 115 = 105 + 9 FRIDA + AGC 114905) |
| MALS 2026 AGC 748816, 2-ring Barolo | 1 | **permissive only** (A4 strict fails) | one outer-ring ROT-ONLY speed at an **inferred** radius; no public cube anywhere (MLS1: NOT EVALUABLE) |
| Siljeg+2024 Apertif seven | 7 | **A1 fails** | none is a row of the 105; one row's tilt is optical |
| Mirashi+2026 six | 6 | **A2/A4 fail** | channel-map half-widths, not rotation curves; also not rows of the 105 |
| FRIDA I twelve | 12 | **A2/A3/A4 fail** | Σ_HI(R) profiles only: no velocity, no inclination, no curve (RHC1 AVAILABILITY class N) |
| WRB1 public samples (WALLABY PDR2, SPARC) | 236 + 153 models | **no HUD-like object** | 1 WALLABY and 2 SPARC galaxies pass the UDG-like cut; 0 are rows of the 105 |
| RAW10 91-row rebuild | 91 of the 105 | **A2 fails** | ALFALFA single-dish W50 + DR10 **optical** axis ratios; no velocity field |
| RAW_CUBE2 17A-210 | 10 HUDs planned | **no data** | criteria only; no measurement on disk or in the record |
| HIP1 | 16 targets | **prospective** | frozen before any data exist |
| AGC 114905 (C+D cube, Gault cube, MP2022/MP2024) | 1 | **companion row** | i measured; distance is flow only |

The count is recomputed from the tables every run (K3/C2), never typed: `|H| = 105`,
`N_strict = 10`, `N_permissive = 11`, shortfall `2 / 1`.

## 4 · The reading on the admissible data (D10c §5(b), frozen statistic)

Base chain: HCR1's J corner (`hcr1.json`: inc `T35/SBown/pop`, q0 0.35, rt 0.7145579530, sig 4.0, adc on,
H0 74, hi 1.0, he 1.33, ml 0.5, geom point). Baseline per-row Δ is HCR1's committed `hcr1_table.csv`; the
substitution replaces, per admissible object, **only** the inclination and **only** R_t; R_t is fitted to the
object's own two velocity nodes (all ten identifiable, `V₂/V₁` 1.0131–1.3948, R_t/R50,HI 0.336–1.367).

| reading | footing | 105-row median | 95 % | upper end vs −0.10 | shift vs base |
|---|---|---|---|---|---|
| **R1 measured i + measured R_t** (primary) | canonical | **−0.3472** | [−0.4666, **−0.2454**] | **STANDS** (0.145 short) | +0.0749 |
| | alt | **−0.3861** | [−0.5049, **−0.2836**] | **STANDS** (0.184 short) | +0.0729 |
| R1b measured i, R_t held at J | canonical / alt | −0.3517 / −0.3884 | [−0.4638, −0.2429] / [−0.5016, −0.2808] | STANDS / STANDS | +0.0704 / +0.0706 |
| V2 published HI-m i (5 rows) | canonical / alt | −0.4045 / −0.4429 | [−0.4996, −0.2826] / [−0.5380, −0.3204] | STANDS / STANDS | +0.0175 / +0.0162 |
| V3 RHC1 v1 i | canonical / alt | −0.3771 / −0.4150 | [−0.4925, −0.2740] / [−0.5305, −0.3115] | STANDS / STANDS | +0.0450 / +0.0440 |
| R2 permissive set (+AGC 748816) | canonical / alt | −0.4221 / −0.4590 | [−0.5008, −0.2811] / [−0.5383, −0.3197] | STANDS / STANDS | +0.0000 / +0.0000 |

- **R3, information only (D10c §5(b): "the resolved subset alone").** n = 10, the same substitution:
  median **−0.2527** [−0.5311, **+0.1229**] canonical, **−0.2905** [−0.5695, **+0.0847**] alt. Its 95 % upper
  end **reaches** the line — the ten-object subset cannot exclude −0.10 at 2 σ. That is a power statement,
  not a pass: see the two biases below.
- **R4, AGC 114905's own interval** (measured i 31, D 78.7, M/L ×0.5): **−0.7190** (s 0.1190), **+2 s −0.4810**
  canonical; **−0.7577**, **+2 s −0.5196** alt. At i 29/33, D 78.7: −0.6665 / −0.7676 and −0.7052 / −0.8063.
  HCR1's most favourable grid point (i 29, D 77.2, M/L ×0.5) is −0.6581 / −0.6968. **STANDS** on every level.
- **R5, information only — the record's own resolved-subset numbers, quoted not recomputed:** FMX1 v5b, direct
  measured V on 11 cubes, median **−0.580 / −0.619** (word NOT EVALUABLE: DDO 87 misses K2 by 0.105);
  RHC1 v1, 9 quality-passing cubes, **−0.788 / −0.827** (NOT EVALUABLE); HRC1's 15 rows (including non-HUDs)
  **−0.550 ± 0.178 / −0.583 ± 0.206** (tilt-safe n = 2, NOT EVALUABLE).

**Two biases the parent must read beside R1/R3, both pointing the same way:**

1. **The width-based chain reads high.** D10c's statistic keeps the single-dish W50 and substitutes the tilt,
   so a low measured tilt *raises* V_c. The record's own width-vs-resolved check puts the width route at
   **1.19×** the resolved speed (median, n 8; `hiw1_resolved.out`), i.e. ≈ +0.15 dex. The direct measured-V
   readings (R5) sit 0.23–0.44 dex below R1, consistent with that.
2. **The measured tilts themselves are the weakest link.** TLT1 finds no method at 2–3 beams across a disc that
   measures a low tilt to better than 10–15°, and its kinematic fit *over*-estimates low tilts by 5–36°. A
   substitution with FMX1's posteriors is therefore conservative in the direction that would lift the rows.

So the honest summary of the reading: **the record's admissible data, put through D10c's frozen statistic, do
not reach −0.10 on the 105-HUD statistic (upper end −0.245 / −0.284) or on AGC 114905 (+2 s −0.481 / −0.520);
the ten-object subset alone is underpowered and its upper end does reach. Neither statement is a gate word, and
the datum is absent regardless.**

## 5 · Controls and twins

`qw9_audit.out` §5 records K0–K8; `qw9_twins.out` records the twins. Nothing failed.

| control | measured | line | verdict |
|---|---|---|---|
| K0 law | max \|g_l(y)/y − (1/2 + √(1/4 + 1/y))\| = **1.4e-14** | 1e-12 | PASS |
| K1 per-row reproduction of HCR1 | max \|Δ − `hcr1_table`\| = **5.0e-5** (CSV prints 4 dp), both footings | 1e-4 | PASS |
| K1 medians vs `hcr1.json` | **−0.4221 [−0.5017, −0.2848]** / **−0.4590 [−0.5400, −0.3229]** — exact | 1e-4 | PASS |
| K2 edit-path neutrality | **6.1e-15** (the i that reproduces each row's own V, re-fed) | 1e-4 | PASS |
| K4 FMX1 table vs JSONL | **4.8e-2** (the CSV prints 1 dp for i and V) | 5e-2 | PASS |
| K5 AGC 114905 | central **−0.7265 / −0.7652**, grid max **−0.6581 / −0.6968**, s **0.11904** — exact vs HCR1 | 1e-4 | PASS |
| K3 count arithmetic | 10 / 11 / floor 12 recomputed from the tables | exact | PASS |
| K6 pins | 32 input files hashed, values in `SOURCES.md` | exact | PASS |
| K7 allow-list | only named columns parsed | subset | PASS |
| K8 network | NONE | none | PASS |
| **twins** | **T1** companion+FRIDA counted (planted 12), **T2** channel-map widths (16), **T3** FRIDA profiles (22), **T4** drop "of the 105" (15) — each **CAUGHT** | frozen count 10 | **4/4 caught** |
| **twin controls** | C1 true count, C2 table arithmetic, C3 the floor rule accepts a 12 (synthetic), C4 the AGC clause can read PRESENT | — | **4/4 pass** |

## 6 · What this changes, and what it does not

- **Changes no gate word.** FXG10's NO ROUTE / FAILS and the tally stand. G10c's row is read here, not regraded.
- **Adds no data.** No fetch, no cube, no paper value that is not already transcribed in a committed record
  file. The UDL1 census's PROVISIONAL look-ups are cited as provenance, never used as numbers.
- **Names the one instrument that can still decide it:** resolved HI at ≥5 beams across each disc (TILT1's
  conclusion), which for these galaxies means the 17A-210 restores plus HIP1's programme — both outside this
  lane, both requiring Carl.

## 7 · Remaining open steps, named

- **O1. Restore the 17A-210 measurement sets and run RAW_CUBE2's frozen pipeline.** Ten HUDs, three of which
  (AGC 198596, 229110, 248937) have no resolved measurement anywhere; the union with the ten Gault-resolved HUDs
  then reaches **11** distinct HUDs of the 105 — still one short of D10c's 12 unless the twelfth Gault HUD is
  recovered too.
- **O2. Identify Gault+2021's twelfth target.** Its identity is not named in the record; the archive holds 11
  cubes and the paper gives maps without speeds. If it is a row of the 105 it would still be short of a curve
  unless the paper's maps are re-fitted; if it is AGC 242019 or AGC 114905 it adds nothing to the count.
- **O3. AGC 114905's distance.** Needs a TRGB (HST/JWST) — the only route that makes D10c's "measured distance"
  clause read PRESENT.
- **O4. The owner's decision on counting flow distances as "measured", and on counting 17A-210 data as D10c.**
  Both are flagged by the record's own lanes (RAW_CUBE2 §6, HIP1 README); neither is this lane's call.
- **O5. Tilt measurement at ≥5 beams** is the systematic that would make any future D10c reading decisive
  (TLT1: no method at Gault resolution measures the HUD tilts well enough).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
