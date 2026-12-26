# QW10_G16_VC · REPORT

Lane QW10_G16_VC, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit `7635257835`,
committed **alone** before any script, number or output existed in this folder. Run: `scripts/qw10_run.py`
(27.1 s, `QW10_G16_VC_RUN.out` + `QW10_G16_VC_results.json`); twins `scripts/qw10_twins.py`
(`QW10_G16_VC_TWINS.out` + `_twins.json`, 4/4 detected); checker `scripts/qw10_check.py`
(`QW10_G16_VC_CHECK.out`, 40/40 PASS, `--mutate` exits 1). Branch main; pathspec-only commits.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## 1 · Verdict

**VC-MISS.** The gap does **not** close, and the LFL1 floor is **not** the record's own baryonic
normalisation — the floor is the *most generous* end of the band, so keying the two sides alike makes the
miss **larger**, not smaller.

**The answer to (a):** the LFL1 band is a baryon-scale span over five census scalings
`s = {0.895028, 0.947514, 1.0, 1.052486, 1.104972}` (`cfg553_predictions.json`), and its published
**floor 217.6 / 222.9 is the `at_s[0]` value, i.e. the s = 0.895028 variant** — 10.5 % **below** the census
central value. The record's own M_b sits at **s = 1.000796** on that axis (three independent measures:
1.000796 by total mass, 1.000585 by the R0 effective mass, 1.004650 by the stars-only mass; spread 0.004065).
So the floor is a **different convention**, and it gave R3 **+8.85 / +8.87 km/s** of credit the record's own
baryons do not earn.

**The answer to (b):** recomputed with the record's own baryons and the LQ form on PSR1's frozen grid, R3's
V_c(R0) is **203.1551 / 207.3726 km/s** — bit-for-bit QW9's number (K1, relative deviation 0.0e+00). Against
the band keyed to the record's own baryon scale, `band(s_rec) = 226.4329 / 231.7289`, the miss is
**-23.2778 / -24.3563 km/s = 4.66x / 4.87x** the frozen 5 km/s. As QW9 froze it (against the floor) it is
**-14.4231 / -15.4854 km/s = 2.88x / 3.10x**. Even at **maximum charity** — keeping the band's whole s-span as
part of the allowed range and adding the 5 km/s outside it (pass edge 212.5782 / 217.8581) — R3 is short by
**-9.4231 / -10.4854 km/s = 1.88x / 2.10x**. **G3 fires on every reading, both footings.** The other five
gates pass on both footings (carried from QW9's committed JSON; §8). No SHAPE-PASS.

**The exact decomposition** of the frozen 14.42/15.49 km/s, anchored on the record's own exact field S1:

| term | canonical | alt |
|---|---|---|
| **T_shape** = V_R3 - V_S1 (R3's shortfall against the record's exact field, same baryons, same grid) | **-12.1619** | **-13.1539** |
| **T_comparator** = V_S1 - band(s_rec) (the band's own construction/kernel offset from the exact field) | **-11.1159** | **-11.2024** |
| **T_baryon** = band(s_rec) - band_floor (the floor's baryon-scale credit) | **+8.8548** | **+8.8708** |
| sum = the frozen gap (identity to 0.0e+00) | **-14.4231** | **-15.4854** |

and inside T_shape + T_comparator, along the stated path R3 -> spherical nu_mono -> plane nu_mono -> band:

| term | canonical | alt |
|---|---|---|
| **T_kernel** = LQ -> the band's own nu_mono kernel, same construction | **-9.7974** | **-10.8144** |
| **T_nuarg** = spherical-enclosed -> plane-field nu argument | **-13.3799** | **-13.4693** |
| **T_resid** = the reconstruction's own grid residual (control) | **-0.1006** | **-0.0725** |
| sum = the like-for-like gap (identity to 0.0e+00) | **-23.2778** | **-24.3563** |

## 2 · The question, and what this lane did not touch

QW9_G16P_SHAPE (`b62b0efe21`; criteria `5498a0cd31`) left the G16-P comparator row one gate short: R3 = C-SPH-LQ
at V_c(R0) 203.2/207.4 against the LFL1 floors 217.6/222.9, the only gate that fires (its REPORT §1, §5, §7(ii),
§8 "OPEN (one gate)"). PRX1 §7 (`c80879dc2c`) leaves G16 NOT DECIDED and names option G16-P ("an equation of the
record fixes the round shape"). This lane asks only what that gate turns on: **is the floor's baryonic
normalisation the record's own M_b, or a different convention; and does V_c(R0), recomputed with the record's own
baryons and the LQ form at the frozen grid, close the gap?** Nothing else is touched: the LFL1 band, the frozen
5 km/s allowance, QW9's row, the sheet and the tally are read-only here, and no gate word is written.

## 3 · The LFL1 band is a baryon-scale span; its floor is s = 0.895028, not the record's s

**(i) The band's own definition.** LFL1 `FROZEN_CRITERIA.md` (`a191b4f001`) §1: form B is read "with the baryon
scale s free inside the sealed census band, exactly as MWB1 reads them"; `Sealed.band()`
(`mwb1_score.py` `7fb6d6312f`) returns the min/max of the sealed `bands[footing][model][quantity]["at_s"]`
array. The sealed file (`cfg553_predictions.json`, sha256 `f8bea44f44c8...` = MWB1's `SEALED_SHA`, commit
`8fb1f2c622`) prints, at R0:

| s | 0.895028 | 0.947514 | 1.000000 | 1.052486 | 1.104972 |
|---|---|---|---|---|---|
| canonical | **217.5782** | 222.0314 | 226.3688 | 230.5994 | 234.7312 |
| alt | **222.8581** | 227.3204 | 231.6646 | 235.9000 | 240.0346 |

The published floor 217.6 / 222.9 is the **s- column**; the central 226.4 / 231.7 is **s = 1.0**. K3 verifies
`at_s` against the sealed per-variant `Vc_R0` entries (max dev 0.0e+00), `lo/hi` against their min/max
(0.0e+00), and the LFL1 RESULT print (max dev 0.031/0.042 km/s — the RESULT's rounding, DEPARTURES D1).

**(ii) Where the record's own M_b sits.** PSR1's census `mcm` is McMillan 2017 stars at `s = M/5.43e10 = 1.0`
plus HI/H2 gas (`psr1_field.py` `ee61cf9023`, `census_density`); CFG553's `rho_b1(s) = s * rho_stars + gas` is
the same model. Three measures, pre-registered, each with its method:

| measure | method | value |
|---|---|---|
| **M1 (primary)** | `(M_b,total - M_gas)/(Mb_grid[s=1] - M_gas)`, both committed totals | **1.00079620** |
| **M2** | the record's R0 effective mass `R g_plane/G = 5.931405e10` against LFL1's own recovered sealed sequence (5.342017 / 5.635078 / 5.928140 / 6.221201 / 6.514262 e10) | **1.00058487** |
| **M3'** | the stars-only grid integral 5.455247727e10 / `census_stars` 5.43e10 | **1.00464967** |

Spread **0.004065** against the frozen 0.02 line (K4) -> `s_rec = 1.00079620` (the primary). The record's total
M_b 6.646114390e10 against the sealed `Mb_grid[s=1]` 6.641781659e10 is a ratio of **1.000652**; the R0 effective
mass 5.931405e10 against the sealed s = 1 recovery 5.928140e10 is **1.000551**. **The record's baryonic
normalisation is the band's central value to 0.06 %.**

**(iii) The trap, and its twin.** The record's **spherical enclosed** mass at R0 (4.909014e10) is 1.21x below its
**plane effective** mass (5.931405e10): a thin disc's midplane radial force exceeds the spherical estimate. LFL1's
recovery returns the **plane-effective** mass, not the spherical enclosed one. Reading s from the spherical mass
against that sequence gives **0.817478** — below the floor, no in-band solution — which is twin **T3** (DEPARTURES
D2). The pre-registered M3 line was written before this was computed and is substituted by M3' with its label
printed; the spread check is unaffected (0.004065).

**(iv) Consequence.** `band(s_rec) = 226.4329 / 231.7289` km/s. The floor QW9 used is **8.8548 / 8.8708 km/s
below** the band value at the record's own baryon scale.

## 4 · The recomputation (R3, the record's own baryons, the LQ form, the frozen grid)

R3 is QW9's `spherical_round` (`qw9_common.py` lines 159-171; `M_c(s) = (nu_LQ(G M_b(s)/s^2) - 1) M_b(s)`,
`rho_c = M_c/(4 pi s^2)`, total field = the exact baryon Newton field + the Newton field of the spherical `rho_c`)
on PSR1's grid at f = 2.0 (380 x 332 cells). Recomputed here:

| quantity | canonical | alt | source |
|---|---|---|---|
| M_b total / M_b,sph(<8.122) | 6.646114390e10 / 4.909013706e10 Msun | same | PSR1 census, recomputed |
| g_plane(R0,0) | 3867.158589 (km/s)^2/kpc, y = g/a0 = 1.338907 | 1.107900 | recomputed |
| **R3 V_c(R0)** | **203.155111** km/s | **207.372640** | this lane; K1 = QW9 to 0.0e+00 |
| R3 K_z(R0,1.1) | 67.990641 Msun/pc^2 | 69.045... | K1 = QW9 to 0.0e+00 |
| S1 exact AQUAL V_c(R0) | 215.317029 | 220.526492 | K1 = QW9 to 0.0e+00 |

**The identifier is exact because the instrument is the record's own:** `qw9_common.py` is imported unchanged
(`Working`, `Field`, `vc`, `kz_grade`, `field_aqual_exact`), and this lane's independent analytic construction
(`V_c^2 = R g_plane + G M_c(<R)/R` on the same grid) reproduces it to 4.1e-05 relative (K2), and the record's own
baryons re-derived plane-field nu_mono curve reproduces the **sealed** central value to 1.6e-04 relative
(226.3324 vs 226.3688; K5) — proof that the record's census **is** the sealed census at s = 1 and that the
construction is implemented correctly.

**The construction x kernel table (information; §5c of the criteria; both footings):**

| construction \ kernel | nu_mono (K-ROUTEA) | LC (K-AQUAL) | LQ |
|---|---|---|---|
| plane field (CFG553's RM-v recipe) | **226.3324** / 231.6564 | 229.0825 / 234.1783 | 216.6276 / 220.7678 |
| spherical enclosed (R2/R3) | 212.9441 / 218.1784 | 215.2240 / 220.2581 (R2) | **203.1551 / 207.3726 (R3)** |
| record's exact field (S1) | — | 215.3170 / 220.5265 | — |

## 5 · The comparator, the gaps, and what the floor's credit means

| reading | canonical | alt | x the 5 km/s |
|---|---|---|---|
| R3 vs the floor `at_s[0]` (s = 0.895028), **as QW9 froze it** | **-14.4231** | **-15.4854** | 2.88x / 3.10x |
| R3 vs `band(s_rec)` (s = 1.000796), **like-for-like** | **-23.2778** | **-24.3563** | 4.66x / 4.87x |
| [information] the frozen rule read literally (the band's s-span retained + 5 km/s outside it; pass edge 212.5782 / 217.8581) — **maximum charity** | **-9.4231** | **-10.4854** | 1.88x / 2.10x |

The floor comparison was the **most favourable** one available: it compares the record's own baryon content to a
model with 10.5 % fewer baryons at R0. Keyed alike, the miss grows by 8.85/8.87 km/s. The literal frozen rule
(which lets the model keep the comparator's whole baryon span as free range) is still a 1.88x/2.10x miss: **no
reading of the frozen rule lets R3 through.**

**The same table for the record's other shapes, for context (both footings, canonical / alt):**

| shape | vs floor | vs band(s_rec) |
|---|---|---|
| S1 exact field (LC, the record's own field) | **-2.2611 / -2.3316** (inside) | **-11.1159 / -11.2024** (2.2x, outside) |
| R2 (spherical LC) | **-2.3542 / -2.6000** (inside) | -11.2089 / -11.4708 (2.2x, outside) |
| R3 (spherical LQ) | -14.4231 / -15.4854 (outside) | -23.2778 / -24.3563 (4.7x, outside) |
| R1 (QW6's M1) | -21.0717 / -23.7874 (outside) | -29.9265 / -32.6583 (6.0x/6.5x, outside) |
| plane-field LQ (information, not a shape) | -0.9506 / -2.0903 (inside) | -9.8054 / -10.9611 (2.0x/2.2x, outside) |
| plane-field LC (information, not a shape) | +11.5044 / +11.3202 (inside the band) | +2.6496 / +2.4494 (inside) |

**Stated plainly:** against the floor, the record's own **exact field** passes G3 while R3 fails it; against the
band at the record's own baryon scale, **every** shape on the record fails G3, the exact field included. The
5 km/s separation between S1 and R3 is therefore not a discriminator between the shapes at all — it is the
baryon-scale span of the comparator (8.85 km/s) read at its generous end. That is a comparator-convention
finding, not a shape result, and it is printed as information: the frozen kill and the 5 km/s are unchanged.

**The construction freedom is larger than the allowance.** The record's two LC constructions — the exact field
(S1, 215.3170 / 220.5265) and the plane-field algebraic round of CFG553's recipe (229.0825 / 234.1783) — differ
by **13.77 / 13.65 km/s** on the same baryons and the same grid: the ν-argument/completion choice alone
(`T_nuarg` = -13.38 / -13.47, §6b) exceeds the 5 km/s allowance by 2.7x. So G3 as frozen cannot discriminate
constructions; it turns on where the model sits on the baryon scale, which is exactly the convention this lane
was dispatched to test.

## 6 · The exact decomposition (two identity-checked forms)

**(a) Anchored on the record's own exact field** (every term a computed number of the record, telescoping exactly
to the frozen gap):

    frozen gap = [V_R3 - V_S1] + [V_S1 - band(s_rec)] + [band(s_rec) - floor]

| footing | T_shape | T_comparator | T_baryon | sum | residual |
|---|---|---|---|---|---|
| canonical | -12.1619 | -11.1159 | +8.8548 | **-14.4231** | 0.0e+00 |
| alt | -13.1539 | -11.2024 | +8.8708 | **-15.4854** | 0.0e+00 |

The comparator term (11.12 / 11.20) is **77 %** of the frozen gap's magnitude and the shape term (12.16 / 13.15)
is **84 %**; the floor's baryon credit (+8.85 / +8.87) offsets the difference. In words: the band's own
construction (plane-field nu_mono with an algebraic enclosed excess) sits **11.12 / 11.20 km/s above** the
record's exact field on the same baryons and the same grid, R3 sits 12.16 / 13.15 km/s below that field, and the
floor comparison had already handed the model 8.85 / 8.87 km/s back.

**(b) Attribution inside the like-for-like gap** (path R3 -> spherical nu_mono -> plane nu_mono -> band):

| footing | T_kernel | T_nuarg | T_resid | sum | residual |
|---|---|---|---|---|---|
| canonical | -9.7974 | -13.3799 | -0.1006 | **-23.2778** | 0.0e+00 |
| alt | -10.8144 | -13.4693 | -0.0725 | **-24.3563** | 0.0e+00 |

`T_kernel` is the law-form fork's kernel difference (LQ vs the band's own nu_mono) at the record's own baryons;
`T_nuarg` is R3's ν-argument (the spherical enclosed mass) against the sealed model's (the plane field) — the
disc's plane/spherical ratio 1.2083 at R0; `T_resid` is the reconstruction's grid residual (0.044 %, control K5).

## 7 · The comparator's kernel: G3 as frozen is a mixed-kernel comparison

- The sealed file states its own kernel: `settings.kernel = "nu_mono 1/(1-exp(-sqrt y))"`, and CFG553's RM-v
  constructs `Mc = r (r nu_mono(g/a0) g)/G - M_enc` with `g` the **plane** baryon field (`cfg553_predict.py` lines
  122-124, 138-142, commit `8fb1f2c622`). That is the **K-ROUTEA** kernel class QW8_KERNEL_ATTR (`256539a056`)
  attributed to the record's DR4 analysis pipeline.
- The record's field equations produce **K-AQUAL** (`mu = x/(1+x)`; QW8_KERNEL_ATTR §2, from `STANDING.md` rev. 13
  and form B rule 4 `g^2/(a0+g) = g_N`), and the brief's law line and QW9's F4 grade the **LQ** branch
  (`g^2 - g_N^2 = a0 g_N`). R3 is LQ.
- So R3-vs-LFL1 is a **mixed-kernel** comparison: the record has never computed a Milky Way band in LQ (or in
  K-AQUAL). The frozen 5 km/s allowance therefore has no like-for-like calibration for this row.
- **Word: STATEMENT FALSE** on "G3 as frozen is a like-for-like comparison". This is recorded as a comparator
  defect (information). It does not move the frozen kill, and it does not create a pass: **no like-for-like band
  in R3's own kernel exists on the record**, so SHAPE-PASS cannot be certified from the record's own objects
  either. The exact statement of G3's status is: **VC-MISS on the frozen comparator, with the comparator defect
  named**; a like-for-like grade is **NOT EVALUABLE until an LQ-kernel (or K-AQUAL) Milky Way band exists**.

## 8 · The row's six gates and the word

| gate | canonical | alt | source |
|---|---|---|---|
| G1 q_rho | 1.000000 (analytic; grid 0.998387) PASS | 1.000000 (grid 0.998192) PASS | QW9 JSON, K7 |
| G2 K_z(R0,1.1) vs 66.4 +- 2.2 | +0.723 errors PASS | +1.203 errors PASS | QW9 JSON, K1 |
| **G3 V_c(R0) vs the band (5 km/s)** | **-14.4231 (floor) / -23.2778 (like-for-like) FIRES** | **-15.4854 / -24.3563 FIRES** | this lane |
| G4 A* vs 1.325+-0.035 / 1.145+-0.033 | 1.2611, -1.83 sigma PASS | 1.1555, +0.32 sigma PASS | QW9 JSON |
| G5 M(<80) vs 6.36+-0.50 e11 | 5.395 e11, -1.93 sigma PASS | 5.923 e11, -0.87 sigma PASS | QW9 JSON |
| G6 one-amplitude chi2/dof | 0.2312 PASS | 0.2376 PASS | QW9 JSON |

G3 is the only gate that fires, on both footings, under **both** readings. **WORD: VC-MISS.** No SHAPE-PASS is
issued: the frozen SHAPE-PASS branch required R3 inside the 5 km/s of the like-for-like band on both footings,
and it is 4.66x/4.87x outside.

## 9 · Controls and twins

**K1-K9, all PASS** (`QW10_G16_VC_RUN.out`): K1 the instrument reproduces QW9's R2/R3/S1 V_c and K_z to 0.0e+00
relative (same imported code path); K2 the independent analytic construction reproduces the gridded solver to
4.2e-05; K3 the sealed band table is self-consistent (0.0e+00) and matches LFL1's printed values to 0.031/0.042
km/s; K4 the three s measures agree (0.004065 <= 0.02); K5 the record's own baryons in the sealed construction
reproduce the sealed central value to 1.6e-04; K6 the footings are tagged and differ (4.2175 km/s); K7 R3's
roundness (analytic 1.000000; grid 0.998387/0.998192 within 1 %, read in the coherent split, DEPARTURES D3);
K8 both decomposition identities hold to 0.0e+00; K9 the grid ladder f = 1.5 vs 2.0 moves R3's V_c by 1e-04
relative and s_M1 by 0.0e+00.

**T1-T4, 4/4 DETECTED, every control PASSES** (`QW10_G16_VC_TWINS.out`):
T1 floor-as-record (s = 0.895028 vs 1.000796: 0.105769 > 0.02);
T2 swapped footings (alt a0 tagged canonical, ratio dev 2.0851e-01);
T3 spherical-enclosed-as-effective (s = 0.817478, outside [0.875, 1.125]);
T4 kernel-blind (R3's LQ value labelled the sealed nu_mono curve: 10.3 % off, line 1 %).

## 10 · Words, scope, non-claims

- **Lane word: VC-MISS** — the record's own inputs do not close the gap; keyed alike it widens to 4.66x/4.87x the
  allowance.
- "The LFL1 floor's baryonic normalisation is the record's own M_b": **STATEMENT FALSE** — the floor is the
  s = 0.895028 variant; the record's M_b is s = 1.000796 (three measures, spread 0.004065).
- "The record's own M_b closes the 14.4/15.5 km/s gap": **STATEMENT FALSE** — R3 recomputes to 203.1551/207.3726,
  the like-for-like gap is -23.2778/-24.3563 km/s.
- "The floor's baryon-scale credit is +8.8548/+8.8708 km/s": **PROVED (scope: the arithmetic identity on committed
  inputs, residual 0.0e+00)**.
- "G3 as frozen is a like-for-like comparison": **STATEMENT FALSE** (the band is nu_mono/K-ROUTEA; R3 is LQ) —
  printed beside the word, changes nothing.
- The one-gate status of R3 **stands**; the gate is now attributed: 11.12/11.20 km/s of the frozen miss is the
  comparator's own construction offset from the record's exact field, 12.16/13.15 km/s is R3's shortfall against
  that field, and the floor's baryon credit is +8.85/+8.87.
- A like-for-like grade of G3 is **NOT EVALUABLE** until the record computes a Milky Way band in R3's kernel.
- OUT: D16 data; the pulsar rows; any change to the LFL1 band, the 5 km/s allowance, QW9's row, the sheet or the
  tally; any gate word; any claim that a plane-field construction of §4 is a registered shape or a pass; any claim
  that R3 is an equation of the record (QW9 §7(i) stands: every collapse is a READING).

## 11 · Open steps (named for the next wave)

1. **A Milky Way band in the record's own kernel** (K-AQUAL, or the LQ branch): rerun CFG553's RM-v construction
   with `nu_LC`/`nu_LQ` and seal it. Without it, G3 cannot be graded like-for-like for any record shape. The
   numbers this lane supplies as the target: at the record's own baryons, plane-field LQ = 216.6276/220.7678,
   plane-field LC = 229.0825/234.1783, spherical LC (R2) = 215.2240/220.2581, exact LC (S1) = 215.3170/220.5265.
2. **The ν-argument question** (`T_nuarg` = -13.38/-13.47 km/s): the record's round construction must state whether
   ν is evaluated on the spherical enclosed mass (R3) or on the actual plane field (CFG553); the two differ by the
   disc's 1.2083 plane/spherical ratio at R0, which is the single largest term in the like-for-like gap.
3. **The `(K_z, V_c)` binding pair** (QW9's open step 4): R3 fixes K_z (+0.72/+1.20) and pays V_c; no shape on the
   record does both at the record's own baryon scale. A carrier with a shorter effective length or a
   monopole-preserving source is the named construction, and it is a new model, not a zero-parameter condition.
4. **D16** — the row's own decider, absent from the repository; the SHAPE-PASS branch stays frozen for it.

## 12 · Compute and files

Run 27.1 s wall (27.1 / 36.3 s over two runs, identical numbers), one thread, PSR1's 380 x 332 production grid and the 286 x 250 ladder grid; 2 exact-AQUAL Picard
solves per footing, 6 spherical-round field constructions, the analytic 2x3 table and the sealed-band arithmetic.
Peak RSS not instrumented. Files: `FROZEN_CRITERIA.md`, this `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`scripts/qw10_common.py`, `scripts/qw10_run.py`, `scripts/qw10_twins.py`, `scripts/qw10_check.py`,
`QW10_G16_VC_RUN.out`, `QW10_G16_VC_results.json`, `QW10_G16_VC_TWINS.out`, `QW10_G16_VC_twins.json`,
`QW10_G16_VC_CHECK.out` (the clean 40/40 capture), `QW10_G16_VC_CHECK_MUTATE.out` (the `--mutate` capture, 39/40
with C23 failing as designed, exit 1), `twins/MUTATE.md`, `twins/controls/README.md`, `controls/README.md`. `_scratch/` untracked,
not committed. No absolute repo paths in committed outputs.

Hypotheses actually used: PRX1 §7 (`c80879dc2c`); QW9_G16P_SHAPE (`5498a0cd31` criteria, `b62b0efe21` report and
`qw9_common.py`); QW6_G16_AXI2D (`c942a20497` criteria, `49108971f7` report); LFL1's RESULT (`8085f60556`),
criteria (`a191b4f001`) and `lfl1_score.py` (`8085f60556`); MWB1's `mwb1_score.py` (`7fb6d6312f`); the sealed CFG553
file and `cfg553_predict.py` (`8fb1f2c622`, sha256 `f8bea44f44c8...`); PSR1's grid, census and solver
(`ee61cf9023`); QW8_KERNEL_ATTR's kernel attribution (`256539a056`); the wave briefs (`393f0a9049`, `6dfecff195`).
Both footings reported separately; nothing pooled; nothing adopted; no gate word changed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
