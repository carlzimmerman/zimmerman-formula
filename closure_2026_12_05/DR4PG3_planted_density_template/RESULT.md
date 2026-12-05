# DR4PG3 result: per-pair planted densities on a grid in A, in DR4PG2's companion likelihood

**POST HOC with respect to the data velocities (seen by DR4PG1). Information only. No data run was made.** The registered
Gaia DR4 wide-binary label stays UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED. Nothing is adopted. Nothing here says the data confirm, support, rule out, close or prove anything.

## The word

| footing | estimand | word |
|---|---|---|
| canonical | gamma (TP6, declared shape) | **NO WORD** (K1, K2, K7, K8 failed on mock skies; no data run) |
| canonical | A_BL | **NO WORD** (K1, K2, K7, K8, twin b failed on mock skies; no data run) |
| alt | gamma (TP6) | **NO WORD** (K1, K8 failed on mock skies; no data run) |
| alt | A_BL | **NO WORD** (K1, K2, K7, K8, twin b failed on mock skies; no data run) |

The frozen rule (criteria section 9) allows a data run only when every mock-sky line passes for every template. Sixteen
lines failed, so `pg3_data.py` was never run and no data velocity entered this lane.

## In plain words

DR4PG2's planted boost read 6-20 % low because its template was one first-order shift. This lane replaced that shift by the
forward model: per-pair densities with the boost planted inside `sky_cx` at six (TP6) or five (BL) amplitudes, interpolated
in A. The sky function was checked bit for bit against DR4PG1's and DR4PG2's skies. With the replacement, the planted boost
no longer reads low. It now reads high:

- TP6: 1.060 (canonical) and 1.052 (alt) for truth 1. The off-grid plant (1.875) reads 1.959 and 1.953. The band floor
  (2.226 and 2.130) reads 2.443 and 2.252.
- BL: 1.027 and 1.019 for truth 1.
- Newton skies read slightly negative: -0.012 and -0.021 (TP6), -0.020 and -0.021 (BL). For BL that is -0.5 to -0.7 of the
  reported error.

The new errors are about 0.5 sigma-bar either side of the truth, against a mark of 0.2. In gamma that is +0.004 at TP6's
truth and +0.016 at the band floor (canonical).

**Template plus companions (K7)** improved from DR4PG2's 0.68-0.78 to 0.915 / 0.947 (TP6) and 0.907 / 0.914 (BL). Only
TP6a is within the 0.5 sigma-bar mark. The BL errors are small (0.04-0.05), so a 9 % shortfall is 2 sigma-bar.

**The companion part still holds.** On central companions with no template (C), LC reads -0.37 to -0.63 sigma-bar. On the
population corners it reads -0.60 to +0.32 sigma-bar, inside K5 and K6 (mark 1.0). The rung without companions (L2) reads
-12 to -15 sigma-bar on the same skies, so the companion model is doing the work. Twin b (mark 0.5 sigma-bar) fails for BL at
-0.53 and -0.63, which is the Newton-sky offset again. The second path agrees to 0.03-0.05 sigma-bar in mean and 0.09-0.11
in SD.

## Where the residual comes from (diagnostics; information only, after the lines were seen; `pg3_diag.out`)

1. **BL Newton offset and planted excess: D1's sparse-tail taper.** The taper switches the A-response off where every node
   density is below 0.01. Refitting skies 0-39 with tau = 0.001 instead of 0.01 gives:
   - BLc: Newton -0.52 -> +0.04 sigma-bar; planted +0.64 -> +0.12.
   - BLa: Newton -0.68 -> -0.03; planted +0.69 -> +0.11.

   Both would pass K1 at tau = 0.001. On these 40 skies the fits are well behaved: SD / sigma-bar is 0.79-1.09 and the
   smallest sigma is 0.030.
2. **TP6 planted excess: not the taper.** At tau = 0.001, P_TP6 still reads +0.46 / +0.61 sigma-bar and the Newton offset
   flips sign (+0.17 / +0.19). TP6's response per unit A is three to four times smaller than BL's, and it is built from the
   difference of node tables of 2,048 skies whose draws decorrelate in the tails. The likely cause, not shown here, is noise in
   the tabulated A-response that dilutes it, so A-hat overshoots. It grows with A: +4.5 % at 1.875, +9.7 % at 2.226
   (canonical). The plant itself is not the cause: the sky function at A = 1 reproduces DR4PG2's planted skies bit for bit.
3. **Template plus companions: the companion-state response (D2) is too crude.** If the companion states are shifted like the
   no-companion state, TC reads 0.83-0.86. D2's measured per-state shifts bring that to 0.91-0.94, so they remove part of the
   deficit, not all. The fitted f on TC skies is 0.88-0.96 for truth 1, a mild f-A trade. What remains comes from one shift
   per pair and state (not per RUWE bin, and not a density), from the 256-sky shift estimates, and from that trade.
4. **The error calibration (K2):** sigma is used as reported (decided before any number). Newton-sky SD / sigma-bar is
   0.91-0.93. K2 fails on the planted skies, 0.58-0.65 for TP6c and BL, because of the bias in point 1 or 2, not because of
   sigma.

So the remaining residual has three sources, each with numbers: the D1 taper for BL, the response noise of the node tables
for TP6, and the companion-state response under a template. An interpolation error between nodes is not what fails. The
off-grid and on-grid plants read alike: TP6c +4.5 % at 1.875 and +6 % at 1. At tau = 0.001, BL's 0.3 reads within -0.2
sigma-bar.

## Calibration table (U+V, rung LC; mock skies only; sigma-bar = mean reported sigma_A; marks as frozen)

| line | TP6c | TP6a | BLc | BLa |
|---|---|---|---|---|
| K1 Newton / planted (0.2) | -0.09 / **+0.50 FAIL** | -0.18 / **+0.54 FAIL** | **-0.51** / **+0.64 FAIL** | **-0.67** / **+0.55 FAIL** |
| K2 cover Newton / planted (63-73 %) | 71.0 / **58.0 FAIL** | 69.5 / 65.0 PASS | 63.0 / **61.0 FAIL** | **59.0** / **62.0 FAIL** |
| K3 SD / sigma_CR(L2) (within 25 %) | 1.068 PASS | 1.051 PASS | 0.962 PASS | 0.939 PASS |
| K4 Newton p < 0.05 (<= 10 %) | 2.0 % PASS | 2.5 % PASS | 4.0 % PASS | 5.0 % PASS |
| K5 C: mean / cover | -0.37 / 0.583 PASS | -0.43 / 0.617 PASS | -0.53 / 0.617 PASS | -0.63 / 0.583 PASS |
| K6 HI: mean / cover | -0.42 / 0.633 PASS | -0.46 / 0.633 PASS | -0.55 / 0.733 PASS | -0.60 / 0.733 PASS |
| K6 LO: mean / cover | +0.32 / 0.667 PASS | +0.25 / 0.633 PASS | +0.10 / 0.767 PASS | +0.01 / 0.733 PASS |
| K7 TC (0.5; cover 0.53-0.84) | **-0.55** / 0.700 **FAIL** | -0.43 / 0.683 PASS | **-1.96 / 0.200 FAIL** | **-2.17 / 0.117 FAIL** |
| K8 off-grid / floor (0.2) | **+0.62 / +1.36 FAIL** | **+0.74 / +0.70 FAIL** | -0.19 / **+0.42 FAIL** | -0.15 / **+0.73 FAIL** |
| twin a (1.0); bite, other footing (>= 1) | +0.50 PASS; -1.13 PASS | +0.54 PASS; +1.99 PASS | +0.64 PASS; -4.82 PASS | +0.55 PASS; +5.89 PASS |
| twin b (0.5, <= 10 % at 2 sigma); bite L2 (abs >= 1) | -0.37, 1.7 % PASS; -12.5 PASS | -0.43, 1.7 % PASS; -14.8 PASS | **-0.53 FAIL**, 1.7 %; -15.4 PASS | **-0.63 FAIL**, 1.7 %; -14.6 PASS |
| twin c LC (0.3); bite L0 (>= 1) | +0.06; +33.5 PASS | +0.06; +35.3 PASS | +0.05; +34.1 PASS | +0.05; +35.0 PASS |
| twin d L1 / L2 / LC (0.3); bite L0 (>= 1) | 0.00; -6.5 PASS | 0.00; -6.6 PASS | 0.00; -7.0 PASS | 0.00; -7.1 PASS |
| second path mean / SD (0.1 / 0.3) | +0.030 / 0.106 PASS | +0.026 / 0.099 PASS | +0.049 / 0.090 PASS | +0.048 / 0.087 PASS |

Each twin carries a planted error, and its bite shows the check fails on that error:
- (a) the wrong footing's template on planted skies;
- (b) companions read by L2, which has no companion model;
- (c) the distance trend read by L0, which has no slice terms;
- (d) the mass scale read by L0, which has no levels.

Sky counts as frozen: NR 200, P 100, C 60, HI and LO 30, TC 60, K8m and K8f 100 each per template. The twins use NR 0-39
and P 0-39. The second path uses NR 0-39 and C 0-29.

## Error budget and forecast (printed before any data run would have been allowed)

- **Bound:** sigma_CR(L2) is 0.121 / 0.099 in A_TP6, which is 0.0087 / 0.0089 in gamma. It is 0.039 / 0.032 in A_BL. The
  bound is larger than DR4PG2's (0.109), whose score-matched response overstated the boost's effect.
- **Companions:** with companions present, mean sigma_gamma is 0.0114 (canonical) and 0.0116 (alt).
- **Forecast:** every forecast fraction is 1.000. Under companions there are 3-sigma separations Newton / TP6 / band floor
  in every sky.
- **Bias under companions:** the mean A on TC skies is TP6 0.915 / 0.947 and BL 0.907 / 0.914 for truth 1, so the bias
  there is still 5-9 %.

## Departures (`DEPARTURES.md`; each committed alone before use)

- **D1** (5da461c0e6): the sparse-tail taper toward the node mean (tau = 0.01) with exact normalisation. Without it, eight
  tail pairs pinned the fit at a node and shrank sigma twenty-fold. It is now the identified cause of BL's K1 failure.
- **D2** (2a5e6ad107): companion states as DR4PG2's tables at a forward-model per-pair, per-state shift. The 256-sky
  density differences carried full sampling noise: C sky 1 read 1.78 +- 0.02.
- **D3:** twin b's bite made two-sided. With this template, L2 goes negative on companion skies.
- **D4** (f1df740cd7): the unused Delta tables are no longer written or opened, because of the disk cap. No number changed.
- **C1-C5 (compute notes):** disk floors, work/ caps and a memory cap from the coordinating session. Node skies were deleted after use.
  The calibration went from 4 processes to 2 after swap pressure. The coordinating session stopped the fits at chunk 228 of
  444 (resumed, no loss of checkpoints).

## Compute

- **Node and calibration skies:** 41,543 CPU-s in 3.9 h wall at 3 processes. Companion node skies 35,058 s; no-companion
  node skies 6,948 s; TC and K8 skies 537 s.
- **Tables:** about 6 min CPU in all.
- **Calibration:** about 39,800 CPU-s in completed chunks; chunks in flight at the two stops were recomputed. Wall:
  - TP6c alone at 1 process alongside the skies, about 2.6 h;
  - all templates, 70 min at 4 processes, then 2.1 h at 2 processes.
- **Diagnostics:** 20 min at 2 processes.
- **Whole lane:** about 7.9 h wall from the criteria commit.
- **Footprint:** `work/` ends at 7.8 GB, git-ignored. Memory free stayed at 25 % or more; free disk stayed at or above
  156.5 GB.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
