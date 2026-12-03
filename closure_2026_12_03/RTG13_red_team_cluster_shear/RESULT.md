# RTG13_red_team_cluster_shear: FAILS / FAILS (canonical / alt)

Red team of the measurement assumptions behind gate G13a / scorecard row 20, the outer cluster shear, under
`FROZEN_CRITERIA.md` (committed alone before any number of this lane). kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a gravitating field component, never a particle. The row
never moves to PASSES.

**Word.** With every named carrier moved by its stated uncertainty (generous set, each at +-1 sigma, combined in
quadrature, carried through ZN4's own statistic), G-OUT-M3 still reads **+2.69 / +2.65** in ZN4's headline cell
(canonical / alt; f* 0.034, h 0.672) and **+2.18 / +2.15** in its easiest cell (f* 0.0615, h 0.686). The miss stays above
ZN4's frozen line (Z <= 2 in both h cells) at both graded f*, on both footings. **canonical: FAILS. alt: FAILS.**
It is close: the generous carriers would have to be 1.09 to 1.40 times their stated size for the miss to reach the line.

## 1. ZN4: data, statistic, line

**The row.** `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md:64`: "ZN4 +4.41 with statistics
only, about +3.0 to +3.5 with systematics". Sources: `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:34`
"fail: ZN4 +4.41 with statistics only, about +3.0 to +3.5 with systematics"; `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:176`
"| yes | FAILS |"; `closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md:279` "STILL FAILS / STILL
FAILS (canonical / alt)" (OTA1) and `:356` "For the outer cluster shear it names nothing."

**The lane.** `rebuild_2026_10_22/ZN4_cluster_resolution/` (criteria 85c7c0652c, result beb7848376).
`README.md:11`: "| **GS4's measured gas, +0.005 (reported)** | **12 of 15, G-OUT-M3 +4.41** | **12 of 15, +4.13** | **X-COP ONLY** |".

**The data.** The record's own stack of KiDS-1000 shear on eRASS1 clusters (F1's estimator, replayed by X7), not a
published lensing profile. `rebuild_2026_10_22/X7_cluster_core_significance/FROZEN_CRITERIA.md:10`: "F1 finds the raw
KiDS-1000 shear stacked on 326 eRASS1 clusters". Source catalogue: KiDS DR4.1 SOM-gold WL catalogue (X7
`ASSUMPTION_LEDGER.md`, row A1); clusters: eRASS1 primary catalogue v3.2 (row A6). G-OUT-M3 is the OUTER band (two bins,
1.42-2.06 and 2.06-3 Mpc physical) of the heaviest catalogue-MGAS500 tercile (109 clusters; edges 7.37e12 and 1.73e13 Msun).

**The statistic.** Z = (A - pred) / s, with A the measured amplitude of M3's OUTER stack against the C* reference
template, pred the same ratio for ZN4's predicted mass (gas x 10^0.005 from GS4, stars f*, cold mass from ZN4's ng 80
zoom shapes), and s X7's calibrated sigma rescaled with A (`ZN1_zooms_to_z0/zn1_grade.py`, `cells()`:
`s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)`). M3A1 established what s holds,
`M3A1_outer_key_audit/README.md:28`: "s is X7's s_CAL, equal to s_STAT: the leakage, cross and R-R terms round to 0. No
model, gas or calibration error is in it."

**The frozen line.** ZN4 `FROZEN_CRITERIA.md:7`: "**Grade.** ZN3's rule and grade, unchanged"; ZN3
`FROZEN_CRITERIA.md:18`: "ZN1's, unchanged: ... 15 keys, both h, |Z| ≤ 2, one template; f★ 0.034 and 0.0615";
ZN1 `FROZEN_CRITERIA.md:32`: "Shear: X74's 15 cluster keys, both h, |Z| ≤ 2." (bold markers dropped) The miss is one-sided (data above
form B), so it falls below the line at an f* when Z <= 2 in both h cells.

**Footings.** ZN4 grades the canonical footing only. Its "fs" chain gives the KiDS prediction no footing dependence
(OTA1: "Canonical and alt agree in Z to 0.004"); this lane reads alt from the same run, side by side.

## 2. Re-run of ZN4's grader (K0, twin at zero)

`rtg13_grade.py` drives ZN4's own grader text (ZN1's `zn1_grade.py` with ZN4's substitutions and `zn4_shapes.json`,
as M3A1 and OTA1 drive it), one job at a time, nice 17, one thread, 35-37 s per job (`rtg13_grade.out`).

| cell (f*, h) | canonical A, pred, s, Z | ZN4 committed Z | alt A, pred, s, Z |
|---|---|---|---|
| 0.034, 0.672 | 1.5596, 1.0403, 0.1178, **+4.408** | +4.408 | 1.4298, 0.9537, 0.1080, +4.407 |
| 0.034, 0.686 | 1.5177, 1.0216, 0.1218, +4.074 | +4.074 | 1.3913, 0.9365, 0.1118, +4.070 |
| 0.0615, 0.672 | 1.5372, 1.0576, 0.1161, +4.130 | +4.130 | 1.4094, 0.9697, 0.1065, +4.129 |
| 0.0615, 0.686 | 1.4959, 1.0387, 0.1200, +3.809 | +3.809 | 1.3714, 0.9522, 0.1102, +3.805 |

K0: max |d| against `zn4_results.json` is 0 (line 1e-9). PASS.

## 3. Carriers

Sizes in A units (and in Z units) in the headline cell, f* 0.034, h 0.672; every cell is in `rtg13_carry.out`. "S" = a
stated 1 sigma or sigma-like range (STRICT set). "G" = a stated bracket, upper-end size or measured central shift taken at
its full size as if it were 1 sigma (added in the GENEROUS set, the red-team side; the word is read on it). Quotes marked
[WF] come from a WebFetch summariser reading of arXiv:2402.08456 (Kleinebreil et al. 2024, eRASS1 x KiDS-1000) and are
PROVISIONAL; the word does not depend on them (section 4).

| # | assumption | stated uncertainty: quote, location | set | effect on G-OUT-M3, canonical / alt |
|---|---|---|---|---|
| 1 | X-ray gas-mass calibration (the "mass calibration" carrier; eRASS1 is X-ray selected, no richness-mass relation enters) | GS4 `README.md:5`: "**Median d +0.005 ± 0.017,**" (45 unique clusters) | S | re-run through ZN4's grader at +0.022 and -0.012 dex: Z +3.990 / +4.811 (canonical), +3.990 / +4.810 (alt); 0.049 / 0.045 in A (0.42 in Z) |
| 2 | gas slope beyond R500 | M3A1 `FROZEN_CRITERIA.md:9`: "one common slope (OG1: s 2.04 to 3.07 moves M3 by 0.37 in Z)"; M3A1 `README.md:28`: "In quadrature with gas 0.021, slope 0.007, seed 0.009, m 0.031, n(z) 0.011, leakage 0.079" | S | 0.007 in A (0.06) |
| 3 | zoom realisation (seed) | same line: "seed 0.009" (ZN4 bootstrap 16-84) | S | 0.009 in A (0.08) |
| 4 | shear calibration m | record: X7 `ASSUMPTION_LEDGER.md` row A2 "m = −0.01 ... inherited; m not re-derived"; M3A1 `README.md:24`: "**m:** no table read here; a provisional 2 % ceiling is 0.26 in Z, reach 0.11." Source [WF], Table 3 from van den Busch et al. 2022: bins 3-5 "m = −0.011±0.017", "0.008±0.012", "0.012±0.010" | S | 2 % of A (covers every quoted per-bin sigma, bins taken fully correlated): 0.031 / 0.029 in A (0.26) |
| 5 | photo-z dilution, n(z) | M3A1 `FROZEN_CRITERIA.md:24`: "n(z) shifted by the SOM_cov_multiplied.asc sigma"; `README.md:28` "n(z) 0.011". Source [WF] Table 3: "Δz = 0.013±0.0116", "0.011±0.0084", "−0.006±0.0097" | S | 0.011 in A (0.10) |
| 6 | PSF leakage (named by X7, M3A1) | M3A1 `README.md:15`: "C4e | X7's per-tile PSF leakage on this template | +0.079, +0.083 in A"; X7 `README.md:53`: the per-tile "bracket is larger (+0.02–0.07), but its coefficients are noise" | S | 0.079 in A (0.67 / 0.74) |
| 7 | cross-shear and random-minus-random excess | M3A1 `m3a1.out:6`: "s_x_exc 0.0000, s_RR_exc 0.0000" | S | 0 (already inside s) |
| 8 | miscentring | M3A1 `README.md:22`: "offsets x 0 and x 2 give +4.40 and +4.44"; `FROZEN_CRITERIA.md:27`: "x 2 is a bracket, not a measurement". Source [WF]: no offset parameters in the fetched text (it points to Grandis et al. 2024, Section 4.2) | G | 0.003 in A (0.03) |
| 9 | boost factor / member contamination | F1 `README.md:80`: "The member-dilution boost could not be measured (deficit-dominated)."; X7 ledger A4 "data boost B < 1 applied (F1 frozen PRIMARY); F1 A1 says the sign is wrong"; M3A1 `m3a1.out:24`: "C4a1 [bracket] B = 1 in every bin: Z +4.83 +4.47 +4.57 +4.22" | G | the applied boost (B about 0.95) taken as +-1 sigma, both signs: 0.079 / 0.072 in A (0.67) |
| 10 | two-halo / correlated term | DR6 `README.md:22`: "so even with no exclusion the term is 3–11 %, against +27 %. The grader's C2 gives about +1.5 %" | G | upper end, 11 % of pred: 0.114 / 0.105 in A (0.97) |
| 11 | triaxiality and projection | record: F1 `README.md:78`: "Asphericity ... bounded in words only ... and was not solved" (no number). Source [WF], App. A: "which currently adds a 2% theoretical systematics floor on the WL bias bWL"; "the first two components δb1,2 fully describe the scatter around the mean μb"; Table 4 δb1, δb2 = −0.007, 0.045 (z 0.24) and −0.011, 0.056 (z 0.42). LCDM-PROCESSED (hydro simulations, NFW-fit masses) | G | sqrt(0.011² + 0.056² + 0.02²) = 6.05 % (the larger redshift node; M3's median z is 0.30), mass to A taken 1:1: 0.094 / 0.087 in A (0.80) |
| 12 | random subtraction (named by M3A1) | M3A1 `m3a1.out:29`: "C4d [I] extended randoms replace F1's: Z +3.96 +3.80 +3.68 +3.54" | G | measured shift taken as +-1 sigma: 0.053 in A (0.45 / 0.49) |

**Named and left out (no stated uncertainty, or one-sided and raising the miss):**
- magnification: [WF] "around the percent-level", no number;
- intrinsic gas-fraction scatter at fixed gas: M3A1 `README.md:57` "It isn't measured here.";
- PSF size leakage and the reduced-shear forward model: X7 `README.md:168-169` "inherited or untested";
- Eddington bias on catalogue MGAS500 (M3A1 C1a, +0.23 in Z) and the SOM-bin n(z) bound (M3A1 C4c, "data up 11 %"): both measured one-sided shifts that raise the miss, not uncertainties;
- pointed gas in M3's window, M3A1 `README.md:11` "+0.016 +- 0.007 (N 89)": the same carrier as row 1 with a smaller sigma; not counted twice;
- stars f* and the two h cells: graded side by side as cells, not a sigma.

No source gives a covariance between these carriers, so they are combined in quadrature. Overlaps (leakage with random
subtraction, per-cluster correlation about +0.2 in M3A1) are not removed; that also errs to the red-team side.

## 4. Combined miss, per footing

Delta = sqrt(sum of squares). **SHIFT** (primary, the frozen wording "each at +-1 sigma"): Z = (A - pred - Delta) / s with
ZN4's own s. **WIDEN** (the record's "with systematics" form, M3A1's Z_tot): Z = (A - pred) / sqrt(s² + Delta²).
Cells in the order f* 0.034 h 0.672 | 0.034 h 0.686 | 0.0615 h 0.672 | 0.0615 h 0.686.

| footing | Delta strict / generous (headline cell) | SHIFT strict | **SHIFT generous** | WIDEN strict | WIDEN generous | word |
|---|---|---|---|---|---|---|
| canonical | 0.100 / 0.202 | +3.56, +3.23, +3.28, +2.96 | **+2.69, +2.47, +2.39, +2.18** | +3.36, +3.12, +3.14, +2.91 | +2.22, +2.15, +2.06, +2.00 | **FAILS** |
| alt | 0.097 / 0.190 | +3.51, +3.18, +3.23, +2.91 | **+2.65, +2.43, +2.36, +2.15** | +3.28, +3.04, +3.06, +2.83 | +2.18, +2.12, +2.03, +1.96 | **FAILS** |

Every reading fails on both footings: no graded f* has both h cells at or below 2. The tightest reading is WIDEN generous
at f* 0.0615, where h 0.686 sits at +2.00 (canonical, 1.996) and +1.96 (alt) and h 0.672 at +2.06 and +2.03; the key needs
both h cells, so it stays over the line by 0.03 to 0.06 in Z.

Scale at which the miss reaches the line (generous set; SHIFT / WIDEN): 1.40 / 1.14 times the stated sizes in the
headline cell, 1.09 to 1.11 / 0.98 to 1.00 in the easiest cell. Strict set: 2.01 to 2.84 / 1.80 to 2.32.

Without the provisional [WF] triaxiality carrier (row 11) the generous SHIFT reads +2.89 in the canonical headline cell
(Delta 0.179): the word does not turn on the WebFetch reading.

## 5. Twin

- **Zero.** All carriers at zero: +4.408 / +4.074 / +4.130 / +3.809 (canonical), equal to ZN4's committed numbers to 1e-9;
  the headline rounds to +4.41. PASS. Alt at zero: +4.407 / +4.070 / +4.129 / +3.805.
- **Ten times.** Every reading moves to NOT DECIDED (RED TEAM) on both footings: SHIFT generous -12.76 to -13.25
  (canonical), WIDEN generous +0.23 to +0.26, SHIFT strict -4.06 to -4.65, WIDEN strict +0.45 to +0.52. PASS.
- Disclosed: the first version of `rtg13_carry.py` tested the line as |Z| <= 2, so a ten-times shift that carried Z past
  -2 read FAILS. The row's miss is one-sided and ZN4's line was written for keys of either sign; the shifted miss had
  crossed the line. I corrected the test to Z <= 2 before writing this file. The correction changes no word at the stated
  sizes (every reading there is positive).

## 6. SI check (independent of the grader's template ratio)

From X7's committed per-cluster stack (`x7_measure_percluster.npz`: Delta Sigma per cluster and bin, m-corrected, randoms
subtracted), I re-selected M3 from catalogue MGAS500 (edges recomputed: 7.370e12, 1.731e13 Msun; N 109, as X7 states),
applied each cluster's boost den/den_r, stacked with inverse-variance weights and bootstrapped over clusters (2000 draws).
I converted to SI with 1 Msun/pc² = 2.0885e-3 kg m^-2 and compared with ZN4's own shape at M3's median (DR6's stated side
values, `dr6_post.out:1`, total mass, to the zoom's edge: 41.5, 25.77, 14.57 Msun/pc² at 1.42, 2, 3 Mpc).

| h | R (Mpc) | measured (kg m^-2) | ZN4 shape at M3's median (kg m^-2) | ratio | excess (kg m^-2) |
|---|---|---|---|---|---|
| 0.672 | 1.711 | 1.040e-1 +- 1.2e-2 | 6.69e-2 | 1.55 | +3.71e-2 (+3.1 sigma) |
| 0.672 | 2.488 | 8.77e-2 +- 9.4e-3 | 3.97e-2 | 2.21 | +4.80e-2 (+5.1 sigma) |
| 0.686 | 1.711 | 9.83e-2 +- 1.2e-2 | 6.69e-2 | 1.47 | +3.13e-2 (+2.7 sigma) |
| 0.686 | 2.488 | 8.41e-2 +- 9.3e-3 | 3.97e-2 | 2.12 | +4.44e-2 (+4.8 sigma) |

The independent stack sits above ZN4's shape in both bins and both h cells, at +5.8 / +5.3 sigma for the two bins
combined (independent errors). The grader's band ratio is A / pred = 1.50 / 1.49; this check gives 1.96 / 1.86. The gap
is on the model side: DR6's side values describe one median cluster with the mass cut at the zoom's edge, not the
stack-weighted prediction with its tail. So the check reproduces the sign and the size class of the miss in SI units. It
does not reproduce +4.41 to the digit, and it is not offered as doing so. Separately, the headline arithmetic is
reproduced exactly: (1.559642 - 1.040287) / 0.117817 = +4.4081, and the rise pred needs to reach the line is +0.2837
(+27.3 %), as M3A1 states.

## 7. Plain words

On both footings the outer cluster shear stays on the wrong side of ZN4's line after every named measurement
assumption is moved by its stated uncertainty. That includes assumptions the record holds only as brackets or upper
ends, each taken at full size. The miss falls from +4.41 to about +2.2 to +2.7 in the generous reading and +3.0 to +3.6
in the strict one. Row 20 stays FAILS: canonical FAILS, alt FAILS.

It is not a wide margin. The generous set would need to be 10 to 40 per cent larger than stated to bring the miss to
the line, and in the widened form the easiest cell sits on the line. The carriers that do most of the work are the
two-halo term (taken at its 11 % upper end), the hydro-simulation weak-lensing bias (LCDM-processed), the per-tile PSF
leakage bracket and the boost bracket. These are the measurements that would decide the row if any of them were
pinned down. No carrier here is measured to close it.

## Disclosures

- Not blind. Before this lane I knew ZN4, M3A1 (its Z_tot +3.03 to +3.51), OTA1, DR6 and the row's wording. Three choices
  were fixed while working, after a back-of-envelope with M3A1's published terms: the two readings (SHIFT primary, WIDEN
  reported), the strict/generous split, and "under the line at either graded f*". All variants are reported, and every
  variant gives the same word.
- GS4's stated sigma (0.017 dex, the offset ZN4 uses) is used, not M3A1's 0.007 dex, so the gas carrier is 2.4 times
  M3A1's. That is the red-team side.
- Rows 2, 3, 5, 6, 8 and 12 come from M3A1's per-cell values, graded on canonical only. For alt their A-unit sizes are
  carried across unchanged. Rows 1, 4, 9, 10 and 11 use alt's own A and pred.
- The [WF] quotes are a summariser's reading, so they are provisional. The truncated fetch garbled one contamination
  number ("R0′=0.69±14 Mpc"), and it was not used. The word holds without row 11 (section 4).
- The re-run writes only inside this folder (TMPDIR pinned here; work dirs removed). Nothing is committed.

## Files

`FROZEN_CRITERIA.md` (frozen before any number); `rtg13_grade.py` and `rtg13_grade.out` (ZN4's grader re-run, BASE and
GS4 +-1 sigma, both f*, both footings); `cache_jobs/*.json` (per-job cells); `rtg13_carry.py`, `rtg13_carry.out` and
`rtg13_carry.json` (carriers, combinations, words, twin, SI check). Read only: ZN4, ZN1, ZN3, M3A1, X7, F1, GS4, DR6, OTA1
and the ARA3, CJ1, BCS1 and OWNER_DECISION files. Never opened: project_apeiron and the quarantined folders.
