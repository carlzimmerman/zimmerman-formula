# DR4TIA1 result: hidden companions injected into Newtonian DR4 skies and run through the registered pipeline

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** rows P-HI and T2 do not stand (skies without the cut on fast pairs); no hidden-star sky reaches the registered value.

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this
lane reads** (canonical 1.1375, fit error 0.0475, total 0.0629; alt 1.1575, 0.0487, 0.0572; 7,416 pairs). The registration
says of this test (D8): information only; it changes no sigma_sys, band or verdict. kappa = 1/2 and 5.41 FITTED. Footings
never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Statistical errors only. Every population number and the detector
model are PROVISIONAL.

Criteria `FROZEN_CRITERIA.md` (21fc17e67b, committed alone first); departures D1-D3 in `DEPARTURES.md` (D2 matters: see
below); known answer 421dc56ce4; injection code 981d25ac52; blind outputs 5ecbbd42fb (written unread); comparison
e3f790b5d9 (`tia1_compare.out`, run once).

## The known answer first

- The copy of the registered pipeline is the pipeline: its command line prints 1.1375 +- 0.0475 / 1.1575 +- 0.0487 on the
  registered CSV (G0a), its `frozen_cuts` keeps all 7,416 real pairs and reproduces the CSV's columns exactly (G0b), and on
  the real stage A / F it reproduces the registered flow through RUWE, 13,141 and 9,963 (G0c).
- With every relative velocity replaced by a Newtonian orbit (thermal e, uniform phase, isotropic, a^-1.6 conditioned on the
  observed separation), Gaia-like noise from each star's own covariance and no companions, 32 skies read gamma-hat
  **0.9930 +- 0.0072 (sd 0.0407) canonical and 0.9923 +- 0.0072 (sd 0.0405) alt**; 16/50/84 % 0.947 / 0.996 / 1.035 and
  0.947 / 1.001 / 1.033; mean kappa 1.002. 62 % / 56 % of skies sit within +-1 sigma_fit of 1.000 (sigma_fit 0.033). KA PASS.
  No Newtonian sky reached the registered reading (largest 1.060 / 1.050).

## Words per population and footing

q = share of skies at or above the registered gamma-hat. Delta = registered - population mean.

| population | hidden companions in surviving pairs | canonical: mean (sd), q | alt: mean (sd), q | word (both footings) |
|---|---|---|---|---|
| P-0 none | 0 | 0.993 (0.041), 0.00 | 0.992 (0.041), 0.00 | FALL SHORT by 0.145 / 0.165 (2.3 / 2.9 registered total sigma); the known answer |
| P-DR4 (central shapes, sf 0.79 from DR4's own RUWE rate) | 15 % of pairs, 0.056 Msun per pair | 1.027 (0.046), 0.00 | 1.027 (0.041), 0.00 | **FALL SHORT** by 0.111 / 0.130 (1.8 / 2.3 total sigma) |
| P-C (DR4TR1 central, sf 1) | 20 %, 0.074 Msun | 1.037 (0.033), 0.03 | 1.039 (0.038), 0.03 | **FALL SHORT** by 0.100 / 0.119 (1.6 / 2.1 total sigma) |
| P-LO corner | 12 %, 0.049 Msun | 1.020 (0.044), 0.00 | 1.022 (0.041), 0.00 | **FALL SHORT** by 0.118 / 0.136 (1.9 / 2.4 total sigma) |
| P-HI corner | 40 %, 0.134 Msun | 1.113 (0.053), 0.38 | 1.115 (0.051), 0.22 | **NO WORD (veto counts fail)** |
| T2 = P-C x 2 = the frozen-rule P-DR4 (sf 2.01, D2) | 51 %, 0.221 Msun | 1.195 (0.053), 0.83 | 1.200 (0.046), 0.83 | **NO WORD (veto counts fail)** |

Shares at or above the registered value minus 1 and 2 total sigma (canonical / alt): P-DR4 0.16 / 0.03 and 0.59 / 0.28;
P-C 0.12 / 0.03 and 0.84 / 0.31; P-LO 0.09 / 0.06 and 0.56 / 0.25; P-HI 0.75 / 0.59 and 1.00 / 0.91; T2 1.00 / 1.00 and
1.00 / 1.00. Full distributions in `tia1_compare.out`.

The veto check is what stops P-HI and T2. On the first draw (no redraw) the populations' companions make the registered
vetoes remove 43 % (P-HI) and 58 % (T2) of the pairs reaching cut 7; DR4's own vetoes removed 19 % of the real candidates
(D2/D3: 32 % as frozen, of which the missing-RUWE removals are not detections). The populations that pass the check
(P-DR4 25 %, P-C 31 %, P-LO 24 %) leave the registered reading 1.6-2.4 total sigma above their mean.

## Twins (all PASS)

TB, a planted boost of 1.10 with no companions, read back 1.109 +- 0.010 canonical and 1.111 +- 0.005 alt. T2 read 0.158 /
0.161 above P-C (+- 0.012), with 3,592 first-draw vetoes against 2,088. TV (veto inputs shuffled across stars) changed the
first-draw veto count to 2,900 against 2,088.

## Bin profile and the splits (excess = sky median vtilde / P-0 mean - 1; z = (data - pop mean) / pop sd)

| group | data | P-0 | P-DR4 | P-C | P-LO | P-HI | T2 |
|---|---|---|---|---|---|---|---|
| 2-3 kAU | +0.027 | 0.000 | +0.046 | +0.059 | +0.028 | +0.126 | +0.185 |
| 3-5 | +0.026 | 0.000 | +0.059 | +0.077 | +0.042 | +0.161 | +0.233 |
| 5-7 | +0.080 | 0.000 | +0.070 | +0.080 | +0.041 | +0.195 | +0.280 |
| 7-10 | +0.071 | 0.000 | +0.075 | +0.101 | +0.053 | +0.220 | +0.336 |
| 10-15 | +0.078 | 0.000 | +0.076 | +0.101 | +0.055 | +0.236 | +0.407 |
| 15-20 | +0.056 | 0.000 | +0.092 | +0.134 | +0.071 | +0.313 | +0.535 |
| 20-30 | +0.100 | 0.000 | +0.105 | +0.133 | +0.066 | +0.352 | +0.770 |
| chi2 over the 7 bins (limit 14.37) | | 42.3 | 9.7 | 16.3 | 6.3 | 163 | 319 |
| light / heavy mass half | +0.077 / +0.012 | 0 / 0 | +0.047 / +0.076 | +0.060 / +0.100 | +0.029 / +0.054 | +0.124 / +0.228 | +0.163 / +0.374 |
| RUWE thirds (low / mid / top) | +0.015 / +0.024 / +0.108 | 0 | +0.059 / +0.058 / +0.070 | +0.077 / +0.078 / +0.086 | +0.043 / +0.040 / +0.040 | +0.16 / +0.17 / +0.19 | +0.25 / +0.25 / +0.28 |

Data bootstrap sigma per separation bin 0.016-0.081. P-DR4 and P-LO pass the separation profile on its own (chi2 9.7, 6.3),
P-C just misses it (16.3); their level in the bins is close to the data's, and the gamma-hat shortfall comes from the
deep-versus-anchor contrast the fit reads, not from the overall level. Every companion population puts more excess in the
HEAVY mass half; the data put it in the LIGHT half (z -5.9 to -19 for the heavy half). The data's excess sits in the top
RUWE third (+0.108) and is small in the lower two (+0.015, +0.024); the populations spread theirs evenly over the thirds
(lower-third z -1.8 to -11). Below 2 kAU: NOT EVALUATED (no registered pairs there).

Information, not a frozen line: the fit's normalisation kappa. The data read 0.993 / 0.987. The injected skies read 1.050
(P-DR4), 1.063 (P-C), 1.032 (P-LO), 1.122 (P-HI), 1.169 (T2): the skies that reach the registered gamma-hat do it with a
kappa 0.12-0.18 above the data's (and outside the registration's 0.95-1.05 window), because companions raise the anchors too.

## Veto counts (first draw, mean over skies; real = the registered build on the 13,141 candidates)

| stage | real (of 13,141) | P-0 (of 7,416) | P-DR4 | P-C | P-LO | P-HI | T2 |
|---|---|---|---|---|---|---|---|
| plx consistency (removed, model only) | n/a (earlier stage) | 5 | 488 | 604 | 387 | 1,057 | 1,169 |
| RUWE | 3,178 (2,071 of them missing RUWE) | 0 | 305 | 385 | 236 | 666 | 744 |
| ipd | 141 | 0 | 543 | 670 | 612 | 722 | 1,192 |
| RV screen | 273 | 11 | 17 | 16 | 14 | 16 | 18 |
| NSS | 592 | 0 | 375 | 459 | 305 | 737 | 778 |
| triple (companion resolved) | 19 | 0 | 464 | 559 | 536 | 554 | 860 |
| companion-veto share | 0.192 (D2/D3; 0.320 frozen) | 0.001 | 0.247 | 0.308 | 0.243 | 0.427 | 0.580 |

The model's ipd and triple removals are far above DR4's cut-8 and cut-13 counts at every fraction: DR4's builder removes
stars sitting in two pairs (stage D) before these cuts, which takes resolved companions out earlier, so those two rows are
not like for like (D2 item 4). The companion parallax bias (5-parameter fit) makes the parallax-consistency cut a large
companion veto in the model; DR4's count at that stage is dominated by chance alignments and cannot be compared.

## P-DR4: what it could and could not be built from

Built from: DR4's own RUWE rate for the candidate pairs (1,103 of the 11,060 pairs whose two stars have a RUWE, 0.0997),
through the record's DR4-calibrated detector model, giving a fraction scale sf 0.79 (D2/D3). The frozen target (3,178 /
13,141) turned out to be mostly missing RUWE values (2,071 pairs); read literally it gives sf 2.01, which is T2 (NO WORD,
veto counts fail). Not built from DR4: the period, eccentricity and mass-ratio shapes of these stars' undetected companions
(no orbital column of any table is on disk; INVENTORY.md); P-DR4 uses DR4TR1's central shapes. Checks at sf 0.79: the
model's NSS-stage rate is about 0.08 against DR4's 0.062; its ipd rate is not comparable (above).

## Both readings at equal strength

Reading 1, companions cannot account for the registered reading within these populations. Every population that
reproduces DR4's own veto rate within a factor 2 (P-DR4, P-C, P-LO) falls short by 0.10-0.14 (1.6-2.4 total sigma); 0-3 % of
their skies reach the registered value. The data's excess sits in the light mass half, where companions put less, and its
kappa sits at 0.99, where companion skies sit at 1.03-1.06. What cuts against this reading: the populations are provisional
and their shapes are not from DR4; the detector model (RUWE scale, NSS threshold, ipd and resolved-companion rules, the
parallax factor, the RV model) is the record's or this lane's approximation; the veto check compares survivors' stars to
candidates and is a coarse factor-2 band; a population with more companions where the vetoes cannot see them (long
periods, faint companions, low-mass primaries) was not tried; and 1.6-2.4 total sigma is not a large distance.

Reading 2, companions can account for it. Populations with about twice the central fraction or the HI corner's shapes
(P-HI, T2) reach the registered value: q 0.22-0.83, means 1.11-1.20. What cuts against this reading: those populations make
the registered vetoes remove 43-58 % of the pairs where DR4 removed 19 %, so DR4's own veto counts are hard to match with
them in this model; they put their excess in the heavy mass half and evenly over the RUWE thirds (data: light half, top
third); and they raise the fit's kappa to 1.12-1.17 against the data's 0.99. What would revive it: a population whose
extra companions are invisible to RUWE, NSS and ipd at DR4's depth (this model has no such knob).

The audit says what each stated population does to the registered pipeline. It cannot say what the true population is.

## Needs the owner's GO

1. A fetch of the orbital columns (period, eccentricity, Thiele-Innes / K, mass function, significance) of nss_two_body_orbit,
   nss_acceleration_astro, nss_non_linear_spectro and rvs_two_body_orbit for the 45,944 candidate component ids.
2. The same for a 250 pc field control matched in G and colour (DR4's detection efficiency in P and q, to extrapolate to the
   undetected part).
3. Epoch astrometry / epoch RV for a calibration subset, to replace the PROVISIONAL along-scan, parallax-factor and RV models.
4. A second pair set below 2 kAU through the same cuts, for the excess below 2 kAU (not evaluated here).

## Departures

D1: one timing smoke-test sky of P-C (first-draw flow, veto share 0.308) was seen before the blind run; companion terms
committed with the known answer; pipeline copy kept out of git (remade by `make_pipeline_copy.sh`, sha256-checked);
calibration set = cuts 1-6 plus mass range (13,131); TV first draw only. D2: the frozen P-DR4 target was mostly missing-RUWE
removals; target and the veto check's real share redefined among pairs with RUWE present; the frozen-rule sf 2.01 is T2.
D3: arithmetic correction of D2 (0.0997, sf 0.7923, real share 0.192).

## Compute

Blind run: 216 skies in two processes, 233 s and 294 s; known answer (32 P-0 skies, model build) 89 s; calibration 68 s +
75 s; the copy's command line about 3 minutes. Peak resident about 1.5 GB per process; work/ about 1 MB. No network.

## Files

`FROZEN_CRITERIA.md`, `INVENTORY.md`, `DEPARTURES.md`, `make_pipeline_copy.sh`, `pipeline_copy/SHA256.txt`, `tia1_lib.py`,
`tia1_known.py` (`.out`, `.json`), `g0a_copy_cli.out`, `tia1_calib.py` (`.out`, `.json`), `tia1_blind.py`, `blind_run.out`,
`blind_outputs.json`, `tia1_compare.py` (`.out`, `.json`), this file.
