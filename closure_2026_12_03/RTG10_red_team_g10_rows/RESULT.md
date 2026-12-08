# RTG10 RESULT (2026-12-03): red team of the source-data assumptions behind form B's failing G10 rows

**G10b canonical: NOT DECIDED (RED TEAM). G10c: FAILS on both footings (AGC 114905, the 105 HUDs; Malin 1 FAILS by
rule). G10d: NOT DECIDED (RED TEAM) on both footings.** G10b alt still PASSES (its committed label; this lane does not
grade it). The parent row G10 still FAILS, because G10c fails.

kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2). Rule 6 and P9 stay
ADOPTED. This lane adopts nothing and relabels nothing. The words here are RTG10's red-team words, placed beside the
committed labels in `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md` lines 54-57. Changing
that table is the owner's call. Criteria: `FROZEN_CRITERIA.md`, committed alone before any number. Every decision the
criteria left open is written in each script's header, fixed before that script's first run. Run on one worker at
nice 17. Each script finishes in seconds to about 3 minutes. No file outside this folder was written.

## Words, per row and footing

"-1 / 0 / +1 sigma" means each carrier shifted by -1, 0, +1 times its stated error, on every object at once (coherent).
For G10d the columns are the two ends of the stated range and its midpoint.

| row | footing | carrier (source; record lane) | stated uncertainty (exact quote, location) | statistic at -1 / 0 / +1 sigma | line | word |
|---|---|---|---|---|---|---|
| G10b | canonical | SPARC inclination (Lelli, McGaugh & Schombert 2016, AJ 152, 157; QX11 on QX8's exact field) | per galaxy, column e_Inc: "e_Inc     Mean error on Inc" (`real_research/data/SPARC_Lelli2016c.mrt:16`) | t = +0.470 / +0.170 / +0.060 | \|t\| <= 0.15 | crosses at +0.25 sigma |
| G10b | canonical | SPARC distance (same paper; same lane) | per galaxy, column e_D: "e_D       Mean error on D" (`real_research/data/SPARC_Lelli2016c.mrt:13`) | t = +0.490 / +0.170 / +0.050 | \|t\| <= 0.15 | crosses at +0.75 sigma |
| **G10b** | **canonical** | | | | | **NOT DECIDED (RED TEAM)** |
| G10b | alt | (committed PASS, +0.090; reported only) | the same two | inc +0.340 / +0.090 / +0.010; dist +0.280 / +0.090 / +0.040 | \|t\| <= 0.15 | PASSES (committed; not moved) |
| G10c AGC 114905 | canonical | inclination (Mancera Piña+2024, arXiv:2404.06537; UD1, UDP1 / CDT1) | "(i0 = 31° ± 2°, D = 78.7 ± 1.5 Mpc)" (`rebuild_2026_10_22/UD1_agc114905_udg_rotation/AMENDMENTS.md:11`); the paper's abstract: "we find an inclination of $31\pm2^\circ$" | UD1 chi2/5: 665.7 / 843.6 / 1038.3 (i 29 / 31 / 33); outer-ring Delta -0.674 / -0.727 / -0.775 dex | UD1 FAIL p < 0.01; Delta 0 | **FAILS** (needs 7.5 sigma_i for p >= 0.01, 9.1 for Delta 0) |
| G10c AGC 114905 | alt | the same | the same | chi2 793.2 / 995.8 / 1216.7; Delta -0.713 / -0.765 / -0.814 | the same | **FAILS** (7.85 / 9.35 sigma_i) |
| G10c HUDs (105) | canonical | statistical inclination (Leisman+2017, ApJ 842, 133, W50 only, no per-galaxy inclination; UDP1, HIW1, CDT1) | "(+ 0.27 inclination for R2)" (`closure_2026_11_19/UDP1_udg_population_host_field/FROZEN_CRITERIA.md:67`); `udp1.py:34` "S_INC_HUD = ... 0.27" (dex in g) | class median [95 %]: -0.917 [-1.006, -0.840] / -0.647 [-0.736, -0.570] / -0.377 [-0.466, -0.300] | 0 (UDP1 S4: CLASS LOW while the interval lies below 0) | **FAILS** (median needs 2.39 sigma) |
| G10c HUDs (105) | alt | the same | the same | -0.956 [-1.044, -0.879] / -0.686 [-0.774, -0.609] / -0.416 [-0.504, -0.339] | the same | **FAILS** (2.54 sigma) |
| G10c Malin 1 | both | none tested | n/a | n/a | n/a | **FAILS** (frozen rule: no mechanism in the action) |
| G10d | canonical | stellar M*/L_K, i.e. the IMF (Humphrey+2006, ApJ 646, 899; QX18) | systematic range Kroupa -> Salpeter: "**Salpeter** (ups_salp) is reported as the IMF systematic." (`closure_2026_11_06/QX18_elliptical_gate/FROZEN_CRITERIA.md:38-39`); columns "ups_krou, ups_salp : M*/L_K predicted by stellar population synthesis for a Kroupa / Salpeter IMF" (`real_research/data/humphrey2006_ellipticals.tsv:8`) | D = +0.210 (Kroupa) / +0.134 (mid) / +0.071 (Salpeter) | \|D\| <= 0.15 (G7) | **NOT DECIDED (RED TEAM)**: crosses at 0.386 of the range (M*/L x 1.21, median of the 7) |
| G10d | alt | the same | the same | +0.189 / +0.115 / +0.053 | the same | **NOT DECIDED (RED TEAM)**: crosses at 0.248 (M*/L x 1.13) |

Sign convention for G10b: +k raises each galaxy's inclination or distance. Both lower g_obs relative to g_bar, and the
slow galaxies' fitted Upsilon falls further than the fast ones'. The two carriers were carried one at a time. Under
the rule fixed in `rtg10_g10b.py`'s header, the row reads NOT DECIDED if either carrier alone crosses. Here both do.

## Twins

- **Zero uncertainty reproduces the committed FAILS.** G10b: t = +0.170 / +0.090, equal to qx11.json to 1e-9; canonical
  FAIL. G10c: UD1 chi2 843.6 / 995.8 equals ud1.json. Outer Delta -0.7265 / -0.7652 equals udp1_table.csv. HUD median
  -0.647 / -0.686 equals CDT1's print. All FAIL. G10d: D = +0.2099 / +0.1888 equals qx18.json to 1e-12; FAIL.
- **10x planted uncertainty flips every row within 10 sigma.** G10b, k = +-10 (clipped to i in [1, 90] deg and
  D >= 0.05 D): t reaches 0.000 / -0.080 for inclination and 0.000 for distance on both footings. That crosses, OK.
  G10c AGC 114905 (7.5-9.35 sigma_i, so within 10): over 11-51 deg, both chi2 and Delta cross on both footings, OK.
  G10c HUDs (2.4-2.5 sigma): +10 sigma gives +2.05 / +2.01, crosses, OK. G10d, 10x range: D = -0.44 / -0.45,
  crosses, OK. Every twin passes.

## Independent SI checks (second route)

- G10b: a separate loader and grid fit, written in `si_refit` with no QX8 or QX11 function, in SI units, using the same
  exact-field parts. It gives t = +0.170 / +0.090 (n 47 / 53). AGREES.
- G10c: AGC 114905's outer ring by hand in SI (26.9 and 21.4 km/s at 9.9 kpc, simple nu) gives -0.7265 / -0.7652.
  AGREES. HUDs: UDP1's chain (i 60, point mass at 3 r_h, Leisman's table read by a separate parser) gives
  -0.6983 / -0.7355 against HIW1 KB1's -0.6982 and UDP1's alt -0.735. AGREES. HIW1's forward-model shift that takes
  -0.698 to the central -0.647 was not recomputed: it is a 25-minute model and was read from `hiw1_table.csv` through
  CDT1.
- G10d: a separate NFW (M_vir includes the stars) + Hernquist + law evaluation in kg, m, s gives D = +0.2099 / +0.1887.
  AGREES.

## Information only (sets no word)

- `rtg10_g10b_random.*`: the same SPARC errors drawn independently for each galaxy instead of as one coherent shift.
  Canonical, 100 draws per carrier. Inclination: t median +0.265 [16-84 %: +0.170, +0.310], with 13 % of draws inside
  the line. Distance: +0.230 [+0.150, +0.310], with 17 % inside. Random per-galaxy errors move the tilt upward on
  average. Only a coherent shift of +0.25 to +0.75 sigma, the same sign for the whole sample, brings it inside. The
  frozen rule asks for the coherent shift, so the word stands. The reader should know the crossing needs a
  sample-wide, one-signed error.
- G10b variant with Vflat rescaled by the inclination change: +0.410 / +0.170 / +0.065. It also crosses.
- G10d: Humphrey+2006's abstract says "The stellar M/LK agree with population synthesis models, assuming a Kroupa IMF."
  The source's own halo-processed fit sits near the Kroupa end. That does not narrow the record's stated range, and the
  fitted ups_fit is barred as a baryonic M/L (QX18). The paper's per-galaxy SSP M/L error bars were not retrieved: the
  journal page is behind a bot check and the arXiv source was not downloaded. So the record's stated range is the one
  carried.
- G10c HUDs: from i = 60 deg, +1 sigma (0.27 dex) means sin i x 0.733, i.e. i of about 39 deg. -1 sigma would need
  sin i > 1, so it is carried formally only. HIW1 already found no population-level support in SDSS b/a for that low
  an inclination. AGC 114905's escape sits 7.5-9.35 sigma_i below the measured inclination.

## Plain words

Two of the three failing sub-rows sit inside the uncertainty their own source data state.

- **G10b canonical.** FG1's Upsilon tilt is +0.170 against a 0.15 line. It moves by about 0.2 for every coherent sigma of
  SPARC's stated inclination or distance errors, and it goes inside the line at +0.25 sigma (inclination) or +0.75 sigma
  (distance). The 0.15 line is finer than this statistic can resolve with these data.
- **G10d.** The ellipticals' +0.210 / +0.189 drops inside 0.15 once the stellar M*/L sits 13-21 % above Kroupa. That is
  inside the record's own stated Kroupa-to-Salpeter range, which reaches +0.071 / +0.053. A measured IMF for these
  seven galaxies decides it.
- **G10c is not a data-assumption artefact on any stated uncertainty.** AGC 114905 needs its inclination 7.5-9.4 sigma
  below the measured 31 ± 2 deg. The 105 HUDs need a population-wide inclination error of 2.4-2.5 times the record's
  generous 0.27 dex per-row sigma. Malin 1 stays FAILS by rule.

None of this reads data as favouring anything. NOT DECIDED says only that the row's own data, at their stated
precision, cannot settle the row.

## Files (all in this folder)

`rtg10_g10b.py` / `.out` / `.json`; `rtg10_g10b_random.py` / `.out` / `.json` (information only);
`rtg10_g10c.py` / `.out` / `.json`; `rtg10_g10d.py` / `.out` / `.json`; this `RESULT.md`. Nothing committed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

## Note added 2026-12-08 after decision 12-08a (the red-team words above are not changed)

The owner's decision 2026-12-08a ("Yes, move both") made RTG10's two red-team words the record's words: G10b canonical
and G10d read NOT DECIDED (RED TEAM), with the graded numbers printed beside them; G10 as a whole still FAILS through
G10c; the tally stays 10 / 5 / 2. The rows as they now read are in `G10BD_ROW_2026-12-08a.md`, beside this file.
ARA3's frozen `TABLE.md` is left as committed.
