# DGA1 — audit of the assumptions under the DESI groups quiescence lead — REPORT

**Slope word: SURVIVES-AUDIT / SURVIVES-AUDIT** (canonical / alt). **Gas words: XRAY-HOTTER /
GAS-SHORT** on both footings. Criteria `b5ab3139ad`, committed alone first. Controls: K1
permutation PASS (0/200 at z >= 5, 1/200 at z >= 3); MUTATE bites as declared (exit 1).

Information only. Not a gate row; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L*
FITTED; footings never pooled.

## What was asked and the short answer

The record's lead (QW18-QW31, note GQS1) is that, at fixed stellar mass, DESI groups with more
quiescent satellites have larger velocity dispersions than form B predicts from their stars. The
lanes were run by other agents on a catalogue whose authors made model choices. This lane rebuilt
the measurement from the raw catalogue with its own code and tested the catalogue-level
assumptions the earlier lanes had left alone.

1. **The slope is real and it reproduces.** Own code, no record module imported: 13,226 groups
   (the record's count exactly), Model S s_q **+0.0576 +- 0.0023, z +25.5, n 9,854** (record
   +0.0570, z +25.17, n 9,855).
2. **It is not made by the survey.** It is unchanged in volume-limited samples and in every
   redshift quartile, it is absent from mocks that obey the law and pass through the same pipeline
   and flux limit, and it does not need DESI's quiescence flag or its satellite flag.
3. **Its size is not pinned.** Two things the earlier lanes never controlled, the 20 % of targets
   with no spectrum and the finder's satellite flag, each take part of it. Stacked (post hoc), the
   slope falls to **+0.025 (43 % of the base value), still z +11**. The published +0.054 sits at
   the top of a 0.025-0.058 range.
4. **The reading that the mean offset is hot gas does not hold.** The X-ray-matched groups are the
   richest 2 % (median 26 members and 437 km/s against 7 and 227), they run hotter than twins of
   the same stellar mass, and with their own measured gas in the law they are still +0.20 dex
   short.

## The catalogue's assumptions and what each test found (canonical; alt in the output file)

| assumption in the catalogue | test | result | word |
|---|---|---|---|
| (pipeline) | T0 own re-implementation | s_q +0.0576, z +25.51, n 9,854; F4 form +0.0662, z +28.93 | REPRODUCED |
| flux limit r < 19.5, no volume limit | T1 volume-limited, z <= 0.10 (M_r <= -18.08) | n 2,004: +0.0584 +- 0.0055, z +10.53 (same groups flux-limited +0.0502) | SURVIVES-VL |
| | T1 volume-limited, z <= 0.15 (M_r <= -19.03) | n 2,774: +0.0530 +- 0.0045, z +11.87 (same groups +0.0516) | SURVIVES-VL |
| | T2a redshift quartiles (median z 0.068, 0.112, 0.153, 0.204) | +0.0463, +0.0595, +0.0633, +0.0568 (z 10.0 to 12.8); trend z +2.0 | Z-STABLE |
| | T2b + zc^2 + zc^3 | +0.0565, z +24.44 | SURVIVES |
| | T4b law-abiding parents seen through the flux limit | parents 1,320 / 745: mean s_q +0.0025 (SD 0.0029) / -0.0003 (SD 0.0052) | FLUX-LIMIT-CLEAN |
| (pipeline) | T4a planted null on the real groups | mean s_q +0.0002 (SD 0.0013), max abs z 1.67 | PIPELINE-CLEAN |
| (pipeline) | T4c planted +0.0570 | recovered +0.0565 (0.99) | RECOVERS |
| 20.7 % of targets have no spectrum | T3a + completeness c | +0.0466, z +21.09 (c itself -0.0668, z -32.5) | |
| | T3b mass divided by c | +0.0512, z +23.46 | |
| | T3c groups with c >= 0.9 | n 1,746: +0.0381 +- 0.0057, z +6.72 | |
| | T3d + mass of the lost rows of the same group | +0.0400, z +19.17 | SURVIVES-COMPLETENESS |
| QUIESCENT from fibre Dn4000 | T5 colour only (redder than the median of its magnitude bin) | +0.0449, z +21.27 | COLOUR-ROBUST |
| IS_SAT from a colour-dependent halo finder | T6 satellites = all survivors but the most massive | +0.0480, z +20.11 | FINDER-FREE-ROBUST |
| redshift precision about 10 km/s | T7 noise on quiescent tracers only | change +0.0003 / +0.0006 / +0.0014 at 20 / 40 / 80 km/s; would need 501 km/s | Z-ERROR-NEGLIGIBLE |
| eRASS1 gas inside a model R500; X-ray selection | T8 G1 matched (211, 2.1 %) against 5 twins each | Delta r +0.144 +- 0.014 | XRAY-HOTTER |
| | T8 G2 stars + gas in the law, matched groups | median r +0.276 [+0.251, +0.287] | GAS-SHORT |

MUTATE (truth broken on purpose in T4b): mean s_q +0.0504 against +0.0025, difference +0.0479
against the declared line +0.0114: BITES.

Two things the tests showed about the nuisance terms:

- **The redshift term is selection, not physics.** In Model S the redshift coefficient is +0.066
  (z +23.5). In both volume-limited samples it vanishes (-0.003, z -0.6; +0.002, z +0.5). The
  flux limit selects richer systems at higher redshift; a volume limit removes that.
- **The richness term is not a pipeline effect.** log N carries +0.81 (z +21) in the data and
  -0.02 in the planted null. At fixed stellar mass, richer groups really are hotter.
- **Completeness is the strongest single covariate in the model** (z -32.5) and no earlier lane
  had it. The lost galaxies sit in dense regions, so c also tracks density.

## Post hoc (dga1_addendum.py; written after the results were read; not graded)

**P1, the corrections stacked.** Base +0.0576 (z +25.5).

| model | s_q | z | n | share of base |
|---|---|---|---|---|
| (i) mass + lost rows, + z(c) | +0.0381 | +18.2 | 9,854 | 66 % |
| (ii) as (i), satellites without IS_SAT | +0.0246 | +11.1 | 9,854 | 43 % |
| (iii) as (ii), groups with c >= 0.9 | +0.0237 | +4.0 | 1,746 | 41 % |
| (iv) as (ii), + zc^2 + zc^3 | +0.0245 | +10.9 | 9,854 | 43 % |
| (v) as (i), colour-defined quiescence | +0.0288 | +15.6 | 9,854 | 50 % |

Each correction alone passes its frozen line, which is why the word is SURVIVES-AUDIT. Together
they remove more than half of the coefficient. The sign and the detection stand; the size does
not. Stacking may over-correct (a satellite list without the finder is noisier, which pulls a
coefficient down, and c also carries density), so +0.025 is a floor, not a new best value.

**P2, the hot-gas reading in the record's own basis** (finder membership, mass over all rows).
The record's numbers reproduce: 13,226 kept, mean stars-only r +0.239 (record +0.238), median
M_gas / M_b 6.03 on 247 matched groups (record 5.85 on 235).

- Matched against unmatched: median log M_b 12.12 against 11.63; members 26 against 7; dispersion
  437 against 227 km/s. The gas ratio was measured on the richest 2 %.
- Their own stars-only residual is **+0.396**, not the sample mean +0.238. Against five twins of
  the same stellar mass, richness and redshift: +0.066 +- 0.009.
- With each group's own gas in the law: median r **+0.201 [+0.178, +0.216]** canonical, +0.181
  alt. In mass that is a factor 6.4 still missing.
- P3: this is not a regime artefact. With the gas counted the median acceleration is 0.025 a0 and
  99 % of the matched groups stay below 0.5 a0.

The closure note of 2026-12-17 subtracted the X-ray groups' gas correction (+0.21 dex) from the
whole sample's mean residual (+0.238) and read "+0.03 dex left". The two numbers belong to
different populations. In the population where the gas is measured, +0.20 dex is left; in the
other 98 % the gas is not measured.

One thing in favour of a baryonic reading of the slope: among the X-ray groups the gas-to-star
ratio rises with quiescence (Spearman +0.39, p 2e-10 in the finder basis; +0.26 in the aperture
basis). The matched sample is too small to say whether gas absorbs the slope there (s_q
coefficient +0.002 +- 0.015 with stars, -0.015 +- 0.014 with stars and gas).

## What the catalogue's authors assume (sources)

Read on 2026-12-17 through text mirrors of the papers by a web look-up; the DESI documentation
page could not be opened. Check the PDFs before citing any formula.

- **Group finder** (Williams, Tinker, Wang and DESI, arXiv:2610.20919; method Tinker 2021,
  arXiv:2007.12200): halo mass by abundance matching of a weighted group luminosity against a
  LCDM halo mass function; membership by a projected NFW profile and a Gaussian velocity window
  set by that halo mass; the satellite threshold and the central weight differ for quiescent and
  star-forming galaxies. IS_SAT, P_SAT, M_HALO and N_SAT inherit all of it. The group luminosity
  is corrected for the flux limit by a factor that grows with redshift.
- **QUIESCENT**: a fibre-spectrum Dn4000 against a luminosity-dependent threshold, with blue
  galaxies forced to star-forming; stated unreliable for faint galaxies.
- **LOGMSTAR**: FastSpecFit; galaxies without a spectrum get a mass by nearest-neighbour look-up
  in colour and magnitude.
- **Completeness**: 20.7 % of targets have no usable spectrum, preferentially in dense regions,
  and are given a neighbour's or a photometric redshift (this copy: Z_ASSIGNED_FLAG != 0 on
  20.6 % of rows, verified here). The authors report satellite purity and completeness near
  82 % and 81 %, and no test of velocity dispersions.
- **Redshifts**: about 10 km/s precision for BGS (arXiv:2306.06307); no per-galaxy error in the
  catalogue.
- **eRASS1** (Bulbul et al. 2024, arXiv:2402.08452): R500 from a lensing-calibrated count-rate to
  mass relation and a halo mass function; the gas mass integrates a fitted profile inside it.

## What this does and does not say

- The lead is a property of the galaxies' redshifts, positions, masses and colours, not of DESI's
  group finder, flags, flux limit or missing spectra, to the extent this catalogue can test it.
- The number to quote changes: detected at z >= 11 under every combination on the full sample;
  coefficient between +0.025 and +0.058 dex per SD depending on how lost galaxies and satellites
  are treated. GQS1 quotes +0.054; that is the upper end.
- The mean offset (+0.24 dex in the finder basis, +0.38 in the fixed-window basis) is not
  explained by measured hot gas. The offset itself moves by 0.14 dex with the membership rule.
- Not tested: an independent group catalogue, orbit anisotropy, interlopers correlated with
  quiescence beyond the record's environment controls, and which physical reading (unseen gas, a
  dark halo, or a second argument of the law) carries the slope.

## Files

- `FROZEN_CRITERIA.md` (b5ab3139ad), `DEPARTURES.md`.
- `dga1.py`, `dga1_results.out`, `dga1_results.json` (runtime 96 s).
- `dga1_mut_results.out`, `dga1_mut_results.json` (MUTATE, exit 1).
- `dga1_addendum.py`, `dga1_addendum.out`, `dga1_addendum.json` (post hoc).
