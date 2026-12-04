# DR4TD2 result: the Gaia DR4 wide-binary distance profile and its zero-distance limit at one common cell mix

**POST HOC, not blind. Information only. No registered label changes** (the registered DR4 wide-binary labels and DR4CS1's
word stay UNDECIDED on both footings). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Every statistic here is a ratio
of velocities against Newton mock skies, so it **does not depend on the footing**. A footing enters only through a planted
template (TP6, BL), and each template is given per footing. Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here
says the data confirm, support, rule out or close anything.

Order of work:
- criteria `FROZEN_CRITERIA.md` committed alone first (263c937920);
- code before any sky (2ea6d259b9);
- new skies, twins, power and second-path tolerance before any data number (99800f0aed, with departure D-TD2-01);
- one data run (this commit; `td2_results.out` / `.json`).

No network.

## The words

| question | word |
|---|---|
| **Q1** matched wide profile (primary grid, 6 g_N x 5 M_abs; matched range **100-500 pc**) | **THE MATCHED PROFILE RISES** over 100-500 pc (slope +0.0254 +- 0.0086 per 100 pc, z 2.96) |
| Q1 variants (information) | 3 g_N x 0.5-mag M_abs, 100-500 pc: RISES (+0.0336 +- 0.0101). The same with total mass added, 150-500 pc: RISES (+0.0382 +- 0.0104). Near run 0-300 pc: NOT DECIDABLE (no power: power 0.4); its slope is +0.067 +- 0.020 |
| **Q2** TP6, canonical and alt (L1, L2, D) | **NOT SEPARABLE (no power)** under every companion population and with none |
| **Q2** BL canonical, L1 | **NO WORD** (the no-companion template twin failed; D-TD2-01). L2, D: NOT SEPARABLE (no power) |
| **Q2** BL alt, L1 | **DEPENDS ON THE COMPANION POPULATION**: BELOW IT under LO; NOT SEPARABLE (no power) under none, C and HI. L2, D: NOT SEPARABLE (no power) |
| **Q3** step at 250 pc | **NOT DECIDABLE**: S = -0.004 +- 0.033, z -0.12. The 2-sigma interval is [-0.070, +0.062], i.e. [-0.94, +0.83] x D_UV. The power for a step of half of D_UV is 0 of 10 |
| **Q4** D_UV against acceleration | **SAME AT EVERY ACCELERATION** (low - high +0.004 +- 0.026; chi2 3.6 / 5, p 0.62) |
| **Q5** close pool, 3.0 arcsec floor (150-450 pc) | **NOT DECIDABLE** (slope +0.008 +- 0.016; power 0.4) |
| Q5 rise (wide minus close), 3.0 arcsec | **NOT DECIDABLE** (slope +0.025 +- 0.020, z 1.26; power 0.4) |

Every gating twin passed (Q1, Q3, Q4, Q5; Q2's TW-N). The exceptions are the Q2 per-population template twins named in
D-TD2-01. The second path passed on all three statistics:
- B: path difference -0.0006 against a tolerance of 0.0031;
- L1: +0.0023 against 0.0112;
- S: +0.0002 against 0.0067.

Both paths chose the same matched range (100-500 pc, 14 cells). Check K4 (this lane's D_UV equals DR4FA2's +0.0741) passed
exactly.

## In plain words

**What was wrong before.** DR4FA2's nine-slice profile and DR4TD1's zero-distance limit put each distance slice against its
own mocks. But each slice kept its own mix of stars, and that mix changes a great deal with distance: nearby slices are
mostly M dwarfs, far ones are K and G stars. So a rise in that profile could come from the stars changing, not from distance.

**What this lane did.** It kept only the (acceleration, brightness) cells that are well filled in every slice. It then
weighted every slice to the same mix of those cells.

**The nearest slice cannot be matched to the far ones at all.** Between 0-100 pc and 450-500 pc no cell holds 20 pairs in
both, on any grid tried. So a matched profile exists only where the mixes overlap. There are two such ranges:
- **100-500 pc** (the headline): 14 cells, holding 21 % of the 100-150 pc pool and 78 % of the 450-500 pc pool. The kept
  pairs' fainter star has median mass 0.67-0.73 Msun in every slice; before matching this ran from 0.38 to 0.72.
- **0-300 pc** (the near run, information): 7 cells, M-dwarf heavy (0.25-0.41 Msun).

**On the common mix the excess still grows with distance over 100-500 pc.**
- The level goes from +0.046 +- 0.047 (100-150 pc) and +0.007 +- 0.035 (150-200) to +0.085 (400-450) and +0.104 +- 0.020
  (450-500).
- The slope is +0.025 +- 0.009 per 100 pc. DR4TD1's own-mix slope was +0.024 +- 0.005, and this run's own-mix
  recomputation gives +0.022 +- 0.005.
- So matching the mix did not remove the climb, and the slope stayed about the same. The errors grew, because about half the
  pairs leave.
- A planted mass-only effect showed what mixing alone can do. It made an own-mix slope of +0.023 in all 10 skies, about the
  data's. On the matched profile the same skies gave +0.0005 and never read a rise.

**What the matched profile cannot say.**
- **Zero distance.** The matched profile starts at 100 pc, so its zero-distance limit is a long extrapolation:
  - L1 reads -0.020 +- 0.031. Mock skies give -0.002 for Newton, +0.058 for central companions, +0.124 for HI and +0.024
    for LO.
  - With this uncertainty no slight boost (TP6) can be told from companions alone, under any population or none.
  - The bare law (BL) can be told apart only in the alt footing with the LO population, where it reads BELOW IT.
  - In the near run (0-300 pc, information), BL alt reads BELOW IT under every population for the nearest-slice form.
- **The step.** No step at 250 pc is seen (S -0.004 +- 0.033). But this matched profile has no power for a step of half of
  D_UV (0 of 10 twins), so the step cannot be excluded at that size: the 2-sigma interval runs from -0.94 to +0.83 x D_UV.
  Matching costs a step this much power: before matching (DR4FA2), the step contrast was +0.029 +- 0.023.
- **The close pool.** On equal angular terms (3 arcsec floor; matched over 150-450 pc) the close-pool level runs +0.019,
  +0.035, +0.063, +0.058, +0.043, +0.039. The slope is +0.008 +- 0.016, with too little power for a word. With a 2-arcsec
  floor (information, power 0.9) it reads CLOSE POOL CLIMBS (+0.025 +- 0.010).

**D_UV at every acceleration.** The matched near-far difference is +0.075, +0.088, +0.066, +0.115, +0.061 and +0.039 across
the six g_N bins, from low to high (each +- 0.030-0.034). Low and high halves agree (+0.076 against +0.073).
- A distance-independent boost (TP6 per footing, or a uniform x 1.05) makes D_UV of about 0 in every bin on mock skies.
- A distance-dependent contaminant acting everywhere makes it about uniform: +0.03 to +0.07 per bin.
- One acting only at low acceleration makes +0.11 to +0.14 low and about 0 high.
- DR4TD1's companion model makes +0.00 to +0.05 (central), +0.03 to +0.07 (HI) and +0.01 to +0.04 (LO), with no low-only
  shape.
- The data look like the "everywhere" kind.

### What changed against DR4FA2 and DR4TD1, and what did not

**Changed:**
- The nine-slice profile is now matched over 100-500 pc. The 0-100 pc slice (+0.015 +- 0.024 own-mix) cannot enter it.
- The matched zero-distance limit (-0.020 +- 0.031) has twice the uncertainty of the own-mix +0.016 +- 0.014. It comes from
  stars of 0.7 Msun, not M dwarfs.
- DR4TD1's "BL BELOW IT" does not carry over to the matched L1. There it reads NO WORD (BLc) or DEPENDS ON THE COMPANION
  POPULATION (BLa), for lack of separation.
- The step at 250 pc is now NOT DECIDABLE with a wide bound. It was "not excluded at a few hundredths".

**Not changed:**
- The climb with distance over 100-500 pc survives a common mix, with a similar slope.
- D_UV itself is the same number (+0.0741 +- 0.0131), and it is present at every acceleration.
- TP6 is still NOT SEPARABLE from companions at zero distance.

## Q1 table: primary matched profile (6 g_N x 5 M_abs; 14 common cells; each slice against its own sample's 64 Newton skies)

| slice (pc) | pairs in wide pool | kept | fraction | fainter-star median mass (kept) | x (pc) | matched level |
|---|---|---|---|---|---|---|
| 0-100 | 976 | **cannot be included** (0 common cells with the far slices) | | | | |
| 100-150 | 1,860 | 395 | 0.21 | 0.69 | 129.6 | +0.0462 +- 0.0469 |
| 150-200 | 2,561 | 620 | 0.24 | 0.69 | 177.3 | +0.0065 +- 0.0351 |
| 200-250 | 3,012 | 958 | 0.32 | 0.69 | 226.8 | +0.0411 +- 0.0260 |
| 250-300 | 3,252 | 1,363 | 0.42 | 0.67 | 277.5 | +0.0405 +- 0.0235 |
| 300-350 | 3,247 | 1,699 | 0.52 | 0.67 | 325.5 | +0.0713 +- 0.0223 |
| 350-400 | 3,242 | 2,024 | 0.62 | 0.68 | 374.7 | +0.0768 +- 0.0188 |
| 400-450 | 2,972 | 2,088 | 0.70 | 0.69 | 425.9 | +0.0851 +- 0.0190 |
| 450-500 | 2,647 | 2,057 | 0.78 | 0.73 | 473.9 | +0.1038 +- 0.0201 |

- Slope: +0.0254 +- 0.0086 per 100 pc (sigma_eff 0.0086; Newton SD 0.0058). B_ref (trend plant) is +0.0359.
- End-to-end difference: +0.058 +- 0.051.
- Adjacent differences: -0.040, +0.035, -0.001, +0.031, +0.006, +0.008, +0.019.
- Covariance between slices: analytic zero (disjoint pairs). Over 16 Newton skies, the off-diagonal correlations average
  +0.08 (range -0.37 to +0.40). On those skies the per-slice SD (0.013-0.027) sits at or below the stated sigmas
  (0.016-0.035).

Near run 0-300 pc (7 cells; information): 0-100 +0.028 +- 0.027 (728 of 976 kept), 100-150 +0.065 +- 0.022, 150-200 +0.080
+- 0.023, 200-250 +0.110 +- 0.027, 250-300 +0.178 +- 0.038 (686 of 3,252). Fainter-star median mass 0.25 to 0.41. Slope
+0.067 +- 0.020; no power for a word (0.4).

Companion model on the same matched profile (calibration means, slices 100-150 ... 450-500):

| model | matched levels | slope |
|---|---|---|
| Newton | about 0 | |
| central C | +0.071 rising to +0.116 | about +0.013 |
| HI | +0.147 rising to +0.226 | about +0.021 |
| LO | +0.039 rising to +0.073 | about +0.008 |

The data (+0.046 to +0.104) sit between LO and C in level, and climb more steeply than either.

## Q2 table: matched zero-distance limit (primary, 100-500 pc) against calibrated limits

| form | data | mu Newton | mu C | mu HI | mu LO |
|---|---|---|---|---|---|
| L1 (d = 0) | -0.0195 +- 0.0311 | -0.0022 | +0.0580 | +0.1239 | +0.0244 |
| L2 (40 pc) | -0.0851 +- 0.0549 | -0.0041 | +0.0221 | +0.0636 | -0.0025 |
| D (100-150 pc) | +0.0462 +- 0.0469 | +0.0028 | +0.0714 | +0.1467 | +0.0392 |

On L1, the data's z against each companions-only limit:

| population | none | C | HI | LO |
|---|---|---|---|---|
| z | -0.55 | -2.30 | -4.51 | -1.37 |

Template limits mu_{T+P} on L1:

| population | TP6c | TP6a | BLc | BLa |
|---|---|---|---|---|
| none | +0.015 | +0.035 | +0.077 | +0.090 |
| C | +0.071 | +0.088 | +0.134 | +0.139 |
| HI | +0.153 | +0.152 | +0.191 | +0.204 |
| LO | +0.047 | +0.039 | +0.109 | +0.124 |

- Separation is below 3 sigma_eff everywhere, except BLa + LO (3.20). That cell reads BELOW IT (z_T -4.46).
- Every L2 and D comparison is NOT SEPARABLE.
- Near-run limits (information): L1 -0.027 +- 0.034. Its D form (0-100 pc, +0.028 +- 0.027) is separable for BL. There BLa
  reads BELOW IT under every population and BLc NO WORD (one twin gate failed). TP6 is never separable.

## Q3 table: step at 250 pc (primary common mix)

| quantity | value |
|---|---|
| boundary difference l(250-300) - l(200-250) | -0.0006 +- 0.0351 |
| adjacent differences inside U | -0.040 +- 0.059, +0.035 +- 0.044 |
| adjacent differences inside V | +0.031, +0.006, +0.008, +0.019 (+- 0.027-0.032) |
| weighted mean inside | +0.014 +- 0.013 |
| local contrast C4 | -0.033 +- 0.057 (Newton SD 0.042) |
| line + step S | -0.0039 +- 0.0328 (Newton SD 0.023) |
| S / D_UV | -0.05; 2-sigma [-0.94, +0.83] |
| power, step of 0.5 D_UV / 1.0 D_UV | 0.0 / 0.4 |

## Q4 table: matched D_UV per g_N bin (DR4FA2's grid)

| g_N bin (low to high) | 0 | 1 | 2 | 3 | 4 | 5 | low (0-2) | high (3-5) |
|---|---|---|---|---|---|---|---|---|
| data | +0.075 +- 0.034 | +0.088 +- 0.034 | +0.066 +- 0.038 | +0.115 +- 0.030 | +0.061 +- 0.032 | +0.039 +- 0.030 | +0.076 +- 0.019 | +0.073 +- 0.018 |
| Newton twins (mean) | -0.003 | +0.006 | +0.011 | -0.028 | -0.011 | -0.002 | | |
| TP6c / TP6a / x 1.05 boost | about the same as Newton (within 0.002) | | | | | | | |
| trend plant (everywhere) | +0.055 | +0.065 | +0.072 | +0.034 | +0.049 | +0.064 | | |
| low-only plant | +0.110 | +0.129 | +0.136 | -0.027 | -0.012 | -0.002 | | |
| companions C / HI / LO | +0.00 / +0.06 / +0.02 | +0.05 / +0.04 / +0.04 | +0.04 / +0.07 / +0.02 | +0.03 / +0.05 / +0.01 | +0.04 / +0.05 / +0.03 | +0.02 / +0.03 / +0.01 | | |

Power on the mock skies: SAME reads on the trend plant 6 of 10 times, and ONLY LOW reads on the low-only plant 9 of 10
times. False words: Newton 0 / 10; trend reading ONLY LOW 0 / 10; low-only reading SAME 0 / 10.

## Q5 table: close pool (0.3-2 kAU) with a common angular floor, matched

Headline floor 3.0 arcsec, matched over 150-450 pc, 9 cells. Pairs kept / pool per slice: 657 / 3,413; 918 / 2,927;
1,134 / 2,225; 1,361 / 1,701; 1,220 / 1,259; 835 / 843.

| floor | range | close-pool levels | close slope | rise (wide - close) | rise slope |
|---|---|---|---|---|---|
| **3.0 arcsec** | 150-450 pc | +0.019, +0.035, +0.063, +0.058, +0.043, +0.039 | +0.008 +- 0.016: **NOT DECIDABLE** | -0.013, +0.006, -0.023, +0.013, +0.034, +0.046 | +0.025 +- 0.020: **NOT DECIDABLE** |
| 2.0 arcsec (information) | 100-450 pc | -0.015, +0.031, +0.038, +0.060, +0.056, +0.073, +0.068 | +0.025 +- 0.010: CLIMBS (power 0.9) | | +0.002 +- 0.016: NOT DECIDABLE |
| 4.0 arcsec (information) | 100-350 pc | | +0.033 +- 0.020: NOT DECIDABLE | | -0.007 +- 0.030: NOT DECIDABLE |

## Twins and power (mock skies; `td2_twins.out`)

| twin (10 Newton twin skies, planted) | matched B (primary) | RISES | IS FLAT | step seen | Q4 |
|---|---|---|---|---|---|
| none | +0.0001 | 0 | 7 | 0 | no word 10 |
| trend x (1 + 3.56e-4 d) | +0.0359 | **10** | 0 | 0 | SAME 6 |
| TP6c / TP6a / x 1.05 | +0.0002 / +0.0001 / +0.0001 | 0 / 0 / 0 | 7 / 7 / 7 | 0 | no word |
| step V x 1.037 (half D_UV) | +0.0115 | 4 | 2 | **0** | |
| step V x 1.074 | +0.0234 | 8 | 0 | 4 | |
| mix-only x (1 + 0.25 (M_f - 0.3)) | +0.0005 (own-mix +0.0234, rises 10 / 10) | **0** | 6 | 0 | no word |
| low-only (g bins 0-2) | +0.0242 | 9 | 0 | 0 | ONLY LOW 9 |

Companions only (twin skies): central C matched B +0.013 (RISES 3 / 10), HI +0.021 (6 / 10), LO +0.008 (1 / 10). None of them
shows a step (seen at most 1 / 10). Q2 separability and per-population gates are given in `td2_twins.out` and D-TD2-01.

## Two readings, at equal strength

**(a) Ordinary companions and measurement under Newtonian gravity.**
- *For:*
  - The companion model climbs on the matched profile too (C +0.013, HI +0.021 per 100 pc). Its climb comes from selection:
    what Gaia catches at each distance (DR4TD1's ablations).
  - The data's matched levels sit between the LO and C populations.
  - The matched zero-distance limit (-0.020 +- 0.031) is within 1.4 sigma of LO companions alone and of Newton.
  - A contaminant that grows with distance acts at every acceleration, which is what Q4 shows.
  - A step at the 250 pc pipeline boundary of up to about 0.8 D_UV is not excluded.
- *Against or open:*
  - The data's matched slope (+0.025) is steeper than every population's (+0.008 to +0.021).
  - No single population matches level and slope together.
  - The central population's matched limit (+0.058) is 2.3 sigma above the data's.

**(b) A distance-independent change of gravity under a distance-dependent contaminant.**
- *For:*
  - A distance-independent boost adds the same amount to every slice and leaves the climb to the contaminant. The matched
    profile cannot tell a TP6-size boost from companions at zero distance under any population.
  - The matched limit does not exclude a TP6-size offset: TP6 + LO +0.047 and TP6 + none +0.015 / +0.035, against the data's
    -0.020 +- 0.031.
- *Against or open:*
  - The boost itself makes no D_UV and no acceleration shape (Q4 predictions about 0 in every bin). So every part of the
    data's distance structure would have to come from the contaminant.
  - Under the central and HI populations the data's limit sits below companions alone (z -2.3, -4.5), which leaves no
    room for any positive boost there.
  - With LO companions the bare-law alt template reads BELOW IT.

## Caveats

- **The nearest slice is not in the matched profile.** The 0-100 pc slice shares no populated cell with the far slices. So
  the headline limit is an extrapolation from 100 pc, on stars of about 0.7 Msun. The near run (0-300 pc, M dwarfs) is a
  different mix and is not comparable to the headline profile; it has power 0.4.
- **Matching costs about half the pairs.** The 100-150 and 150-200 pc slices keep only 21-24 %. Every sigma grew, so
  several frozen comparisons lost their power: Q3, Q5, and Q2 for BL.
- The 3 g_N x 0.5-mag grid and the total-mass grid agree on the climb, with steeper slopes (+0.034, +0.038). The total-mass
  grid matches from 150 pc only.
- Inside each cell some mass mix remains: the kept fainter-star median mass at 450-500 pc is 0.73 against 0.67-0.69
  elsewhere. The mix-only twin bounds its effect on B to about +0.0005 for a mass slope of 0.25 per Msun.
- The Q4 word uses DR4FA2's grid. On Newton twins bin 3 shows a mean of -0.028 (10 skies); the data's bin 3 (+0.115) is the
  largest.
- Q2 calibrations use 16 skies per population (C 32); SEMs are 0.005-0.011. The template families T + none / HI / LO are
  new here (664 skies, seeds disjoint from DR4TD1's). The companion populations, the detector (H4, resolution 1.2 arcsec) and
  their fractions are DR4TR1's PROVISIONAL numbers, as before.
- The 3.0 arcsec floor was fixed before any level; 2.0 and 4.0 are information. The close-pool reading depends on the floor:
  it reads CLIMBS at 2.0 arcsec with power 0.9.
- Departure D-TD2-01: a one-line fix in `td2_twins.py` after the code commit, rerun from the start with identical mock
  numbers; the implications of the frozen rules were recorded before the data.
- The plants multiply mock vtilde after conditioning (as in DR4FA2); TP6 / BL in Q2 enter inside the mock before
  conditioning (DR4TD1's sky function).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
