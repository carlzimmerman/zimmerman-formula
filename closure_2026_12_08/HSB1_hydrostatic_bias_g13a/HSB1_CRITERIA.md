# HSB1 frozen criteria (2026-12-08): G13a like for like at the measured hydrostatic bias

Committed alone, with `hsb1_bias.json` (the literature compilation) and `hsb1.py` (the driver), before any HSB1 job
runs. Not blind: LFX1's G13a numbers (origin e28939e218) are known, including Z -1.09 / -1.30 at (1 - b) = 1 and
-5.08 / -5.12 at 0.8. Information only. It changes no gate word and adopts nothing; gate words change only by Carl's
dated decision. kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. The cold component of form B is cold dark
energy.

## The row
G13a: KiDS-1000 shear around 109 eRASS1 clusters, sample G-OUT-M3 (the heaviest catalogue-Mgas500 tercile; LCDM
M500 median 3.5e14, 16-84 % 2.4e14-6.6e14 Msun; z median 0.30, 16-84 % 0.18-0.41). Line: |Z| <= 2 in both h cells at
either graded f* (0.034, 0.0615). Harness: LFX1's `lfx1_g13a.py`, imported read-only, own cache here.

## Where hydrostatic masses enter (read from the chain before freezing)
- **LCDM.** Only through FGAS, the Lovisari+2015 fit log M500 = 2.562 + 0.887 log Mgas500 on 20 groups. Its M500 are
  hydrostatic, and its Mgas500 were measured inside the hydrostatic R500.
- **Form B.** Nowhere in G-OUT-M3.
  - The gas is eRASS1's Mgas500 at eRASS1's R500. That radius comes from a weak-lensing-calibrated scaling, which is
    LCDM-processed but not hydrostatic. GS4's +0.005 dex compares gas at that same radius.
  - Pointed catalogues' hydrostatic R500 enter GS4 only as the geometric radius where their gas was measured. A bias
    relabels the mass that radius encloses, not the gas inside it.
  - f* is a stars-to-gas ratio at one radius, so a common mass bias cancels.
  - The fair share is 5.41 x the baryons. The bins and the tercile cut use eRASS1's own R500 and Mgas500.
  - So form B's Z is the injection-off job at every b.
- The X-COP path (hydrostatic) does not enter G-OUT-M3.

## The measured (1 - b): frozen rule (`hsb1_bias.json`)
- **Set D:** direct X-ray hydrostatic vs weak-lensing masses at R500 on clusters, from papers opened on arXiv:
  - Mahdavi+2013 (CCCP): 0.90;
  - Martino+2014 (LoCuSS): 0.93;
  - Smith+2016 (LoCuSS, beta_X): 0.95 +- 0.05;
  - Ettori+2019 (X-COP, M_WL/M_HSE = 1.16, inverted): 0.85.
- **Central:** the median of set D, **0.915**. **Range:** its min and max, **0.85-0.95**.
- **Kept out of D, reported as information:**
  - Planck-SZ masses: Hoekstra+2015 0.76, von der Linden+2014 0.70, Herbonnet+2020 0.84, Medezinski+2018 0.80, Smith+2016 beta_P 0.95, Eckert+2019 0.85.
  - Applegate+2016: r2500, relaxed clusters only, 1.04.
  - Li+2024 eRASS1: 22 clusters, no error, 0.48, an outlier.
  - PRIORS from simulations, not data: Rasia+2012 0.65-0.75, Biffi+2016 0.80-0.90.
  - Every Planck-SZ, prior and Li+2024 value lies at or below 0.95, so each would push LCDM's mass up, never toward
    the line.
- **Group scale:** no direct hydrostatic vs lensing number was found below 1e14 Msun (Kettula+2015 and XXL IV give
  none). Lovisari's 20 groups carry no measured bias. Applying the cluster b to them is an assumption, stated.

## Applying b (the same b everywhere hydrostatic masses enter)
- **RC, radius-consistent (PRIMARY).** True M500 = M_HSE / (1 - b). Lovisari's gas inside the true R500 is larger by
  (1 - b)^(-s/3), with s = 1.19 (GS4's frozen d ln Mgas / d ln r from X-COP). The relation's intercept shifts by
  -log10(1 - b) x (1 - 0.887 x 1.19 / 3) = -0.648 log10(1 - b). In LFX1's injection: hse = (1 - b)^0.648.
- **MO, mass only.** LFX1's convention, hse = (1 - b). Information, at the central value.
- **WLCAT.** LCDM's M500 taken from eRASS1's own weak-lensing-calibrated R500, with no hydrostatic mass anywhere (ZN1's
  rho_crit convention). Information.
- **Form B.** No change; nothing hydrostatic enters.

## Words
- **LCDM's word per footing:** PASSES or FAILS on the line, at the central value and at both range ends (RC).
- **G13a LIKE FOR LIKE, per footing:**
  - If LCDM's word differs between the central value and either range end: **CANNOT BE DECIDED WITH DATA IN HAND.**
    Name the deciding data.
  - Otherwise, with form B's word and LCDM's central word: **SHARED FAIL** (both FAIL), **FORM B ONLY** (form B FAILS,
    LCDM PASSES), **BOTH PASS**, or LCDM ONLY.
- **Form B's own G13a word at the measured b**, per footing.

## Controls
- **K0.** Re-run LFX1's PRI ((1 - b) = 1), HSE ((1 - b) = 0.8, MO) and OFF jobs. They must reproduce LFX1's cached Z
  and pred on every key, cell and footing to 1e-9.
- **PLANTED b.** Set A to LCDM's pred at (1 - b) = 0.88 (RC). Among the jobs at 1, 0.95, 0.915, 0.85, 0.8 and 0.88,
  the scan must recover the planted job (Z = 0) and every other job must sit at |Z| > 0.2 (by hand: nearest about 0.4).
- **MUTATE.** Apply the bias the wrong way (hse = 1 / (1 - b)^0.648). LCDM's Z must move opposite to the central
  shift in every cell. The env HSB1_MUTATE=1 flips the printed word.
- **Lean.** `HSB1.lean` certifies the word bookkeeping and exits 0. `HSB1_MUTATE.lean` flips one input and exits 1.
- If any control fails, the row reads NOT COMPUTED.

## By-hand expectation, written before any run
- **The slope.** From LFX1, pred moves 1.688 -> 2.158 for +0.097 dex in M500, so Z moves by about -41 per dex. The line
  Z = -2 at h0672 is reached at about +0.022 dex.
- **RC.** The line sits at (1 - b) ~ 0.924.
  - Central 0.915: Z about -2.1 / -2.3, FAILS, barely.
  - 0.95: about -1.7 / -1.9, PASSES.
  - 0.85: about -3.0 / -3.2, FAILS.
- **MO.** The line sits at about 0.95. Central gives about -2.7, FAILS.
- **Expected word: CANNOT BE DECIDED WITH DATA IN HAND** on both footings, because the measured range straddles the
  line. The central value alone leans SHARED FAIL.
- **Deciding data:**
  - a direct hydrostatic vs weak-lensing (1 - b) for eRASS1-like clusters at z ~ 0.3, M500 ~ 3e14, to about +-0.02;
  - or, better, a gas-fraction relation calibrated on lensing masses, which removes hydrostatic masses from LCDM's
    side entirely.
- **WLCAT** is expected to land between the RC ends.
- **Form B:** FAILS, +4.41 / +4.07 canonical, unchanged.

Run cost: 9 configurations x 2 f*, at about 1.5 min each, about 30 minutes at nice 15.
