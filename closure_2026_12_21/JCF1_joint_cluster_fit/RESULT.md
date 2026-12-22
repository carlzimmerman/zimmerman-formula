# JCF1 RESULT: taken together, the cluster data do not rule out form B's unchanged cluster rule, but the test is weak and leans on the gas

Criteria `fce7ed3842`. 17 rows, no fitted parameter, both footings printed (they agree to 0.001 in p), never pooled. kappa = 1/2, 5.41 and L* FITTED.
Information only: adopts nothing, changes no gate word. **G13a's registered line is per key and is not touched by this.** Not blind (disclosed in the criteria).

> **Erratum, 2026-12-21 (later the same day).** Lanes CLD10 and CLD01 rebuilt this fit and found errors in it: KiDS's own errors counted two null tests that are noise, XXL's stars used masses 1.87 times too high, X-COP lacked the h scaling, HSC's scatter was left out, CCCP's error was too small, and standard cosmology's KiDS rows lacked the cluster-centre offsets form B's have.
> Corrected, 17 rows: form B **22.7 / 20.2, p 0.16 / 0.27** (printed below: 22.3 / 20.4, p 0.17 / 0.25), standard cosmology **25.5 / 23.3, p 0.09 / 0.14** (printed below: 28.2 / 26.1, p 0.04 / 0.07). Form B's word stays CONSISTENT; **standard cosmology's TENSION at h 0.672 is withdrawn.** The text below is left as first written. See [`CLD`](../CLD_ten_cluster_doors/RESULT.md), which also puts in ten further lanes.

## Word: CONSISTENT [FRAGILE] [LOW POWER]

| | h 0.672 | h 0.686 |
|---|---|---|
| chi-square for 17 | 22.30 | 20.42 |
| p | **0.17** | **0.25** |
| the one constant cold share the rows ask for, against the rule's | 0.91 (0.84 to 0.99) | 0.95 (0.87 to 1.03) |

- **With no input errors the same rows are impossible** (chi-square 133 for 17). The agreement comes entirely from counting the errors of the inputs.
- **What it leans on.** Fitting each shared offset with its error as a prior gives the same chi-square (to 1e-6) and shows two real strains:
  - eRASS1's gas has to be 10^+0.057 times the catalogue's. GDC1 measured 10^-0.017 +- 0.032. That is **2.3 sigma off**, in the direction the A4 gas factors go.
  - HSC's shear has to be 0.07 dex (18 %) too high, 1.2 sigma of the scale error allowed.
- **[FRAGILE].** If HSC's shear scale is the right one, p is 0.049 (TENSION). With every input error halved, p is 0.002 (INCONSISTENT). All 17 other frozen sweeps, including leaving out any one sample, stay CONSISTENT (p 0.10 to 0.42).
- **[LOW POWER].** A cold share 25 % too high would show at 2.8 sigma, short of the 3 asked for (25 % too low: 3.5). "No cold share" is excluded (p 3e-137).
- Printed only: GLC3's other gas model beyond R500 (P24, which breaks X-COP) gives p 0.012.
- **No rise of the share toward light clusters is asked for:** share ~ M^-b with b = 0.00 +- 0.06. That is the pattern gas loss would give; as a set these rows give it no support (eFEDS alone leans that way, XXL does not).

## The rows (canonical, h 0.672 / 0.686)

| row | data over form B, dex | score with every error counted |
|---|---|---|
| KiDS inner, all | -0.052 / -0.035 +- 0.056 | -0.3 / -0.1 |
| KiDS middle band: cool, mid, hot | +0.18, -0.04, +0.03 (h 0.672) | +1.3, -0.1, +0.6 |
| KiDS outer: light, middle, heavy | +0.18, +0.16, +0.09 (h 0.672) | +0.5, +1.1, +1.4 |
| HSC outer | +0.141 / +0.152 +- 0.028 | +2.0 / +2.1 |
| HSC 0.5 to 1.4 Mpc | +0.124 / +0.137 +- 0.020 | +1.9 / +2.0 |
| eFEDS 2e14 | +0.273 / +0.284 +- 0.072 | +2.0 / +2.1 |
| eFEDS 5e13 | +0.389 / +0.399 +- 0.126 | +2.2 / +2.2 |
| XXL | -0.033 / -0.022 +- 0.046 | -0.4 / -0.3 |
| LoCuSS, CCCP, CLASH, SPT | -0.026, -0.028, -0.045, -0.026 (h 0.672) | -0.8, -0.8, -0.9, -0.3 |
| X-COP | -0.016 +- 0.028 | -0.3 |

Survey-lensed rows lean high, except XXL and two KiDS bins; every pointed row leans slightly low. One direct contrast (after the fact): +0.063 +- 0.055 dex, 1.2 sigma.

## Standard cosmology, same baryons, same rules

Halo mass = baryons inside R500 / (0.90 x 0.157), NFW, same errors plus 0.024 dex for the depletion factor.

| | h 0.672 | h 0.686 |
|---|---|---|
| its own distances | chi-square 28.15, p 0.043: TENSION | 26.10, p 0.073: CONSISTENT |
| this framework's distances, as in the stored rows | 28.32, p 0.041: TENSION | 25.73, p 0.080: CONSISTENT |

- Read this both ways. Its offsets on the survey rows are **smaller** than form B's (HSC outer +0.07 against +0.14; eFEDS +0.18 and +0.27 against +0.27 and +0.39). Its p is lower because of the
  groups (without eFEDS it is 0.30, without XXL 0.16): its predictions depend less steeply on the gas, so its error bars there are half the size (0.035 and 0.051 against 0.072 and 0.126).
- Counting the baryons inside the halo's own R500 (printed only) lowers it to p 0.018 to 0.031.
- This is standard cosmology with a **fixed** 10 % baryon loss. The usual version lets light clusters lose much more, as form B's "fell in" reading does. So this is not evidence against standard cosmology, and it is not evidence that form B beats it.

## After the fact: two better inputs, and what would decide it (`jcf1_after.out`)

- **A tighter gas scale was already on record, and I missed it when freezing.** GS4 compared 45 clusters with pointed gas: +0.005 +- 0.017. The frozen value (GDC1) rests on 9. With GS4's, p is 0.13 / 0.19: **still CONSISTENT**. The strain on the
  gas falls to 1.7 sigma and the strain on HSC's shear grows to 1.6. Standard cosmology: 0.049 / 0.083.
- **A third survey.** On shared eRASS1 clusters DES reads 0.117 +- 0.066 below KiDS, and HSC 0.212 +- 0.082 above it (arXiv 2402.08456 v1, Sec. 4.1; 125 and 48 clusters). On direct shear KiDS sits in the middle and HSC is the outlier. With both differences
  used as data p is 0.19 to 0.33 at the frozen size of scale error, and 0.10 to 0.35 for sizes from 0.03 to 0.12 dex. **This does not settle it:** the same paper's fitted mass scales pair the surveys the other way (DES and HSC 0.23 sigma apart,
  KiDS and DES 2.7).
- **What decides it is the shear scale, more than the gas.** With GS4's gas, p is 0.19 if KiDS's scale is right and 0.003 if HSC's is.
- Gas alone, known to 0.01 dex: p 0.017 at -0.017, 0.056 at 0, 0.24 at +0.03, 0.49 at +0.057. It cannot reach INCONSISTENT by itself.

## Checks

KA1, KA2 PASS. KA3 (added): the rival code at h 0.7 returns MIC1's HSC rows, LSC1's KiDS functions and CAG5's eFEDS rows to 1e-4 dex. Second route SAME. KP 5.03 % (5.0 +- 0.7) PASS. MUTATE BITES (p 3.5e-4 at most). Clean rerun byte-identical.
The run prints numpy matmul warnings (a known false alarm of this machine's linear algebra library); every quoted chi-square is confirmed by the second route.
Departures are in `DEPARTURES.md`; none changes a word.
