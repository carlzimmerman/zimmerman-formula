# JCF1 RESULT: taken together, the cluster data do not rule out form B's unchanged cluster rule, but the test is weak and leans on the gas

Criteria `fce7ed3842`. 17 rows, no fitted parameter, both footings printed (they agree to 0.001 in p), never pooled. kappa = 1/2, 5.41 and L* FITTED.
Information only: adopts nothing, changes no gate word. **G13a's registered line is per key and is not touched by this.** Not blind (disclosed in the criteria).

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

## What would decide it (after the fact)

- **eRASS1's gas scale to 0.01 dex.** At the measured centre (-0.017) p falls to 0.017, TENSION; at +0.03 it is 0.24; at +0.057, 0.49. So gas alone cannot reach INCONSISTENT.
- **Which of HSC and KiDS has the right shear scale.** Both together are needed.

## Checks

KA1, KA2 PASS. KA3 (added): the rival code at h 0.7 returns MIC1's HSC rows, LSC1's KiDS functions and CAG5's eFEDS rows to 1e-4 dex. Second route SAME. KP 5.03 % (5.0 +- 0.7) PASS. MUTATE BITES (p 3.5e-4 at most). Clean rerun byte-identical.
The run prints numpy matmul warnings (a known false alarm of this machine's linear algebra library); every quoted chi-square is confirmed by the second route.
Departures are in `DEPARTURES.md`; none changes a word.
