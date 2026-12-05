# DR4PG1 result: the most precise gamma the Gaia DR4 pairs on disk allow, and why it gets no word

**POST HOC with respect to the Gaia DR4 release. Information only. No registered label changes**: the registered Gaia DR4
wide-binary label stays UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Nothing is adopted. Nothing here says the data confirm, support, rule out, close or prove anything.

Order of work (local commits): inventory d031824cb8; criteria alone 1c16127d98; code 2cae645420 (+ syntax fix 692deb76a8);
departure D1 and tables 45dfd60f89; compute departures D2 3f8ec97742 and D3 59ac023619; calibration, bound, twins and
forecast f2cc831b80 (before the data); the one data run 2fd524be7f; this file. No network; no file written outside the lane
folder; `dr4ea1/` never read.

## The words (headline: U+V, rung L2)

| footing | estimand | value (no word attached) | word |
|---|---|---|---|
| canonical | gamma (declared shape; = 1 + 0.0725 A_TP6) | 1.1065 +- 0.0122 (A_TP6 +1.47 +- 0.17) | **NO WORD** (K1 failed; twin b failed; second path -2.85 sigma; data goodness of fit p ~ 1e-131) |
| canonical | A_BL | +0.48 +- 0.05 | **NO WORD** (K1, K2, twin b, second path -3.32 sigma, goodness of fit) |
| alt | gamma (= 1 + 0.09 A_TP6) | 1.1071 +- 0.0124 (A_TP6 +1.19 +- 0.14) | **NO WORD** (K1; twin b; second path -2.81 sigma; goodness of fit) |
| alt | A_BL | +0.39 +- 0.04 | **NO WORD** (K1, K2, twin b, second path -3.30 sigma, goodness of fit) |

The frozen rule gives a distance in sigma only with MEASURED, so none is quoted as a reading. The model does not describe the
data: the goodness-of-fit chi^2 is about 790-800 for 54 degrees of freedom on U+V (Newton skies: p < 0.05 in 2-3 %). That
alone withholds every word, whatever the error bar.

## In plain words

**The information limit is far below the registered error.** Suppose each pair's Newton velocity distribution is known from
its own mock skies, and the only unknowns are a level per star type and a term per distance slice (L2). Then no estimator can
measure gamma on the 49,612 U+V pairs more precisely than +-0.0083 (canonical) / +-0.0084 (alt). The registered fit, on 7,416
pairs, has sigma_fit 0.0475 and sigma_b 0.0629. The estimator built here reaches that limit on mock skies: its scatter is
0.99-1.01 of the bound (K3) and its intervals cover 67 % (K2, on Newton skies).

**But precision is not accuracy here, for three reasons the lane measured before seeing the data.**
- **Companions.** On skies of Newton pairs with the record's central companion population (DR4TR1's "C"), the L2 estimator
  reads A_TP6 = +0.57 (3.3 sigma; 92 % of skies read A/sigma >= 2). That bias is five times the statistical error. The
  frozen L3 rung, with Gaussian-kick companions free per RUWE tercile, overcorrects to -2.5 on the same skies. Its model of
  a companion is not the record's, so twin (b) fails on every template.
- **Calibration.** The headline estimator reads -0.10 sigma on Newton skies and -0.23 to -0.25 sigma (TP6) or -0.63 to -0.86
  sigma (BL) on planted skies (K1, mark 0.2). The bias is small next to the companion bias, but it fails the frozen line.
- **Second path.** The independent binned estimator scatters 0.36 sigma from the main path on Newton skies, so it agrees
  within 0.3 sigma in only 56 % of skies. On the data it differs by -2.8 to -3.3 sigma. When the model fits, the two paths
  agree. When it does not, they weight the misfit differently.

**On the data the model fails.** Each rung moves gamma by far more than its error, and the data's goodness of fit fails
everywhere:
- L0 (nothing free): 1.41.
- L1 (a level per star type): 1.136.
- L2 (plus distance slices): 1.107.
- L3 (plus companions): 0.923, with companion fractions 9 / 14 / 49 % by RUWE tercile at v_c 0.28 km/s. Its goodness of fit
  improves (chi^2 233 / 54) but still fails.

The value depends on what is assumed about the nuisances, not on the counting statistics.

## The ladder: bound and achieved error (A; gamma = A x 0.0725 canonical, x 0.09 alt for TP6)

Bound = Cramer-Rao from the configuration and Newton skies only. Achieved = SD of A-hat over Newton mock skies (400 at L2, 200
at L0 / L1, 40 at L3). Data = the sandwich error on the data.

| row, template | L0 bound / achieved / data | L1 | **L2 (headline)** | L3 |
|---|---|---|---|---|
| U+V TP6c | 0.090 / 0.094 / 0.172 | 0.114 / 0.118 / 0.173 | **0.115 / 0.115 / 0.168** | 0.128 / 0.156 / 0.199 |
| U+V TP6a | 0.074 / 0.077 / 0.141 | 0.093 / 0.096 / 0.141 | **0.094 / 0.094 / 0.137** | 0.104 / 0.128 / 0.162 |
| U+V BLc | 0.029 / 0.030 / 0.053 | 0.035 / 0.037 / 0.053 | **0.036 / 0.035 / 0.052** | 0.040 / 0.046 / 0.058 |
| U+V BLa | 0.023 / 0.024 / 0.043 | 0.029 / 0.030 / 0.044 | **0.029 / 0.029 / 0.042** | 0.033 / 0.038 / 0.047 |
| U TP6c | 0.145 / 0.137 / 0.270 | 0.174 / 0.169 / 0.274 | 0.175 / 0.172 / 0.267 | 0.195 / - / 0.279 |
| U TP6a | 0.119 / 0.113 / 0.221 | 0.142 / 0.138 / 0.224 | 0.143 / 0.140 / 0.218 | 0.158 / - / 0.228 |
| V TP6c | 0.114 / 0.118 / 0.224 | 0.152 / 0.147 / 0.217 | 0.152 / 0.147 / 0.215 | 0.170 / - / 0.273 |
| V TP6a | 0.094 / 0.097 / 0.184 | 0.124 / 0.120 / 0.177 | 0.124 / 0.120 / 0.175 | 0.138 / - / 0.223 |
| U / V BLc, BLa | see `pg1_cal.out` | | | |

In gamma (U+V, L2 bound): 0.0083 canonical, 0.0084 alt; U alone 0.0127 / 0.0129; V alone 0.0110 / 0.0111. At kernel width
h/2 the bounds are 17 % smaller (U+V TP6c L2 0.095), the information a sharper Newton density would add. On the data the
sandwich error is 1.4-1.9 times the bound, the cost of the misfit. At L3 the achieved scatter on Newton skies is 1.16-1.23
times the bound. There v_c sits at the grid floor in 28 of 40 skies, and the coverage is 0.28-0.30, so L3 is not
calibrated.

## Error budget (U+V, TP6 canonical, in gamma)

- Statistical floor, L0: 0.0065.
- Free level per star-type cell (mass scale, close-pair offset), L0 to L1: adds 0.0050 in quadrature.
- Free acceleration-independent term per distance slice, L1 to L2: adds 0.0011.
- Companions free per RUWE tercile, L2 to L3: adds 0.0040 (at the record's fiducial population).
- Systematic, not statistical (mock skies):
  - Central companions bias L2 by +0.041 in gamma (A +0.57).
  - A planted distance trend of the size of D_UV moves A by +39 sigma at L0, +2.2 sigma at L1 and +0.07 sigma at L2 (twin c
    passes; the rung matters).
  - A +5 % mass scale moves A by -7.6 sigma at L0 and 0.00 sigma at L1-L3 (twin d passes).
- Model misfit on the data: the error grows from the bound 0.0083 to 0.0122.

## Calibration lines and twins (mock skies, all committed before the data)

| | TP6c | TP6a | BLc | BLa |
|---|---|---|---|---|
| K1 Newton / planted (sigma-bar; mark 0.2) | -0.10 / -0.25 FAIL | -0.10 / -0.23 FAIL | -0.06 / -0.63 FAIL | -0.06 / -0.86 FAIL |
| K2 coverage Newton / planted (63-73 %) | 67.7 / 66.7 PASS | 67.2 / 65.7 PASS | 67.2 / 58.5 FAIL | 67.2 / 53.0 FAIL |
| K3 SD / bound | 1.005 PASS | 1.006 PASS | 0.993 PASS | 0.993 PASS |
| K4 p < 0.05 fraction | 0.022 PASS | 0.022 PASS | 0.025 PASS | 0.025 PASS |
| twin a (planted recovered within 1 sigma) | -0.25 PASS | -0.23 PASS | -0.63 PASS | -0.86 PASS |
| twin b (companions only, L3) | -2.48 (-10.9 sigma) FAIL; L2 +0.57 (+3.3 sigma) | -2.02 FAIL; L2 +0.46 (+3.2) | -0.72 FAIL; L2 +0.19 (+3.6) | -0.59 FAIL; L2 +0.16 (+3.7) |
| twin c (trend: L2 / L0, sigma) | +0.07 / +38.9 PASS | +0.07 / +38.7 PASS | +0.06 / +35.5 PASS | +0.06 / +35.9 PASS |
| twin d (mass +5 %: L1, L2, L3) | 0.00 PASS | 0.00 PASS | 0.00 PASS | 0.00 PASS |
| second path on 50 Newton skies: SD of difference | 0.36 sigma | 0.36 | 0.37 | 0.37 |
| second path on the data (mark 0.3 sigma) | -2.85 FAIL | -2.81 FAIL | -3.32 FAIL | -3.30 FAIL |

The U and V rows (information) pass K1 for TP6 on V, fail elsewhere; all pass K3 and K4 (`pg1_cal.out`). The goodness of fit
does catch companions: on the companion-only skies it rejects at p < 0.05 in 100 % of skies at L2 and L3.

## The forecast, as printed before the data run (`pg1_cal.out`, f2cc831b80)

On Newton-plus-noise skies and on skies with the template planted, the headline estimator separates the two sides at 3 sigma
nearly always:
- Newton against TP6 at 3 sigma: 0.995 (U canonical TP6 skies) and 1.000 in every other cell, on U, V and U+V, both footings.
- Newton against the band floor (BL skies, Newton skies, and the declared shape at the floor): 1.000 everywhere.
- Mean sigma_gamma: 0.0121 (U), 0.0106 (V), 0.0080 (U+V) canonical; 0.0123 / 0.0107 / 0.0081 alt.

The same forecast is void under the record's companion population: companions alone read about half of TP6 (twin b).

For DR5, quoted from the record (`INVENTORY.md`):
- DR5F1 gives no 3-sigma Newton-versus-TP6 or band-floor forecast for gamma-hat. Its best design detects TP6 under
  companions in at most 22 / 31 of 100 skies (canonical / alt) at tau 0.018.
- The DR5 pre-registration's SUPPORTED word needs sigma <= about 0.024.

## Two readings of the excess, at equal strength

**(a) A real boost.**
- *For:* With a level per star type and a term per distance slice, the excess has the acceleration shape of a boost: A_TP6
  near 1.2-1.5 and A_BL near 0.4-0.5, many statistical sigma from zero on both footings. Twin (c) shows that a
  distance-dependent, acceleration-independent excess of D_UV's size does not make this signal at L2.
- *Against or open:* The fit fails badly, the rung changes the value by tens of sigma, and a known contaminant (the record's
  companions) makes a TP6-size A by itself.

**(b) Newtonian pairs with contamination.**
- *For:* The central companion population alone reads A_TP6 +0.57 at L2, and its goodness-of-fit failure looks like the
  data's. When companions are allowed to vary by RUWE tercile (L3), the data's companion fractions climb with RUWE (9 / 14 /
  49 %), as hidden companions would. The boost then reads below Newton (gamma 0.92).
- *Against or open:* L3 is not calibrated (twin b: it overcorrects by about 11 sigma on companion skies). No companion model
  in this lane fits the data. The record's central population gives about 0.57 of the data's 1.47 at L2.

Neither reading is preferred here. Both need a companion model that passes on mock skies and fits the data.

## What would make it more precise, and what would make it accurate

The statistical limit is not what holds the measurement back: +-0.008 in gamma on the DR4 pairs at L2, already three times
below the DR5 pre-registration's sigma 0.024. The limit is the companion model. An L2 estimator is pulled by the record's
central companion population by about 0.04 in gamma, five times its error. A Gaussian-kick L3 does not reproduce that
population's effect.

Two things would help, and both are about accuracy rather than counting statistics:
- A per-pair companion likelihood built from the forward model of DR4TR1 (photocentre wobble, vetoes, masses) in place of a
  velocity kick.
- A screen that removes the companions.

The record's draft for the epoch-astrometry screen expects it to remove about 13-29 % of the companion-induced excess. It
says the screen "cannot separate Newton from a 10 % boost at 3 sigma". That is not enough to remove a 0.04 bias. DR5 brings
more pairs and better astrometry. DR5F1 already finds that, under companions, no number of pairs is enough at DR4's
between-sample scatter. The gain has to come from the contamination model.

## Caveats

- **What these numbers are not.** The L2 values are the most precise numbers this lane can make. They carry no word, and
  they are not gamma-hat in the registered sense: no anchoring, different pairs, conditioned mock skies.
- **The L0 fit on U+V did not converge on the data** (two TP6 templates). It is information only, and its value moves by tens
  of sigma anyway.
- **The L3 bound uses the record's companion numbers.** Its fiducial companions are DR4JM1's fitted f and v_c, which were
  measured on data by another lane. L3's achieved errors come from only 40 skies.
- **Departures.** D1 changed the second path and sped up L3 after a mock-only smoke test. D2 and D3 changed the compute only.
  No number after the data entered was changed. There was one data run.
- **Template planting.** The BL and TP6 templates are planted inside the mock at the true 3-D separation. The estimator's
  template response is the median ratio over 256 paired skies. That approximation is what the K1 shortfall on planted skies
  (-0.23 to -0.86 sigma) measures.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
