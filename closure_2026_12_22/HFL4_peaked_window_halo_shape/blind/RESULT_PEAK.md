# HFL4, peaked windows: blind repeat

Information only. Footings never pooled. kappa = 1/2, 5.41 and L* are fitted. I opened nothing else of this lane or of the peaked-window lane.
Before starting I had seen one general line in session notes: the peaked form with m = 3 is under study and passes a gate in a quick look. It held no shape number.

## Verdict

The peaked law makes nearly round halos. For m = 3 all red gives f = 0.023 (canonical), 0.025 (alt) against 0.146 +- 0.015 measured: 8.4 and 8.3 errors short at middle inputs.
Even n = 6 light (0.027 / 0.029), or no outer rounding at all (F = 1: 0.035 / 0.037), does not come near. m = 4 is slightly rounder.

## Numbers

| | m = 3 | m = 4 |
|---|---|---|
| test galaxy A/DS at 3, 6, 12, 25 r_M | 0.066, 0.031, 0.0126, 0.0041 | 0.061, 0.028, 0.0114, 0.0037 |

| f, with F | red 10.0-10.5 | 10.5-11.0 | 11.0-11.5 | all red | all red n = 2.5 | all red n = 6 |
|---|---|---|---|---|---|---|
| measured | 0.202 +- 0.039 | 0.110 +- 0.022 | 0.163 +- 0.022 | 0.146 +- 0.015 | | |
| m = 3 canonical | 0.0074 | 0.0160 | 0.0348 | 0.0229 | 0.0174 | 0.0270 |
| m = 3 alt | 0.0080 | 0.0172 | 0.0372 | 0.0246 | 0.0187 | 0.0290 |
| m = 4 canonical | 0.0068 | 0.0146 | 0.0318 | 0.0210 | 0.0159 | 0.0246 |
| m = 4 alt | 0.0073 | 0.0157 | 0.0339 | 0.0225 | 0.0170 | 0.0264 |

## Checks

- m = 0 is the gauss window: e + u e'/2 equals H - 1 of that window to all printed digits; test galaxy 0.173, 0.129, 0.079, 0.035 (HFL2: 0.174, 0.129, 0.080, 0.035). PASS
- Compact round galaxy (half-light radius 0.003 r_M) follows the point-mass law within 0.1 per cent, 0.4 to 75 r_M, for m = 3 (0.2 for m = 4). PASS
- e = 1, m = 0 (Newton) returns the galaxy's own shape signal within 0.2 per cent to 10 half-light radii and 0.8 at 30; 0.03 on the fine grid. PASS
- Grid halved (m = 3): the extra shape signal moves by -0.3 to +1.4 per cent, A/DS by at most 0.0001. PASS
- Multipoles to 8 or to 12: no change in the printed digits, so no runaway for the test galaxy. PASS
- Full and linear answers meet for a nearly round galaxy (q = 0.98: 0.997 to 0.999). PASS

## Method

Phi = -2 pi G Int ds G_s * [P1 + Lap P2], P1 = a(2 e w + u e' w - c e w'), P2 = -(s/3) a e w', a = rho_s. The Laplacians needed for the density are put on the Gaussian, so nothing is differentiated numerically.
e(u) comes from a Mellin transform: a power u^-p pulls as T(p) x^(2p-2), T by quadrature. Weak end for m = 3: e = 1.721 u^-1/2 - 4.071 + 5.168 u^1/2.
P1 and P2 are set to zero where the density is below 1e-250, and c is capped at 1.
Lens averages: linear l = 2 response on 24 values of G M/(Rc^2 a0) from 0.001 to 30000 and 60 radii, cubic interpolation in both logs.
The step beyond linear comes from full runs at q = 0.9, 0.68, 0.4 and three sizes (mean factors 0.99, 0.95, 0.81), linear in ellipticity between them, extrapolated to 0.66 at the flattest shapes.

## Uncertain, and criticism

1. The factor beyond linear is averaged over size and radius (at q = 0.4 it runs from 0.76 to 0.86) and taken at F = 1.
2. Likely reason for the roundness (not separately tested): the weight goes to windows centred on the galaxy, where a flattened body enters only at second order in size/distance. The strong flattening of the sharp balls came from windows whose edge crosses the galaxy.
3. On extended light the law is only tested through its Newton limit and m = 0; there is no known answer for m = 3 with a flattened body.
4. e(u) is fixed by inverting T(p). A zero of T could add free pieces; T has none at the nine real p checked between 0.5 and 0.97. I did not search complex p.
5. The galaxy is alone. The shortfall says the galaxy's own light does not make the measured shape; neighbours are not covered.
6. No frozen word is given: only one bracket was asked for.

Scripts: w_peak.py, w_ptest.py, w_ptab.py; numbers in out/.
