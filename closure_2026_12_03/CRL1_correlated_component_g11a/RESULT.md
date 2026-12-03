# CRL1 result: G11a FAILS EVEN AT THE UPPER BOUND (canonical / alt)

Form B's own correlated matter does not close the KiDS gap beyond 0.5 Mpc. Neither does any fraction of it.

- **Criteria:** `FROZEN_CRITERIA.md`, 49eed76502, committed alone first.
- **Departures:** D1-D5 in `DEPARTURES.md`. All five were found by the independent review (an Opus subagent). The run
  was repeated with every repair, and no word changed.
- **Files:** `crl1.py` -> `crl1.out` / `crl1.json`, log `run_crl1.txt`. 46 s.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating
field component, never a particle. No download. Adopts nothing.

## What was added

On ISO1's current G11a harness (isolated lenses, rule 6's layout, neighbours counted once), the CENTRAL corner received:

    S = s_P9 (1 - f_cnt) a2

- **a2** is KRR1's two-halo term on form B's own linear spectrum (QX15's CMB fit), rescaled to P9's pinned sigma8 0.8271
  (s_P9 0.958). Its bias is KRR1's Tinker proxy per bin, 0.764 / 0.884 / 1.074 / 1.508, which is PROVISIONAL. Its
  exclusion sits at turnaround.
- **f_cnt** removes the part of the correlated mass the counted neighbours already carry: 0 / 0 / 0.02 / 0.06.

## The words

| | canonical | alt |
|---|---|---|
| ISO1 (S = 0): 0.5-1.1 / 1.3-2.7 Mpc log A, chi^2 | +0.185 (7.5 s) / +0.273 (6.4 s), 199.1 | +0.181 / +0.272, 195.8 |
| U (all of S): log A, chi^2 | +0.194 (7.6 s) / +0.254 (6.0 s), 216.2 | +0.191 / +0.254, 212.8 |
| M (primary): log A, chi^2 | +0.194 (7.6 s) / +0.259 (6.2 s), 214.7 | +0.190 / +0.259, 211.3 |
| fraction of S scanned 0-1 | none passes; best chi^2 198 | none passes; best chi^2 195 |
| **Word** | **G11a FAILS EVEN AT THE UPPER BOUND** | **G11a FAILS EVEN AT THE UPPER BOUND** |

Information, every one FAILS on both footings:
- unpinned sigma8;
- bias x 0.8 and x 1.2 (at 1.2, 1.3-2.7 Mpc is still +0.216, 5.1 sigma);
- the favourable ends with S added (0.5-1.1 Mpc is still +0.135 to +0.139).

## Why it cannot close the gap

1. **The two-halo term barely changes the ESD at these radii.**
   - The data are 0.18-0.27 dex above the model. Adding S moves 1.3-2.7 Mpc by at most 0.02 dex, and it moves
     0.5-1.1 Mpc the wrong way by 0.01 dex.
   - The wrong-way move comes from the exclusion hole. Rule 6 assigns everything inside turnaround to the lens's own
     layout, so the correlated term starts at r_ta, and its excess surface density is negative just inside that radius.
2. **There is plenty of correlated mass, and it is the wrong shape.**
   - Within 3 Mpc the two-halo mass is 1.6e13-1.0e14 Msun per lens, 10-16 times the lens's own share. All of it fits
     the budget.
   - But a nearly flat sheet of correlated matter adds almost nothing to Delta Sigma = Sigma-bar(<R) - Sigma(R).
   - The KiDS excess at 0.5-3 Mpc needs mass that is concentrated toward the lens, falling steeply with radius.
3. **The counted neighbours of isolated lenses show a deficit at small separation** (bins 1-2: M_a1 < 0). That is the
   isolation selection at work. It leaves no room for a neighbour-borne correction either.

## Mass budget (both footings alike to 3 digits)

| bin | own share M_b(1 + C) | M_a1 (neighbours, r_ex-R_h) | M_2h (cylinder) | f_cnt | counted (M) vs available |
|---|---|---|---|---|---|
| 1 | 1.01e12 | -2.43e12 (deficit) | 1.62e13 | 0 | 1.72e13 = 1.72e13 |
| 2 | 3.25e12 | -3.74e12 (deficit) | 5.24e13 | 0 | 5.56e13 = 5.56e13 |
| 3 | 5.55e12 | +1.50e12 | 7.37e13 | 0.020 | 7.92e13 = 7.92e13 |
| 4 | 8.76e12 | +5.97e12 | 1.02e14 | 0.059 | 1.105e14 = 1.105e14 |

U overcounts by the positive M_a1 only (bins 3-4). The primary reading M counts exactly what the background holds.

## Checks

- **KA-off:** S = 0 reproduces ISO1 exactly (199.1117588282 / 195.8266541520).
- **Hankel J2 second route for a2:** agrees to 0.7 %.
- **Cylinder integral on a doubled grid:** agrees to 2e-4 or better.
- **Twin T-plant, noisy** (D1): amplitude 0.877 +- 0.199 recovered within 3 sigma. The noiseless identity is also kept.
- **Twin T-bite:** halving r_ex moves 0.5-1.1 Mpc by 0.009 dex.

## Reading, with OSK1 (994bed817a)

Two lanes now agree on the shape:
- OSK1: more cold mass in each halo's own outskirts overshoots at 0.15-0.45 Mpc and overfills the budget.
- CRL1: smooth correlated matter outside turnaround is the wrong shape to show up in the ESD.

What the data want is excess mass at 0.5-3 Mpc that is concentrated toward the lens, beyond the reference shape. That
is what an extended halo running to several hundred kpc and beyond provides. In form B, that region is the reference
layout outside R_3 (not enough) and the correlated sea outside r_ta (wrong shape).

The live candidates, none tested here, are:
- the exclusion choice: turnaround as a hard edge;
- the bias proxy;
- the 1-3 Mpc measurement itself (its systematics are not examined here).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
