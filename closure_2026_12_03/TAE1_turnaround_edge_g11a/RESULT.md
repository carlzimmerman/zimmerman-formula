# TAE1 result: G11a FAILS WITH ANY EDGE (canonical / alt), under departure D1

**The hard edge at turnaround is not what keeps KiDS short at 0.5-1.1 Mpc.**
- Removing the edge helps at 1.3-2.7 Mpc. Counting both sources on top of each other closes that range.
- No edge treatment brings 0.5-1.1 Mpc within reach.

**Record.**
- **Criteria:** `FROZEN_CRITERIA.md`, origin b45294a39c, committed alone first. The owner typed "test the hard edge at
  turnaround next" in this session.
- **Frozen word: NO VERDICT on both footings,** because check 4 failed as frozen.
- **Word under D1** (`DEPARTURES.md`): the check was ill-posed with an exclusion hole. It was arbitrated with a converged
  direct projection, and the projection error moves no group amplitude by more than 0.005 dex.
- **Files:** `tae1.py` -> `tae1.out` / `tae1.json` (log `run_tae1.txt`, 91 s); `tae1_check4.py` and `tae1_d1.py` for D1.
- **Second look:** an independent Opus review found D3-D5 (minor). No number changed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. No download. Adopts nothing.

## What was tested

On ISO1's G11a harness (isolated lenses, rule 6's layout, neighbours counted once), the edge sits in two places:
- the lens's own layout stops at r_ta;
- CRL1's correlated term (form B's own linear two-halo matter at P9's sigma8, Tinker bias PROVISIONAL) starts there.

Each lens in the stack was rebuilt with:
- **E(lambda):** the hard edge moved to lambda r_ta, for both pieces at once;
- **SOFT (primary):** no edge. At every radius, whichever is denser, the lens's own layout (continued past r_ta by its own
  NFW-shaped reference profile) or the correlated matter (Hayashi & White 2008). No free parameter;
- **SUM (ceiling):** both summed everywhere. This counts the matter twice.

## Readings, CENTRAL corner (log A = data over model; KRR1's pass rule)

| reading | G1M 0.5-1.1 Mpc | G3M 1.3-2.7 Mpc | chi^2 / 48 | word |
|---|---|---|---|---|
| H (CRL1 M, hard edge) | +0.194 (7.6 s) / +0.190 | +0.259 (6.2 s) / +0.259 | 214.7 / 211.3 | FAILS |
| E(0.5) | +0.206 / +0.203 | +0.164 / +0.162 | 177.0 / 172.9 | FAILS |
| E(1) | +0.196 / +0.192 | +0.264 / +0.264 | 206.2 / 202.8 | FAILS |
| E(1.5) | +0.189 / +0.186 | +0.368 / +0.368 | 225.9 / 222.6 | FAILS |
| E(3) | +0.187 / +0.184 | +0.250 / +0.249 | 210.5 / 207.4 | FAILS |
| E(5) | +0.186 / +0.183 | +0.255 / +0.254 | 201.4 / 198.1 | FAILS |
| **SOFT** | **+0.206 (8.2 s) / +0.203 (8.0 s)** | **+0.163 (4.5 s) / +0.162 (4.4 s)** | **176.6 / 172.6** | **FAILS** |
| SUM | +0.131 (5.7 s) / +0.128 (5.6 s) | +0.029 (0.9 s) / +0.029 (0.9 s) | 114.1 / 111.8 | FAILS |

Values are canonical / alt. E(0.75) and E(2) also fail; they are in `tae1.out`.

**Information, every one FAILS on both footings:**
- SOFT with bias x 1.2: G3M +0.111 / +0.110, G1M +0.210 / +0.206.
- SOFT in the favourable-like corner: G1M +0.152 / +0.148.
- SUM in the favourable-like corner: G1M +0.078 / +0.075 (3.4-3.6 sigma). G3M passes.

## What the numbers say

1. **Beyond turnaround, the correlated matter is everywhere denser than the lens's own continued profile.**
   - SOFT adds beyond r_ta exactly the linear two-halo mass: the ratio is 1.000 in every bin.
   - Inside r_ta, the correlated density already exceeds the layout from about half the turnaround radius outward. So
     SOFT is nearly the same as E(0.5). It adds 24-40 % of the lens's own share inside r_ta.
2. **That helps at 1.3-2.7 Mpc and hurts at 0.5-1.1 Mpc.**
   - Filling the outer half of r_ta with the flatter correlated density raises Sigma(R) there more than its mean inside
     R. So Delta Sigma at 0.5-1.1 Mpc drops (G1M +0.011 dex, the wrong way), while 1.3-2.7 Mpc gains (G3M -0.10 dex).
   - Moving the hard edge outward (lambda > 1) trades denser correlated matter for the thinner own tail and puts the
     hole on the 1.3-2.7 Mpc points. G3M gets worse.
3. **Even counting both sources everywhere does not reach 0.5-1.1 Mpc.**
   - SUM adds 64-86 % of the lens's own share inside r_ta on top of the layout. It closes G3M, but leaves G1M 0.13 dex
     (5.6-5.7 sigma) short.
   - No edge treatment of these two components passes.

## Reading with OSK1 and CRL1

**Three lanes now pin the shape.**
- **OSK1:** scaling the halo's own outskirts overshoots 0.15-0.45 Mpc.
- **CRL1:** smooth correlated matter beyond turnaround barely moves the ESD.
- **TAE1:**
  - At 1.3-2.7 Mpc, the shortfall is largely an edge effect. Correlated matter counted inside r_ta on top of the halo
    closes it.
  - At 0.5-1.1 Mpc, the shortfall is not an edge effect. It needs extra mass placed so that Delta Sigma rises at
    0.5-1.1 Mpc without rising at 0.15-0.45 Mpc.

**Untested levers that remain:**
- the bias proxy (x 1.2 does not reach G1M);
- the 0.5-1.1 Mpc measurement itself (its systematics are not examined here).

## Checks

| check | result |
|---|---|
| 1 KA-H | CRL1 M chi^2 reproduced exactly (rel 0) |
| 2 KA-off | ISO1 chi^2 to 4e-15 / 3e-15 (D2) |
| 3 continuation identity | 0 over 71 lens nodes |
| 4 two-halo second route | FAILED as frozen; arbitrated under D1 (no hole: 1.0 % per R against the converged projection) |
| 5 untruncated NFW vs Wright & Brainerd | 1.9e-4 |
| 6 T-bite | E(3) moves G3M by 0.014 / 0.015 dex |
| 7 noisy T-plant | amplitude 1.28 +- 0.40 / 1.28 +- 0.40 |

**Mass budget:** see `tae1.out`, per bin and reading.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
