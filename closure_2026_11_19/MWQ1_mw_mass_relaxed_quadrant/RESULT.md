# MWQ1 RESULT: the framework's Milky Way + LMC line against the relaxed-quadrant mass inside 60 kpc

2026-11-19. TEST lane. Adopts nothing, relabels nothing (MWM1, RAW1, LMC1, RFX1, RRL2, EFC1 keep their labels),
does not edit the scorecard, registers nothing. Criteria `FROZEN_CRITERIA.md` (sha256 cded8d1e..., written 15:50 UTC
before Section V.4 of the paper was read and before any number of this lane was computed). One graded run
(`mwq1.out`, `mwq1_results.json`); a second run reproduced `mwq1.out` byte for byte. No amendment. Not committed,
not pushed. Not blind: the abstract value (7.5 +3.0 / -2.2e11) was known when the criteria were written.

Data: Beraldo e Silva et al., arXiv:2611.21732, Table 1. The graded row is octants 7 and 8 (l > 0, b > 0), Sgr
excluded, 44 BHB stars at 50-60 kpc, M_vr(<60 kpc) = 7.49 +2.97 / -2.25e11 Msun at alpha = 0.5 (the abstract value)
and 7.58 +2.90 / -2.17 at alpha = 1. **It is the TOTAL Galactocentric mass inside 60 kpc, MW plus whatever part of the
LMC lies inside that sphere** (the N-body "true MW+LMC mass" is the enclosed mass of all particles about the MW
centre; the LMC at about 50 kpc is mostly inside). So the LMC was added to every model line.

## Words (FW census = primary case; standing a0 9.3603e-11 / 1.1312e-10; framework LMC = its baryons 3.2e9 before nu)

| case | canonical | alt |
|---|---|---|
| **FW census + LMC** | **PASSES** (z -1.41) | **PASSES** (z -1.17) |
| FW rc + LMC (reported beside it) | PASSES (z -1.10) | PASSES (z -0.98) |
| Newton twin (baryons + LMC baryons, 0.70e11) | STILL FAILS [60 LOW], z -6.4 | (same) |
| LCDM reference (McMillan 2017 NFW + baryons + LMC 1-2e11) | PASSES, z -0.29 to -0.39 (6.46-6.70e11) | (same) |

- No NO VERDICT trigger fires. The as-published alpha 0.5 and alpha 1 values give PASS on every case. The paper offers
  no other quadrant as an equally valid MW + LMC estimate: it calls all-octants "with caution", and octants 5 and 6
  biased low. As a report only, 7&8 with Sgr included (6.84) and all-octants (5.83) also pass.
- No FRAGILE trigger fires. Every bracket keeps PASS: LMC as a linear add of M_eff 1.6 / 2.5 / 4e10, LMC baryons
  x 0.75 / 1.25, hot gas, alpha_FW at 60 kpc, and the other K route. The z range is -1.25 to -1.43 (canonical) and
  -1.03 to -1.19 (alt).
- **Power.** At this precision a line is LOW only below 3.61e11 and HIGH only above 14.6e11. So the gate rejects
  Newton by about 1 dex, and it cannot separate the framework (4.46 / 4.87) from LCDM (6.5-6.7). Both PASS. The data
  sit above both lines, and above the framework by about 0.2 dex.
- A PASS is a HIT for the framework, not a pass of the theory. It awaits an independent re-grade.

## The numbers (1e11 Msun, r = 60 kpc)

| model | M(<60) | own alpha (50-60) | data at own alpha | s_D / s_M (dex) | z |
|---|---|---|---|---|---|
| FW census canonical, MW only | 4.353 | | | | |
| FW census canonical + LMC (L-B) | 4.464 | 0.015 | 7.430 | 0.155 / 0.024 | -1.41 |
| FW census alt + LMC | 4.871 | 0.007 | 7.429 | 0.155 / 0.024 | -1.17 |
| Newton + LMC baryons | 0.697 | 0.86 | 7.518 | | -6.41 |
| LCDM, LMC 1.5e11 (0.71 inside 60) | 6.605 | -0.01 | 7.426 | 0.155 / 0 | -0.33 |

The framework's LMC adds 0.11 (canonical) / 0.12 (alt) inside 60 kpc. That is 3.2e9 of baryons, 98.7 per cent of them
inside the sphere, taken through the kernel. The LCDM LMC adds 0.56-0.80.

## The alpha question (raw vs framework-native)

M_vr needs an assumed total-mass slope alpha, and the paper uses 1 (the outer-NFW slope) or 0.5. The framework's own
slope at 50-60 kpc is alpha = 0.01-0.04, a nearly flat curve. The data were re-derived at each model's own alpha:
M x (alpha + gamma - 2 beta) / (0.5 + gamma - 2 beta) x K, with gamma 5.69 and beta -0.76 as published for the
44 stars. The prefactor falls, but K rises (the r^alpha weighting), and the two nearly cancel. At alpha_FW the data
become 7.43, 0.8 per cent below 7.49.

**The hand estimate in the criteria was wrong here.** It expected a 10-15 per cent drop, because it ignored K.
The same formula reproduces the paper's own alpha 1 to 0.5 ratio: 0.9855 (route b) or 0.9952 (route a, stars) against
the published 0.9881. The alpha assumption does not matter for this number.

## Re-run on the public VAC (sec. 9; check only, never graded)

| step | this lane | paper |
|---|---|---|
| main / bright / RVS_WARN 0 / proper motions | 4,161 stars | 4,161 |
| 50-60 kpc | 245 | 245 |
| l > 0, b > 0 | 53 | 53 (Sgr included) |
| M_vr, alpha 0.5, published gamma and beta, 7&8 Sgr included | 6.99 | 6.84 [4.97, 9.06]: REPRODUCED |
| M_vr, all octants, Sgr included | 5.69 | 5.83: REPRODUCED |

The Sgr-excluded 44-star set was not rebuilt, because the Hernitschek distance tracks are not on disk. gamma and beta
were taken from the paper, not re-derived. The 53 stars served as the proxy for K route (a).

## MWM1's "canonical sits low" tension: NOT RESOLVED (NO POWER)

MWM1 has the census canonical line at 4.35 against DESI DR2 NIMBLE 5.33 at 60 kpc (z -1.46). Removing the
framework's LMC (0.11) from the new number leaves an implied MW-only mass of 7.32. That is 0.14 dex ABOVE DESI DR2's
5.33, at 0.88 sigma (sigma 0.157 dex; with an LCDM LMC removed, 6.72, +0.64 sigma). Under the frozen rule that is
NO POWER. The lean goes the wrong way: the new number does not lower the outer mass toward the line, and if anything
it sits higher. The canonical pull here (-1.41) matches MWM1's at the same radius (-1.46), on a datum with about 2.5
times MWM1's error.

## Known answers, twins, mutations

All pass:
- KA0: paper sha256.
- KA1: MWM1's line reproduced (4.3534 / 4.7510, Newton 0.6657).
- KA2: SI M = g r^2 / G to 1e-9; 7.49e11 inside 60 kpc is v_c = 231.7 km/s.
- KA3: NFW analytic vs numeric to 1e-4.
- KA4: Monte Carlo fractions.
- KA5: M_vr recovers a synthetic power-law mass to -0.4 per cent.

TW0 passes on both footings. MU1 (framework x 0.5) bites: LOW, z -3.3 / -3.1. MU2 (data x 3) bites: LOW. The Newton
twin is LOW, so the gate has power against "no extra mass", but not against LCDM.

## Limits

- One radius, one 44-star bin. The error (+0.15 / -0.15 dex) is about 2.5 times MWM1's sigma at 60 kpc.
- The estimator was calibrated on N-body MW dark-matter tracers in an LCDM-type halo. Whether the relaxed-quadrant
  logic holds for the framework's LMC, which is about 7 times lighter in effective mass and has no particle halo, was
  not tested. Section VI of the paper also notes that its estimates assume a smooth halo.
- The framework's LMC enters as baryons through the kernel (the monopole reading). The linear M_eff add is the
  bracket. Neither is a two-body field solution.
- The LCDM reference is one halo (McMillan 2017) and is not fitted. It shows separability, not LCDM's own verdict.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
