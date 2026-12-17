# GQS1 CLOSURE ATTEMPT — what the 15σ group-quiescence excess could be (2026-12-17)

Information only. Not a lane; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED; footings never pooled. Diagnostics on the DESI DR1 BGS group catalogue (same file,
sha256 `fa209a…368b`) in the member-based QW18 recipe; canonical a0 = 9.3603e-11.

## What stands (record, QW18–QW31, GQS1 Zenodo 25266423)

- sigma_law^4 = (4/81) G M_ap a0 (deep-MOND virial, Milgrom 1994); M_ap = sum WEIGHT x 10^LOGMSTAR.
- mean residual r = log10(sigma) - log10(sigma_law): **+0.238 dex** canonical / +0.217 alt
  (QW18 K3; x8.9 in sigma^4). r rises with log M_b (+0.19).
- s_q (satellite quiescent fraction) slope: +0.0543 dex/SD in the full Model E (z +14.63), half A
  +0.0494 (z 9.81) / half B +0.0607 (z 11.10), z_diff -1.52; no column-based absorber (QW30);
  linear shape adequate (QW31); survives aperture, structure, environment, phase-space, velocity
  bias (QW23–QW28).

## Diagnostic 1 — the catalogue's WEIGHT column (new)

The DESI data model says WEIGHT is *"Internal detail of group finding. Related to how the
luminosity was weighted in abundance matching"* (Williams+26, 'w_cen' parameters) — not a
completeness weight. In the catalogue WEIGHT correlates with QUIESCENT (mean 0.951 quiescent vs
0.815 star-forming; corr 0.548). QW18's M_b = sum WEIGHT x M_* and QW21/QW24's f4/s_q are
WEIGHT-weighted, so this was a possible artefact channel.

Member-based re-measurement (13,226 groups, QW18 cuts; `gqs_weight_test.py`), same base OLS
(lM, lM^2, N, log N, z(s_q)):

| masses / s_q weighting | coefficient on z(s_q) | z |
|---|---|---|
| WEIGHT x M_*, WEIGHT-weighted s_q (as record) | +0.0619 | +38.6 |
| WEIGHT x M_*, unweighted s_q | +0.0597 | +37.4 |
| unweighted M_*, WEIGHT-weighted s_q | +0.0631 | +39.7 |
| unweighted M_*, unweighted s_q | +0.0610 | +38.6 |

Mean r: 0.276 (weighted) vs 0.268 (unweighted). **WEIGHT is not the source of either the offset
or the slope** — dead end recorded.

## Diagnostic 2 — deepness and the transition (new)

y = G M_b/(r_rms^2 a0) percentiles in the cut: 1% 0.0005, 50% **0.0025**, 99% 0.016 (max 0.459).
The sample is genuinely deep (median 0.25% of a0): the (4/81) limit is legitimate.

- r falls with y: y-bin means 0.367 -> 0.306 -> 0.264 -> 0.238 -> 0.205 (five bins), slope z -8.7
  in the base regression — a transition/acceleration term exists but is small.
- It does NOT absorb s_q: base + z(s_q) + y gives z(s_q) +0.0602 (z +37.3); + y + y^2 +0.0594
  (z +36.7); + lrr + lrr^2 gives +0.0550 (z +33.9) (lrr = log r_rms, the group size).
- z(s_q) ~ covariates: R^2 0.161; its own strongest correlate is richness (log N, z -14.9).

## What is going on — the two pieces

1. **The mean offset (+0.238 dex, x8.9 in sigma^4) is almost exactly the hot gas.** QW20's
   X-ray-matched subsample (eRASS1 MGAS500, 235 groups) has median M_gas/M_* = 5.85 -> total
   baryons 6.85 x stars -> sigma^4 x 6.85 -> sigma x 1.617 -> 0.208 dex; leaves +0.030 dex. The
   stars-only M_b simply misses the intragroup gas. (Consistent with the record's D8 reading:
   "stars only, as catalogued".)
2. **The s_q slope is the real anomaly.** It is not the WEIGHT channel, not the size r_rms, not
   the acceleration y, not aperture/structure/environment/phase-space/velocity bias. QW20's gas
   test (on the 235 matched groups, F4 not s_q) says the measured hot gas does not absorb it
   (s_* +0.0612 -> s_*+gas +0.0645).

## What would close it

- (a) **gas-ratio vs s_q on a real gas sample**: is M_gas/M_* a function of s_q? If yes the slope
  is baryons (reading ii); if no it is the second argument (reading i). QW20's 235 groups were
  not tested for that correlation and used F4.
- (b) an **independent group catalogue** (SDSS/GAMA) replication of the s_q slope; not on disk.
- (c) a derivation of the one-parameter form sigma^4 = (4/81) G M_ap a0 x 10^(4 beta z(s_q))
  from the B2 kernel fork (one mu(u, s), s environment-carried).

## Diagnostic 3 — the hot gas vs s_q (new, 235 eRASS1-matched groups)

`gqs_gas_test*.py` (member-based sample, QW20's eRASS1 MGAS500 match: 255 matched, 238 finite,
235 after the stars+gas regime cut; median M_gas/M_star = 5.85 with QW18's Mb_all = sum WEIGHT x
M_star over all group rows — reproduces QW20's 5.85).

| item | value |
|---|---|
| log10(M_gas/M_star) vs z(s_q) (ctrl log M) | **+0.343 dex/SD, z +6.39; corr 0.382** |
| r (stars only, ctrl M_star) ~ z(s_q) | **+0.0506, z +3.56** |
| r (stars+gas, ctrl M_star) ~ z(s_q) | **-0.0055, z -0.35** (gone) |
| r (stars only, ctrl M_star) ~ F4_all | +0.0596, z +4.70 (QW18 F4) |
| r (stars+gas, ctrl M_star) ~ F4_all | +0.0030, z +0.21 (gone) |
| r (stars+gas, ctrl M_total) ~ F4_all | +0.0633, z +4.96 (QW20's spec) |
| mean r: stars / stars+gas | 0.391 / 0.185 |

**The gas-to-stars ratio is a strong function of s_q, and at fixed STELLAR mass the s_q slope
vanishes once the measured hot gas is added to the baryon mass.** QW20's GAS-DOES-NOT-ABSORB
compared r(stars)~Mb with r(stars+gas)~M_total — switching the control mass with the response;
the fixed-stellar-mass comparison (the note's own question) is the one that absorbs.

Consistency: d log10(M_tot)/dz = (5.85/6.85) x 0.343 = 0.293 -> r slope 0.293/4 = **0.073** dex
predicted vs 0.0506 (s_q) / 0.0596 (F4) measured on the 235 X-ray groups — same order (gas
measurement noise, selection). This reading needs no second argument: sigma^4 = (4/81) G M_b a0
with M_b = stars + hot gas, where the gas fraction tracks satellite quiescence.

Caveats: only the 235 X-ray-detected groups have gas; the other ~9,600 have none measured; the
residual slope when conditioning on M_total (a collider, since M_total contains the s_q signal)
is +0.04-0.06 (z 2.7-5.0) — spec-dependent, not a second argument yet.
