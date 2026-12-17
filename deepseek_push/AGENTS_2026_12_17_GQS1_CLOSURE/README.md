# GQS1 CLOSURE ATTEMPT — what the 15σ group-quiescence excess could be (2026-12-17)

Information only. Not a lane; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED; footings never pooled. Diagnostics on the DESI DR1 BGS group catalogue (same file,
sha256 `fa209a…368b`) in the member-based QW18 recipe; canonical a0 = 9.3603e-11.

> **Correction, 2026-12-17 (audit DGA1).** Item 1 under "What is going on" (the mean offset is
> the hot gas, +0.030 dex left) **does not hold**; the slope's size and Diagnostic 3's reading
> also carry new limits. See "Correction, 2026-12-17" at the end. The text above it is left as
> written.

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

1. *[Does not hold; see "Correction, 2026-12-17" at the end.]*
   **The mean offset (+0.238 dex, x8.9 in sigma^4) is almost exactly the hot gas.** QW20's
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

## Correction, 2026-12-17 (from the audit DGA1)

Source: `closure_2026_12_17/DGA1_desi_groups_assumption_audit/` (REPORT.md; `dga1_results.out`
for the graded tests, `dga1_addendum.out` for the post hoc items P1 to P3). DGA1 rebuilt the
measurement from the raw catalogue with its own code and reproduces this note's inputs: 13,226
groups, mean stars-only r +0.239 canonical / +0.218 alt, median M_gas/M_b 6.03 on 247 matched
groups (here 5.85 on 235). Information only; adopts nothing; changes no gate word.

**1. Item 1 does not hold: the mean offset is not explained by the measured hot gas.**

The +0.208 dex gas correction and the +0.238 dex offset belong to different populations. The gas
ratio is the median of the X-ray-matched groups; the offset is the mean of all 13,226.

| | X-ray matched (about 2 %) | not matched |
|---|---|---|
| median members | 26 | 7 |
| median sigma (km/s) | 437 | 227 |
| median log10 M_b | 12.12 | 11.63 |
| mean stars-only r (canonical) | **+0.396** | +0.236 |

- With each matched group's own gas in the law, the median residual is **+0.201 [+0.178, +0.216]**
  canonical, +0.181 [+0.157, +0.195] alt. In the deep formula that is a factor 6.4 (canonical) or
  5.3 (alt) in mass still missing.
- This note's own Diagnostic 3 already shows it: its last row is mean r 0.391 with stars and
  0.185 with stars and gas. Subtracting 0.208 from the matched groups' own 0.391 leaves 0.18, not
  0.03.
- It is not a regime artefact: with the gas counted, the median acceleration of the matched
  groups is 0.025 a0 and 99 % stay below 0.5 a0.
- The matched groups are not typical of the rest: against five twins each of the same stellar
  mass, richness and redshift they sit +0.066 +- 0.009 dex higher. For the other 98 % no gas is
  measured, so their offset is neither explained nor excluded by gas.
- In DGA1's fixed-window basis (211 matched): twins difference +0.144 +- 0.014, median residual
  with gas +0.276 [+0.251, +0.287].

Corrected statement: in the only groups where hot gas is measured, stars plus that gas leave the
law about 0.2 dex short in sigma on both footings.

**2. The s_q slope: it stands, but its size is a range.**

DGA1 reproduces the slope (Model S +0.0576, z +25.5, n 9,854) and it survives volume limits,
redshift quartiles, fibre completeness, colour-defined quiescence, satellites chosen without
IS_SAT, and planted-null and flux-limit mocks. Two channels no earlier lane controlled, the 20 %
of targets without a spectrum and the finder's satellite flag, each take part of it. Stacked
(post hoc, not graded) the coefficient is +0.0246, z +11.1. Quote 0.025 to 0.058 dex per SD; the
+0.0543 above is the upper end.

**3. Diagnostic 3 (gas absorbs the slope at fixed stellar mass): open, not established.**

- Reproduced: the gas-to-star ratio rises with quiescence among the X-ray groups (Spearman +0.39
  with F4 in the finder basis, p 2e-10; +0.26 with s_q in the fixed-window basis).
- Basis-dependent: this note's regression (finder basis; controls mass and two richness counts,
  no redshift) gives +0.051 before the gas and -0.006 after. DGA1's own regression (fixed-window
  basis; controls mass, richness and redshift) gives no s_q slope on the matched groups before
  or after (+0.002 +- 0.015, then -0.015 +- 0.014). The two disagree before any gas is added. A
  sample of 211 to 247 of the richest groups cannot decide whether gas carries the slope in the
  other 98 %.
- The scripts here were re-run on 2026-12-17 after their data paths were made repo-relative; all
  stored outputs reproduce exactly, so the numbers of Diagnostics 1 to 3 are as computed. The
  correction concerns their reading, not their arithmetic.
- So "needs no second argument" is one reading, not a result. With point 1, a gas-only account
  would also have to explain why the matched groups stay 0.2 dex high with their gas counted.

Still untested: an independent group catalogue (item (b) above), orbit anisotropy, and
interlopers tied to quiescence.
