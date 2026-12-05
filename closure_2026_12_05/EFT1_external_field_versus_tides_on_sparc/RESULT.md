# EFT1 RESULT: outer SPARC curves against the uniform external field and a tidal proxy: NO POWER on the primary test, both footings

2026-12-05. **POST HOC, information only: this lane changes no row word and no gate word, adopts nothing, and adopts no
reading of the frame question.** kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 9.3603e-11, alt
1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

The proposal worked here asked whether outer curves of undisturbed discs fall below the isolated prediction with the
uniform external field (M / D^2), separately from tidal strength (M / D^3). Its own words for outcomes are not used.

Files: `INVENTORY.md`, `FROZEN_CRITERIA.md` (committed alone), `DEPARTURES.md` (D1-D4, each committed alone before use),
`eft1_env.py`, `eft1_inventory.py`, `eft1.py`, outputs `eft1_inventory.out`, `eft1_ka.out`, `eft1_forecast.out/json`,
`eft1_data.out/json`, `NEEDS.md`.

## 1. What is on disk (INVENTORY.md)

- **Uniform field:** Chae et al. 2021 Table 3, log e_N for 109 SPARC galaxies. A Newtonian field of baryons; no LCDM
  halo machinery, simulation or reconstruction is described for it; its cluster masses are MOND dynamical masses (tagged).
  Its spread (sd 0.185 dex) is below its own median quoted error (0.288 dex).
- **Local field and tides (PROXY):** built here from the Kourkchi-Tully 2017 group catalogue already on disk:
  U_kt (vector sum of G M / d^2) and T_kt (sum of G M / d^3), group points of baryons (logMK / 6.41), for 137 galaxies.
  U_chae and U_kt agree at Spearman +0.19 only; U_kt and T_kt are nearly the same regressor (+0.90 Pearson, VIF 8).
- **Disturbance:** SPARC's quality flag, inclination, and per-side curves for 31 galaxies. No published disturbance
  classification, no galaxy-level neighbour catalogue.

## 2. The predictions (frozen before the data; FROZEN_CRITERIA section 1)

- **P1, bare law + external field** [PREDICTION]: the record's algebraic angle-averaged prescription (U320 / FRD1), Chae's
  e_N as the kernel's Newtonian field (the actual-field reading returns it unchanged for a baryon source). Predicted outer
  deficit for Chae's fields: **mean -0.002 dex, sd 0.006 dex, largest -0.035 dex**; predicted slope b_pred **-0.008 to
  -0.010 per dex of log e_N** (both footings). Read as an actual acceleration instead, the predicted slope is -0.0000.
  With the local proxy's fields (members at projected host distances, an upper bound) the deficits reach -0.33 dex and
  b_pred is -0.051 to -0.054.
- **P2, form B** [PREDICTION, reading-dependent; the adopted theory does not choose]: no external-field effect.
  **REST**: zero deficit for every galaxy, slope 0. **SWEEP** (FCG1's L-ACT primary cell): 10 (sample A) / 15 (sample K)
  members Newtonian beyond R_A, every other galaxy unchanged; projected on the field slope this is **+0.09 (A) and
  -0.27 to -0.29 (K) per dex**.
- **P3, strong equivalence** [BY DEFINITION]: slope 0 against the uniform field at fixed tides; the tidal coefficient free.

## 3. Forecast before data (`eft1_forecast.out`, committed 7b6043d756)

| sample (N full / undisturbed) | b_pred | sd of the no-effect slope | separation abs(S) | direct comparison S | tide plant S_T |
|---|---|---|---|---|---|
| A: Chae e_N + T_kt (82 / 73) | -0.009 / -0.010 | 0.116 / 0.097 | **0.08 / 0.10** | 0.39-0.48 | 0.34-0.41 |
| C: Chae e_N only (102 / 88) | -0.008 | 0.088 / 0.074 | 0.09 / 0.10 | 0.29-0.41 | n/a |
| K: local proxy U_kt + T_kt (130 / 115) | -0.051 / -0.054 | 0.059 / 0.054 | 0.87-1.01 | **3.66-4.61** | 1.03-1.17 |

(Canonical and alt agree to the third decimal; ranges cover both.)

- **Every slope test is under 2 sigma: NO POWER, frozen before the data.** The only test with power is the direct
  observed-against-predicted-deficit comparison on the local proxy (sample K).
- **Dilution by the field's own uncertainty:** if Chae's quoted errors were independent between galaxies, the table's
  reliability would be about 0 and any expected slope would be diluted to about 0. If noclu were the truth (fields 8x
  smaller), the planted slope falls to -0.000 (F3). Part of the error is surely shared between galaxies; the table does not
  say how much.
- **Tides:** in sample A, U and T separate (corr +0.09-0.12, VIF 1.3), but a tidal signal as strong per sd as P1's is not
  detectable (S_T about 0.4): PROXY TOO WEAK. In sample K they barely separate (VIF 8). By construction the planted pure-tide
  signal does not leak into b when the proxy is in the design (an exact identity of least squares); the real leak is the
  difference between the true tides and the proxy, which this lane cannot measure.
- Known answers: K0 (grader reproduces LCT1 exactly), K1, K2, K3 (an OLS identity after D4), K4 PASS.

## 4. The data (`eft1_data.out`, committed 290f55649c; one run)

Slope b of the outer residual (A0, outermost third, Upsilon 0.50 / 0.70) on log e_N, per dex, bootstrap sd, permutation p:

| sample | canonical | alt | word |
|---|---|---|---|
| **A full (PRIMARY)** | **-0.126 +- 0.142** (p 0.27) | -0.125 +- 0.142 (p 0.27) | **NO POWER / NO POWER** |
| **A undisturbed (PRIMARY)** | **-0.138 +- 0.131** (p 0.15) | -0.138 +- 0.131 (p 0.15) | **NO POWER / NO POWER** |
| C full | -0.041 +- 0.085 | -0.041 +- 0.085 | NO POWER / NO POWER |
| C undisturbed | -0.079 +- 0.078 | -0.079 +- 0.078 | NO POWER / NO POWER |
| K full | +0.073 +- 0.058 (p 0.23) | +0.073 +- 0.058 | NO POWER / NO POWER |
| K undisturbed | +0.120 +- 0.047 (p 0.021) | +0.120 +- 0.047 | NO POWER / NO POWER |

**Tidal proxy:** PROXY TOO WEAK in every sample and footing. Data numbers: A c_T +0.000 +- 0.016 (full), -0.008 +- 0.014
(undisturbed); K -0.041 +- 0.032 (full), -0.068 +- 0.025 (undisturbed).

**Observed against predicted deficit** (slope s of the outer residual on P1's per-galaxy deficit; 1 under P1, the forecast's
no-effect line under P3 and form B REST):

| sample | canonical | alt | word |
|---|---|---|---|
| A full / undisturbed | +2.84 +- 3.94 / +3.24 +- 4.09 (no-effect +2.03 / +1.92) | +3.06 +- 3.95 / +3.44 +- 4.15 | NO POWER |
| C full / undisturbed | +3.26 +- 3.66 / +3.48 +- 3.25 | +3.47 +- 3.70 / +3.67 +- 3.29 | NO POWER |
| **K full** | **+0.05 +- 0.47** (no-effect +0.01; bare law +1.01; 2.06 sd below the bare law) | +0.05 +- 0.46 | **NO UNIFORM-FIELD SLOPE / NO UNIFORM-FIELD SLOPE** |
| K undisturbed | +0.13 +- 0.58 (1.58 sd below) | +0.12 +- 0.57 | NO POWER / NO POWER |

The data's bootstrap error on s in sample K (0.47) is wider than the forecast's no-effect spread (0.27), so the realized
separation (2.06 sd) is smaller than forecast (3.7). Five group members (UGC07089, UGC08550, NGC5985, UGC06923, KK98-251)
carry 96 % of sample K's predicted signal, all at projected host distances (upper bounds on their fields).

**Sensitivities (no word):** rank version A -0.235 +- 0.131 (full), -0.344 +- 0.146 (undisturbed), in sd units; E0 residual
(form B's isolated field) within 0.006 of A0 everywhere; EB (FIT, best Upsilon) -0.036 to -0.050 in A; outer points below
0.1 a0: A -0.053 +- 0.167 (N 55) / -0.067 +- 0.151 (N 48); noclu in place of maxclu -0.138 +- 0.145.

**Against form B SWEEP's projections** (information, no frozen word): sample A observed -0.126 +- 0.142 vs +0.09 (1.5 sd);
sample K +0.073 +- 0.058 vs -0.27 (5.8 sd canonical, 6.2 alt) and +0.120 +- 0.047 vs -0.27 / -0.29 (8.3 sd canonical, 8.7 alt).
This is FCG1's member result (+0.003 +- 0.018 dex against -0.14) seen through a different regressor, not a new one.

## 5. What the words mean (as frozen in section 7 of the criteria)

- **P1, the bare law.** On Chae's fields the test cannot see the bare law's external-field effect at all: the predicted
  effect on outer SPARC points is 0.002 dex on average, about 1/20 of the data's error. **NO POWER is the answer, not a
  null.** On the local proxy, where members' host fields are larger, the observed outer residuals do not follow the
  predicted deficits (s = 0.05 +- 0.47 against 1; 2.06 sd, full sample only, undisturbed 1.58 sd). That cuts against the
  bare law's external-field effect at the proxy's amplitude, weakly: five members carry the signal and their fields are
  upper bounds.
- **P2, form B, REST:** consistent everywhere (it predicts no deficit). **SWEEP:** its projected slope in sample K sits
  5.8-8.7 sd from the observed slope; this repeats FCG1 / FCG2 / XF2's finding that SPARC members show no loss of boost.
  The adopted theory does not choose between the readings and this lane does not choose.
- **P3, strong equivalence:** consistent on every primary word (it predicts zero slope; NO POWER tells nothing against it,
  and the K direct comparison's NO UNIFORM-FIELD SLOPE is what it predicts). The tidal coefficient is free under P3 and the
  proxy is too weak to say anything about it.

## 6. What cuts against each side, at equal strength

**Against the framework's side:**
- The bare law: sample K's direct comparison, 2.06 sd below the predicted deficits (full sample; not on the undisturbed
  sample). Weak (five galaxies, projected distances), but it is the only test here with power, and it points the same way as
  CFG393 (members +0.03 dex) and FCG1 (+0.003 +- 0.018).
- Form B under SWEEP: 5.8-8.7 sd in sample K (the known FCG1 result).
- In sample K undisturbed, the slope on the local field is positive, +0.120 +- 0.047 (2.5 sd), the sign opposite to P1.
  The frozen word is NO POWER (P1's predicted slope is too small for the test); with VIF 8 its partner, the tidal
  coefficient, is -0.068 +- 0.025, the classic split of two collinear regressors. Taken at face value it cuts against P1 and
  against P3 equally (P3 predicts zero at fixed tides).

**Against the strong-equivalence side:**
- No frozen word. The rank version in the primary sample reads -0.34 +- 0.15 sd per sd (undisturbed, 2.4 sd), in the
  external-field direction. It has no word, and its size is far larger than P1 can produce: P1's deficits have sd 0.006 dex
  against an outer-residual sd near 0.1 dex, so even a perfect P1 signal gives a rank coefficient of order 0.05. If real it
  is not the bare law's external-field effect at the predicted amount, and under P3 a leak from tides the proxy misses can
  produce it. It is information only.
- The same sample K undisturbed slope listed above (+0.120 +- 0.047 at fixed T_kt) is 2.5 sd from P3's zero.

Neither side is cut by any primary word. Before and after this lane, outer SPARC curves do not separate an
acceleration law's external-field effect from a model that obeys the strong equivalence principle, because the
environmental fields of SPARC galaxies are one to two orders of magnitude below the internal fields their curves reach.

## 7. Relation to earlier lanes

- W4-15 (decline slope against e_N, rho -0.25, opposite sign): this lane's outer level against e_N is negative in sample A
  (the external-field direction) but within 1 sd of zero and of P1; the two statistics differ (slope of a0 with radius vs
  outer level) and neither has power for P1's amplitude.
- LCT1 Part B and CFG393 (satellites vs field): consistent; members sit on the law.

## 8. Departures (DEPARTURES.md)

- **D1:** U and T permuted together (keeps the U-T overlap). Before any run.
- **D2:** K1's field-dominated line corrected to the prescription's own limit nu(e)(1 + L/3); the first run returned exactly
  L/3 = -0.0258. Code unchanged.
- **D3:** the within-tertile permutation null was not centred (K2 failed in the first forecast, Z mean up to +0.043); free
  joint permutation; K3 / K4 on paired differences; words measured from the forecast's no-effect line.
- **D4:** K3 compared a permuted-design mean with the real-design slope; b_BL = no-effect mean + b_pred(real design),
  S = |b_pred| / sd(Z); K3 became the least-squares identity. Under the D3 rule sample K's separation would have read
  1.6-1.8 instead of 0.87-1.01; both are under 2, so no word moved.
- Seen numbers before each departure are listed in the file. No data slope was formed before D4.

## 9. Compute

Each run under 35 s, one process, `nice -n 17`, well under 1 GB resident. Free memory read 42-44 % before the known
answers and the first forecasts; it read **19 % just before the data run** (another process holding memory); the run was a
30-second numpy job, not heavy compute, and was started anyway; this is recorded here. Free disk above the 154 GB floor
throughout (159.3 GB at the start, 157.7 GB at the end). work/ empty.

## 10. Needs

See NEEDS.md: a galaxy-level neighbour catalogue (2M++-type) for a real M / d^3 sum; an independent uniform-field estimate
(with direction) to measure the e_N error; better neighbour and member distances; a published disturbance classification;
and, the real lever, rotation curves reaching internal fields near e_N. No fetch was made.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
