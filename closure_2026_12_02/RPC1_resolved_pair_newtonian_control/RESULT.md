# RPC1 result: DR4 resolved-pair Newtonian control

**Verdict (PRIMARY, as frozen in c8b246663e): PASS.** The 3,327 DR4 `nss_resolved_pair` close pairs used here have
internal gravity far above a0. On them, the registered v-tilde, mass rule and Kepler model give the right absolute
velocity scale to within the registered window of 0.95 to 1.05:

- thermal default: gamma_th = 1.070 +- 0.013
- flat bracket: gamma_fl = 0.955 +- 0.012

The Newtonian median lies between the two eccentricity models, as it should.

**Secondary (point estimate): UNDECIDED.** gamma_mix = 1.058 +- 0.019, with thermal share w = 0.91 +- 0.14. The
scale-free shape ratio is R = 2.095 +- 0.033, inside the model bracket [1.909, 2.110]. The point estimate sits just
above the 1.05 edge and about 3 sigma above 1. It is not more than 2 sigma outside the window, so by the frozen rule it
is UNDECIDED, not FAIL HIGH.

Form B's boost in this window is below 0.001 on both footings (canonical a0 = 9.36e-11, alt 1.13e-10; see
`rpc1_boost_bound.out`). Newton and form B therefore both predict gamma = 1 here, and this control cannot tell them
apart. It tests the method, not the law.

## Data and checks

- **Query.** One async query, as frozen, run with login access (DEPARTURES D1, owner's words "Yes, use login"). It
  started after the release chain's fetches had ended. 44,460 rows; file sha256 `cf239d76…3de14`. The FITS file is kept
  locally only (7.5 MB) and its hash is committed.
- **Rows by solution type.**

  | solution type | rows |
  |---|---|
  | Fixed | 20,041 |
  | Linear | 18,478 |
  | Acceleration | 611 |
  | Jerk | 93 |
  | DiverseAcceleration | 1,789 |
  | DiverseJerk | 3,448 |

- **Cut flow.** Full list in `rpc1_dr4_run.out`. Pairs left after the main cuts:

  | after the cut | pairs left |
  |---|---|
  | \|b\| > 15 | 7,596 |
  | G < 17 (both stars) | 5,839 |
  | jitter and efficiency | 5,206 |
  | no third source | 4,549 |
  | RV screen | 4,456 |
  | Diverse removed | 3,369 |
  | v-tilde error | **3,327** |

- **Fixed share.** 0.4 % of the selected pairs are Fixed solutions (limit 5 %).
- **Twin T1 re-run at N = 3,327: PASSES.**
  - With the true scale at 1.0, both labels read PASS.
  - A planted scale of 1.2 is detected: the secondary reads FAIL HIGH at 1.168 (thermal truth) and 1.215 (flat truth),
    and the primary is not PASS.

## Variants (information only, no weight on the label)

| variant | N | gamma_th | gamma_fl | primary | gamma_mix | secondary |
|---|---|---|---|---|---|---|
| V1 theta 0.4-1.0″ | 362 | 1.059 | 0.945 | PASS | 1.059 ± 0.054 | UNDECIDED |
| V2 Fixed excluded | 3315 | 1.072 | 0.956 | PASS | 1.055 ± 0.020 | UNDECIDED |
| V3 Linear only | 3196 | 1.069 | 0.954 | PASS | 1.056 ± 0.019 | UNDECIDED |
| V4a s 50-150 AU | 1614 | 1.051 | 0.938 | PASS | 1.038 ± 0.025 | PASS |
| V4b s 150-400 AU | 1713 | 1.076 | 0.960 | PASS | 1.074 ± 0.023 | UNDECIDED |
| V5 d < 50 pc | 415 | 1.074 | 0.959 | PASS | 1.074 ± 0.033 | UNDECIDED |
| V6 multiplicity screen off | 3660 | 1.073 | 0.958 | PASS | 1.073 ± 0.016 | UNDECIDED |
| V7 Diverse included | 4311 | 1.119 | 0.999 | PASS | 1.119 ± 0.015 | FAIL HIGH |

**y bins.** Shown separately on each footing, never pooled. From log y = 2.5 to 4.5, gamma_th runs 1.03 to 1.10 and
gamma_fl runs 0.92 to 0.98. There is no trend toward low y beyond the errors: on the alt footing the 2.5-3.0 bin is
1.072, the same as the 3.0-3.5 bin.

## Reading (by the rules said in advance, section 7)

1. **The PASS means** the absolute velocity scale of the registered method is right to 5 % for DR4 pairs where gravity
   is Newtonian. This is true across separation, distance, solution type and both footings' y bins. It does NOT
   validate the main sample's contamination handling at 2-30 kAU.
2. **The leaning-high point estimate** (1.058, about 3 sigma above 1) is the one thing to watch. It points the same way
   as the two known contamination signals:
   - V7: including the Diverse solutions, which are poorer fits, moves the point estimate to 1.119.
   - DR3 rehearsal: without a RUWE cut, gamma_mix was 1.126.

   In both cases, inflation from unresolved inner companions is the first candidate (section 7, FAIL HIGH item 1). The
   wider separations (V4b, 1.074) lean higher than the closer ones (V4a, 1.038; difference 1.2 sigma). That is the
   separation-dependent direction that, in the main test, could mimic a boost. It is not significant here.
3. **Nothing here changes a registered label of the main test.** It is a method note to sit beside the main test.
4. **Blind.** This lane read no gamma-hat or fit line from the release-day session.

## Departures

- **D1 (login access).** See `DEPARTURES.md`. The query, cuts and statistic are unchanged.
- **Fetch log.** Python DeprecationWarning lines that carried an absolute local path were removed from
  `rpc1_fetch_dr4.log`. No other change was made to the log.

kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. Rule 6 stays ADOPTED. Adopts nothing.
