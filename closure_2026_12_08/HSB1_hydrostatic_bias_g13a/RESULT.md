# HSB1 RESULT (2026-12-08): G13a like for like at the measured hydrostatic bias reads CANNOT BE DECIDED WITH DATA IN HAND on both footings; form B's own G13a word stays FAILS

At the measured central (1 - b), LCDM also FAILS G13a: Z -1.93 / -2.10 on the record-only set, -2.05 / -2.21 on the
fetched set. The measured range (0.85 to 0.95) crosses LCDM's line at (1 - b) of about 0.934, so the like-for-like word
cannot be decided. It leans SHARED FAIL, not FORM B ONLY.

**What this is.** Information only. It changes no gate word and adopts nothing; gate words change only by Carl's dated
decision.
- The criteria are `HSB1_CRITERIA.md` (origin 5529ae08db, committed alone).
- Addendum `ADDENDUM_A1_CRITERIA.md` (origin aaf4e2f1af, committed alone) holds the record-only set and the grid.
- kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. The cold component of form B is cold dark energy.

## Addendum A2 (graded, Carl's GO): the hydrostatic-free LCDM route on eRASS1's weak-lensing mass calibration
Criteria `ADDENDUM_A2_CRITERIA.md` (origin fdb50646df) were committed alone, before the fetch. Carl's GO, verbatim:
"GO, fetch it" (2026-12-08). Its scope was eRASS1's weak-lensing mass calibration only: arxiv.org text and tables,
nothing saved.

**G13a LIKE FOR LIKE, hydrostatic-free route: CANNOT BE DECIDED WITH DATA IN HAND, both footings.** It does not move to
SHARED FAIL or to FORM B ONLY. It leans SHARED FAIL: LCDM FAILS at the central calibration, and passes only if eRASS1's
weak-lensing masses are about 5 % too high (q below about 0.95, about 0.4 sigma_M).

**Q1, provenance.**
- The catalogue's M500 are weak-lensing-calibrated (Bulbul+24, 2402.08452, section 5.3). They come from the
  count-rate - mass relation, taken as the median over Ghirardini+24's final LCDM cosmology run (2402.08458).
- The text says R500 uses the best-fit count cosmology (H0 prior 67.77, Omega_m 0.29). The catalogue's own columns
  satisfy h 0.70, Omega_m 0.30 (GS3, 10,430 clusters). The route uses the columns, as frozen. This mismatch is stated,
  not resolved.

**Q2, sigma_M.**
- No paper states a single mass-scale percentage. Our mapping, d ln M = -d ln A_X / B_X at fixed count rate, uses the
  papers' own relation form.
- KiDS-1000, Kleinebreil+24 (2402.08456, Table 2): A_X 1.77 +- 0.42, B_X 1.68 +- 0.27, giving **sigma_M 0.14
  (graded; KiDS preferred by the frozen rule)**.
- Others:
  - DES (2402.08455): 0.14;
  - HSC: 0.25, the largest;
  - joint weak lensing plus counts (Ghirardini+24 Table 2): +0.045 / -0.068;
  - KiDS systematic only: 0.05-0.06.
- KiDS and DES are in 2.7 sigma tension.

| LCDM M500 = eRASS1 WL catalogue x q | Z (h0672 / h0686, canonical, f* 0.034) | word |
|---|---|---|
| q 0.86 (low end) | -0.656 / -1.035 | PASSES |
| **q 1 (central)** | **-2.236 / -2.569** | **FAILS** |
| q 1.14 (high end) | -3.751 / -4.039 | FAILS |
| A1's WLCAT (ZN1 rho_c convention; MUTATE base) | -2.342 / -2.233 | FAILS |
| form B | +4.408 / +4.074 | FAILS |

- **Alt footing and f* 0.0615:** agree to within 0.005.
- **The line:** at q of about 0.946 (interpolated in log q). The joint posterior's low end (q 0.932) would also pass
  by that interpolation, which was not run, so the word holds at sigma_M 0.068 too.
- **By hand vs result:**
  - expected central -2.18 / -2.76, got -2.24 / -2.57;
  - expected CANNOT BE DECIDED, got CANNOT BE DECIDED.
- **Controls:**
  - K0: LFX1's PRI and OFF and A1's CAT reproduced under A2's substitution, max |dZ| 0.0e+00;
  - planted q 0.93 recovered (others at 0.78 or more);
  - MUTATE (catalogue convention dropped) bites: |dZ| 0.335 at h0686, and the env flip prints BOTH PASS;
  - Lean: `HSB1_A2.lean` exits 0, `HSB1_A2_MUTATE.lean` exits 1.
- **What would decide it:** the eRASS1 weak-lensing mass scale to about +-2 % at M500 ~ 3e14, z ~ 0.3. Today KiDS
  gives 14 % and the joint posterior 5-7 %.
- **Files:**
  - `hsb1_a2.py`, `hsb1_a2.out` and `.json`, `hsb1_a2_MUTATE.*`;
  - `hsb1_a2_calib.json` (the fetched quantities, with sources);
  - `cache_a2/`, `run_hsb1_a2.txt`, `HSB1_A2*.lean` and `*_lean.out`.

**Words now, side by side (both footings):**
- record-only (A1, graded): CANNOT BE DECIDED WITH DATA IN HAND;
- hydrostatic-free (A2, graded): CANNOT BE DECIDED WITH DATA IN HAND;
- set D (information, fetched before Carl's GO): CANNOT BE DECIDED;
- form B's own G13a word: FAILS.

All three lean SHARED FAIL. None reads FORM B ONLY.

## Where hydrostatic masses enter G-OUT-M3
- **LCDM: one place only.** That place is the Lovisari+2015 gas-fraction fit (log M500 = 2.562 + 0.887 log Mgas500,
  20 groups). Its M500 are hydrostatic, and its Mgas500 were measured inside the hydrostatic R500.
- **Form B: nowhere.** Form B's gas is eRASS1's Mgas500 at eRASS1's R500, which is weak-lensing-calibrated. GS4's
  +0.005 dex is read at that same radius. f* is a stars-to-gas ratio, and the fair share is 5.41 x the baryons.
- **So the same b on both sides moves only LCDM.** Form B reads +4.41 / +4.07 (canonical, f* 0.034) at every b.
- **Applying b (radius-consistent, primary).** True M500 = M_HSE / (1 - b), and Lovisari's gas inside the true R500
  grows by (1 - b)^(-1.19/3). The relation's mass therefore rises by (1 - b)^(-0.648).

## The measured (1 - b)
| set | values | central | range | status |
|---|---|---|---|---|
| **record-only (A1)**, on the record before HSB1 (`opus_48_extended_research/reviews/WL_VS_HYDRO_ETA_2026-06-20.md`) | Smith+16 0.925 (beta 0.90-0.95), Eckert+19 X-COP non-thermal 0.93, X-COP HSE vs WL 0.875 | **0.925** | **0.85-0.95** | **graded** (no GO from Carl for new fetches) |
| set D, **fetched before Carl's GO**, direct HSE vs WL at R500 | Mahdavi+13 0.90, Martino+14 0.93, Smith+16 0.95 +- 0.05, Ettori+19 0.85 | 0.915 | 0.85-0.95 | information |
| Planck-SZ vs WL (information) | Hoekstra+15 0.76, von der Linden+14 0.70, Herbonnet+20 0.84, Medezinski+18 0.80, Eckert+19 SZ 0.85 | | | every value lower, so LCDM fails harder |
| others (information) | Applegate+16 1.04 (r2500, relaxed only); Li+24 eRASS1 0.48 (22 clusters, no error); PRIORS (simulations): Rasia+12 0.65-0.75, Biffi+16 0.80-0.90 | | | |
| groups below 1e14 | none found | | | Lovisari's groups carry no measured bias; applying the cluster b to them is an assumption |

## G-OUT-M3 Z
The line is |Z| <= 2 in both h cells. Values are given as h0672 / h0686, canonical footing, f* 0.034. Alt and
f* 0.0615 agree to within 0.005.

| LCDM at (1 - b), RC | Z | word |
|---|---|---|
| 1.0 (LFX1, reproduced exactly) | -1.092 / -1.302 | PASSES |
| 0.95 (high end) | -1.637 / -1.822 | PASSES |
| **0.925 (record-only central)** | **-1.926 / -2.100** | **FAILS** |
| **0.915 (set D central)** | **-2.046 / -2.214** | **FAILS** |
| 0.90 | -2.229 / -2.390 | FAILS |
| 0.85 (low end) | -2.877 / -3.009 | FAILS |
| 0.80 | -3.588 / -3.689 | FAILS |
| 0.70 | -5.238 / -5.269 | FAILS |
| 0.8, mass only (LFX1, reproduced exactly) | -5.079 / -5.117 | FAILS |
| 0.915, mass only (information) | -2.585 / -2.730 | FAILS |
| **WLCAT (information):** M500 from eRASS1's own weak-lensing-calibrated R500, no hydrostatic mass anywhere | **-2.342 / -2.233** | **FAILS** |
| form B, every b | +4.408 / +4.074 | FAILS |

## Words (both footings)
- **G13a LIKE FOR LIKE, graded on the record-only set: CANNOT BE DECIDED WITH DATA IN HAND.**
  - The central value and the low end FAIL; the high end PASSES. LCDM's line sits at (1 - b) ~ 0.934, inside the
    range.
  - Set D (information) reads the same word.
- **Form B's own G13a word at the measured b: FAILS** (+4.41 / +4.07), unchanged.
- **The size of the miss is not like for like.** Where LCDM fails, it misses by at most about 0.2 sigma past the line
  (central). Form B misses by 1.8-2.4 sigma past it, in the other direction.
- **The deciding data.** Any one of these would decide the row:
  - a direct hydrostatic vs weak-lensing (1 - b) to about +-0.015 for eRASS1-like clusters (z ~ 0.3, M500 ~ 3e14);
  - better, a weak-lensing-calibrated gas-fraction relation, which takes hydrostatic masses out of LCDM's side;
  - or a measured bias for Lovisari's groups.
- **Post-result reading, not graded.** WLCAT is the hydrostatic-free LCDM halo, and it FAILS (-2.34 / -2.23). That
  points the same way as the central value: toward SHARED FAIL, not FORM B ONLY. WLCAT uses eRASS1's own LCDM count-fit
  scaling, read with ZN1's rho_crit convention.

## By hand vs result
- **Expected:** line at about 0.924; central 0.915 at about -2.1 / -2.3; 0.95 at about -1.7 / -1.9; 0.925 at about
  -2.0 / -2.2; word CANNOT BE DECIDED.
- **Got:** line at about 0.934; -2.05 / -2.21; -1.64 / -1.82; -1.93 / -2.10; CANNOT BE DECIDED.
- **Agreement:** to within 0.1 in Z.

## Controls (all PASS)
| control | result |
|---|---|
| K0: LFX1's PRI ((1 - b) = 1), HSE (0.8, mass only) and OFF jobs re-run | every key, cell and footing reproduced, max dev 0.0e+00 |
| planted (1 - b) = 0.88 (A := its LCDM pred) | recovered: PLT 0.00. Nearest others: RCL 0.40, RCC 0.44 (> 0.2) |
| MUTATE (bias applied the wrong way) | shifts opposite in every cell (Z -0.19 / -0.44); env flip prints BOTH PASS (`hsb1_MUTATE.out`) |
| Lean | `HSB1.lean` exit 0; `HSB1_MUTATE.lean` (record-only high end flipped) exit 1 |

## Departures
- **D1.** In an edit made before the freeze, while I reworked the planted control, the two lines defining MUTATE's
  check (`mz`, `MUOK`) were deleted. The frozen script ran every job and then stopped at the report with a NameError
  (`run_hsb1.txt`).
  - I restored the two lines exactly as specified in the criteria. They are marked in `hsb1.py`.
  - The report was then produced from the cache, together with the A1 jobs (`run_hsb1_a1.txt`). No number changed.
  - The first run's stdout holds the main tables; I read only its error tail before the rerun.
- **D2.** A1 was frozen after the main run had started. At that point the run had printed only form B's
  injection-off Z, which equals LFX1's. A1 adds the record-only set and the grid at the request of the session that
  started this lane, after a HOLD on new fetches.
- **D3 (disclosed).** Set D came from arXiv abstract pages and two full texts (Mahdavi+13, Ettori+19) that an Opus
  subagent opened before the HOLD arrived. Nothing fetched is stored except the numbers in `hsb1_bias.json`. Set D is
  information, labelled as fetched before Carl's GO.

## Limits
- The cluster b is applied to Lovisari's 1e13-1e14 groups, and the fit is extrapolated about 0.5 dex. Both are as in
  LFX1.
- s = 1.19 is GS4's X-COP slope.
- One LCDM column; form B's footings differ.

## Files
- `hsb1.py`: imports LFX1's `lfx1_g13a.py` read-only.
- `hsb1.out` and `hsb1.json`: the graded numbers.
- `hsb1_MUTATE.*`: the MUTATE run.
- `hsb1_bias.json`: the compiled (1 - b) values.
- `cache_jobs/`: the per-job cache.
- `run_hsb1.txt` and `run_hsb1_a1.txt`: the two run logs.
- `HSB1*.lean` and `*_lean.out`: the Lean certificate and its mutant.
