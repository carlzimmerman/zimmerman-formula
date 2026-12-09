# RAW_CUBE — FROZEN CRITERIA (committed before any cube was downloaded or imaged)

Lane: RAW_CUBE, 2026-12-10 wave. Word of this lane: a TEST reading, no gate word changes.
kappa = 1/2 and 5.41 FITTED. Footings canonical / alt, never pooled. Adopts nothing.

## Question

RAW10 measured AGC 114905's G10c row from a W50-based speed (26.9 km/s at i = 31 deg) and an
optical axis ratio (q = 0.847 +- 0.148 -> i_opt = 33.8 deg at q0 = 0.30). At that central tilt the
row reads -0.794 (canonical) / -0.832 (alt); only the -1 sigma_q face-on end (i = 10 deg, the
floor) reaches the -0.10 line. The decisive data are the raw resolved HI cube.

This lane fetches the public VLA 17A-210 C/D calibrated visibilities of AGC 114905 (5 execution
blocks: 2244, 2245 D-configuration; 18584, 18585, 18586 C-configuration; ~32.7 GB raw SDM
estimate), images them, extracts the rotation curve and the inclination from the HI morphology,
and recomputes the same G10c row with measured (not sigma_q) inputs.

## Frozen inputs (no tuning after any cube is seen)

- Law and footing exactly as RAW10's `outer_delta`:
  Delta(i, V) = log10( g_obs / g_law ),
  g_obs = V^2 / R,  R = 9.9 kpc,
  g_law = gN * (1/2 + sqrt(1/4 + a0/gN)),  gN = V_b^2 / R,  V_b = 21.4 km/s.
  canonical a0 and alt a0 exactly as RAW10's FOOTS (read from raw10.py at run time; not retyped).
- R = 9.9 kpc is fixed by the RAW10 row. The rotation curve is evaluated at that radius by
  interpolation between ring centres; no re-scaling of R is allowed after seeing the curve.
- M_b / V_b stays RAW10's. This isolates the two measured inputs: i and V(R).
- Distances: D = 78.7 Mpc (the value the 2024 A&A reduction adopts from v_sys = 5433 km/s) for
  kpc conversion; the RA/Dec/PA geometry comes from the data, not from a catalogue.

## Measurements (S1-S3)

S1 — HI morphology / inclination.
  - Moment-0 map from the combined C+D cube, masked at 2 sigma (sigma from line-free channels).
  - Ellipse fits to the N_HI = 1e20 and 2e20 cm^-2 contours (outer disc, where the HI disc is
    regular): centroid, PA, axis ratio q_HI.
  - i_HI = arccos(q_HI) (thin disc; also report the q0 = 0.2 variant for bookkeeping).
  - Error: max of (a) the spread between the two contours' inclinations, (b) the formal ellipse
    fit error, (c) the spread over bootstrap resamples of the visibilities (if time permits).
  - Cross-check: the kinematic inclination from the tilted-ring fit (S2). The two must agree
    within the quoted errors; if they do not, the larger error is used and the disagreement is
    reported.

S2 — rotation curve.
  - Moment-1 velocity field from the cube; rings of width = the synthesized beam, fixed centre and
    PA from S1, inclinations from S1 (and a free-i variant).
  - V(R) via the standard ring fit V_los = V_sys + V_rot(R) cos(theta) sin(i); report the curve
    at all ring centres and interpolate to R = 9.9 kpc.
  - Error: the ring-to-ring scatter and the fit error, whichever is larger.
  - Cross-check: the PV diagram along the kinematic major axis (the curve must reproduce the
    terminal velocities); the integrated flux must match the published 0.73 +- 0.07 Jy km/s
    within 20% or the cube is declared unusable (flux scale check).
  - A curve that is not flat and not regular (no monotone rise to a flat part) is reported as
    such; no smoothing or clipping to make it regular.

S3 — the G10c row.
  - Delta at the measured i and measured V(9.9 kpc), both footings.
  - Report Delta(i_HI - sigma_i, V + sigma_V) and Delta(i_HI + sigma_i, V - sigma_V) as the
    favourable/unfavourable faces; the WORD uses the central values, the interval is reported.
  - Also report the row recomputed at the literature HI tilt 31 +- 2 deg and at RAW10's optical
    tilt 33.8 deg, for like-for-like comparison ONLY (not as the measurement).

## Decision rule (frozen)

- CONFIRMS THE CENTRAL TILT if Delta_central < -0.10 on both footings at the measured i. In that
  case G10c stays FAILS and no gate word changes.
- CANDIDATE TO MOVE only if Delta_central >= -0.10 on both footings at a MEASURED inclination whose
  1-sigma interval does not include 31 deg, and the measured V(9.9 kpc) is reproduced by an
  independent extraction (PV terminal-velocity check). A face-on escape that exists only at the
  -1 sigma tail is NOT a move; it is the RAW10 result restated.
- INACCESSIBLE if the archive/staging fails: report the exact access path and stop; no surrogate
  numbers.

## Data and provenance

- NRAO archive, project 17A-210 (PI Leisman), public. Calibrated MS requested per EB through the
  Archive Access Tool Request Handler; staging at dl-dsoc.nrao.edu. Every downloaded file is
  SHA-256 hashed into `checksums.sha256`; the archive's own MD5SUMS are kept and checked.
- CASA/casatools/casatasks installed from conda-forge into `casa/` inside this lane folder only.
  No other system changes.
- The VLA pipeline-calibrated MS is the input; the calibration is NRAO's, not ours, and that is
  stated in the result. Our steps: split target, continuum subtraction, concat, image, measure.
- Published cross-references, read but not adopted: Mancera Pina et al. 2022 (MNRAS 512, 3230:
  V_rot ~ 23 km/s, i from HI morphology); the 2024 A&A GTC study (i = 31 +- 2 deg from stellar
  morphology). Our numbers must come from our own cube.

## Forbidden

- No fabricated numbers; no tuning of R, V_b, a0, or the mask after a Delta is seen.
- No pooling of footings; no gate word change.
- No use of the 20A-095 B-configuration data (1.04 TB) — not fetched.
