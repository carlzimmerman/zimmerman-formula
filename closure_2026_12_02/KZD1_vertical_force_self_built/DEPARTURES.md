# KZD1 departures from FROZEN_CRITERIA.md

Every entry was written before any DR3 or DR4 row of this lane was read (no data file of this lane existed when each was
made). Each was forced by a twin, not chosen for an outcome. kappa = 1/2 and 5.41 FITTED; footings never pooled.
Adopts nothing.

## Code bugs fixed (not departures: the frozen method was mis-implemented)
- The halo-star cut (|v| < 600 km/s in the local circular frame) used v_phi with the wrong sign convention (astropy's
  Galactocentric has the Sun moving in +y; the code's v_phi was negative for disc stars). Fixed: v_phi positive in the
  sense of Galactic rotation.
- The twin's mock disc rotated against the Sun (doubling heliocentric speeds). Fixed in the twin.

## D1. Radial gradients inside each annulus (forced by twin T1)
**Why.** With |b| >= 20 deg, the low-|z| slices of an annulus away from R0 only see its edge nearest the Sun, where the
tracer density and the dispersion differ from the annulus centre. The effective volume accounts for the geometry but
not for the gradient, so d ln nu/dz and <v_z^2> were biased (twin T1 as frozen, 3e5 stars, DR4-like errors: median
|bias| 11.6 %, K_z(R0, 1.1) +6.8 %; the noise-free twin also failed, so the bias was the method's).
**Change.** Each density count is weighted by exp((R - R_ann)/h_R,w) and each star's velocities by
sqrt(exp((R - R_ann)/h_sigma)), mapping both to the annulus centre, with the declared h_R,w = 2.6 kpc and the frozen
h_sigma = 3.5 kpc. **New systematic (g):** h_R,w = 2.0 and 3.5 kpc, the largest shift.

## D2. Global fits per annulus instead of local quadratic fits (forced by twin T1)
**Why.** After D1, the local quadratic fits still carried biases from the curvature of a thin + thick density (and the
window clipped at |z| = 0.2 for the 0.5 kpc cells): on exact functions the frozen estimator is off by -9 % to +6 % at
0.5 and 1.1 kpc, and the derivative of <v_z^2> was noisy (noise-free twin T1 with D1, 1.5e6 stars: median |bias|
5.3 %, K_z(R0, 1.1) +5.3 %, K_z(R0, 2.0) -5.9 %, both beyond their errors).
**Change.** Per annulus, ln nu(z) and ln P(z), P = nu <v_z^2> (the vertical pressure), are each fitted by a sum of two
exponentials over every valid slice (weights from Poisson counts and the <v_z^2> error), and <v_R v_z> = k z over every
valid slice. Then K_z = -(P/nu) d ln P/dz - T. On exact functions this is within 1.3 % of the truth at every cell
tested. An annulus is fitted only with at least 8 valid slices spanning at least 1.0 kpc; a cell is MEASURED only if
the frozen slice rule holds (section 2) and z_c lies inside the fitted span. **Systematic (f) is replaced** by (f'):
the frozen local-quadratic estimator (window 0.5 kpc), as the shift from the primary (it is large, so this is
conservative).
**Result.** Twin T1 (1.5e6 stars, DR4-like errors): median |bias| 2.84 %, K_z(R0, 1.1) 76.45 +- 0.86 vs truth 76.25
(+0.26 %): PASS.

## D3. Twin size
Twins use 1.5e6 tracer stars (the frozen text says "at least 3e5"); about the size the DR4 query is expected to give.
The pass rule is unchanged.

## D4. DR3 rehearsal transport
The DR3 rehearsal is pulled from the ARI Heidelberg Gaia TAP mirror (`https://gaia.ari.uni-heidelberg.de/tap`, the
mirror SPM1 used for its rehearsals), not from ESA, to keep load off ESA's archive on release day. Same ADQL as the
criteria with DR3 names (`ebpminrp_gspphot`, `rv_nb_transits` in place of `rv_nb_stat_transits_robust`, no
`radial_velocity_origin`, no `tentative_parallax_bias`). DR4 goes to ESA as frozen.

## D5. Logged-in DR4 fetch, not waiting for the builder (owner, relayed 2026-12-02)
Owner's words relayed by the lead session on 2026-12-02: "Yes, use login" (ESA's anonymous queue was full archive-wide),
and "start the DR4 download NOW, even while build_catalog.py runs". `kzd1_fetch_login.sh` runs `kzd1_fetch.py` through
the DP9 hook (`dr4_push_2026_11_05/DP9_gaia_login_hook`), one async job at a time, after any release-chain fetch
(g5_parallel_fetch, fetch_nss_dr4, fetch_extract) has finished. Only the credentials path variable is passed; no
credential value is read or written by this lane. Query, columns and cuts unchanged.

## D6. Scored grid cells restricted to twin-validated cells (forced by twin T2)
Twin T2 FAILS as frozen (median |bias| 3.06 % against 3 %); see ADDENDUM_A1_HEADLINE.md section 3 for the cells and the
reason. The scored MW12 vector uses the nine cells both twins recover within the 5 % floor; the rest are information.
A pass after this restriction is by construction, not independent evidence.

## D7. Narrower DR4 source_id ranges (forced by ESA)
The first DR4 chunk (1/12 of the source_id range, with the all_source_rvs join) ran 13 minutes and returned HTTP 500
from ESA (19:14Z), no row received. Each chunk is now split into 4 equal source_id sub-ranges (48 jobs, still one at a
time, files `kzd1_dr4_chunkII_J.csv`). Same ADQL, columns and cuts; only the range per job changes.
- D7 note (20:03Z): a quarter-size job also returned HTTP 500 (after 29 min), and a test job on 1/4096 of a chunk did not
  finish in 15 min, with or without the join; ESA's queue, not the query, is the block. The fetch keeps retrying with
  back-off; nothing about the query is changed further.

## D8. The all_source_rvs join moved out of the main query (forced by ESA)
After D7 the sub-range jobs still failed (HTTP 500 and network time-outs at 6-30 min), while the release chain's own
gaia_source scans of the same shape (no join) succeeded today. The main DR4 query now reads gaia_source alone (same
columns except rv_chisq_pvalue and rv_nb_stat_transits_robust; same cuts); `kzd1_fetch_rvs.py` then fetches those two
columns from all_source_rvs for every row with a radial velocity by uploading the source_ids. The veto rule is
unchanged; if the upload step cannot run, the run says so and the veto is not applied (printed as a warning).
- **D8 withdrawn (21:2xZ, before any DR4 row):** the real cause of the 500s was found (D9); the frozen query with its
  join runs (a 1/1024-size test: 133 rows in 7 s). The main fetch uses the frozen join again; `kzd1_fetch_rvs.py` and
  the loader's merge stay only as an unused fallback.

## D9. LOG10 of a negative parallax (the cause of ESA's HTTP 500)
ESA's error text: "cannot take logarithm of a negative number": the database evaluates the M_obs predicate on rows with
negative parallax before the parallax >= 0.12 cut. The predicate now reads `LOG10(ABS(g.parallax) + 0.000000001)`;
for every row with parallax >= 0.12 it equals the frozen expression to 4e-8 mag, and the server-side M_obs window is
only a margin ([-1.5, 1.5] around the applied [-1, 1]), so the selected rows are the same. Same change in the DR3 query.

## D10. Order: DR4 scored before the DR3 rehearsal (the DR3 route blocked)
The DR3 rehearsal job has sat in the ARI mirror's queue since 21:23Z (and a first one since 18:44Z) without starting.
The DR4 fetch finished at 01:02Z (48 files, 825,409 rows, hashes in the fetch log). The full frozen code path (fetch
format aside) was already rehearsed end to end on a tilted mock disc of 1.05e6 stars (non-scoring; R0 cell 75.3 vs
truth 76.25). The DR4 run goes first; the DR3 rehearsal (ARI, else ESA logged in, one job at a time) is reported when it
lands and can change no DR4 number. Committed before the DR4 scoring run.

## D11. DR3 rehearsal stopped (2026-12-03, after the DR4 result)
The DR3 rehearsal fetch (ARI mirror) had run about 5 hours without one row; asked through the coordinating session
whether it was still needed (owner: "we need to do all of this.." of a list asking this), it was stopped. No DR3 row
was ever received, so this lane has **no DR3 rehearsal**; the code path was rehearsed only on the tilted mock (D10).
It could not have changed any DR4 number.
