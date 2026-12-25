# DR4EA1 phase A: departures and filled definitions (dated; appended, never edited)

kappa = 1/2 FITTED; footings never pooled; nothing adopted. No sentence here says data confirm, support or rule out a
theory. The frozen criteria (`FROZEN_CRITERIA.md`) and the draft they incorporate are not edited.

## D-EA1-01 (2026-12-03 03:50 UTC, before any epoch row of a sample star was read): definitions the frozen text leaves open

Fixed in `ea1a_samples.py` before the fetch; the only epoch rows read so far are the batch probes of the first 30
catalogue ids (transport measurement, no statistic computed).

1. **Distance** of a single star = 1000 / parallax (pc), the builder's convention.
2. **"Not a component of any cut-6 candidate pair at any distance"**: the builder's stage-F candidate pairs
   (`real_research/data/widebinaries/dr4_extract/stage_F.npz`) that pass the builder's cuts 1, 2, 4, 5 and 6 (|b| > 15,
   G < 17 both, parallax S/N >= 40 both, parallax consistency, 2 < s < 30 kAU), with cut 3 (d < 250) left out; formulas
   copied from `build_catalog.frozen_cuts`, no proper motion used. 16,599 pairs, 33,198 components.
3. **The 12-02 base extract** = the builder's `stage_A.npz` (the 12 chunk files de-duplicated by source_id), 5,013,512 stars.
   The section 1.3 field there holds 2,198,278 stars; no magnitude cut is applied (the frozen text names none), so 93,946
   of the 200,000 sample stars have G < 17.
4. **Draw** "uniformly at random with default_rng(20261206)": the field sorted by source_id, permuted by
   `default_rng(20261206).permutation(n)`, the first 200,000 taken; that order is also the fetch order, so a fetch stopped
   early leaves a uniform random subset. Injection subset: `default_rng(20261207).permutation(200000)[:50000]` applied to
   the 200,000 sorted by source_id. Control cap: the union of P1-P4 sorted by source_id, permuted by
   `default_rng(20261209).permutation`, the first 20,000 kept, in that order (also the fetch order).
5. **P1 / P2 "same G and distance cells as the sample"**: G < 17 (the builder's magnitude cut), 25 <= d < 250 pc,
   |b| > 15 deg, any RUWE and any ipd_frac_multi_peak (the controls are known multiples; a RUWE cut would remove most of
   them). Flagged fractions are also printed split at RUWE 1.4 (information).
6. **P2 "astrometric orbit"**: `solution_type` starting with "Orbital" or "AstroSpectro" or containing "Astrometric"
   (rule fixed before the table is read; every distinct type seen is printed); "P < 5 yr" = period < 1826.21 d.
7. **P3** = the two components of each of DR4HC1 H4's 560 pairs (the NSS-off rung `nss_off_rung_dr4.csv` minus the
   catalogue, both files read by their two id columns only): 1,120 stars.
8. **P4** = stars with DR4PMA1 S > 3 (`pma1_stars.npz`) that are section 1.3 field stars (whole field, not only the
   200,000) or catalogue components: 49,496 + 174 = 49,670 stars before the cap.
9. **Per-transit time**: t_k = (mean of the used AF entries of `obs_time_tcb` + `obs_time_bary_corr`) in Julian years
   from J2017.5 (J2010.0 + 7.5 yr), since `obs_time_tcb` counts ns from J2010.0.
10. **Kept on disk**: raw DataLink responses (gzip) for every batch until S5 has built and hashed the per-star table;
    then raw rows of field stars outside the injection subset are deleted (O5); compact per-transit arrays (time, AL
    position, error, scan angle, parallax factor: about 2-3 kB per star) and the per-star results are kept for every
    star so every number can be rebuilt without a new fetch. These arrays are derived values, not raw rows.

## D-EA1-02 (2026-12-03 03:50 UTC, before the read): P1 / P2 ids from the bulk NSS tables

Draft section 2.1 defines P1 (stars in `nss_acceleration_astro`) and P2 (astrometric `nss_two_body_orbit`, P < 5 yr); no
full list of either table is on disk (the `nss_ids/` files hold only candidate-pair components). The GO line names bulk
reads of `spurious_signal`, `all_source_flags` and `all_source_astrometry`; identifying the controls needs the
`source_id`, `solution_type` (and `period`) columns of the two NSS tables as well (about 0.1-0.3 GB of column bytes, all
1,788 files each). They are read with DR4BLK1's reader at ONE connection (DR4CS1 first in the shared limit), counted in
the 60 GB cap (`transfer_ledger.json`). No statistic of this screen comes from these tables; they only say which stars
are controls.

## D-EA1-03 (2026-12-03 04:20 UTC, before any field-star epoch row was read): implementation choices of S5 / S6

1. **Cell merging** (draft 1.3 "cells with fewer than 500 field stars merge first in BP-RP, then in G"): a fixed hierarchy.
   Level 0: G 0.5 mag x BP-RP 0.5 mag x transit class x k2 tercile; then BP-RP widened to 1.0, 2.0, all (G 0.5 kept); then G
   widened to 1.0, 2.0, all (BP-RP all); the transit class and the k2 tercile are kept at every level; last resort one cell of
   all stars. Each star takes the first level whose cell holds >= 500 evaluable field stars. A missing BP-RP is its own bin
   until BP-RP is merged.
2. **scan_direction_strength_k2** for the cells is computed from each star's own delivered transits, |mean exp(2 i theta)|
   over its usable transits (the definition of Gaia's k = 2 strength), not read from `all_source_astrometry`: the bulk read
   of that product for 235,000 scattered stars would cost tens of GB (DR4BLK1: about 0.17 MB per star and product) against
   the 60 GB cap and DR4CS1's priority on the shared connections. The terciles are of the field sample, as written.
3. **K1 reference** = the base extract's astrometry (`stage_A.npz`, gaia_source columns of the 12-02 extract), for the same
   reason; for single-star solutions these are the AGIS values of `all_source_astrometry`. K2 = stars in the DataLink request
   with no row in the response after one retry; `has_epoch_astrometry` for the catalogue components is read in A4 as
   information (`ea1a_a4_info.py`, one connection, catalogue components only; `spurious_signal` columns likewise).
4. **Injection hosts**: injection-subset stars that are evaluable, NOT flagged at FAR 3 % by themselves, and G < 17 (the
   catalogue's range), so that P_det measures the injected companion and not a companion the host already has. Bins:
   G 1 mag centred on integers 5..16 (last bin 16.5-17), distance 25-75-125-200-250 pc; 50 hosts per grid cell per (G, d)
   bin drawn with replacement; orbit angles isotropic. Implementation seeds (not fixed by the criteria): host and orbit draws
   20261210, T2 star order 20261211, T1 permutations 20261212 + host index, S6 detection draws 20261213 + 100 x scale.
5. **T1** (shuffled times): the companion's orbit is evaluated at the host's transit times permuted at random, projected with
   each transit's own scan angle, and added to the real data, which stay at their real times (the literal "permute the
   transit times among transits, keeping scan angles" applied to the injected signal; permuting the real data's own times
   would destroy the star's proper motion and parallax fit). Expected caveat, stated before data: D1 and D2 are chi-square
   differences not normalised by each star's residual scatter, so a strong shuffled signal, which becomes extra scatter, can
   still raise D1 / D2; T1 then FAILS and is reported as failing.
6. **T2**: |g| = 5 sigma_g with sigma_g = sqrt(k1) x the star's formal 7p acceleration error (mean of the two components),
   random direction, 1,000 injection-subset stars in a seeded order; flagged by D1 alone at FAR 3 %; median |g_fit| / |g_planted|
   within 10 %.
7. **Planning comparison** (draft 2.2): the map at FAR 1 % (the planning grid's FAR), dark, circular, against the physical
   rows of `ea1_sensitivity.json` at d = 100 and 250 pc and P = 1-30 yr (map bins 75-125 and 200-250 pc).
8. **H4-EA** (S6): the draft's population model (`ea1_power.py` executed unchanged above `run_sample`) with its planning
   detector replaced by the measured map: a star with an inner companion is flagged with probability
   1 - (1 - FAR)(1 - P_det(m2, P, G, d; dark below 0.08 Msun, else main sequence; e uniform)), a star without one with
   probability FAR. Rows: R (registered cuts as modelled), E, E-complement, E x model RUWE terciles; x 0.5 / 1.0 / 1.5.
9. **S7** (250 pc POST HOC): sigma_sys = the registered 250 pc recipe (b) values for gamma-hat (canonical 0.0413, alt 0.0300,
   `sigma_sys_dr4.json`), none for r_b (0, printed); references from DR4CS1's conditioned mocks with the distance window
   0-250 pc; the over-luminosity flag is DR4HC1's H1 ridge rule replicated on the catalogue stars; RUWE terciles = pair
   RUWE_max terciles over R; H4-EA for the over-luminosity rows is E's (the model has no over-luminosity flag).
10. **Catalogue components' proper motions** are not kept by the detector (their 5p proper-motion fits are set to NaN in the
    star table) so no code before S7 holds a catalogue proper motion or difference.

## D-EA1-04 (2026-12-03 04:20 UTC, transport): early connection resets, the anonymous quota, the order of the fetch

1. ESA's quota page gives at most 50 sources per DataLink request for anonymous users (5,000 registered); the lane uses 25.
2. The service resets a further concurrent request after about 11 s with no byte while another request from this machine is
   being served (seen four times today, including while two probe requests the lane had abandoned at 200 s were probably
   still running on the server). Such a reset is treated as a refusal: back-off 60, 120, 240, 480, 900, 1200, 1200 s (about
   70 minutes), then STOP. HTTP 429 keeps the 30-minute rule; a login request stops at once.
3. Order of the fetch (lead's priority rule): K0 (the first 20 stars of the field order, so the K checks can run on field
   stars early; same set), A1 catalogue components, A2 controls (capped random order), A3 field in the frozen seed's
   permutation. A star delivered in an earlier queue is not requested again.
4. Measured service time is about 33 s per star per connection (batch measurement, `batch_measurement.json`); at that rate
   phase A (about 235,000 stars) needs weeks, not the GO line's "about 6 hours". The fetch runs in the stated order; the
   driver waits for it to end (DONE or the 60 GB cap). Stated here so the owner can choose a faster route (an archive login
   with 5,000 ids per request, or ESA's SFTP route on request) or a smaller field sample; no such change is made by the lane.

## D-EA1-L01 (lead, 2026-12-03 about 04:25 UTC, transport): bulk readers deferred until DR4CS1's bulk reads end

The lead's brief allowed "at most 1 bulk connection" beside DR4CS1. That was wrong: DR4CS1's download already used all 8 of
the frozen 8-connection limit to ESA's bulk repository, so a 9th would exceed it. The lead stopped `ea1a_nss_ids.py`
(about 0.14 GB read, no output written) and its chained `ea1a_a4_info.py` before it started. Both are requeued by a
background waiter that starts them, one connection each in turn, only when DR4CS1's fetch driver STATUS reads DONE (all
its bulk reads finished); then `ea1a_samples.py controls`. The DataLink fetch (a different host, gea.esac.esa.int, at most
2 connections) is unaffected; its A2 queue needs the control ids only after the A1 catalogue stars, days away at the
anonymous rate. No rule, threshold or sample definition changes.

## D-EA1-05 (2026-12-03 04:30 UTC): lead's pause of all ESA traffic; offline code tests; what T1 will do

1. The lead paused all of this lane's ESA traffic (STOP_REQUEST written, the fetch process stopped; the shell download has
   priority). Two DataLink transfers that outlived the stopped fetch (orphaned curl children, batches K0 0 and A1 1) were
   ended by the lane at 04:21 UTC; their partial files are not in the manifest and will be requested again. Delivered so far:
   one batch, A1 0 (25 catalogue components, 1,856 transit rows, 3.51 MB). The fetch resumes from its manifest when the lead
   restarts it; STOP_REQUEST must be removed first, or the fetch writes "STOPPED: STOP_REQUEST file present" and the driver
   (which goes on only after DONE or the transfer cap) ends with a status line.
2. Offline code tests (no data result; scratch outputs only): S5 on the delivered catalogue stars standing in for every role,
   S6 on the resulting test map, S7 on a synthetic catalogue (the real non-velocity columns with Newtonian draws for
   v_perp_kms) and a fabricated screen table. They exercise every code path; none of their numbers is a result.
3. T1 as fixed in D-EA1-03 item 5: in the code test the D1-or-D2 rate after shuffling the times of the injected P >= 30 yr
   signal was 0.97 (limit 0.02). As stated there before data, D1 and D2 are chi-square differences not normalised by each
   star's scatter, and a shuffled long-period signal (mostly linear motion over 66 months) becomes scatter far above the
   per-transit error, which raises D1 / D2. T1 is therefore expected to FAIL in the real run; it is reported as failing and,
   by the frozen text, changes no word (only P1-P4 do).

## D-EA1-L02 (lead, 2026-12-03 about 12:15 UTC): the requeue waiter started early; the limit held; the fetch restarted

1. The requeue waiter of D-EA1-L01 broke on any DR4CS1 driver STATUS beginning "DONE" or "STOPPED"; it was meant to wait
   for DONE. The DR4CS1 driver stopped at stage_f by design at 07:02 UTC, so the bulk readers ran 07:05-08:14 UTC
   (`ea1a_nss_ids.py`, `ea1a_a4_info.py`, `ea1a_samples.py controls`; one connection each, in turn; 9.78 GB read). In that
   window DR4CS1 made no bulk transfer: its W2, DR3-neighbourhood and VET1 reads had finished by 07:01 UTC, and its W3 cones
   began at 08:28 UTC. So the shared 8-connection limit was not exceeded. Controls built: 20,000 (P1 2,553, P2 11,248, P3
   142, P4 6,709).
2. The DataLink fetch stopped at 11:01 UTC after ESA returned HTTP 500 five times on batch A1 16 (420 stars delivered:
   K0 20, A1 400). Restarted by the lead at about 12:12 UTC, same command and limits, with the driver (the first driver restart
   read the old STOPPED state before the fetch wrote RUNNING and exited; restarted again). Still the anonymous route
   (about 60 stars per hour); the faster routes wait for the owner.

## D-EA1-L03 (lead, owner decision 2026-12-03f, about 19:20 UTC): field sample 20,000 instead of 200,000

The owner: "use a smaller field sample for the epoch screen". `ea1a_samples.py` now takes the first 20,000 of the same
frozen permutation (seed 20261206) and an injection subset of 5,000 by the same rule (seed 20261207, permutation(20000)[:5000]).
Checked after the rebuild: the catalogue list, P3 and P4 are byte-identical; the new field order equals the first 20,000 of
the old one; the old file is kept as `samples_base_N200000.npz` (sha256 6e32b479d1e182bd...). The fetch stopped at a batch
boundary (STOP_REQUEST), the file was rebuilt, and the fetch restarted on the shorter queue; the driver kept running. Only
the 20 K0 field stars had been fetched; no field result had been computed. No threshold, FAR, pass mark or word changes.

## D-EA1-L04 (lead, owner decision 2026-12-03g, about 19:35 UTC): controls 5,109 instead of 20,000

The owner: "Yes, cap at 5,000". `ea1a_samples.py controls` keeps the first 5,000 of the frozen 20,000 order (seed
20261209) and appends every P3 star of that 20,000 that falls later (142 P3 in all; only 33 in the first 5,000). Result
5,109: P1 649, P2 2,813, P3 142, P4 1,715. Checked: the first 5,000 equal the old first 5,000; every star is in the old
20,000; the old file is kept as `samples_controls_N20000.npz`. The fetch is restarted at a batch boundary so its plan
reads the new list; no control star had been fetched. Pass marks unchanged.

## D-EA1-B01 (2026-12-03 about 21:00 UTC, before any phase B epoch row is fetched): phase B lists, transport, S5B / S6B and the E / E1 scorer

Owner decision 2026-12-03h ("approve phase B for the epoch screen"; GO DR4EA1 PHASE B recorded in `OWNER_APPROVAL_DR4.md`).
Fixed in the `ea1b_*` code before the phase B fetch starts; no phase B epoch row exists and no E / E1 statistic has been
computed. The frozen criteria and the draft are not edited; phase A's code is imported unchanged (its module globals are
re-pointed inside the phase B processes only); phase A's processes, FETCH_STATE, manifest and queues are not touched.

1. **Lists** (`ea1b_samples.py`; `samples_phaseB_summary.json`). B1 = the 26,222 components of DR4CS1's R catalogue
   (13,111 pairs, `catalogue/wide_binaries_cs1_shell_open.csv`, two id columns only), sorted by source_id (fetch order).
   B3 = the section 1.3 field of the shell base extract (21,299,840 stars): 250 <= 1000/parallax < 500 pc, |b| > 15 deg,
   RUWE < 1.4 and ipd_frac_multi_peak <= 2 by itself, not a component of any cut-6 candidate pair at any distance = the
   shell extract's stage-F pairs passing cuts 1, 2, 4, 5, 6 (cut 3 left out; `ea1a_samples.cut6_components`' formulas):
   40,859 pairs, 81,718 stars, united with phase A's 33,198 from the 12-02 extract (81,972 in all; every R component is in
   it). Field 8,991,208 stars, sorted by source_id, `default_rng(20261208).permutation`, the first 20,000 (sample and fetch
   order; decision 2026-12-03f applied, the frozen text says 200,000). No magnitude cut (as phase A): 5,801 of the 20,000
   have G < 17 (median G 18.3). Injection subset: `default_rng(20261207).permutation(20000)[:5000]` applied to the 20,000
   sorted by source_id, phase A's rule verbatim (the criteria fix no phase B injection seed); 1,452 of them have G < 17 (only
   G < 17 stars host injections, D-EA1-03 item 4). Positive controls: phase A's (no new control fetch).
2. **Transport** (`ea1b_fetch.py`, `ea1b_start_after_A.sh`). `ea1a_fetch` imported unchanged, pointed at
   `data/phaseB/` (raw, manifest, its own transfer ledger and 60 GB cap, FETCH_STATE, STOP_REQUEST, fetch.log) and the lane's
   `fetch_status_phaseB.txt`; queues B1 then B3, then one retry of missing ids (R), every transport rule phase A's (25 ids per
   request, 2 connections, anonymous, back-offs, a login request stops, 150 GB disk floor). The waiter starts it only when
   phase A's FETCH_STATE reads DONE or "STOPPED: transfer cap" and no phase A fetch process is alive (checked twice, 2
   minutes apart); any other phase A state keeps it waiting, so the lane never holds more than 2 DataLink connections. Phase
   A's S5-S7 may run beside the phase B fetch. A file `data/phaseB/WAITER_STOP` ends the waiter before it starts anything.
3. **S5B** (`ea1b_detect.py`). Cells, k scales, FAR 3 % (0.3 / 1 / 10 % printed), P5, K1-K3, T1-T3 and the injection grid
   exactly as phase A, on shell field stars only; the cells' G / BP-RP and K1's reference astrometry come from the shell base
   extract; the injection map's distance bins are 250-312.5-375-437.5-500 pc (phase A's 25-75-125-200-250; the other axes and
   50 per cell unchanged); the planning comparison uses the planning grid's only shell distance, d = 400 pc (map bin
   375-437.5 pc); K2 = coverage of the 26,222 R components; implementation seeds as D-EA1-03; at most 2 worker processes.
   P1-P4 are not recomputed: phase A's committed `s5_controls.json` is read when E / E1 are built (commit and sha256
   recorded); the controls pass only if its all-pass line is true and each of P1-P4 reads PASS. The driver waits up to 72 h
   for that commit, then stops. O5 prune after S5B is committed: raw rows kept for R components and the injection subset.
4. **S6B** (`ea1b_h4ea.py`). H4-EA as phase A's S6 (the draft's literature population, `ea1_power.py` above `run_sample`
   unchanged, through the measured map), on the R catalogue's own 13,111 pairs (non-velocity columns) x 8 replicas in place
   of the draft's planning shell (the 250 pc pairs moved to volume-uniform distances); population seeds 12 + 100 x scale
   (the draft's shell seeds); detection draws 20261213 + 100 x scale (phase A's rule); low-acceleration third gN < 2.37 a0
   (the draft's edge). E1 needs C1 in the model: Q1 = both stars' model RUWE <= the 0.595 quantile (DR4CS1's registered
   q_R) of a model field's RUWE (the draft's `run_sample` field: same masses and distances, unconstrained companions,
   passing RUWE < 1.4 and the IPD cut; seed 20261214 + 100 x scale); Q2 = both stars' blend shift -2.5 log10((L1 + L2)/L1)
   > -0.35 mag (the field-ridge scatter removes stars independently of companions and is not modelled). H4-EA(E) and
   H4-EA(E1) at x 1.0 (central), x 0.5 and x 1.5. The gamma proxy is computed on the canonical a0 and used on both footings,
   as phase A's S7.
5. **E / E1 and their words** (`ea1b_score.py`). A star passes if it is evaluable and not flagged at FAR 3 %; a star without
   epoch rows or NOT EVALUABLE cannot pass; E = R pairs whose two stars pass; E1 = DR4CS1's `in_C1` and E.
   - Predictions (velocity-free; committed with the twins before the velocities are joined): `cs1_mocks.run` on the R
     catalogue's non-velocity columns with subsets E and E1 (how DR4CS1 mocked C1 / C2), conditioned, window 250-500 pc,
     R = 64, seeds 20261203000 + k, DR4CS1's nine hypotheses; the R catalogue's parallax-pair z width.
   - sigma_sys: no ladder was registered for E / E1, and the ladder's NSS-off and seed-build rungs hold pairs whose stars
     are not fetched, so E takes DR4CS1's registered R values and E1 DR4CS1's registered C1 values ((b) and (b') per footing,
     `cs1_score_result.json`); the r_b recipes are floored at 0.020 (rb_T - rb_N) / (T' - gamma_N) of the set's own mocks
     (decision 2026-12-03b item 2). The sealed velocity file and the aug catalogue are checked against DR4CS1's pins first.
   - H4-EA in place of H4 in `cs1_score.score_c` (x 1.0: gamma proxy for gamma-hat, r_b for r_b; sigma_comp = H4-EA / 2 on
     the Newton side); DR4CS1's "companion template not validated" rule belongs to its H4 and does not apply to H4-EA.
   - "UNDECIDED (no power)": (i) G-twin-B on E = DR4CS1's G-twin-B procedure with E's own pairs in place of the population
     mocks: 16 conditioned mock skies at T_f per footing (seeds 20261205000 + j), the harness's fast fit (seeds
     20261205500 + j), `cs1_score.score_r` with DR4CS1's twin sigma_sys (0.0412 / 0.0300; (b') 0.020); it passes if the mean
     (x - T'_f) lies within the mean sigma_fit and NOT REPLICATED appears in at most 1 of 16 (each recipe and combined);
     applied to E and E1; (ii) the planned separation H1a - (H0 + H4-EA) below 3 sigma_tot, with sigma_tot from mock
     quantities only (the H0 realisation SD as the predicted sigma_fit, recipe (b) sigma_sys, sigma_noise, SD_mock / sqrt(R)).
   - Precedence (phase A's S7 order): UNDECIDED (screen control failed) > NOT EVALUABLE (fewer than 1,000 pairs in E; applies
     to E and E1) > UNDECIDED (no power) > the rule word ((b) and (b') combined); then DR4CS1's own gate outcomes as
     `cs1_score` applies them (G-pos, G-twin-N; both passed on 12-03). Overall word per set and footing: `cs1_score.overall_c`.
   - gamma-hat: the frozen pipeline CLI (default seed); r_b: DP8's CLI. A set for which the CLI prints no fit line for both
     footings (or DP8 fails) reads NOT EVALUABLE (no fit) for that statistic unless an earlier row applies. Every table
     carries "registered before DR4CS1 unsealed; scored after DR4CS1's aggregate words were printed".
6. **Scorer twins** (`ea1b_twins.py`, after the predictions, before the velocities; any twin that does not bite stops the
   scoring): TW1 footing swap (blocks swapped; a0 alone swapped) must be stopped by the footing-identity check; TW2 E cut to
   999 pairs reads NOT EVALUABLE everywhere, 1,000 nowhere; TW3 each of P1-P4 failed in turn (and the all-pass line false)
   reads UNDECIDED (screen control failed) everywhere; TW4 a planted companion population on 10 % of E's pairs (one star
   each; seed 20261219; m2 log-uniform 0.01-0.5 Msun, P log-uniform 0.1-1,000 yr, e uniform 0-0.8, isotropic) injected with
   the detector's own code must be cut at the injection map's predicted rate within 3 binomial SE + 0.05, while two
   mutations (new flags ignored; a pair passing when either star passes) must fail that test.
7. **Dry run** (`ea1b_driver.sh --dry-run`, `ea1b_dryrun.py`): phase A's delivered epoch rows relabelled onto 2,600 R pairs
   and 3,000 B3 stars, injections at 10 per cell, mocks at R = 16, a stand-in for phase A's controls (all PASS, labelled) while
   phase A's S5 has not run, mock Newtonian velocities from one DR4CS1 conditioned mock sky; outputs under
   `data/phaseB_dry/out/` (gitignored); commit points simulated. K1 fails there by design (the rows belong to other stars).

## D-EA1-L05 (lead, owner decision 2026-12-03i, about 21:08 UTC): field samples restricted to G < 17

The owner: "Yes, G < 17 (Rec.)". `ea1a_samples.py` and `ea1b_samples.py` keep the frozen orders (seeds 20261206 and
20261208) and skip stars with phot_g_mean_mag >= 17; the first 20,000 that remain are each field sample; injection 5,000 each
by the existing rule. Before: 9,374 (phase A) and 5,801 (phase B) of the 20,000 were at G < 17. Checked after the rebuild:
catalogue, P3 and P4 identical; field 20,000, all G < 17; controls 5,109 with the same first 5,000. Phase A's fetch stopped
at a batch boundary and restarted (21:09 UTC); phase B's fetch had not started. Old lists kept as `samples_base_noGcut.npz`
and `phaseB/samples_phaseB_noGcut.npz`. No field star's epoch data had been used (only the 20 old K0 stars were fetched;
K0 is now the first 20 of the new order).

## D-EA1-L06 (lead, 2026-12-04 about 10:45 UTC): the fetch stopped on the refusal rule; restarted from the manifest

1. **What happened.** From 06:39 UTC DataLink reset requests after 10-11 s with no byte, on and off; between 04:19 and
   08:47 UTC four requests also ran into curl's 7,200 s limit with part of the body received (each retried and later
   delivered whole). Batch A1 131 was reset at every attempt from 08:58 to 09:49 UTC on the D-EA1-04 back-off (60 ... 1,200 s),
   so the 4,200 s rule fired at 10:09:41 UTC; the fetch let the batch in flight finish (A1 135, delivered whole at
   10:34:07 UTC) and wrote "STOPPED: DataLink refused the connection (reset before any byte) for 4200 s (A1 batch 131)".
   Batches 132-134 were delivered while 131 was being refused. Delivered when it stopped: K0 20 and A1 3,375 of 14,832
   (0.58 GB through DataLink; 0.599 GB DataLink and 9.78 GB bulk on the 60 GB ledger).
2. **Not this fetch's own concurrency.** Of the 29 resets since the 21:09 UTC restart, 14 came while no other request of this
   fetch was in flight (log read by the lead), so D-EA1-04's reading (a second concurrent request refused) does not explain
   them. Another session's archive query on the same host held one connection from about 05:07 UTC; it is not this lane's,
   the lane does not touch it, and whether the service counts it against this machine is not known.
3. **Rule.** Frozen criteria section 0 item 6 (DataLink refuses: the lane stops that part and reports) and D-EA1-04 item 2
   (an early reset is a refusal: back-off, then STOP). The stop was reported to the coordinating session (10:40 UTC). The
   frozen text does not forbid a resume after the report; the precedent is D-EA1-L02.
4. **Action.** The old phase A driver read the STOPPED state and ended as designed (no S5 run). The lead restarted the fetch
   at 10:40:00 UTC (the old driver had ended at 10:39:41 UTC) with the same command (`ea1a_fetch.py run`, 25 ids per
   request, 2 connections, anonymous, the same back-off and stop rules, the same 60 GB cap), from `manifest.jsonl` (136
   batches done before); batch A1 131 is requested again, not skipped. A new driver started at 10:40:09 UTC, after the
   fetch wrote RUNNING. The phase B waiter kept waiting (it starts only on phase A's DONE or the transfer cap). No route,
   limit, sample, threshold, pass mark or word changes.
5. **Batch A1 131.** Its first request after the restart was reset again (10:40:11 UTC; it started in the same second as
   batch 136 on the other connection). Batch 131 has been reset 8 times and never delivered; batch 135 was reset 6 times
   and then delivered whole, so 131 is not yet shown to be a batch the service cannot serve. If the rule fires again on
   131 (about 70 minutes of resets), the lane stops again and reports. Splitting or skipping the batch, a faster or
   different route (the owner's archive login, ESA's SFTP delivery) or dropping stars would need the owner's word.
   **Later the same morning:** batch A1 131 was delivered whole at 10:49:38 UTC (25 ids, 25 found, 2,355 rows, 4.36 MB,
   126 s) after three more resets; nothing was split or skipped.

## D-EA1-L07 (lead, owner decision 2026-12-04, about 11:33 UTC): a restart watchdog for service stops

The owner: "keep it running and report when phase A finishes". `ea1a_keepalive.sh` (started 11:32:52 UTC, detached, polls
every 5 minutes) restarts the phase A fetch and a new driver after a stop the service caused: early resets ("DataLink refused
the connection") or a batch failing its retries ("batch k failed n times"). It waits 30 minutes after the stop, checks that
nothing else changed (same state, no fetch alive, no STOP_REQUEST), waits for the old driver to end, starts the fetch with
the same command, and starts a new driver once the fetch writes RUNNING. It gives up ("GAVE UP" in `keepalive.log` and
`keepalive_status.txt`; the fetch stays stopped) on a login request or redirect, persistent HTTP 429, free disk below 150 GB,
STOP_REQUEST, any stop it does not recognise, RUNNING with no fetch process, the same batch stopping the fetch twice in a row,
or more than 8 restarts in 24 hours; those wait for the owner or the lead. It ends by itself on DONE or the transfer cap (the
driver goes on to S5-S7). Tested before the start on scratch copies with stand-in fetch and driver scripts: restart after
resets and after a failed batch, the same-batch guard, the 429 and login stops, a fetch ending at once, RUNNING with no
process, the transfer cap and DONE. Route, connections, ids per request, back-off and stop rules, cap, samples, thresholds,
pass marks and words are unchanged. Each restart is listed here when phase A ends.

## D-EA1-L08 (lead, 2026-12-04 about 12:30 UTC): information row EA1D1, its code and its power, before any flag

1. **Registered** `INFO_ROW_EA1D1.md` alone (1c4155bd49 on origin; 417c187c0f in the local history), on the coordinating session's suggestion that the screen can test
   DR4TD1's mechanism (vetoes catching fewer companions farther out). Registered after the velocity distance trend
   (DR4FA1 / FA2 / TD1) was seen, before any pair star's screen outcome exists. Information only; no word.
2. **Code** `ea1_d1row.py` (modes power / run / test) and the power output `ea1_d1_power.json` / `.out`, committed together
   before any flag. The model is H4-EA's, loaded the same way, with H4-EA's population seeds; version (b) re-draws the same
   companions with the distance set to 150 pc and keeps only its cut outcome (asserted: same companions).
3. **One fix before the committed power run.** A first power run (not committed) used the planning detector's flags as
   they are. That detector flags single stars below FAR (its field calibration includes field companions), so version (b)
   fell below FAR and the A >= 0 fit separated (a) from (b) by level, not by distance shape; it read phase B as powered
   for that reason. The committed code puts the planning detector on the registration's section 2 convention (a star with a
   companion flagged with probability 1 - (1 - FAR)(1 - det); one without, FAR), the convention the measured map uses.
4. **Power (committed):** phase A (0-250 pc) has power at every multiplicity scale (x 1.0: (a) skies Delta chi2 >= 9 in
   1.000, (b) skies <= -9 in 1.000; mechanism shape 4.4 -> 5.7 % flagged, no-mechanism 8.7 -> 3.5 %). Phase B (250-500 pc)
   has NO POWER (x 1.0: 0.155 / 0.000; both shapes flat), so every phase B comparison will carry NO POWER first. In the code
   tests the phase B dry-run injection map did separate planted shapes, so this NO POWER is the cautious reading; it stands
   as registered.
5. **Code tests** (scratch output, synthetic flags on the real pair lists, the phase B dry-run map; not data): planted (a)
   and (b) read back correctly in both phases (phase A Delta chi2 +85.4 / -48.7; phase B +56.4 / -16.0, each with NO POWER
   first).
6. **When it runs:** phase A once after the driver's S7 commit; phase B once after S5B's commit; outputs
   `ea1_d1_phase{A,B}.json` / `.out` beside this file.

## D-EA1-L09 (lead, 2026-12-04 about 18:50 UTC): the watchdog gave up on batch A1 176; the fetch waits for the owner

The watchdog (D-EA1-L07) restarted the fetch once (stop 16:57 UTC, restart 17:28 UTC) after batch A1 176 was reset for
4,200 s. Batch 176 was then reset again for 4,200 s (stop 18:39 / 18:42 UTC), so by the owner decision of 2026-12-04 the
watchdog gave up (18:43 UTC) and the fetch stays stopped. Batch 176 has been reset 14 times from 15:44 to 18:19 UTC and never
delivered; 12 of the 14 resets came with no other request of this fetch in flight, while batches 170, 177, 178 and 179 were
delivered in the same hours. Batch 131 needed 11 attempts on 2026-12-04, so a run of refusals alone is not proof, but 14 in a
row while its neighbours get through points to something in this batch's request. Delivered so far (manifest): K0 20 and
A1 4,475 of 14,832 (179 batches; 1,100 stars in the 8 hours since 10:40 UTC). Splitting or skipping the batch needs the owner's word (decision
2026-12-04 item 2); nothing was changed.

## D-EA1-L10 (lead, owner decision 2026-12-04 "Split batch 176", about 20:45 UTC): batch A1 176 requested in parts

1. **Decision** `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-04_DR4EA1_SPLIT_BATCH_176.md`, committed alone before the
   code. The owner chose to split the batch out of three offered routes (split, skip its 25 stars, restart unchanged).
2. **Code** (`ea1a_fetch.py`): a table `SPLIT` naming phase A's (A1, 176) only (phase B's queues B1 / B3 / R never match).
   That batch's ids are requested in groups of 5 in source_id order; a group still refused after the full refusal back-off
   (60 ... 1,200 s) is requested one star at a time; a star refused on its own after the full back-off is written to the
   manifest as without epoch data (`missing`, `refused_alone: true`, `file: null`) and is not re-requested (it is left
   out of the queue R retry). Guard: a group or star counts as refused on its own only if another request of this fetch
   was delivered during its back-off; otherwise the usual refusal STOP (the watchdog restarts once, then gives up on the
   same batch, unchanged). Split records carry `split` (5 or 1) and the decision's file name; raw files are
   `A1_00176_n<size>_<first source_id>.ecsv.gz`; a split record does not mark the batch done (its ids do), so a stop
   mid-split resumes with the batch's remaining ids. Everything else is unchanged: anonymous DataLink, at most 2
   connections, at most 25 ids per request, every back-off and stop rule, the cap, the samples, thresholds, pass marks and
   words. S5's K2 reads the split records as it reads any batch (ids asked; `missing` listed as without epoch rows).
3. **Tests** (`test_ea1a_split.py`, output `test_ea1a_split.out`: 23 of 23 PASS; no network, scratch directories, a fake
   service built from the rows of 20 delivered A1 files): one star refused in the split batch (4 groups and 4 single stars
   delivered, the star recorded alone, never in queue R, every other id delivered once, K2 lists it, S5's reader parses
   every file, a re-run requests nothing); a service-wide refusal (the usual refusal STOP, which the watchdog recognises,
   no star dropped); a stop mid-split and a resume (no delivered id requested again); a refused non-split batch (the
   unchanged STOP message); at most 2 requests in flight and at most 25 ids each. One test was re-timed after its first run:
   on a resume the second worker starts 5 s after the first, longer than the test's 3.5 s back-off, so the guard (correctly)
   stopped; the test then used a 7 s back-off. The real back-off is about 70 minutes.
4. **Restart** with the same command and limits from the manifest, after this commit: the fetch, a new driver and the
   watchdog. The phase A report lists every star of batch 176 recorded as without epoch data.
5. **Second word** (relayed verbatim by the coordinating session): "Split it", on the option "split into single-star
   requests with the same limits, keep every star that delivers, and skip and list by id any that still fails"
   (`OWNER_DECISION_2026-12-04_DR4EA1_SPLIT_BATCH_176_COORDINATING_CHAT.md`, a21cea5c20 on origin). Same outcome per star as
   the running code; the limits are DataLink's (2 connections).
6. **Outcome (2026-12-04): all 25 stars of batch 176 delivered; no star recorded as without epoch data.** Restarted 20:55
   UTC; four groups of 5 delivered from 20:56 to 21:00 UTC (each on its first or second try). The fifth group (from
   source_id 1884564789731271680) was then reset for 4,200 s from 21:00 to 22:11 UTC while batch A1 181 on the other
   connection was reset for the same 70 minutes and nothing was delivered, so the guard stopped the fetch (22:11 UTC) as a
   service-wide refusal instead of breaking the group into single stars. The watchdog restarted it after its cool-down
   (22:45 UTC, its restart 1 of this run), and the fifth group was delivered on its first try (22:45:38 UTC). The pattern
   (14 resets of the whole batch, then 4 of 5 groups through in minutes, then a 70-minute refusal of everything) points
   to the service rather than one star in the batch. Raw files `A1_00176_n5_<first source_id>.ecsv.gz`, five records with
   `split: 5` in the manifest.

## D-EA1-L11 (lead, owner decision 2026-12-05 "Yes, keep restarting", about 02:05 UTC): the watchdog restarts through a service-wide refusal

1. **Decision** `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-05_DR4EA1_RESTART_ON_SERVICE_WIDE_REFUSAL.md`, committed
   alone before the code. Night of 12-04 to 12-05: ESA refused nearly every request; the fetch stopped at 22:11 UTC (A1 176's
   fifth group, with 181 refused too) and at 00:45 UTC (A1 194, with 186 and 195 refused too); the watchdog restarted it at
   22:45 and 01:15 UTC. Under D-EA1-L07 a second stop on batch 194 would have ended the run overnight for the owner's word.
2. **Code** (`ea1a_keepalive.sh`): the same-batch give-up applies only if something was delivered in the 4,200 s before
   the stop (stop time = `FETCH_STATE`'s last write, last delivery = `manifest.jsonl`'s last write, which changes only when
   a batch lands). If nothing was, the log says so and the restart goes ahead as usual. On start the watchdog rebuilds
   its 24-hour restart count and the last restart's batch from `keepalive.log` (RESTART lines; a GAVE UP clears the batch),
   so a new watchdog keeps the earlier restarts; this counts a restart of the earlier watchdog (17:28 UTC on 12-04) that the
   running one did not, which only brings the 8-a-day cap closer. Unchanged: the 8-a-day cap, the 30-minute cool-down, the
   restartable stops and every stop that waits for the owner; route, 2 connections, 25 ids, back-off, samples, thresholds
   and words.
3. **Tests** (`test_ea1a_keepalive_l11.sh` with the stand-in `test_ka_fake_fetch.py` / `test_ka_fake_driver.sh`; output
   `test_ea1a_keepalive_l11.out`; scratch directories, no network, the real processes never matched): the revised watchdog
   passes 9 of 9 (the rebuild from the log; a different batch; the same batch with nothing delivered for 5,000 s restarts;
   the same batch with a delivery 100 s before the stop gives up; a GAVE UP clears the batch; the cap rebuilt from the
   log; a login stop still gives up). The same tests on the watchdog it replaces fail 7 of 9, as they must.
4. **Swap**: the new file was installed as a new file (the running watchdog keeps reading its own copy); the running
   watchdog (started 20:55 UTC on 12-04) is ended and the new one started while the fetch runs. Batch 194 had in fact been
   delivered at 01:24 UTC, before the owner's word. Swapped at 02:13 UTC; the new watchdog's start line reads "from the
   log: 3 restarts in 24 h, last restart's batch 'A1 batch 194'".

## D-EA1-L12 (lead, owner decision 2026-12-05c "Yes, wait it out", about 15:13 UTC): at the 8-a-day cap the watchdog waits for the 24-hour window

1. **Decision** `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-05c_DR4EA1_WAIT_OUT_RESTART_CAP.md`, committed alone
   before the code (origin 2676909a3c). On 12-05 ESA's DataLink refused most requests: 25 stars delivered in the 6 hours
   before 15:06 UTC, 200 in 12 hours, 900 in 24 hours (about 88 an hour over the 48 hours before); 5,220 of 39,961 planned
   stars in. The fetch stopped on the refusal rule at 00:45, 03:38, 05:48, 12:27 and 15:00 UTC, with watchdog restarts at
   01:15, 04:08, 06:19 and 12:57 UTC (and 17:28 and 22:45 UTC on 12-04). Under D-EA1-L07 / L11 a ninth restart within
   24 hours is refused (GAVE UP): if ESA kept refusing, that would have happened at about 21:00 UTC on 12-05.
2. **Code** (`ea1a_keepalive.sh`): a restartable stop that finds 8 or more restarts in the last 24 hours no longer gives
   up. The watchdog logs the time at which enough of the oldest restarts are more than 24 hours old for the count to fall
   below 8, waits until then (polling every 300 s), and goes back to the top of its loop, where the stop is handled as
   usual (the same-batch rule, the 30-minute cool-down, the restart). During the wait it still ends on `KEEPALIVE_STOP`,
   still gives up on `STOP_REQUEST`, and does not restart if `FETCH_STATE` changes. The cap of 8 restarts in any 24 hours
   stays. Unchanged: the cool-down, the restartable stops, the same-batch rule of D-EA1-L11 and every stop that waits for
   the owner; route, 2 connections, 25 ids, back-off, samples, fetch order, thresholds and words.
3. **Tests** (`test_ea1a_keepalive_l12.sh` with the stand-ins of D-EA1-L11; output `test_ea1a_keepalive_l12.out`;
   scratch directories, no network, the real processes never matched): the revised watchdog passes 16 of 16. A to D and F
   are L11's tests, unchanged. E1 to E5 replace L11's test E, which expected GAVE UP at the cap: 8 restarts in 24 h,
   oldest leaving the window in 12 s (waits, logs the right time, restarts as the 8th after the window frees and the
   cool-down); 9 restarts (waits for the second-oldest); `KEEPALIVE_STOP`, `STOP_REQUEST` and a changed `FETCH_STATE`
   during the wait (ends, gives up, does not restart). The same tests on the watchdog it replaces (L11, origin da37a9eafc)
   pass A to D and F and fail all 8 checks of E1 to E5, as they must. A first run of the test file failed E1 and E2 for
   two faults in the test, not in the watchdog: the script's clock was read once at its start, so after tests A to D the
   seeded oldest restart was already outside the window, and the pattern for a real restart needed a pid the stand-in
   fetch no longer had. Both fixed (a fresh clock per E test; a pattern that excludes only the seeded lines) before the
   run archived here.
4. **Swap**: code and tests pushed first (origin 9e8a426d93). The running watchdog (started 02:13 UTC) kept reading its
   own copy of the file, so the in-place change did not touch it. It made its seventh restart in 24 hours at 15:32:23 UTC
   (A1 batch 209). It was then ended while the restarted fetch and driver ran, and the new watchdog was started at
   15:32:51 UTC. Its start line reads "from the log: 7 restarts in 24 h, last restart's batch 'A1 batch 209'". Free disk
   at 15:25 UTC was 163.2 GB by the watchdog's measure (df) and 167.1 GB by the fetch's: both floors are 150 GB.

## D-EA1-L13 (lead, owner decision 2026-12-05e "RV first", about 20:27 UTC): phase A paused for the epoch-RV fetch

1. **Decision** `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-05e_DR4EA1_EPOCH_RV_FIRST.md`, committed alone before the
   code (origin 0d0187a313), under the GO of 2026-12-05d (origin ab41d47cde). Sizing origin ed8faaba42: 10,535 stars with
   `external_apparent_grvs` <= 14; 422 anonymous requests for both products. Controls' RVs are not covered (sized only,
   origin 32ba9122d5).
2. **A conflicting relay, and a withdrawn first pause.**
   - The pause files went in at 20:29 UTC. At about 20:31 the coordinating chat relayed a paste of outside advice that
     the owner had sent there at about the same minute, with no words of his own: "put remaining astrometry first and
     epoch-RV second".
   - The lane asked the owner in its chat which stood, and withdrew the pause before it took effect. The watchdog had
     ended on `KEEPALIVE_STOP` at 20:33:13; `STOP_REQUEST` was removed at 20:33:18, while both fetch workers were in
     1,200 s back-offs and had not read it. A new watchdog started at 20:33:29 and rebuilt "8 restarts in 24 h, last
     restart's batch 'A1 batch 211'".
   - At about 20:34 the coordinating chat withdrew its relay: the owner's typed answer in this chat outranks the paste.
     The pause files went back in at 20:34:37.
3. **Code** (`ea1rv_fetch.py`): phase A's transport and failure rules, with phase A's watchdog rules inside the same
   process (cool-down 1,800 s after a refusal stop; at most 8 resumes in any 24 hours, waiting for the window at the
   cap; a STOP for the owner when the same batch causes two refusal stops in a row while other requests were delivered
   in the 4,200 s before).
   - Requests: at most 50 ids, 2 connections, anonymous.
   - Products: `EPOCH_PARAMETERS_RVS_SINGLE` (RS) and `_DOUBLE` (RD) for every batch. RS ids with no record are
     retried once (RR).
   - Its own data folder (`real_research/data/widebinaries/dr4ea1/rv/`), `STOP_REQUEST` and `FETCH_STATE`. Its bytes
     count against the lane's shared 60 GB transfer ledger.
   - Only each response's source_id column is parsed. No RV value is parsed, printed or summarised; the raw files stay
     unread until DR4RVV1's converter is committed (coordinating chat, origin 463675b24c).
4. **Tests** (`test_ea1rv_fetch.py`, output `test_ea1rv_fetch.out`). A local stand-in service with synthetic rows,
   scratch directories, no network beyond 127.0.0.1, waits scaled by 0.002.
   - The fetch passes 17 of 17, twice: a normal run; a service-wide refusal with a cool-down and resume; the cap waiting
     for the window; login; `STOP_REQUEST` during the cool-down; the same-batch rule; a kill and restart with no
     delivered batch requested again; persistent 429; ids not requested; the disk floor. Every run checks <= 50 ids per
     request and <= 2 requests at once.
   - Twins: with the same-batch rule removed, only T6 fails; with the cap made to give up, only T3 fails.
   - Earlier runs found three faults, all fixed before the archived run:
     - a kill and restart could leave the killed process's curl writing the same `.part` file (part and tmp names now
       carry the pid and thread);
     - two workers committing at once could race on the status tmp file and stop the fetch with an "unexpected error"
       (now under the lock, one tmp per thread);
     - the harness crashed on a timeout instead of failing the test.
   - Phase A's `ea1a_fetch.py` has the same latent status-file race. It has not fired there (requests are slow), and
     phase A's code is not changed here; a fix before phase A resumes needs its own departure.
5. **Format probe refused.** `ea1rv_probe.py` (two requests, one at a time, phase A stopped; prints column names and
   row counts only) was refused at 20:54 UTC: both connections were reset before any byte, the same refusal phase A
   sees. ESA's file format for these products is therefore not yet seen. If the first response is not ECSV / CSV with
   a `source_id` column, the fetch fails its parse five times and STOPS, keeping nothing (a safe failure); the parser is
   then adapted under a further departure.
6. **The run, the format, and the converter.**
   - The fetch started at 21:08:57 UTC on 12-05. ESA refused nearly everything overnight: one empty DOUBLE batch
     (HTTP 200, 0 bytes) at 21:10, and six cool-down resumes, within the cap of 8. Delivery resumed at about 08:12 UTC on
     12-06. By 08:20: 20 RS batches, 1,000 of 1,000 stars with records; 21 RD batches, all empty.
   - The SINGLE product's format was seen from one file's ECSV header only (column names, types, units, descriptions;
     no data row printed). Four points beyond DR4RVV1's D5 went to the coordinating chat, which committed them as
     DR4RVV1 departure D6 (origin 3c9b3dcde5) before the converter was written:
     - `rv_assumed_sb2` is set per transit;
     - `obs_time_rv` is in days, so t_yr = obs_time_rv / 365.25;
     - valid rows with unusable values are dropped, invalid rows are kept with nan;
     - duplicates are kept once, or the converter stops if the copies differ.
   - The converter `ea1rv_convert.py` transcribes D5 and D6. Three readings of the lead's, stated in its docstring
     before any value:
     - an empty `rv_invalid_reason` is read as 0 and counted;
     - an empty or unreadable `rv_validity_flag` stops it;
     - the star-level `rv_assumed_sb2` and bit-62 flags use every row except bit-15 rows, and the report counts the
       stars whose flag comes only from bit-11 rows.
   - Tests (`test_ea1rv_convert.py`, output `test_ea1rv_convert.out`; synthetic files only; also reads the output with
     DR4RVV1's own `rvv1_score.read_epochs`): 23 of 23.
   - Twins: each fails the test aimed at it:
     - dropping invalid rows without a finite RV fails C1's nan check and the reader check;
     - removing the per-star unit guard fails H1;
     - setting `invalid_scatter` from bit 9 regardless of validity fails C1's valid-bit-9 check.
     Each twin also fails G1 only because a copy outside the repository cannot find the real data folder.
   - The converter is committed here before any epoch-RV value is read. It refuses to run on real data unless the
     fetch reads DONE and the file is committed and unchanged.

7. **A disk-floor stop and a restart.**
   - The fetch stopped itself at 17:54:00 UTC on 12-06 ("free disk 149.4 GB < 150 GB"; df read 145.9 GB at 17:54:23),
     after 89 of 211 batches of each product: 4,450 of 10,535 stars, all with SINGLE records (174,896 rows), one with a
     DOUBLE record. ESA had answered HTTP 503 at 17:44, its first 503s.
   - The cause was swap (14.3 GB), from the coordinating chat's compute lanes while the owner's local model held about
     22 GB. The RV data were 19 MB. The coordinating chat paused its lanes at 17:55 UTC.
   - Free disk then held at or above 155 GB (df) for 10 minutes, and the fetch was restarted with the same command and
     limits from its manifest at 18:09:55 UTC (pid 21307), as the lead's call (precedents D-EA1-L02, L06). It met HTTP
     503 at once.
   - This run uses `ea1rv_fetch.py` as revised by D-EA1-L14.

## D-EA1-L14 (lead, 2026-12-06 about 08:30 UTC, phase A paused): three races in the fetch's bookkeeping fixed before phase A resumes

1. **Found** while testing the epoch-RV fetch (D-EA1-L13 item 4). No rule, limit, order or word changes; bookkeeping only.
   Each race can stop a fetch with "unexpected error ... FileNotFoundError", and the watchdog then gives up for the owner
   ("stop not restartable"). None had fired in phase A.
   - Two workers committing at once wrote the same status tmp file.
   - The data-folder size walk failed when another worker renamed or deleted a `.part` / `.tmp` file during it.
   - The commit re-read the manifest outside the lock, while the other worker could be appending.
2. **Code.**
   - `ea1a_fetch.py`: status written under the lock, with one tmp file per thread; `dir_bytes` skips a file that vanishes
     during the walk; the commit reads the manifest under the lock.
   - `ea1rv_fetch.py`: the commit reads the manifest under the lock (its status write was already fixed in L13).
3. **Tests.**
   - Race test (`test_ea1a_status_race.py`, output `test_ea1a_status_race.out`; two threads, 4,000 status writes, scratch
     paths only): the revised `ea1a_fetch.py` has 0 errors in each of 3 runs. Twin: the file it replaces (origin
     8589a53fc2) has 1,989 errors.
   - Phase A's split suite on the revised file: 23 of 23 (`test_ea1a_split_l14.out`; same stand-in service as
     D-EA1-L10).
   - The RV fetch's suite on its revised file: 17 of 17 (`test_ea1rv_fetch_l14.out`).
4. **When it takes effect.** The running RV fetch (started 21:08:57 UTC on 12-05) keeps the code it loaded, so the
   commit-read fix applies to it only if it is restarted. Phase A resumes on the revised `ea1a_fetch.py` with the same
   command and limits.

## D-EA1-L15 (lead, owner decision 2026-12-06 about 22:54 UTC, read first-hand): the remaining epoch-RV stars from ESA's bulk files

1. **Decision** `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-06_DR4EA1_RV_BULK_ROUTE.md`, committed alone before the
   code (origin f7442c2a6d).
   - The owner's words were typed in the coordinating chat: "we need RV rigorously bro quit holding me back". This
     lane read them first-hand in that session's transcript, right after it told him the bulk route needed his answer.
   - The coordinating chat's DR4RVV1 departure D8 (origin 54a225d318) allows the second source under its four
     conditions.
   - DataLink was stopped (`rv/STOP_REQUEST`, 22:56:50 UTC) so that no batch comes from both sources.
2. **Code** `ea1rv_bulk.py`, in four modes, in order:
   - **plan:** the two size listings and MD5 lists; each star mapped to its file by the HEALPix level-12 path of its
     source_id (the longest listed region that prefixes it).
   - **check:** D8 item 2. Identifiers only: for regions rich in stars already fetched through DataLink, the multiset of
     transit_id per star in the bulk SINGLE files against the DataLink files. Any difference: exit, no run.
   - **run:** needs the check's pass and D8's commit. Up to 4 downloads at once, each MD5-verified (one re-download,
     then STOP), read for the target stars' rows, written to a per-file extract, then deleted. The transfer cap is
     90 GB; the 150 GB disk floor and `bulk/STOP_REQUEST` stop it; HTTP failures are retried 4 times, then STOP.
   - **assemble:** per missing DataLink batch, RS / RD batch files with the same columns. Their records go into
     `rv/manifest.jsonl` with `"source": "bulk"`; `rv/star_source.csv` names every star's source (D8 items 1 and 3);
     `rv/FETCH_STATE` becomes DONE once every batch of both products exists.
   - Values are written, never printed. The converter (origin 6b9109be36) runs unchanged.
3. **Tests** (`test_ea1rv_bulk.py`, output `test_ea1rv_bulk.out`): a local stand-in repository with synthetic Parquet
   files in the real 32-column layout; no Gaia file opened.
   - 19 of 19, covering: plan; run refused before the check; check passes; run with MD5, the cache emptied and at most
     4 downloads at once; reuse of the check's cached file; the ledger; resume; assemble, with missing stars, no star
     of no interest, and the per-star source list; the committed converter reading DataLink and bulk batches together;
     a check that fails on one differing transit; the D8 guard; MD5 mismatch twice; the cap; the disk floor; two 503s
     retried; `STOP_REQUEST`.
   - Twins: with the MD5 check removed, only B4 fails; with the check made to always pass, only B2 fails.
4. **The row-selection check passed** before the run (origin 935019f8c3): regions 413, 410, 403 and 411, 0.90 GB.
   - 310 DataLink-fetched stars compared on identifiers only, all identical: 9,010 rows on each side.
   - The run started at 23:04:25 UTC with `--d8 54a225d318`. It streams 404 SINGLE and 303 DOUBLE files (74.9 GB),
     which hold only 49 of the 4,450 DataLink-fetched stars, all in one region.
5. **DR4RVV1 departure D9** (origin 87c25d2b49) fixes how D8 item 2 is applied. This lane added, after the run started
   and without touching it:
   - `check2-select`: D9's pick rule, from metadata alone. Round-robin over HEALPix base pixels in rising order, each
     taking its region with the most fetched stars not yet checked. "The lower region number" in a tie is read as
     string order of the region names. It stops before 3.0 GB or the 90 GB cap.
   - `check2`: refuses unless the picked list is committed unchanged as `ea1rv_bulk_check2_regions.json`, then makes
     the same identifier-only comparison.
   - D9 item 4 in `assemble`: if more than 1 % of the bulk-source stars have no SINGLE row, `rv/FETCH_STATE` is not
     set DONE (so the converter refuses) until a further departure.
   - Tests: 25 of 25. Twins: with no MD5 check, B4 fails; with both checks always passing, B2 and B8 fail; with
     D9 item 4 ignored, B1 fails.

## D-EA1-L16 (lead, 2026-12-07 01:19 UTC): phase A's resume stopped on the shared transfer cap; its driver stopped before S5

1. **What happened.** The epoch-RV fetch read DONE at 01:13:36 UTC on 12-07 (D-EA1-L15; DataLink 4,450 / bulk 6,085
   stars). Phase A then resumed with its usual command at 01:19:13: fetch, driver, then watchdog.
   - The fetch stopped at once: "STOP: transfer cap: 89.88 GB of 60 GB used". The lane's transfer ledger is shared,
     and the RV bulk route brought it to 89.88 GB (DataLink 1.00, bulk 88.88). `ea1a_fetch.py` still holds the
     original 60 GB cap; the owner's 2026-12-06 decision raised the lane's cap to 90 GB for the bulk route.
2. **The driver was stopped before S5.**
   - `ea1a_driver.sh` treats "STOPPED: transfer cap" as the end of the fetch and goes on to S5-S7 with what was
     delivered. Here that would have screened 5,295 of 39,961 planned stars, against the owner's "No, full run only"
     (decision 2026-12-05b).
   - The driver (started 01:19:13) was killed at 01:19:43, during its first 600 s wait; its log shows "driver start"
     and nothing after. The watchdog is ended by `KEEPALIVE_STOP`, and `STOP_REQUEST` is back in place.
   - No S5 output exists, and no epoch-astrometry statistic was computed.
3. **What phase A needs.** About 6 GB more through DataLink (about 0.18 MB per star over the 34,666 planned stars not
   yet fetched). The ledger is at 89.88 GB, so finishing needs the cap at about 96 GB. Raising the cap, or counting
   the RV bulk bytes apart from phase A's cap, is the owner's call. Until then phase A holds; nothing is lost.

## D-EA1-L17 (lead, owner decision 2026-12-07 about 01:28 UTC, read first-hand): the transfer cap is 100 GB; phase A resumes

1. **Decision** `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-07_DR4EA1_CAP_100GB.md`, committed alone before the code
   (local afc0c3f4a8): "raid the cap i dont give a fuck", read as the 100 GB put to him.
2. **Code.** `ea1a_fetch.py`: `CAP_BYTES` changes from 60e9 to 100e9, and the docstring, stop message and status line
   now print the constant. No other line changes; the stand-in tests do not exercise the cap's value. Syntax checked.
3. **Headroom.** The ledger is at 89.88 GB, leaving about 10.1 GB, against about 6.1 GB that phase A still needs (about
   0.18 MB per star over 34,666 stars). If the cap were still reached before the planned stars are in, the driver must
   not go on to S5 ("No, full run only"): the lead stops it, as in D-EA1-L16.
4. **No bulk alternative.** ESA's epoch astrometry is 62 TB in all, and the remaining stars (20,000 random field stars,
   5,109 controls and 9,557 catalogue stars) are spread over the sky. A bulk read would touch a large share of that,
   far beyond 100 GB, so phase A stays on DataLink (anonymous, 2 connections). DataLink answered 503 at 01:27 UTC, so
   the watchdog's failed-batch restarts apply.

## D-EA1-L18 (Carl's decision 2026-12-25, about 12:05 UTC): the free-disk stop is 25 GB; the fetch resumes for the comparison stars; no reading

1. **Why it stood still.** The fetch stopped itself on 2026-12-09 at 14:21 UTC on the 150 GB floor (132.3 GB free) and the
   watchdog gave up, as its rules say. 14,395 of the 39,961 planned stars were in. Free disk is now about 36 GB.
2. **Decision.** Carl lowers the floor to 25 GB and restarts the fetch.
3. **What is left.** 25,539 stars: 457 catalogue stars, 5,104 controls, 19,989 field stars (11 counted twice). At the
   last files' size (0.176 MB a star, 0.064 MB kept) that is about 4.5 GB fetched and 1.6 GB kept. The shared ledger is
   at 91.46 GB, so it would end near 96 GB under the 100 GB cap. At the last session's 134 stars an hour: about 8 days.
4. **Code.** `ea1a_fetch.py`: `MIN_FREE` 150e9 -> 25e9; its messages now print the constant. `ea1a_keepalive.sh`: the
   same floor, and a switch `EA1_KA_NODRIVER=1` with which a restart starts the fetch only. Phase B's fetch
   (`ea1b_fetch.py`) still asserts the old floor and cap, so it refuses to start: the new floor does not reach it. The
   two epoch-RV programs keep their own 150 GB.
5. **No reading follows by itself.** The driver (S5 to S7, which opens the pair velocities and commits) is NOT started.
   It was written to go on as soon as the fetch reads DONE. Whether it runs, and any use of these stars by lane WBM15,
   needs its own step, with rules committed first.
6. **Checks before the restart** (stand-ins, no network): with 24.9 GB free the fetch stops before any request, with
   25.1 GB it goes on; the watchdog restarted a stand-in fetch after a refusal and started no driver; the split test
   passes 23 of 23.

kappa = 1/2 FITTED; footings never pooled; adopts nothing.
