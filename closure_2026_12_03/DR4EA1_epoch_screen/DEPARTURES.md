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
