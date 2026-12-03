# DR4EA1: frozen criteria for the Gaia DR4 epoch-astrometry companion screen

**Status: FROZEN when this file is committed (alone).** Owner decision 2026-12-03c
(`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-03c_DR4EA1_EPOCH_SCREEN.md`). Committed before any epoch row, DataLink
product or data-file byte for this lane is fetched, and before DR4CS1's single unsealing. kappa = 1/2 FITTED; footings
never pooled; not theory closed. Nothing adopted. No sentence here says data confirm, support or rule out a theory.

**What the screen can do, stated first and repeated in every result:** by the draft's own power section, this screen
cannot separate Newton from a 10 % boost at 3 sigma, on the 250 pc sample or in the shell. Companions at 30-1,000 AU,
which carry most of the modelled velocity bias, are invisible to 66 months of astrometry at 100-500 pc. What it can
measure is how much of the excess sits in companions with periods below about 200 years.

## 0. What is incorporated, and what changes

The draft `closure_2026_12_03/DR4EA1_epoch_astrometry_companion_screen_DRAFT/PREREGISTRATION_DRAFT.md` (commit 65d28bbc65,
sha256 8c3ec86f230c6136bc74995ec53c97b544bd915cf603c55c6c6a227c2cc32fe7) is frozen by reference: sections 1 (detector,
statistics D1-D3, null calibration from field stars only, threshold), 2 (positive controls P1-P4 with their pass marks,
injection map, twins), 3.1-3.2 (statistics; the 250 pc run POST HOC), 5.1 (the companion population fixed for H4-EA),
6 (data request) and 7 (not allowed; must report) hold as written, **except** as this file says. Where they differ, this
file governs. The draft's section 5.2-5.4 (power) is planning text.

Changes and filled blanks, all fixed before any data:

1. **Section 8 choices** (owner decision 2026-12-03c, the draft's recommendation at each): O1 FAR 3 % per star (0.3, 1 and
   10 % printed as information); O2 phase A runs, POST HOC; O3 pass marks as written; O4 H4-EA from the x 1.0 population,
   x 0.5 and x 1.5 printed; O5 raw field epoch rows kept for the injection subset only; O6 E and E1 are registered
   secondaries in the shell; O7 no DR5 filing now; O8 DataLink needing a login stops that part for the owner; O9 no
   acceleration-differential control.
2. **Seeds and samples:** phase A field calibration = 200,000 stars drawn uniformly at random with
   `numpy.random.default_rng(20261206)` from the field of section 1.3 (25 <= d < 250 pc, |b| > 15 deg, not a component of
   any cut-6 candidate pair at any distance, RUWE < 1.4 and ipd_frac_multi_peak <= 2 by themselves) in the 12-02 base
   extract; the injection subset = 50,000 of them by `default_rng(20261207)`. Phase B field = 200,000 shell field stars
   (250 <= d < 500 pc, the same definition on the DR4CS1 shell base extract) by `default_rng(20261208)`. Positive-control
   stars (P1-P4) as section 2.1 defines them, capped at 20,000 by `default_rng(20261209)` if more exist.
3. **The shell test follows the frozen DR4CS1 criteria**, not the DR4CS1 draft that section 3.3 cites:
   `closure_2026_12_03/DR4CS1_shell_250_500pc/FROZEN_CRITERIA.md` with owner decisions 2026-12-02r / 12-02s / 12-03 /
   12-03b. So H1b = T'_f from the conditioned shell mocks (T = 1.1375 canonical, 1.1575 alt), the word "TONIGHT'S SIZE
   REPLICATED" reads **THE 250 PC SIZE REPLICATED** and "SMALL BOOST, SMALLER THAN TONIGHT'S" reads **SMALL BOOST, SMALLER
   THAN THE 250 PC SIZE**, and the reference mocks are conditioned on the builder's cuts. E (R + both stars pass) and E1
   (C1 + E) are registered secondaries printed beside DR4CS1's words; **they never change DR4CS1's primary word (R) or its
   C1 / C2 words.** H4-EA replaces H4 for E and E1 only.
4. **Timing, stated plainly.** These rules are frozen before DR4CS1 unseals. DR4CS1's single scoring run will print the
   shell's R / C1 / C2 words before E and E1 can be scored (phase B needs its own fetch). The screen's thresholds come from
   field stars only, and each shell star's pass / fail is computed and committed before E or E1 is scored, so no rule
   here can depend on shell velocities. But E and E1 are scored on a shell whose aggregate numbers have been seen; every
   E / E1 table carries the line "registered before DR4CS1 unsealed; scored after DR4CS1's aggregate words were printed".
5. **Phase B is held.** Its GO line (draft section 6) needs the owner's own word; nothing for phase B is fetched before it.
6. **Transport limits.** DataLink at most 2 connections. Selective bulk reads count against the 8-connection limit to ESA's
   bulk repository shared with DR4CS1, and DR4CS1 goes first. Anonymous access only; if DataLink refuses (HTTP 429) or asks
   for a login, the lane stops that part and reports. Stop and report if free disk falls below 150 GB.
7. **Leak audit (S2), done before this commit:** no code in any lane since 2026-12-01 reads epoch_astrometry or calls
   DataLink (the only mentions are in audit / test files that record nss_epoch_flags as DataLink-only). spurious_signal
   columns were read by VET1 (astro_scanangle_sig35 for the 250 pc catalogue stars, published 12-02) and by DR4CS1's fetch
   lane (VET1 columns for shell components); neither is a statistic of this screen (D1-D3 come from epoch rows only).
   Result: NO LEAK.

## 1. Order of steps (replaces the draft's section 0 from S3 on)

| step | what |
|---|---|
| S1 | this file committed alone |
| S3 | GO DR4EA1 PHASE A recorded in `OWNER_APPROVAL_DR4.md` (own commit) |
| S4 | phase A fetch: A1 250 pc catalogue components, A2 positive controls, A3 field calibration + injection set, A4 information columns |
| S5 | K checks, null calibration, positive controls, injection map, twins: committed with hashes before any pair statistic |
| S6 | H4-EA committed |
| S7 | 250 pc POST HOC run (information only; labelled POST HOC on every row) |
| S8 | phase B, only on the owner's own GO word: shell components and shell field stars, S4-S6 again, then the shell words for E / E1 |
