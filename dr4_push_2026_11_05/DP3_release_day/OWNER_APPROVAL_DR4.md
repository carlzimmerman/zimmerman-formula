# Owner approvals for Gaia DR4 release-day steps

Written by the session on the owner's words in chat. One line per approved step, beginning `GO <step>`; the wrapper
(`dr4_release_day.sh --run`) and `spm1_fetch_pm.py --release dr4` read only those lines. kappa = 1/2 FITTED; footings
never pooled; not theory closed.

Owner's words in chat, 2026-12-01 10:47 EST: "GO G1 and GO SPM1". Scope as stated to the owner in the same session
before the words were given:

GO G1 2026-12-01 owner "GO G1": save ESA's published Gaia DR4 data model (URL, UTC, sha256) into release_2026_12_02/datamodel/; one page / PDF, a few MB; anonymous; on or after the archive opening 2026-12-02 06:00 EST
GO SPM1 2026-12-01 owner "GO SPM1": spm1_fetch_pm.py --release dr4; tables gaiadr4.dr3_neighbourhood, gaiadr4.gaia_source, gaiadr4.all_source_astrometry (fallback only); 120,309 identifiers; ~241 + ~241 sync queries of 500 ids; ~120,000 rows, < 20 MB; anonymous; on or after 2026-12-02 06:00 EST

Owner's words in chat, 2026-12-01 ~10:50 EST: "Yes, approve them" (to: "approve G3, G5 and G7 tonight as well", with the
sizes and the suggested G7 caps stated in that question):

GO G3 2026-12-01 owner "Yes, approve them": DP5 fetch_extract_dr4.py --release dr4, 12 sky chunks + Sigma_18 map from gaiadr4.gaia_source (frozen WHERE); ~7 M rows, ~620 MB, ~2.8 h; anonymous async; on or after 2026-12-02 06:00 EST
GO G5 2026-12-01 owner "Yes, approve them": DP5 fetch_nss_dr4.py, the 6 Amendment 17 counted nss_* tables + all_source_flags non_single_star join, inlist transport of the sample ids; < 10 MB; anonymous; on or after 2026-12-02 06:00 EST
GO G7 accepted_mb=2540 received_mb=3100 max_queries=58900 2026-12-01 owner "Yes, approve them": q1_cones_dr4.py neighbour-cone fetch (cut 13, Amendment 16(b) primary), dr4_all_source; central ~39,000 queries, ~1.7 GB accepted, ~47 h serial; caps 1.5x central as suggested; optional tables not searched (Q10); on or after 2026-12-02 06:00 EST

Owner's words in chat, 2026-12-01: "Yes, approve them" (to: "approve G4 and G6 too?", with G4 and G6 described in that
question, and that G7 then starts on the caps above without the G6 pre-brief being read to the owner first):

GO G4 2026-12-01 owner "Yes, approve them": build_catalog.py --release dr4, stages A-F offline (~16 min), its own stage G fetches correlations (information only); small; anonymous; on or after 2026-12-02 06:00 EST
GO G6 2026-12-01 owner "Yes, approve them": dry_run_driver.py --release dr4 --cut13 extract-builder --dump-candidates (stage-G correlation fetch, ~3,000 ids per 1,000 pairs), Q1 pre-brief and plan-only; small; anonymous; on or after 2026-12-02 06:00 EST. Owner accepted that G7 may start on its recorded caps without the pre-brief read first; the pre-brief is still written and reported.

Decided earlier (2026-11-15b T3), not a new approval:

SKIP G2 access stays anonymous, as rehearsed; no login hook

Owner's words in chat, 2026-12-01: "approve G8, G10, G11, G11S too" (scope as the runbook table and wrapper describe each
step; read by the session before writing these lines):

GO G8 2026-12-01 owner "approve G8, G10, G11, G11S too": primary build, dry_run_driver.py --release dr4 --cut13 cones-literal (explicit) --allow-network, through dp6_with_a17.py; stage-G correlation fetch, minutes; --corr-transport sync only if async fails, recorded; anonymous; on or after 2026-12-02 06:00 EST
GO G10 2026-12-01 owner "approve G8, G10, G11, G11S too": Amendment 18 seed sweep, seed_sweep.py --release dr4 --mode g-only --K 50 --cut13 extract-builder --fit --ladder --allow-network --tag dr4_g50, then seed_label.py --evaluate; ~100 pipeline fits, ~1-2 h; delta correlation fetches; anonymous; on or after 2026-12-02 06:00 EST
GO G11 2026-12-01 owner "approve G8, G10, G11, G11S too": NSS-off rung (only if DP1 reads REPRODUCED), nss_off_rung.py --release dr4 --cut13 cones-literal --missing-cones extract-fallback --allow-network, then dp8_fallback_count.py; DR3 peak 4.25 GB; stage-G correlation fetch; anonymous; on or after 2026-12-02 06:00 EST
GO G11S 2026-12-01 owner "approve G8, G10, G11, G11S too": seed-mean NSS-off sweep through DP8's dp8_seed_mean_release.py --release dr4 --cut13 cones-literal --fit-path pipeline --K 50 --rung-missing-cones extract-fallback --allow-network (only if G11 built the rung and DP8's q1_launcher_check is PASS); ~70-80 min offline, RSS 4-5 GB; delta correlation fetches; anonymous; on or after 2026-12-02 06:00 EST

Owner's words in chat, 2026-12-01: "approve G14 too" (G14 described to the owner in the previous reply as the once-only
scoring run on the DR4 catalogue that refuses a second run):

GO G14 2026-12-01 owner "approve G14 too": THE ONCE-ONLY CFG825 RUN, python3 -B campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r.py --dr4 pairs_dr4.csv (registered catalogue, --declare-neutral non_single_star, D7 N5); writes cfg816_r_dr4_results.json and refuses a second run; any later change is a Departure; offline, seconds (B = 2,000); only after G8, O12 and the pair table are built; on or after 2026-12-02 06:00 EST

Owner's words in chat, 2026-12-02: "Yes, approve the wider G5 fetch" (to: widen GO G5 from "the 6 counted tables +
all_source_flags" to the cut-12 fetch as now placed, 16 counted tables plus 3 diagnostic tables, still small). This
line widens the scope of the G5 line above; it is not a new step:

GO G5 2026-12-02 owner "Yes, approve the wider G5 fetch": DP5 fetch_nss_dr4.py --transport inlist on the sample's component ids, the 16 counted tables (A17's six; nss_acceleration_astro_supp, nss_multiple_orbits_supp, nss_two_body_orbit_supp, nss_resolved_pair_supp; bh_two_body_orbit, rvs_two_body_orbit, resolved_pair_orbit, rv_combined_orbital_solutions, rv_constrained_multiple_systems, rv_constrained_single_systems; decisions 2026-12-02 and 12-02b) + the 3 A17 diagnostic tables (nss_masses, nss_multiplicity, optical_pair) + the all_source_flags non_single_star join; preceded by SELECT DISTINCT solution_type on nss_resolved_pair and nss_resolved_pair_supp; < 50 MB; anonymous; after G3/G4

Owner's words in chat, 2026-12-02 ~09:30 EST: "log me in then bro", then "Yes, I have one" (after ESA's anonymous queue
refused every job from 06:00 EST). The fetches above run logged in to the owner's ESA Gaia archive account through
dr4_push_2026_11_05/DP9_gaia_login_hook/ (credentials file written by the owner, never read by the session). Where a GO
line above says "anonymous", the same step now runs logged in; nothing else in any line changes. This reverses decision
2026-11-15b T3 for the release-day fetches.

Owner's words in chat, 2026-12-02 about 14:28 UTC, to the second lead session: "Yes, go ahead" (to: "Shall I go ahead with
ESA's bulk files as the transport, starting with the Milky Way fetch?", with the tables, transfer sizes and costs stated in
that message; full text in `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02c_DR4_BULK_TRANSPORT.md`). No wrapper step or
script reads the line below; it records the download approval for lane DR4BLK1:

GO BULK 2026-12-02 owner "Yes, go ahead": ESA bulk-download repository https://cdn.gea.esac.esa.int/Gaia/gdr4/ (VOParquet, anonymous HTTPS) as transport, a release-day departure, transport only; Milky Way proper motions (Dr3Neighbourhood, GaiaSource, all-source astrometry) at most ~70 GB transferred; wide-binary base extract (GaiaSource, the frozen G3 SELECT and WHERE) ~100-150 GB; multiple-star tables a few GB; neighbour cones a few GB to tens of GB; only filtered rows kept; archive spot-check when ESA's queue admits a query, the archive governing any difference

Owner's words in chat, 2026-12-02: "Keep cut, measure it" (to the cut-13 duplicate question; decision 2026-12-02d,
section 2):

GO DUP1 2026-12-02 owner "Keep cut, measure it": report-only id query (inlist, sync) on the neighbours that caused cut-13 rejections in G8, columns source_id, astrometric_duplicate_source_id, spurious_class from gaiadr4.all_source_astrometry; information only; small; logged in; after G8

Owner's words in chat, 2026-12-02: "Yes, wait for it" (to: "Should G14 wait for the 1,000-pair bulk-vs-archive comparison
to read identical before it runs?", after the owner's "yes use the bulk files for the cones", decision 2026-12-02e).
Condition on the GO G14 line above, recorded before any cone or catalogue exists: G14 (the once-only CFG825 run) runs on
a catalogue built with bulk cones only after DR4BLK1's archive spot-check C7 (archive cone units covering >= 1,000 pairs,
compared row for row with the bulk cones) reads TRANSPORT IDENTICAL. If it reads TRANSPORT DIFFERS, G14 waits for the full
archive cone fetch and runs on the catalogue built from it. The session does not start the wrapper past O12 before C7's
word exists.

Owner's words in chat, 2026-12-02: "or do both bro.. i want to see if we can spot anything but we need the rawest one you are doing now too and i want to see what it shows" (decision 2026-12-02h):

GO VRUWE 2026-12-02 owner "or do both": inlist sync query of source_id, ruwe from gaiadr4.all_source_astrometry for the NULL-ruwe stars among the stage-F pair components; small; logged in; information-only variant build after G6

GO VET1 DR3 2026-12-02 owner "yes publish v2.0 and go on vet1" (second lead session, about 23:20 UTC): lane VET1 check K2, the 25 anonymous synchronous queries of closure_2026_12_01/VET1_dr4_information_vetoes/k2_dr3_queries.adql against gaiadr3.gaia_source (12,420 source_ids of the local DR3 catalogue; columns source_id, rv_nb_transits, rv_renormalised_gof, rv_chisq_pvalue); a NON-SCORING code-path test, never a result.

GO VET1 2026-12-02 owner "yes publish v2.0 and go on vet1" (second lead session, about 23:20 UTC): lane VET1's per-star DR4 fetch exactly as its frozen criteria and DR4 spec define it, for the stars of the registered primary catalogue wide_binaries_dr4.csv (sha256 43badf73ec687097...); information only, no verdict weight for any theory, changes no registered label; anonymous access. Row V1's reading (R0 to R4) is NOT chosen by these words and stays the owner's to choose.

Owner's words in chat, 2026-12-02 (relayed verbatim by the second lead session): "approve" (to the DR4CS1 pre-registration with outer limit 500 pc and to its GO DR4CS1 FETCH line; decision 2026-12-02s); confirmed 2026-12-03 about 00:10 UTC in the DR4CS1 side session's own chat: "GO, start the fetch (Rec.)" (to the line below with transfer about 160-220 GB, 17-45 GB kept, 8-20 h; decision 2026-12-03), after the frozen criteria (closure_2026_12_03/DR4CS1_shell_250_500pc/FROZEN_CRITERIA.md) and the leak audit (NO LEAK FOUND) were committed. DR3 proper motions: "Yes, via release session (Rec.)" (id-list queries run by the release-day session under the owner's login; this session never uses it):

GO DR4CS1 FETCH 2026-12-03 owner "approve" / "GO, start the fetch (Rec.)": base extract for 250 <= d < 500 pc (WHERE as W1 with parallax > 1.75 mas) from ESA's bulk files; chance-alignment scores by the DR4SF1 needed-pairs route; all multiple-star tables counted on 12-02; neighbour cones by the W3 route; VET1 columns and DR3 proper motions for the shell's candidate components and field-calibration stars; cap 300 GB; the catalogue's velocity column stays sealed until the S8 checks pass.

Owner's words, 2026-12-03 about 03:25 UTC, typed in the coordinating session's chat and relayed verbatim (decision 2026-12-03c): "the Milky Way "design B" fetch, the epoch-astrometry screen draft, the bare-law paper, and the slight-rise lane. yes to all i want my mac cranking" (to the list 'Waiting for your word, no rush: the Milky Way "design B" fetch, the epoch-astrometry screen draft, the bare-law paper, and the slight-rise lane.'). Read as approving the DR4EA1 draft and its phase A line; phase B is held for his own word. Recorded after DR4EA1's frozen criteria (closure_2026_12_03/DR4EA1_epoch_screen/FROZEN_CRITERIA.md) and its leak audit (NO LEAK):

GO DR4EA1 PHASE A 2026-12-03 owner "yes to all i want my mac cranking" (relayed): DataLink EPOCH_ASTROMETRY (DATAMODEL_GAIA) from the ESA Gaia archive for the 14,832 catalogue stars, about 20,000 positive-control stars and 200,000 field stars at 25-250 pc chosen as the frozen criteria fix (seed 20261206); page-selective bulk reads of spurious_signal, all_source_flags and all_source_astrometry columns for those stars from ESA's bulk files; at most 2 DataLink connections, bulk reads within the shared 8-connection limit with DR4CS1 first; transfer cap 60 GB; about 6 hours; under 15 GB kept; anonymous only (a login request stops the step); the catalogue's velocity column is not opened before the S5 and S6 outputs are committed; every 250 pc number is labelled POST HOC.

GO MWD1 FETCH 2026-12-03 owner "the Milky Way "design B" fetch, the epoch-astrometry screen draft, the bare-law paper, and the slight-rise lane. yes to all i want my mac cranking" (relayed verbatim by the coordinating session; decision 2026-12-03c): lane MWD1 design B as frozen in closure_2026_12_03/MWD1_milky_way_decision_design/FROZEN_CRITERIA.md (sha256 44fc61c4ac9753b79bd7eabea36f192594f8b9bd3794175c0c328c9a1ebcafaf): one COUNT query, then logged-in chunked TAP jobs on gaiadr4.gaia_source (the columns and WHERE of criteria section 5; stop above 20 M rows; about 2-5 GB) and the Zhang+23 XP parameter catalogue from Zenodo (about 41 GB), both kept outside the repo; information only beside SB1, self-built only; no other table; no wide-binary file touched; the release-day session's login used only through the DP9 hook, never read by this lane.

Owner's words in the DR4CS1 / DR4EA1 side session's chat, 2026-12-03 about 20:28 UTC: "approve phase B for the epoch screen" (decision 2026-12-03h; sizes as that file states, the smaller-field decision 2026-12-03f applied):

GO DR4EA1 PHASE B 2026-12-03 owner "approve phase B for the epoch screen": DataLink EPOCH_ASTROMETRY (DATAMODEL_GAIA) from the ESA Gaia archive for the 26,222 components of the DR4CS1 R sample and 20,000 shell field stars (250-500 pc, default_rng(20261208) prefix); after phase A, on the same at most 2 DataLink connections; anonymous only (a login request stops the step); transfer cap 60 GB; about 7 GB and about 11 days at the measured rate; the shell's E / E1 sets are scored only after phase B's S4-S6 calibration is committed, with the line "registered before DR4CS1 unsealed; scored after DR4CS1's aggregate words were printed".
