#!/usr/bin/env python3
"""WBN1 "Gaia DR4 wide binaries, three days after release": read every number the note quotes from the record's committed files.

This is the one script of the note that needs the project's repository. It reads each source file as a git blob at ONE
pinned commit (PIN below: the public branch's head at the review revision), finds the line that holds each number,
checks that the exact source text is on that line, and writes

    data/facts.json      every fact: its exact source text, the numbers in it, path:line, the pinned commit, and the
                         printable forms the note may use (the build turns each used form into a TeX macro)
    data/c*.csv          the small tables the charts are drawn from (wbn1_charts.py reads only these)
    prereg/*             the six pre-registration files, copied byte for byte from the pinned commit
    data/prereg_manifest.json   their git blob hashes and the commit that last touched each, at the pin

Commit hashes and commit times quoted by the note are read with git at the pinned commit's history (each such commit
must be an ancestor of the pin).

    nice -n 17 python3 -B wbn1_sources.py

It writes only inside this folder. It uses no network.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import csv, hashlib, json, os, re, subprocess, sys

PIN = "d3d6d257aacb7455ac628ce19def6130169fa368"   # git rev-parse origin/main at the second-look revision (2026-12-05); earlier
# pins 9813359093 (first build), 4faabfa34e (review revision), c3d3b37961 (DR4TIA2); moved to include DR4TIA2's erratum
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(HERE, "data")
PRE = os.path.join(HERE, "prereg")

C5 = "closure_2026_12_05/"
OM = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out"
VP = "closure_2026_12_03/GAIA_DR4_VERDICT_PAGE_2026-12-03.md"
CS1 = "closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md"
PG1 = "closure_2026_12_04/DR4PG1_most_precise_gamma/RESULT.md"
TIA = C5 + "DR4TIA1_blind_triple_injection_audit/RESULT.md"
TIAO = C5 + "DR4TIA1_blind_triple_injection_audit/tia1_compare.out"
TS1 = C5 + "DR4TS1_companion_fingerprint_splits/RESULT.md"
TS2 = C5 + "DR4TS2_dynamical_signature_splits/RESULT.md"
TS3 = C5 + "DR4TS3_edge_with_measured_eccentricities/RESULT.md"
RW = C5 + "DR4RW1_ruwe_model_recalibrated_on_dr4/RESULT.md"
RWI = C5 + "DR4RW1_ruwe_model_recalibrated_on_dr4/INVENTORY.md"
FM1 = C5 + "DR4FM1_companion_model_fit_in_the_newtonian_window/RESULT.md"
PG3 = C5 + "DR4PG3_planted_density_template/RESULT.md"
RVD = C5 + "DR4RVV1_epoch_rv_stability_veto_prereg/"
RVC, RVDEP, RVR, RVF = RVD + "FROZEN_CRITERIA.md", RVD + "DEPARTURES.md", RVD + "RESULT.md", RVD + "rvv1_forecast.out"
FETCH = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-05e_DR4EA1_EPOCH_RV_FIRST.md"
GO = C5 + "OWNER_DECISION_2026-12-05d_EPOCH_RV_ASTROMETRY_FETCH_GO.md"
CORR = C5 + "OWNER_DECISION_2026-12-05d_EPOCH_FETCH_CORRECTION.md"
WBA = "closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md"
ERR = C5 + "DR4RW1_ruwe_model_recalibrated_on_dr4/ERRATUM_2026-12-05.md"
LIT4 = "closure_2026_12_04/DR4LIT4_post_release_scan_day_three/SCAN.md"
RES1 = "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_record_v2_0.json"
T2D = C5 + "DR4TIA2_velocity_free_companion_fit_then_blind_gamma/"
T2R, T2C, T2F = T2D + "RESULT.md", T2D + "tia2v_checks.out", T2D + "FROZEN_CRITERIA.md"
T2J, T2E = T2D + "tia2v_checks.json", T2D + "ERRATUM_2026-12-05.md"
GEX = C5 + "GEX1_the_question_is_gamma_explainer/"
GEXT, GEXZ = GEX + "GEX1_the_question_is_gamma_2026.tex", GEX + "GEX1_zenodo_metadata.json"
GEXR = GEX + "GEX1_record.json"
WBDZ = "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1.zenodo.json"
FIRZ = "closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1.zenodo.json"
XAZ = "closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1.zenodo.json"
PREREG_FILES = ["FROZEN_CRITERIA.md", "DEPARTURES.md", "RESULT.md", "rvv1_score.py", "rvv1_lib.py", "rvv1_forecast.out"]

# ---------------------------------------------------------------- facts: (key, path, text identifying the line, exact text on that line)
FACTS = [
    # 1. where things stood (registered; the release-day files, as GEX1 reads them)
    ("dr4.canonical.gamma", OM, "[canonical] gamma-hat", "gamma-hat 1.1375"),
    ("dr4.canonical.sigma_fit", OM, "[canonical] gamma-hat", "sigma_fit 0.0475"),
    ("dr4.canonical.sigma_b", OM, "[canonical] gamma-hat", "sigma_b 0.0629"),
    ("dr4.canonical.z_newton", OM, "[canonical] D2 rows", "(g-1)/sigma +2.19"),
    ("dr4.canonical.label", OM, "[canonical] LABEL", "LABEL: UNDECIDED"),
    ("dr4.alt.gamma", OM, "[alt] gamma-hat", "gamma-hat 1.1575"),
    ("dr4.alt.sigma_fit", OM, "[alt] gamma-hat", "sigma_fit 0.0487"),
    ("dr4.alt.sigma_b", OM, "[alt] gamma-hat", "sigma_b 0.0572"),
    ("dr4.alt.z_newton", OM, "[alt] D2 rows", "(g-1)/sigma +2.75"),
    ("dr4.alt.label", OM, "[alt] LABEL", "LABEL: UNDECIDED"),
    ("dr4.three_sigma", OM, "frozen rows: Newton 1.000", "3 sigma"),
    ("dr4.d8", OM, "D8: the mock-triple injection test", "D8: the mock-triple injection test, if run, is information only; it changes no sigma_sys, band or verdict"),
    ("dr4.npairs", PG1, "The registered fit, on", "7,416"),
    ("dr4.sample", VP, "| Wide binaries, 250 pc (gate G15) |", "Wide binaries, 250 pc"),
    ("dr4.results_doi", VP, "| Wide binaries, 250 pc (gate G15) |", "10.5281/zenodo.24763220"),
    ("standing.line", VP, "kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical / alt).", "kappa = 1/2 and 5.41 FITTED"),
    ("cs1.n", CS1, "**Registered primary word (R sample", "13,111 new pairs): UNDECIDED on both footings"),
    ("cs1.canonical", CS1, "| canonical | 1.0525 |", "| canonical | 1.0525 | 0.0300 |"),
    ("cs1.alt", CS1, "| alt | 1.0450 |", "| alt | 1.0450 | 0.0287 |"),
    ("cs1.z", CS1, "That is about 2 sigma above the shell's own Newton reference", "about 2 sigma above the shell's own Newton reference and about 1.7 to 2.3 sigma below"),
    ("cs1.neither", CS1, "Neither \"replicated\"", "Neither \"replicated\" nor \"not replicated\" is reached"),
    ("cs1.range", CS1, "# DR4CS1 result", "the 250-500 pc Gaia DR4 wide-binary shell"),
    # 2. DR4TIA1, the blind injection audit
    ("tia.word", TIA, "**POST HOC, information only. The registered Gaia DR4", "POST HOC, information only"),
    ("tia.prov", TIA, "never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Statistical errors only.", "Every population number and the detector"),
    ("tia.prov2", TIA, "model are PROVISIONAL.", "model are PROVISIONAL."),
    ("tia.p0", TIA, "32 skies read gamma-hat", "32 skies read gamma-hat"),
    ("tia.p0v", TIA, "**0.9930 +- 0.0072 (sd 0.0407) canonical", "**0.9930 +- 0.0072 (sd 0.0407) canonical and 0.9923 +- 0.0072 (sd 0.0405) alt**"),
    ("tia.p0max", TIA, "No Newtonian sky reached the registered reading", "No Newtonian sky reached the registered reading (largest 1.060 / 1.050)"),
    ("tia.tb", TIA, "TB, a planted boost of 1.10", "TB, a planted boost of 1.10 with no companions, read back 1.109 +- 0.010 canonical and 1.111 +- 0.005 alt"),
    ("tia.pdr4", TIA, "| P-DR4 (central shapes, sf 0.79", "| P-DR4 (central shapes, sf 0.79 from DR4's own RUWE rate) | 15 % of pairs, 0.056 Msun per pair | 1.027 (0.046), 0.00 | 1.027 (0.041), 0.00 | **FALL SHORT** by 0.111 / 0.130 (1.8 / 2.3 total sigma) |"),
    ("tia.pc", TIA, "| P-C (DR4TR1 central, sf 1)", "| P-C (DR4TR1 central, sf 1) | 20 %, 0.074 Msun | 1.037 (0.033), 0.03 | 1.039 (0.038), 0.03 | **FALL SHORT** by 0.100 / 0.119 (1.6 / 2.1 total sigma) |"),
    ("tia.plo", TIA, "| P-LO corner |", "| P-LO corner | 12 %, 0.049 Msun | 1.020 (0.044), 0.00 | 1.022 (0.041), 0.00 | **FALL SHORT** by 0.118 / 0.136 (1.9 / 2.4 total sigma) |"),
    ("tia.phi", TIA, "| P-HI corner |", "| P-HI corner | 40 %, 0.134 Msun | 1.113 (0.053), 0.38 | 1.115 (0.051), 0.22 | **NO WORD (veto counts fail)** |"),
    ("tia.t2", TIA, "| T2 = P-C x 2 = the frozen-rule P-DR4", "| T2 = P-C x 2 = the frozen-rule P-DR4 (sf 2.01, D2) | 51 %, 0.221 Msun | 1.195 (0.053), 0.83 | 1.200 (0.046), 0.83 | **NO WORD (veto counts fail)** |"),
    ("tia.veto", TIA, "vetoes remove 43 % (P-HI) and 58 % (T2)", "vetoes remove 43 % (P-HI) and 58 % (T2) of the pairs reaching cut 7; DR4's own vetoes removed 19 % of the real candidates"),
    ("tia.pass", TIA, "(P-DR4 25 %, P-C 31 %, P-LO 24 %)", "(P-DR4 25 %, P-C 31 %, P-LO 24 %) leave the registered reading 1.6-2.4 total sigma above their mean."),
    ("tia.short", TIA, "reproduces DR4's own veto rate within a factor 2", "reproduces DR4's own veto rate within a factor 2 (P-DR4, P-C, P-LO) falls short by 0.10-0.14 (1.6-2.4 total sigma); 0-3 % of"),
    ("tia.chi2", TIA, "| chi2 over the 7 bins (limit 14.37) |", "| chi2 over the 7 bins (limit 14.37) | | 42.3 | 9.7 | 16.3 | 6.3 | 163 | 319 |"),
    ("tia.mass", TIA, "| light / heavy mass half |", "| light / heavy mass half | +0.077 / +0.012 | 0 / 0 | +0.047 / +0.076 | +0.060 / +0.100 | +0.029 / +0.054 |"),
    ("tia.ruwe", TIA, "| RUWE thirds (low / mid / top) |", "| RUWE thirds (low / mid / top) | +0.015 / +0.024 / +0.108 | 0 | +0.059 / +0.058 / +0.070 |"),
    ("tia.massz", TIA, "HEAVY mass half; the data put it in the LIGHT half", "HEAVY mass half; the data put it in the LIGHT half (z -5.9 to -19 for the heavy half)"),
    ("tia.ruwez", TIA, "(lower-third z -1.8 to -11)", "(lower-third z -1.8 to -11)"),
    ("tia.binsig", TIA, "Data bootstrap sigma per separation bin", "Data bootstrap sigma per separation bin 0.016-0.081"),
    ("tia.kdata", TIA, "the fit's normalisation kappa. The data read", "The data read 0.993 / 0.987"),
    ("tia.kpop", TIA, "(P-DR4), 1.063 (P-C), 1.032 (P-LO)", "(P-DR4), 1.063 (P-C), 1.032 (P-LO), 1.122 (P-HI), 1.169 (T2)"),
    ("tia.kpop0", TIA, "the fit's normalisation kappa. The data read", "The injected skies read 1.050"),
    ("tia.kwin", TIA, "kappa 0.12-0.18 above the data's", "kappa 0.12-0.18 above the data's (and outside the registration's 0.95-1.05 window)"),
    ("tia.real", TIA, "| RUWE | 3,178 (2,071 of them missing RUWE) |", "3,178 (2,071 of them missing RUWE)"),
    ("tia.cands", TIA, "| stage | real (of 13,141) |", "real (of 13,141)"),
    ("tia.built", TIA, "Built from: DR4's own RUWE rate", "Built from: DR4's own RUWE rate for the candidate pairs (1,103 of the 11,060 pairs whose two stars have a RUWE, 0.0997),"),
    ("tia.notbuilt", TIA, "veto counts fail). Not built from DR4", "Not built from DR4: the period, eccentricity and mass-ratio shapes of these stars' undetected companions"),
    ("tia.notbuilt2", TIA, "(no orbital column of any table is on disk; INVENTORY.md)", "P-DR4 uses DR4TR1's central shapes"),
    ("tia.limit", TIA, "periods, faint companions, low-mass primaries) was not tried", "periods, faint companions, low-mass primaries) was not tried; and 1.6-2.4 total sigma is not a large distance."),
    ("tia.revive", TIA, "What would revive it:", "What would revive it: a population whose"),
    ("tia.revive2", TIA, "extra companions are invisible to RUWE, NSS and ipd", "extra companions are invisible to RUWE, NSS and ipd at DR4's depth (this model has no such knob)."),
    ("tia.cannot", TIA, "The audit says what each stated population", "The audit says what each stated population does to the registered pipeline. It cannot say what the true population is."),
    ("tia.below2", TIA, "Below 2 kAU: NOT EVALUATED", "Below 2 kAU: NOT EVALUATED (no registered pairs there)"),
    ("tia.qshare", TIA, "| P-C (DR4TR1 central, sf 1)", "| 20 %, 0.074 Msun |"),
    # chart table: DR4TIA1's gamma-hat distributions over skies (tia1_compare.out)
    ("tiao.P0.canonical", TIAO, "[canonical] gamma-hat mean 0.9930", "gamma-hat mean 0.9930 sd 0.0407 SEM 0.0072; 16/50/84 % 0.9473 / 0.9962 / 1.0351; mean kappa 1.0023"),
    ("tiao.P0.alt", TIAO, "[alt] gamma-hat mean 0.9923", "gamma-hat mean 0.9923 sd 0.0405 SEM 0.0072; 16/50/84 % 0.9474 / 1.0012 / 1.0327; mean kappa 1.0024"),
    ("tiao.PDR4.canonical", TIAO, "[canonical] gamma-hat mean 1.0267", "gamma-hat mean 1.0267 sd 0.0460 SEM 0.0081; 16/50/84 % 0.9825 / 1.0200 / 1.0727; mean kappa 1.0495"),
    ("tiao.PDR4.alt", TIAO, "[alt] gamma-hat mean 1.0273", "gamma-hat mean 1.0273 sd 0.0410 SEM 0.0072; 16/50/84 % 0.9849 / 1.0187 / 1.0826; mean kappa 1.0495"),
    ("tiao.PC.canonical", TIAO, "[canonical] gamma-hat mean 1.0374", "gamma-hat mean 1.0374 sd 0.0331 SEM 0.0058; 16/50/84 % 1.0124 / 1.0312 / 1.0604; mean kappa 1.0632"),
    ("tiao.PC.alt", TIAO, "[alt] gamma-hat mean 1.0385", "gamma-hat mean 1.0385 sd 0.0380 SEM 0.0067; 16/50/84 % 1.0121 / 1.0300 / 1.0631; mean kappa 1.0632"),
    ("tiao.PLO.canonical", TIAO, "[canonical] gamma-hat mean 1.0197", "gamma-hat mean 1.0197 sd 0.0437 SEM 0.0077; 16/50/84 % 0.9775 / 1.0262 / 1.0505; mean kappa 1.0322"),
    ("tiao.PLO.alt", TIAO, "[alt] gamma-hat mean 1.0215", "gamma-hat mean 1.0215 sd 0.0407 SEM 0.0072; 16/50/84 % 0.9874 / 1.0237 / 1.0528; mean kappa 1.0315"),
    ("tiao.PHI.canonical", TIAO, "[canonical] gamma-hat mean 1.1125", "gamma-hat mean 1.1125 sd 0.0531 SEM 0.0094; 16/50/84 % 1.0500 / 1.1187 / 1.1603; mean kappa 1.1219"),
    ("tiao.PHI.alt", TIAO, "[alt] gamma-hat mean 1.1152", "gamma-hat mean 1.1152 sd 0.0506 SEM 0.0089; 16/50/84 % 1.0673 / 1.1225 / 1.1704; mean kappa 1.1226"),
    ("tiao.T2.canonical", TIAO, "[canonical] gamma-hat mean 1.1952", "gamma-hat mean 1.1952 sd 0.0530 SEM 0.0108; 16/50/84 % 1.1368 / 1.2062 / 1.2464; mean kappa 1.1686"),
    ("tiao.T2.alt", TIAO, "[alt] gamma-hat mean 1.1998", "gamma-hat mean 1.1998 sd 0.0463 SEM 0.0094; 16/50/84 % 1.1635 / 1.1887 / 1.2533; mean kappa 1.1690"),
    ("tiao.TB.canonical", TIAO, "TB [canonical] planted 1.10", "mean 1.1086 sd 0.0510 SEM 0.0104 (n 24)"),
    ("tiao.TB.alt", TIAO, "TB [alt] planted 1.10", "mean 1.1105 sd 0.0251 SEM 0.0051 (n 24)"),
    # 3. DR4TS1, companion fingerprints
    ("ts1.n", TS1, "## Table (sample U, d < 250 pc", "23,308 pairs at 0.3-30 kAU"),
    ("ts1.cancel", TS1, "differences. The forecasts show it:", "reads within about 0.01-0.06 of plain"),
    ("ts1.eight", TS1, "# DR4TS1 result", "(eight split tests)"),
    ("ts1.T1", TS1, "| T1 ridge vs photometric excess", "DD +0.0547 +- 0.0243 | +0.048 (+0.053, +0.027) / -0.012 to -0.002 |"),
    ("ts1.T1z", TS1, "| T1 ridge vs photometric excess", "(z vs companions +0.28; vs boost +2.29 to +2.68)"),
    ("ts1.T1n", TS1, "| T1 ridge vs photometric excess", ">= 0.35 mag above ridge: +0.0959 (n 2,321) | both on the ridge: +0.0412 (n 2,703)"),
    ("ts1.T2", TS1, "| T2 strict multiplicity veto, 0.3-2 kAU", "DD +0.0173 +- 0.0174 | +0.063 (+0.103, +0.047) / -0.005 to +0.004 |"),
    ("ts1.T2z", TS1, "| T2 strict multiplicity veto, 0.3-2 kAU", "(vs companions -2.60; vs boost +0.74 to +1.26)"),
    ("ts1.T4", TS1, "| T4 core vs tail, 2-30 kAU", "S4 +0.0870 +- 0.0101 | +0.084 (+0.195, +0.040) / -0.004 to +0.002 |"),
    ("ts1.T4z", TS1, "| T4 core vs tail, 2-30 kAU", "(vs companions +0.30; vs boost +8.32 to +8.84)"),
    ("ts1.T4tail", TS1, "| T4 core vs tail, 2-30 kAU", "tail excess +0.1386 | core excess +0.0487"),
    ("ts1.T5", TS1, "| T5 DR3-DR4 motion-change veto", "DD +0.4308 +- 0.0855 | +0.396 (+0.421, +0.324) / -0.033 to +0.002 |"),
    ("ts1.T5z", TS1, "| T5 DR3-DR4 motion-change veto", "(vs companions +0.40; vs boost +4.97 to +5.33)"),
    ("ts1.T5n", TS1, "| T5 DR3-DR4 motion-change veto", "S_max > 3: +0.4729 (n 240) | S_max <= 3: +0.0421 (n 8,169)"),
    ("ts1.ipdflag", TS1, "ipd_frac_multi_peak >= 1 (2,355 of 2,586", "ipd_frac_multi_peak >= 1 (2,355 of 2,586 close flagged pairs)"),
    ("ts1.counts", TS1, "2. Counts: the companion skies hold about 615", "the companion skies hold about 615 wide pairs with S_max > 3; the data hold 240; noise alone gives about 180"),
    ("ts1.factor7", TS1, "model's population of companions with periods of 3-100 years is too rich", "periods of 3-100 years is too rich"),
    ("ts1.factor7b", TS1, "about 7 in the excess count", "about 7 in the excess count"),
    ("ts1.closeridge", TS1, "3. Close-pool ridge split (information)", "+0.136 +- 0.018, 5.3 sigma ABOVE the companion model's +0.039"),
    ("ts1.levels", TS1, "5. Levels (information, no errors computed", "the data's pooled core excess on the wide pool (+0.049) sits at the"),
    ("ts1.levels2", TS1, "boost-alone core (Tc2 +0.050)", "boost-alone core (Tc2 +0.050) and below the companions-alone core (+0.072)"),
    ("ts1.chance", TS1, "At 4.55 % per comparison", "chance gives about 0.2 per reading over 4 independent tests"),
    ("ts1.templates", TS1, "in sigma (Tc1 / Ta1 / Tc2 / Ta2 = declared shape at", "declared shape at 1.0725 canonical / 1.0900 alt / 1.1375 canonical / 1.1575 alt"),
    # 4. DR4TS2 / DR4TS3, the escape-speed edge
    ("ts2.edge", TS2, "Newton + noise skies, reads sqrt 2 = 1.414 by construction", "reads sqrt 2 = 1.414 by construction"),
    ("ts2.edge2", TS2, "The data's edge sits at 1.566 +- 0.010", "The data's edge sits at 1.566 +- 0.010, 10.7 % beyond it"),
    ("ts2.models", TS2, "median moves by +9.6 +- 0.6 %", "median moves by +9.6 +- 0.6 %. The companion model moves the edge to 1.520 (+7.5 %), the slight boost to 1.451 (+2.6 %),"),
    ("ts2.bl", TS2, "the bare law to 1.526 (canonical) and 1.555 (alt)", "the bare law to 1.526 (canonical) and 1.555 (alt)"),
    ("ts2.word", TS2, "| S2 escape-speed edge |", "**NO WORD (check KA3 failed)**"),
    ("ts2.K", TS2, "The shape K says the data's edge moved 1.25 +- 0.62 % MORE", "The shape K says the data's edge moved 1.25 +- 0.62 % MORE than the median."),
    ("ts2.thermal", TS2, "**A caution that sits on both S2 numbers.**", "All mock skies use thermal eccentricities."),
    ("ts3.posthoc", TS3, "support, rule out, prove, favour or close anything. DR4TS2's data values had been seen.", "DR4TS2's data values had been seen."),
    ("ts3.posthoc2", TS3, "D_E was read off DR4TS2's files after", "D_E was read off DR4TS2's files after"),
    ("ts3.alpha", TS3, "- wide pool: alpha = 1.371", "alpha = 1.371 +- 0.073"),
    ("ts3.circular", TS3, "The law is POST HOC and partly circular", "The law is POST HOC and partly circular"),
    ("ts3.Erange", TS3, "The data's calibrated edge reads 1.566 to 1.581", "The data's calibrated edge reads 1.566 to 1.581 under every law."),
    ("ts3.EC", TS3, "The central companion model C predicts 1.520-1.531", "The central companion model C predicts 1.520-1.531, so the data sit 4.7 to 5.3 sigma beyond it under every law."),
    ("ts3.BLa", TS3, "The bare law on the alt footing (BLa) sits 1.2 sigma", "sits 1.2 sigma from the data under thermal orbits and 2.3 to 2.6 sigma under the"),
    ("ts3.TP6", TS3, "TP6 (the slight boost) falls 11 to 13 sigma short", "TP6 (the slight boost) falls 11 to 13 sigma short under every law."),
    ("ts3.K", TS3, "- Under the measured laws the data's K is", "the data's K is -0.003 to -0.012"),
    ("ts3.Kthermal", TS3, "- Under thermal orbits the data's edge moved more than the median", "(K +0.0125)"),
    ("ts3.median", TS3, "It grows from +0.096 (thermal)", "It grows from +0.096 (thermal) to +0.122 to +0.134 under the measured laws."),
    ("ts3.DE", TS3, "- The data's edge is 0.057 to 0.062", "The data's edge is 0.057 to 0.062 (+- 0.020) lower in the near sample than in the far one."),
    ("ts3.DEC", TS3, "- The central companion model predicts -0.041 to -0.050", "The central companion model predicts -0.041 to -0.050"),
    ("ts3.DEB", TS3, "- Every boost reading predicts about zero", "Every boost reading predicts about zero (-0.007 to +0.016)"),
    ("ts3.DEz", TS3, "- The data sit 0.5 to 1.0 sigma from C", "The data sit 0.5 to 1.0 sigma from C and 2.8 to 3.7 sigma from every boost reading."),
    ("ts3.DEpost", TS3, "- D_E was found post hoc", "D_E was found post hoc, in files where the data had already been seen."),
    ("ts3.Cshort", TS3, "C falls short of the median shift by 3.3-4.7 sigma", "C falls short of the median shift by 3.3-4.7 sigma under"),
    ("ts3.HI", TS3, "HI overshoots both by 9-14 sigma", "HI overshoots both by 9-14 sigma."),
    ("ts3.nocell", TS3, "when the median shift, E, K and D_E are all within 2 sigma.", "**No cell does.**"),
    ("ts3.words", TS3, "- 48 graded words in all.", "48 graded words in all. About 2 to 3 could cross a 2-sigma line by chance."),
    ("ts3.nomix", TS3, "Boost plus companions was not built", "Boost plus companions was not built, so nothing here speaks to a mixture."),
    # 5. DR4RW1, missing RUWE
    ("rw.vfree", RW, "The lane is velocity-free:", "The lane is velocity-free: no pair motion was formed or read."),
    ("rw.missing", RW, "- **Missing RUWE.** 10.3 % of the shell", "10.3 % of the shell; 15.9 % inside 250 pc"),
    ("rw.bright", RW, "At G < 17 it is more common for BRIGHT stars", "16.5 % at"),
    ("rw.bright2", RW, "G < 10 against 7.8 % at G 16-17", "G < 10 against 7.8 % at G 16-17"),
    ("rw.nss", RW, "- Of the astrometric-NSS-listed candidate components inside 250 pc, 68 %", "68 % have NO RUWE. Matched unlisted stars: 6.9 %."),
    ("rw.nss41", RW, "- Of the missing-RUWE candidate components inside 250 pc, at least 41 %", "at least 41 % are listed"),
    ("rw.nbr34", RWI, "| < 2 arcsec | 34.1 % |", "| < 2 arcsec | 34.1 % |"),
    ("rw.nbr76", RWI, "| none within 30 arcsec | 7.6 % |", "| none within 30 arcsec | 7.6 % |"),
    ("rw.ipd0", RWI, "- **ipd_frac_multi_peak.** It reads exactly 0", "It reads exactly 0 for 100 % of missing-RUWE stars, against 11.2 % > 0 for the others."),
    ("rw.ipdnull", RWI, "column is a 16-bit integer with no null marker", "column is a 16-bit integer with no null marker in the FITS"),
    ("rw.ipdcut", RWI, "**a missing-RUWE star passes an ipd <= 2 cut by construction.**", "a missing-RUWE star passes an ipd <= 2 cut by construction."),
    ("rw.errs", RW, "- **Larger parallax errors**, 1.14-1.35x at fixed G.", "1.14-1.35x at fixed G"),
    ("rw.tia2071", RW, "The 2,071 missing-RUWE pairs in DR4TIA1's veto table", "The 2,071 missing-RUWE pairs in DR4TIA1's veto table are therefore to a large part astrometric binaries plus close"),
    ("rw.small0", RW, "- **Small angles.** Below 2.5 arcsec every variant under-predicts", "Below 2.5 arcsec every variant under-predicts by 1.5-3x."),
    ("rw.thr", RW, "**Registered U / V components, share of RUWE >= 1.15", "share of RUWE >= 1.15 (conditional on RUWE < 1.4)"),
    ("rw.word", RW, "- **NOT REPRODUCED.** Where it fails:", "NOT REPRODUCED"),
    ("rw.v0", RW, "- **Field core (V0).**", "The lower-bin shares miss tolerance in 5 of 38 G-bin checks, by up to 0.10 at P(R < 1.0386)."),
    ("rw.v0b", RW, "agree within 0.005 / 15 % in only 55 % of 128 cells.", "in only 55 % of 128 cells."),
    ("rw.closecore", RW, "Close pairs sit higher than the model: U close", "U close 1.0035 vs 0.9981; V close"),
    ("rw.blendfail", RW, "The missing share below 1.5 arcsec is over-predicted", "0.18 vs 0.78 below 1 arcsec, and"),
    ("rw.ipdfail", RW, "The ipd shares at 1.5-3 arcsec are under-predicted 2-3x", "The ipd shares at 1.5-3 arcsec are under-predicted 2-3x"),
    ("rw.core", RW, "- **Centre.** The core sits at 0.993-1.005", "The core sits at 0.993-1.005 for G 6.5-17. The proxy's centre is 0.008-0.020 higher at G 12-15.5"),
    ("rw.width", RW, "- **Width.** 0.024-0.036", "0.024-0.036, the same as the proxy's to within 0.005. So the core is NOT wider than the proxy."),
    ("rw.ka1", RW, "-0.5 %) and within 3 bootstrap sigma in 97 % of cells. The frozen 0.002 tolerance", "The frozen 0.002 tolerance was tighter than the half-sample mode's"),
    ("rw.ka1b", RW, "own scatter of 0.003. The same scatter drives V0's", "own scatter of 0.003."),
    ("rw.small", RW, "It now reads 12-29 % observed against 4-17 % for M1", "It now reads 12-29 % observed against 4-17 % for M1"),
    ("rw.dg", RW, "+0.29 to +0.47, while a brighter one gives about 0", "+0.29 to +0.47, while a brighter one gives about 0"),
    ("rw.dg0", RW, "At 1-1.5 arcsec, a neighbour 0-4 mag fainter gives a missing excess of", "a neighbour 0-4 mag fainter"),
    ("rw.purity", RW, "Below 1 arcsec the", "Below 1 arcsec the"),
    ("rw.purity2", RW, "\"inconsistent parallax\" set is 98 % something else", "set is 98 % something else"),
    ("rw.b.0", RW, "| 0-1 | 6,937 |", "| 0-1 | 6,937 | 0.02 | +0.78 +- 0.01 | +0.95 | +0.92 | +0.62 | +0.44 | 0.95 / 0.60 |"),
    ("rw.b.1", RW, "| 1-1.5 | 482 |", "| 1-1.5 | 482 | 0.31 | +0.20 +- 0.02 | +0.69 +- 0.03 | +0.57 | +0.40 | +0.16 +- 0.02 | 0.69 / 0.31 |"),
    ("rw.b.2", RW, "| 1.5-2 | 440 |", "| 1.5-2 | 440 | 0.48 | +0.00 +- 0.02 | +0.23 +- 0.02 | +0.11 | +0.16 | +0.11 +- 0.02 | 0.55 / 0.20 |"),
    ("rw.b.3", RW, "| 2-2.5 | 425 |", "| 2-2.5 | 425 | 0.64 | -0.01 +- 0.01 | +0.10 +- 0.02 | +0.07 | +0.10 | +0.06 +- 0.02 | 0.35 / 0.09 |"),
    ("rw.b.4", RW, "| 2.5-3 | 419 |", "| 2.5-3 | 419 | 0.79 | +0.01 | +0.10 | +0.06 | +0.07 | +0.03 +- 0.02 | 0.23 / 0.05 |"),
    ("rw.b.5", RW, "| 3-4 | 868 |", "| 3-4 | 868 | 0.97 | +0.00 | +0.08 +- 0.01 | +0.05 | +0.05 | +0.02 +- 0.01 | 0.16 / 0.02 |"),
    ("rw.b.6", RW, "| 4-6 | 2,360 |", "| 4-6 | 2,360 | 1.02 | +0.00 | +0.03 +- 0.01 | +0.01 | +0.01 | +0.00 | 0.08 / -0.02 |"),
    ("rw.b.7", RW, "| 6-10 | 7,560 |", "| 6-10 | 7,560 | 1.02 | -0.007 | +0.015 +- 0.003 | +0.003 | -0.003 | -0.005 | 0.03 / -0.03 |"),
    ("rw.b.8", RW, "| 10-30 | 96,089 |", "| 10-30 | 96,089 | 1.00 | -0.003 | 0.000 | 0.000 | -0.004 | -0.003 | 0.00 / -0.03 |"),
    # 6. DR4FM1 and DR4PG3, two nulls
    ("fm1.word", FM1, "| canonical | **NO WORD** (mock calibration failed", "**NO WORD** (mock calibration failed"),
    ("fm1.noheld", FM1, "held-out half's velocities and the wide pairs' velocities entered no number", "held-out half's velocities and the wide pairs' velocities entered no number of this lane.**"),
    ("fm1.chi2", FM1, "At the best fit the 41 statistics give chi2 816", "At the best fit the 41 statistics give chi2 816 on 32 degrees of freedom"),
    ("fm1.ruwe", FM1, "- below 2.5 arcsec: 36 % of the data's pairs", "36 % of the data's pairs have RUWE >= 1.15; at the prior centre the model gives 2 %"),
    ("fm1.c5", FM1, "- C5: planted boosts read low", "planted boosts read low (TP6: 0.78 canonical, 0.47 alt; declared shape 0.81 / 0.75; bare law 0.89 / 0.95, for a"),
    ("fm1.c4", FM1, "- C4: a distance-dependent proper-motion noise", "reads as a strongly negative boost"),
    ("fm1.c4b", FM1, "(A = -3 to -4 sigma-bar on every template).", "(A = -3 to -4 sigma-bar on every template)."),
    ("fm1.window", FM1, "The plan was to repair the forward model only where every gravity model predicts Newton", "(0.3-2 kAU)"),
    ("pg3.word", PG3, "| canonical | gamma (TP6, declared shape) |", "**NO WORD** (K1, K2, K7, K8 failed on mock skies; no data run)"),
    ("pg3.never", PG3, "lines failed, so `pg3_data.py` was never run", "was never run and no data velocity entered this lane."),
    ("pg3.pg2low", PG3, "DR4PG2's planted boost read 6-20 % low", "DR4PG2's planted boost read 6-20 % low because its template was one first-order shift."),
    ("pg3.tp6", PG3, "- TP6: 1.060 (canonical) and 1.052 (alt)", "TP6: 1.060 (canonical) and 1.052 (alt) for truth 1."),
    ("pg3.bl", PG3, "- BL: 1.027 and 1.019 for truth 1.", "BL: 1.027 and 1.019 for truth 1."),
    ("pg3.k7", PG3, "**Template plus companions (K7)**", "improved from DR4PG2's 0.68-0.78 to 0.915 / 0.947 (TP6) and 0.907 / 0.914 (BL)."),
    ("pg3.comp", PG3, "On central companions with no template (C), LC reads", "On central companions with no template (C), LC reads -0.37 to -0.63 sigma-bar."),
    # 7. DR4RVV1, the pre-registration
    ("rv.crit.evaluable", RVC, "- Evaluable: at least N_MIN = 5 valid transits", "at least N_MIN = 5 valid transits AND their time span >= 2.0 yr"),
    ("rv.crit.L1", RVC, "- L1 constancy:", "FAIL if p(chi2, N - 1) < 0.01"),
    ("rv.crit.L2", RVC, "- L2 trend (long periods drift):", "FAIL if |b| / sigma_b > 4"),
    ("rv.crit.L3", RVC, "- L3 range, calibrated against N:", "FAIL if R exceeds the 99.5th percentile"),
    ("rv.crit.C2", RVC, "evaluable stars in the lowest RUWE third that are not in nss_multiplicity is reported; if it exceeds 0.25",
     "if it exceeds 0.25"),
    ("rv.crit.C3", RVC, "a rate above the other evaluable stars' by more than 2 binomial sigma; if fewer than 30", "if fewer than 30 are evaluable C3 is NOT EVALUABLE"),
    ("rv.crit.C4", RVC, "in the registration's frozen window [0.95, 1.05]", "in the registration's frozen window [0.95, 1.05]"),
    ("rv.crit.prosp", RVC, "**What is prospective and what is not.**", "The pair velocities are catalogue values many lanes have read; the excess is"),
    ("rv.crit.prosp2", RVC, "known. What is unseen is which pairs the epoch RVs call quiet.", "What is unseen is which pairs the epoch RVs call quiet. The selection is prospective; the velocities are not."),
    ("rv.crit.alone", RVC, "Committed alone, 2026-12-05, before any epoch-RV value exists on disk", "Committed alone, 2026-12-05, before any epoch-RV value exists on disk (the fetch has not started)"),
    ("rv.crit.scan", RVC, "Scanning model for the mocks (PROVISIONAL)", "Scanning model for the mocks (PROVISIONAL): transits Poisson with mean 12 / 23 / 40"),
    ("rv.crit.unverified", RVC, "Scanning model for the mocks (PROVISIONAL)", "the UNVERIFIED pasted"),
    ("rv.crit.product", RVC, "The product's name, columns and archive limits are", "The product's name, columns and archive limits are"),
    ("rv.crit.relay", RVC, "and a third party's suggested criteria relayed by the coordinator", "a third party's suggested criteria relayed by the coordinator"),
    ("rv.dep.D1", RVDEP, "## D1 (after the criteria", "## D1 (after the criteria ac219a7d95, before the forecast run; mock numbers only)"),
    ("rv.dep.D2", RVDEP, "## D2 (before any epoch-RV value exists;", "## D2 (before any epoch-RV value exists;"),
    ("rv.dep.D3", RVDEP, "## D3 (before any epoch-RV value exists;", "## D3 (before any epoch-RV value exists;"),
    ("rv.dep.D4", RVDEP, "## D4 (before any epoch-RV value exists; after the forecast commit", "## D4 (before any epoch-RV value exists; after the forecast commit and one mock test of the scorer)"),
    ("rv.dep.D5", RVDEP, "## D5 (before any epoch-RV value exists;", "## D5 (before any epoch-RV value exists; maps the verified validity coding onto the converter's columns; no threshold changes)"),
    ("rv.dep.D4seen", RVDEP, "0.542 / 0.543. The share of P-DR4 skies", "The share of P-DR4 skies inside [0.95, 1.05] is 0.62 and its anchor sits 2.7 P-0 sd above P-0's."),
    ("rv.dep.D4change", RVDEP, "read. Change (before use): C4 passes if the QUIET subsample's kappa", "C4 passes if the QUIET subsample's kappa and anchor-bin median BOTH lie within 2 sd of at least"),
    ("rv.dep.D5no", RVDEP, "No frozen threshold changes (N_MIN 5", "No frozen threshold changes (N_MIN 5, span 2.0 yr, 99 % / 99.5 % / 4 sigma lines, C1-C4, words)."),
    ("rv.res.none", RVR, "existed on disk at any commit of this lane, and none was looked for.", "existed on disk at any commit of this lane, and none was looked for."),
    ("rv.res.none0", RVR, "later.** kappa = 1/2 and 5.41 FITTED.", "No epoch-RV value"),
    ("rv.res.crit", RVR, "## What is frozen (criteria", "## What is frozen (criteria ac219a7d95"),
    ("rv.res.scorer", RVR, "- Scorer: `rvv1_score.py` (06e56132ce).", "- Scorer: `rvv1_score.py` (06e56132ce)."),
    ("rv.res.P0", RVR, "| Newton, no companions (P-0) |", "| Newton, no companions (P-0) | 3,275 / 128 / 4,011 | 0.997 / 1.000 (0.037-0.038) | 1.004 |"),
    ("rv.res.PDR4", RVR, "| DR4-rate companions (P-DR4, sf 0.79) |", "| DR4-rate companions (P-DR4, sf 0.79) | 3,158 / 305 / 3,950 | 1.039 / 1.042 (0.056 / 0.045) | 1.040 |"),
    ("rv.res.PHI", RVR, "| HI corner |", "| HI corner | 2,891 / 727 / 3,795 | 1.122 / 1.132 | 1.137 |"),
    ("rv.res.B", RVR, "| registered-size boost (1.1375 / 1.1575) |", "| registered-size boost (1.1375 / 1.1575) | 3,278 / 125 / 4,011 | 1.145 / 1.170 | 0.996 / 0.994 |"),
    ("rv.res.caught", RVR, "| caught (low / central / high transit counts) |", "| caught (low / central / high transit counts) | 0.77 / 0.87 / 0.92 | 0.30 / 0.42 / 0.56 | 0.04 / 0.11 / 0.23 | 0.01 / 0.02 / 0.05 | 0.01 | 0.01 |"),
    ("rv.res.Pbins", RVR, "| log10 P (days) |", "| log10 P (days) | 0-2 | 2-3 | 3-4 | 4-5 | 5-6 | > 6 |"),
    ("rv.res.q", RVR, "By mass ratio, 0.15 are caught", "By mass ratio, 0.15 are caught at q 0.1-0.4 and 0.35 at q 0.7-1."),
    ("rv.res.hidden", RVR, "Companions that stay hidden are those with periods beyond about 10^3.5 days", "Companions that stay hidden are those with periods beyond about 10^3.5 days"),
    ("rv.res.grvs", RVR, "every star fainter than G_RVS 14.", "every star fainter than G_RVS 14."),
    ("rv.res.sep", RVR, "| central | 1.90 / 2.82 |", "| central | 1.90 / 2.82 | 1.69 / 2.05 | 1.97 / 2.86 | 3.99 / 4.44 | 0.32 / 0.49 |"),
    ("rv.res.110", RVR, "A boost of only 1.10 is separated from P-DR4 by S of about 1.0 / 1.3.", "A boost of only 1.10 is separated from P-DR4 by S of about 1.0 / 1.3."),
    ("rv.res.nopower", RVR, "In the central case the NO POWER line sits at 3,512 QUIET pairs", "the NO POWER line sits at 3,512 QUIET pairs (canonical) and"),
    ("rv.res.nopower2", RVR, "1,589 (alt).", "1,589 (alt)."),
    ("rv.res.ceiling", RVR, "- At the archive's eligibility ceiling (3,772 pairs;", "At the archive's eligibility ceiling (3,772 pairs; about 3,540 QUIET pairs expected), S is about 2.0 canonical and 3.0"),
    ("rv.res.5sig", RVR, "- 5 sigma between DR4-rate companions and a registered-size boost needs about 22,000", "5 sigma between DR4-rate companions and a registered-size boost needs about 22,000 (canonical) or 10,000 (alt) QUIET"),
    ("rv.res.elig", RVR, "estimated G_RVS < 14, giving at most 3,361 pairs.", "estimated G_RVS < 14, giving at most 3,361 pairs."),
    ("rv.res.cases", RVR, "Scanning cases (PROVISIONAL): 12 / 23 (the UNVERIFIED pasted average) / 40 transits.", "Scanning cases (PROVISIONAL): 12 / 23 (the UNVERIFIED pasted average) / 40 transits."),
    ("rv.res.err", RVR, "k (0.5 + 2.5 x 10^(0.4 (G_RVS - 12))) km/s, with k = 1.5 / 1 / 0.67.", "with k = 1.5 / 1 / 0.67."),
    ("rv.res.heavy", RVR, "QUIET pairs are brighter and heavier than the sample", "(median M1 + M2 1.53 against 1.25)"),
    ("rv.res.Bnewton", RVR, "Newton without companions, a registered-size boost on QUIET sits about 2.5 / 2.9 sigma_fit above 1.000",
     "a registered-size boost on QUIET sits about 2.5 / 2.9 sigma_fit above 1.000"),
    ("rv.res.110b", RVR, "- The third party's \"above 1.10 at more than 3 sigma\" is unreachable", "is unreachable: a registered-size boost on QUIET reads only"),
    ("rv.res.110c", RVR, "0.8-1.2 sigma_fit above 1.10.", "0.8-1.2 sigma_fit above 1.10."),
    ("rv.res.twins", RVR, "## Twins and mock controls (central case): all PASS", "## Twins and mock controls (central case): all PASS"),
    ("rv.res.c2", RVR, "| C2 (mock) |", "| C2 (mock) | single-star false-alarm rate 0.013 |"),
    ("rv.res.c3", RVR, "| C3 (mock) |", "| C3 (mock) | 0.997 of companions with P < 1,000 d and K > 3 sigma are caught |"),
    ("rv.res.skies", RVR, "## The forecast (`rvv1_forecast.out`; 24 skies x 9 hypotheses x 3 scanning cases)", "24 skies x 9 hypotheses x 3 scanning cases"),
    ("rv.res.c1", RVR, "- C1 recovered 1.35-1.38 against an injected 1.30", "C1 recovered 1.35-1.38 against an injected 1.30"),
    ("rv.fetch.unread", FETCH, "3. **Reading.** The raw RV files land unread.", "The raw RV files land unread. No epoch-RV value is opened, scored or summarised until the coordinating"),
    # forecast chart table (rvv1_forecast.out, central scanning case)
    ("rvf.P0", RVF, "P0    QUIET 3275 ACTIVE 128", "can QUIET 0.9968 (sd 0.0372, sigma_fit 0.0513) untested 0.9898 | alt QUIET 1.0000 (sd 0.0382, sigma_fit 0.0521)"),
    ("rvf.PDR4", RVF, "PDR4  QUIET 3158 ACTIVE 305", "can QUIET 1.0394 (sd 0.0559, sigma_fit 0.0560) untested 1.0154 | alt QUIET 1.0419 (sd 0.0453, sigma_fit 0.0554)"),
    ("rvf.PC", RVF, "PC    QUIET 3120 ACTIVE 365", "can QUIET 1.0384 (sd 0.0633, sigma_fit 0.0548) untested 1.0509 | alt QUIET 1.0335 (sd 0.0663, sigma_fit 0.0528)"),
    ("rvf.PLO", RVF, "PLO   QUIET 3197 ACTIVE 252", "can QUIET 1.0272 (sd 0.0599, sigma_fit 0.0542) untested 1.0044 | alt QUIET 1.0241 (sd 0.0510, sigma_fit 0.0549)"),
    ("rvf.PHI", RVF, "PHI   QUIET 2891 ACTIVE 727", "can QUIET 1.1224 (sd 0.0721, sigma_fit 0.0707) untested 1.1018 | alt QUIET 1.1322 (sd 0.0767, sigma_fit 0.0708)"),
    ("rvf.TBc", RVF, "TBc   QUIET 3275 ACTIVE 129", "can QUIET 1.0970 (sd 0.0545, sigma_fit 0.0543)"),
    ("rvf.TBa", RVF, "TBa   QUIET 3274 ACTIVE 128", "alt QUIET 1.1003 (sd 0.0597, sigma_fit 0.0554)"),
    ("rvf.TRc", RVF, "TRc   QUIET 3278 ACTIVE 125", "can QUIET 1.1453 (sd 0.0515, sigma_fit 0.0584)"),
    ("rvf.TRa", RVF, "TRa   QUIET 3277 ACTIVE 125", "alt QUIET 1.1696 (sd 0.0717, sigma_fit 0.0574)"),
    ("rvf.Scan", RVF, "[canonical] vs PDR4: registered-size boost S = 1.90", "registered-size boost S = 1.90"),
    ("rvf.Salt", RVF, "[alt] vs PDR4: registered-size boost S = 2.82", "registered-size boost S = 2.82"),
    # review revision: day count, order of events, the DR4 data model, scope words, caveats restored
    ("rel.date", OM, "DR4 OUTCOME MAP", "DR4 2026-12-02"),
    ("lit4.day3", LIT4, "# DR4LIT4: post-release literature scan, day three", "post-release literature scan, day three (Gaia DR4, released 2026-12-02)"),
    ("lit4.time", LIT4, "- Scan time: 2026-12-04", "Scan time: 2026-12-04"),
    ("vp.formb", VP, "| Wide binaries, 250 pc (gate G15) |", "form B and LCDM both predict 1.000"),
    ("go.yes", GO, "wide-binary sample?\": \"Yes, GO\".", "\"Yes, GO\""),
    ("go.posthoc", GO, "criterion is committed first, before any fetched value is read.", "criterion is committed first, before any fetched value is read."),
    ("corr.freeze", CORR, "It is freezing the RV-stability veto's criteria", "It is freezing the RV-stability veto's criteria and its mock-sky forecast (lane DR4RVV1) before any fetched"),
    ("dm.ruwe", WBA, "- ESA, DM-gs `ruwe`:", "\"set to null for sources that only have a two-parameter solution, as well as sources for which the astrometry is stemming"),
    ("dm.ruwe2", WBA, "from gaia_source_environment, crowded_field_source, nss_two_body_orbit, nss_vim_fl", "from gaia_source_environment, crowded_field_source, nss_two_body_orbit, nss_vim_fl, nss_multiple_orbits, and for non-Jerk solutions stemming"),
    ("dm.asa", WBA, "DM-asa keeps an AGIS `ruwe` for the same source_id", "DM-asa keeps an AGIS `ruwe` for the same source_id"),
    ("dm.ipd", WBA, "\"is zero when the astrometry originates from any module other than AGIS\"", "\"is zero when the astrometry originates from any module other than AGIS\""),
    ("err.prescribed", ERR, "It is prescribed by the release, not", "It is prescribed by the release, not"),
    ("err.notnew", ERR, "extract; it is not a new property of DR4.", "it is not a new property of DR4."),
    ("err.stands", ERR, "  table, the core) stands as a measurement on the project's two extracts", "stands as a measurement on the project's two extracts"),
    ("rwi.inner", RWI, "volume**, not only pair candidates: parallax > 3.5 mas", "parallax > 3.5 mas, parallax_over_error > 5, parallax_error < 2 mas, |b| > 10 deg"),
    ("rwi.shell", RWI, "1.75 mas and the same other conditions", "1.75 mas and the same other conditions"),
    ("rwi.nbr", RWI, "- **Neighbours.** Missing rate by the separation of the nearest OTHER extract star", "Missing rate by the separation of the nearest OTHER extract star (6,218,933 evaluable stars, G < 17,"),
    ("rwi.nbr2", RWI, "  |b| > 14.5):", "|b| > 14.5"),
    ("rw.select", RW, "- **Wide-pair components carry a smaller high-RUWE tail than isolated field stars.**", "Part of this is the record's own"),
    ("rw.select2", RW, "selection: cut C4, parallax consistency, removes companions", "selection: cut C4, parallax consistency, removes companions that disturb the parallax"),
    ("rw.select3", RW, "not separate that part.", "not separate that part."),
    ("tia.frozenrule", TIA, "13,141) turned out to be mostly missing RUWE values", "read literally it gives sf 2.01, which is T2"),
    ("tia.coarse", TIA, "candidates and is a coarse factor-2 band", "a coarse factor-2 band"),
    ("tia.notlike", TIA, "not like for like (D2 item 4).", "not like for like"),
    ("tia.smoke", TIA, "D1: one timing smoke-test sky of P-C", "D1: one timing smoke-test sky of P-C (first-draw flow, veto share 0.308) was seen before the blind run"),
    ("ts1.hc1", TS1, "DR4HC1 H1 (+0.054 +- 0.022 on the registered catalogue)", "DR4HC1 H1 (+0.054 +- 0.022 on the registered catalogue)"),
    ("ts1.pma1", TS1, "This extends DR4PMA1", "This extends DR4PMA1 (top vs bottom S tercile, +3.02 sigma, on the registered catalogue)"),
    ("ts3.Ecentral", TS3, "| central | E | 1.5751", "| central | E | 1.5751 +- 0.0096 |"),
    ("ts3.Ehigh", TS3, "| high | E | 1.5812", "| high | E | 1.5812 +- 0.0097 |"),
    ("ts3.Ethermal", TS3, "| thermal | E | 1.5663", "| thermal | E | 1.5663 +- 0.0096 |"),
    ("ts3.KA1fail", TS3, "Under the central law KA1 fails for E:", "the Newton skies read 1.4095 +- 0.0013 against sqrt 2"),
    ("ts3.KA1word", TS3, "reads NO WORD (check failed).", "reads NO WORD (check failed)."),
    ("rv.dep.ceiling", RVDEP, "exist only for external_apparent_grvs <= 14;", "exist only for external_apparent_grvs <= 14; by that column 10,535 of 14,832 sample stars and 3,772 of 7,416 pairs are"),
    ("rv.lib.seeds", RVD + "rvv1_lib.py", "RANGE_SEED = 20261205800", "RANGE_SEED = 20261205800"),
    ("rv.lib.guard", RVD + "rvv1_lib.py", "CRITERIA_COMMIT = ", "CRITERIA_COMMIT = \"ac219a7d95\""),
    ("cs1.zN", CS1, "| canonical | 1.0525 |", "| +2.00 | -1.66 |"),
    ("cs1.zNa", CS1, "| alt | 1.0450 |", "| +1.63 / +1.77 | -2.11 / -2.29 |"),
    ("doi.res", RES1, '"doi": "10.5281/zenodo.24763220"', "10.5281/zenodo.24763220"),
    ("doi.res.concept", RES1, '"concept_doi":', "10.5281/zenodo.24760340"),
    # DR4TIA2: companions fitted without pair velocities (velocity-free stages; no gamma formed)
    ("tia2.design", T2F, "# DR4TIA2 frozen criteria:", "fit the companions without pair velocities, then predict gamma-hat once, blind"),
    ("tia2.n25", T2F, "The 25 fitted shares:", "The 25 fitted shares"),
    ("tia2.word", T2R, "- **canonical: NO WORD", "canonical: NO WORD (THE DETECTOR MODEL DOES NOT FIT)"),
    ("tia2.worda", T2R, "- **alt: NO WORD", "alt: NO WORD (THE DETECTOR MODEL DOES NOT FIT)"),
    ("tia2.nine", T2R, "The best companion population cannot reproduce", "(9 of 29 beyond 3 sigma)"),
    ("tia2.nogamma", T2R, "Stage 3 did not run, so no sky was drawn", "Stage 3 did not run, so no sky was drawn and no gamma-hat was formed."),
    ("tia2.audit", T2R, "- `tia2v_audit.py` PASSES on every", "`tia2v_audit.py` PASSES on every `tia2v_*.py` file."),
    ("tia2.twins", T2R, "- Both planted twins BITE:", "Both planted twins BITE: a planted token and a planted import each make the audit fail."),
    ("tia2.rebuild", T2R, "registered flow exactly (13,141). The mass range leaves 13,131 pairs.", "registered flow exactly (13,141). The mass range leaves 13,131 pairs."),
    ("tia2.fithalf", T2R, "## 2. Stage 1: the fit", "(fit half, 6,650 pairs, 25 shares)"),
    ("tia2.held", T2R, "| PPC, held-out half", "(6,481 pairs, 200 posterior draws)"),
    ("tia2.bank", T2R, "**Bank.** 16,000 mocks", "16,000 mocks in three rounds"),
    ("tia2.chi2", T2R, "chi2_min is 138 for 18 dof", "chi2_min is 138 for 18 dof"),
    ("tia2.ess", T2R, "**Posterior.** The importance-sampling ESS is 7.3", "The importance-sampling ESS is 7.3"),
    ("tia2.wall", T2R, "| lgain |", "**at the prior wall (0.5)**"),
    ("tia2.sf", T2R, "- It wants many companions", "It wants many companions (sf about 1.8, against the record's central 1)"),
    ("tia2.notpop", T2R, "These numbers describe what a misfitting model does.", "These numbers describe what a misfitting model does. They are not a measured companion population."),
    ("tia2.p.astro", T2R, "| pair_astro_after_ipd | 0.041 |", "| pair_astro_after_ipd | 0.041 | 0.000 | **+8.2** |"),
    ("tia2.p.astroG0", T2R, "| astro_G0 (G < 12.5) |", "| astro_G0 (G < 12.5) | 0.176 | 0.061 | **+6.1** |"),
    ("tia2.p.missG0", T2R, "| miss_G0 (replacement, G < 12.5) |", "| miss_G0 (replacement, G < 12.5) | 0.132 | 0.049 | **+5.7** |"),
    ("tia2.p.R75", T2R, "| R75 (ridge >= 0.75 mag) |", "| R75 (ridge >= 0.75 mag) | 0.100 | 0.053 | +4.4 |"),
    ("tia2.p.t25", T2R, "| t2.5_G0 / t2.5_G1 |", "| t2.5_G0 / t2.5_G1 | 0.029 / 0.044 | 0.011 / 0.019 | +4.1 / +3.8 |"),
    ("tia2.p.S", T2R, "| S3 / S5 |", "| S3 / S5 | 0.092 / 0.061 | 0.132 / 0.086 | -4.0 / -3.7 |"),
    ("tia2.p.t115", T2R, "| t1.15_G0 |", "| t1.15_G0 | 0.069 | 0.101 | -3.5 |"),
    ("tia2.p.pairmiss", T2R, "| pair_miss |", "| pair_miss | 0.156 | 0.107 | +2.9 |"),
    ("tia2.threshold", T2R, "| pair_astro_after_ipd | 0.041 |", "In the model, listing is a threshold on the same RUWE excess"),
    ("tia2.keep", T2R, "| pair_astro_after_ipd | 0.041 |", "Real DR4 lists astrometric binaries (JerkColour and some alternative orbits) that KEEP single-star astrometry at RUWE < 1.4."),
    ("tia2.bright", T2R, "| astro_G0 (G < 12.5) |", "DR4 lists far more bright stars than the model can make."),
    ("tia2.ts1", T2R, "This echoes DR4TS1's count:", "615 modelled against 240 observed"),
    ("tia2.see1", T2R, "| log P 1.5-4.5 d (about 1 month to 90 yr) |", "| log P 1.5-4.5 d (about 1 month to 90 yr) | RUWE and astrometric listing"),
    ("tia2.see2", T2R, "| log P 2.0-5.0 d (about 0.3-270 yr) |", "| log P 2.0-5.0 d (about 0.3-270 yr) | S (DR3-to-DR4 motion change)"),
    ("tia2.see3", T2R, "| any period below resolution |", "the ridge, for q >= 0.7 only (0.72 of such companions)"),
    ("tia2.see4", T2R, "| log P >= 6.0 d (rho >= 1.3 arcsec) |", "| log P >= 6.0 d (rho >= 1.3 arcsec) | selection: resolved companions with G2 < 20 are taken out"),
    ("tia2.wudef", T2R, "**The unconstrained range W_U**", "(cells where every counted signal sees fewer than 20 % of companions)"),
    ("tia2.err.shares", T2E, "| fitted shares | 25 |", "| fitted shares | 25 | **22** |"),
    ("tia2.err.dof", T2E, "| degrees of freedom of the fit | 18 |", "| degrees of freedom of the fit | 18 | **15** (22 shares, 7 parameters) |"),
    ("tia2.err.n", T2E, "| quantities in the held-out check and in the twin | 29 |", "| quantities in the held-out check and in the twin | 29 | **26** (22 shares and 4 cut-flow numbers) |"),
    ("tia2.see5", T2R, "| log P 4.5-6.0 d (0.15-1.2 arcsec) |", "| log P 4.5-6.0 d (0.15-1.2 arcsec) | only the H4 ipd rule (0.22-0.85 of companions)"),
    ("tia2.wu", T2R, "**The unconstrained range W_U**", "has 13 cells"),
    ("tia2.wu2", T2R, "- log P 4.5-6.0 d (about 90-2,700 yr;", "log P 4.5-6.0 d (about 90-2,700 yr; 0.15-1 arcsec at these distances)"),
    ("tia2.wu3", T2R, "The second range is the one that matters for the velocities", "these are slow, unresolved, not-bright companions, which kick a"),
    ("tia2.ka1", T2R, "| KA1 (truth = the record's central population) |", "ESS 1.6 |"),
    ("tia2.ka2", T2R, "| KA2 (sf 0.6, muP 4.4, gq 0.8) |", "ESS 2.7 |"),
    ("tia2.df", T2R, "| Twin DF (sf doubled) |", "| Twin DF (sf doubled) | BITES: 20 of 29 beyond 3; worst S3 -12.7 |"),
    ("tia2.Sover", T2R, "  (0.132 against 0.092).", "(0.132 against 0.092)"),
    ("tia2.nolimit", T2R, "- Nothing here limits companions.", "Nothing here limits companions. The model fails, so no population is excluded."),
    ("tia2.pref", T2R, "What cuts against this reading: this is a misfitting model's preference", "this is a misfitting model's preference, not a measurement."),
    ("tia2.sbound", T2R, "What cuts against this reading: the same model fails elsewhere", "the same model fails elsewhere, so its S prediction is not a reliable bound either."),
    ("tia2.need1", T2R, "1. **NSS orbital and acceleration columns**", "NSS orbital and acceleration columns"),
    ("tia2.need2", T2R, "2. **all_source_astrometry `ruwe`**", "all_source_astrometry `ruwe`** (the single-star RUWE kept for replaced stars)"),
    # the related records (titles and DOIs) and the deposit conventions copied from GEX1
    ("doi.gex1", GEXR, '"doi":', "10.5281/zenodo.24863666"),
    ("doi.first1", VP, "**First-measurements note:**", "10.5281/zenodo.24808043"),
    ("doi.xa1", VP, "**Synthesis note:**", "10.5281/zenodo.24798824"),
    ("doi.wbd1", "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_record.json", '"doi":', "10.5281/zenodo.24848142"),
    ("title.gex1", GEXZ, '"title":', "The Question Is γ: what Gaia DR4 wide binaries can and cannot yet say"),
    ("title.wbd1", WBDZ, '"title":', "Gaia DR4 Wide Binaries: at Matched Acceleration"),
    ("title.first1", FIRZ, '"title":', "Gaia DR4: first measurements, registered and post hoc"),
    ("title.xa1", XAZ, '"title":', "What Carries the Gaia DR4 Wide-Binary Excess?"),
    ("gex1.author", GEXT, "Carl P.\\ Zimmerman", "Carl P.\\ Zimmerman\\\\ \\small Briar Creek Tech"),
    ("gex1.ack1", GEXT, "This work has made use of data", "This work has made use of data from the European Space Agency (ESA) mission"),
]
ACK_LINES = 6

# commits quoted by the note: (key, commit, a path the commit must touch, what it is)
GITC = [
    ("git.crit", "e878d18e8e", RVC, "frozen criteria, committed alone"),
    ("git.D1", "6e72b99819", RVDEP, "departure D1"),
    ("git.lib", "42e08c03af", RVD + "rvv1_lib.py", "per-star statistic code"),
    ("git.D2", "b559b5a1bd", RVDEP, "departure D2"),
    ("git.D3", "54aa01939b", RVDEP, "departure D3"),
    ("git.forecast", "81f9443f91", RVF, "forecast"),
    ("git.D4", "97dfe461ba", RVDEP, "departure D4"),
    ("git.scorer", "41e5f89d49", RVD + "rvv1_score.py", "scorer"),
    ("git.result", "77cfaa3f9e", RVR, "pre-registration result"),
    ("git.D5", "12a9e52244", RVDEP, "departure D5"),
    ("git.header", "463675b24c", RVD + "rvv1_score.py", "scorer header comment per D5"),
    ("git.fetch", "0d0187a313", FETCH, "owner decision on when to run the epoch-RV fetch (\"RV first\")"),
    ("git.go", "ab41d47cde", GO, "owner GO for the epoch-RV and epoch-astrometry fetch"),
    ("git.corr", "c65bbedea6", CORR, "correction to the GO: the veto is frozen before any fetched value is read"),
    ("git.fetchcode", "3146531d75", "closure_2026_12_03/DR4EA1_epoch_screen/ea1rv_fetch.py", "first commit of the epoch-RV fetch code"),
    ("git.erratum", "4faabfa34e", ERR, "DR4RW1 erratum"),
    ("git.tia2", "c3d3b37961", T2R, "DR4TIA2 result"),
    ("git.tia2err", "d3d6d257aa", T2E, "DR4TIA2 erratum"),
]
# the order of events the note states: (earlier, later), checked with git merge-base --is-ancestor at the pin
ORDER = [("git.go", "git.crit"), ("git.corr", "git.crit"), ("git.crit", "git.D1"), ("git.D4", "git.scorer"), ("git.scorer", "git.result"),
         ("git.result", "git.fetch"), ("git.fetch", "git.D5"), ("git.fetch", "git.header"), ("git.header", "git.fetchcode")]
# facts measured on the project's extracts (the note must say so wherever it prints one; audit A13)
PARAM_KEYS = ["tia2.sf"]   # DR4TIA2's fitted parameters: printed only beside "a misfitting model's preferences" (audit A16)
EXTRACT_SCOPE = ["rw.missing", "rw.bright", "rw.bright2", "rw.nss", "rw.nss41", "rw.nbr34", "rw.nbr76", "rw.ipd0"] + [f"rw.b.{i}" for i in range(9)]
# the lane's own files cite the same commits by their hashes before they were replayed onto the public branch
LOCAL_ALIASES = [("git.crit", "ac219a7d95", RVC), ("git.scorer", "06e56132ce", RVD + "rvv1_score.py")]

NUM = re.compile(r"[-+]?\d[\d,]*\.?\d*(?:e[-+]?\d+)?")


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True)


def blob(commit, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{commit}:{path}"], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def forms_of(text):
    out = []
    for x in NUM.findall(text):
        if not re.search(r"\d", x): continue
        x = x.rstrip(",").rstrip(".")
        out.append(x)
        if x[0] in "+-": out.append(x[1:])
    return out


def tia2_counts(pin):
    """DR4TIA2's counts computed from its own check output and parameter table at the pin, not from its printed text
    (the lane prints 25, 18 and 29; see its erratum). Used by the audit too (A17)."""
    J = json.loads(blob(pin, T2J).decode())
    names = J["names"]; nflow = sum(1 for n in names if n.startswith("pair_"))
    nsh = len(names) - nflow
    lines = blob(pin, T2R).decode().splitlines()
    i0 = next(i for i, l in enumerate(lines) if l.startswith("| parameter | posterior mean"))
    npar = 0
    for l in lines[i0 + 2:]:
        if not l.startswith("|"): break
        npar += 1
    ppc = sum(1 for z in J["ppc"]["z"] if abs(z) > 3); dfz = sum(1 for z in J["df"]["z"] if abs(z) > 3)
    src = f"{T2J}: computed"
    def F_(k, v, how): return (k, {"text": str(v), "numbers": [float(v)], "source": src, "commit": pin[:10], "computed": True, "how": how})
    return dict([F_("tia2.nshares", nsh, "len(names) minus the names starting pair_ (the 4 flow numbers)"),
                 F_("tia2.nchecked", len(names), "len(names) of tia2v_checks.json"),
                 F_("tia2.ppc3", ppc, "count of |z| > 3 in ppc.z"),
                 F_("tia2.df3", dfz, "count of |z| > 3 in df.z"),
                 F_("tia2.npar", npar, "rows of RESULT.md's parameter table"),
                 F_("tia2.dof", nsh - npar, "fitted shares minus parameters")])


def main():
    if git("cat-file", "-e", PIN + "^{commit}").returncode != 0:
        sys.exit("SOURCES: FAILED (the pinned commit is not in this repository)")
    files, pins = {}, {}
    for path in sorted({f[1] for f in FACTS}):
        b = blob(PIN, path)
        if b is None: sys.exit(f"SOURCES: FAILED ({path} is not committed at the pin)")
        files[path] = b.decode("utf-8").splitlines()
        last = git("log", "-1", "--format=%h", PIN, "--", path).stdout.strip()
        pins[path] = {"blob": git("rev-parse", f"{PIN}:{path}").stdout.strip(), "last_commit": last,
                      "sha256": hashlib.sha256(b).hexdigest()}
    out, bad = {}, []
    for key, path, line_id, value_text in FACTS:
        hits = [i for i, ln in enumerate(files[path]) if line_id in ln]
        if not hits: bad.append(f"{key}: no line holding {line_id!r} in {path}"); continue
        i = hits[0]
        vt = value_text
        if vt not in files[path][i]: bad.append(f"{key}: {vt!r} not on {path}:{i + 1}"); continue
        out[key] = {"text": vt, "numbers": [float(x.replace(",", "")) for x in NUM.findall(vt) if re.search(r"\d", x)],
                    "source": f"{path}:{i + 1}", "commit": PIN[:10]}
    if bad: sys.exit("SOURCES: FAILED\n  " + "\n  ".join(bad))
    out.update(tia2_counts(PIN))
    i0 = int(out["gex1.ack1"]["source"].rsplit(":", 1)[1]) - 1
    out["gex1.ack"] = {"text": "\n".join(files[GEXT][i0:i0 + ACK_LINES]), "numbers": [],
                       "source": f"{GEXT}:{i0 + 1}-{i0 + ACK_LINES}", "commit": PIN[:10]}
    # ---------------------------------------------------------------- git facts (hash and commit time at the pin's history)
    gitf = {}
    for key, c, path, what in GITC:
        full = git("rev-parse", c + "^{commit}").stdout.strip()
        if not full or git("merge-base", "--is-ancestor", full, PIN).returncode != 0:
            sys.exit(f"SOURCES: FAILED ({key}: {c} is not an ancestor of the pin)")
        touched = git("show", "--name-only", "--format=", full).stdout.split()
        if path not in touched: sys.exit(f"SOURCES: FAILED ({key}: {c} does not touch {path})")
        ci = git("show", "-s", "--format=%cI", full).stdout.strip()
        gitf[key] = {"commit": full[:10], "time": ci, "what": what, "touches": path, "files": touched}
    for key, local, path in LOCAL_ALIASES:
        lf = git("rev-parse", local + "^{commit}").stdout.strip()
        same = bool(lf) and git("rev-parse", f"{lf}:{path}").stdout.strip() == git("rev-parse", f"{gitf[key]['commit']}:{path}").stdout.strip()
        if not same: sys.exit(f"SOURCES: FAILED ({key}: the lane's cited commit {local} does not hold the same {path})")
        gitf[key]["lane_cites"] = local
    pin_time = git("show", "-s", "--format=%cI", PIN).stdout.strip()
    for a_, b_ in ORDER:
        if git("merge-base", "--is-ancestor", gitf[a_]["commit"], gitf[b_]["commit"]).returncode != 0:
            sys.exit(f"SOURCES: FAILED (order: {a_} is not before {b_} in the history)")
    for k, g in gitf.items():
        par = git("show", "-s", "--format=%cI", g["commit"] + "^").stdout.strip()
        g["parent_time"] = par
        g["replayed_date"] = par > g["time"]       # recorded date earlier than its parent's: a date carried over from a replayed original
    # ---------------------------------------------------------------- derived numbers (stated arithmetic)
    der = {}
    # ---------------------------------------------------------------- printable forms
    show = {}
    def add(key, *fs): show.setdefault(key, []).extend(fs)
    for k, v in out.items():
        add(k, *forms_of(v["text"]))
    for k, g in gitf.items():
        add(k, g["commit"], g["time"], g["time"][11:19], g["time"][:10])
        if "lane_cites" in g: add(k, g["lane_cites"])
    add("pin", PIN[:10], pin_time, pin_time[11:19])
    add("tia.cands", "13,141"); add("cs1.n", "13,111")
    add("rw.missing", "10", "16")      # "10 to 16 %": 10.3 % and 15.9 % rounded to whole per cent (stated in the note)
    add("rv.res.sep", "1.9", "2.8")    # the central-case separations 1.90 / 2.82 at two significant figures
    add("rv.res.caught", "0.87", "0.42", "0.11", "0.02")
    show = {k: sorted(set(v)) for k, v in show.items()}
    gm = json.loads(blob(PIN, GEXZ).decode())["metadata"]
    gex_meta = {k: gm[k] for k in ("upload_type", "publication_type", "creators", "license", "language")}
    gex_meta["relation"] = sorted({r["relation"] for r in gm["related_identifiers"]})
    gex_meta["resource_type"] = sorted({r["resource_type"] for r in gm["related_identifiers"]})
    gex_meta["source"] = f"{GEXZ} @ {PIN[:10]}"
    os.makedirs(DATA, exist_ok=True)
    # ---------------------------------------------------------------- the pre-registration's files, verbatim
    os.makedirs(PRE, exist_ok=True)
    pman = {}
    for f in PREREG_FILES:
        p = RVD + f; b = blob(PIN, p)
        open(os.path.join(PRE, f), "wb").write(b)
        pman[f] = {"path": p, "git_blob": git("rev-parse", f"{PIN}:{p}").stdout.strip(),
                   "last_commit_at_pin": git("log", "-1", "--format=%H", PIN, "--", p).stdout.strip(),
                   "sha256": hashlib.sha256(b).hexdigest(), "bytes": len(b)}
    json.dump({"pin": PIN, "files": pman, "note": "copied byte for byte from the pinned commit; git hash-object of each copy equals git_blob"},
              open(os.path.join(DATA, "prereg_manifest.json"), "w"), indent=1, sort_keys=True)
    json.dump({"gex1_meta": gex_meta, "pin": PIN, "pin_short": PIN[:10], "pin_time": pin_time, "pins": pins,
               "facts": out, "git": gitf, "order": ORDER, "extract_scope": EXTRACT_SCOPE, "param_keys": PARAM_KEYS, "derived": der, "show": show},
              open(os.path.join(DATA, "facts.json"), "w"), indent=1, ensure_ascii=False, sort_keys=True)

    # ---------------------------------------------------------------- chart tables
    def W(name, header, rows):
        with open(os.path.join(DATA, name), "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(header); w.writerows(rows)
    rows = []
    reg = {"canonical": out["dr4.canonical.gamma"]["numbers"][0], "alt": out["dr4.alt.gamma"]["numbers"][0]}
    labels = {"P0": ("P-0: Newton, no companions", "known answer"), "TB": ("planted boost 1.10, no companions", "twin"),
              "PLO": ("P-LO: low companion corner", "FALL SHORT"), "PDR4": ("P-DR4: DR4-rate companions", "FALL SHORT"),
              "PC": ("P-C: central companions", "FALL SHORT"), "PHI": ("P-HI: high companion corner", "NO WORD (veto counts fail)"),
              "T2": ("T2: twice the central rate", "NO WORD (veto counts fail)")}
    for pop in ("P0", "TB", "PLO", "PDR4", "PC", "PHI", "T2"):
        for f in ("canonical", "alt"):
            k = f"tiao.{pop}.{f}"; t = out[k]["text"]
            m = re.search(r"mean ([\d.]+) sd ([\d.]+)", t)
            q = re.search(r"% ([\d.]+) / ([\d.]+) / ([\d.]+)", t)
            rows.append([pop, labels[pop][0], f, m.group(1), m.group(2), *(q.groups() if q else ("", "", "")),
                         labels[pop][1], reg[f], out[k]["source"]])
    W("c1_injection.csv", ["population", "label", "footing", "gamma_mean", "gamma_sd_over_skies", "p16", "p50", "p84", "word",
                           "registered_gamma_hat", "source"], rows)
    rows = []
    for test, key, label in (("T1", "ts1.T1", "T1 ridge: over-luminous minus on-ridge pairs (2-30 kAU)"),
                             ("T2", "ts1.T2", "T2 strict multiplicity veto: flagged minus clean (0.3-2 kAU)"),
                             ("T4", "ts1.T4", "T4 tail minus core of the speed distribution (2-30 kAU)"),
                             ("T5", "ts1.T5", "T5 DR3-DR4 motion change: changed minus unchanged (2-30 kAU)")):
        t = out[key]["text"]
        m = re.search(r"([+-][\d.]+) \+- ([\d.]+) \| ([+-][\d.]+) \(([+-][\d.]+), ([+-][\d.]+)\) / ([+-][\d.]+) to ([+-][\d.]+)", t)
        rows.append([test, label, *m.groups(), out[key]["source"]])
    W("c2_fingerprints.csv", ["test", "label", "data", "data_err", "companions_C", "companions_HI", "companions_LO",
                              "boost_lo", "boost_hi", "source"], rows)
    rows = []
    for i in range(9):
        k = f"rw.b.{i}"; cells = [c.strip() for c in out[k]["text"].strip("|").split("|")]
        lo, hi = cells[0].split("-")
        def pe(c):
            m = re.match(r"([+-]?[\d.]+)(?: \+- ([\d.]+))?", c); return m.group(1), (m.group(2) or "")
        miss, miss_e = pe(cells[3]); ipd, ipd_e = pe(cells[4]); e14, e14_e = pe(cells[7])
        rows.append([lo, hi, cells[1].replace(",", ""), cells[2], miss, miss_e, ipd, ipd_e, e14, e14_e, out[k]["source"]])
    W("c3_blend.csv", ["theta_lo_arcsec", "theta_hi_arcsec", "n", "purity", "missing_excess", "missing_err", "ipd_gt0_excess",
                       "ipd_gt0_err", "ruwe_ge_1p4_excess", "ruwe_ge_1p4_err", "source"], rows)
    rows = []
    hyp = [("P0", "Newton, no companions (P-0)", "rvf.P0", "rvf.P0"), ("PLO", "low companion corner (P-LO)", "rvf.PLO", "rvf.PLO"),
           ("PDR4", "DR4-rate companions (P-DR4) = H_N", "rvf.PDR4", "rvf.PDR4"), ("PC", "central companions (P-C)", "rvf.PC", "rvf.PC"),
           ("PHI", "high companion corner (P-HI)", "rvf.PHI", "rvf.PHI"), ("TB", "boost 1.10, no companions", "rvf.TBc", "rvf.TBa"),
           ("TR", "registered-size boost = H_B", "rvf.TRc", "rvf.TRa")]
    for code, label, kc, ka in hyp:
        for f, k, tag in (("canonical", kc, "can"), ("alt", ka, "alt")):
            m = re.search(tag + r" QUIET ([\d.]+) \(sd ([\d.]+)", out[k]["text"])
            rows.append([code, label, f, m.group(1), m.group(2), out[k]["source"]])
    W("c4_forecast.csv", ["hypothesis", "label", "footing", "gamma_quiet_mean", "sd_over_skies", "source"], rows)
    W("c4_separation.csv", ["footing", "S_boost_vs_PDR4", "source"],
      [["canonical", out["rvf.Scan"]["numbers"][-1], out["rvf.Scan"]["source"]], ["alt", out["rvf.Salt"]["numbers"][-1], out["rvf.Salt"]["source"]]])
    print(f"SOURCES: OK  {len(out)} facts from {len(pins)} files and {len(gitf)} commits, all at the pinned commit {PIN[:10]} ({pin_time})")
    for p, v in sorted(pins.items()):
        print(f"  {v['last_commit']}  {p}")


if __name__ == "__main__":
    main()
