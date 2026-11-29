#!/usr/bin/env python3
"""GS4P1 v1.4 audit: every quoted number and phrase of the v1.4 note is checked against the committed file it comes from.

Each entry is (fragment that must be in the TeX, file, literal that must be in that file). Both are compared after removing
markdown asterisks and collapsing whitespace. Extra checks: the PDF is newer than the TeX; no home path in the TeX; every commit
the note names exists; the five Lean certificates compiled clean and every theorem of each twin failed.
  python3 GS4P1_v1_4_audit.py            audit (exit 1 on any failure)
  python3 GS4P1_v1_4_audit.py --mutate   twin: every file literal altered by one character; every entry must fail
kappa = 1/2 FITTED; one disc excludes no model; not theory closed. Nothing here says the data favour the framework.
"""
import re, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TEX = HERE / "GS4P1_gs4_24110_sealed_test_outcome_2026_v1_4.tex"
PDF = HERE / "GS4P1_gs4_24110_sealed_test_outcome_2026_v1_4.pdf"
CI = "closure_2026_11_28/CIA1_gs4_24110_ci21_aperture_search/"
RUN1, RUN2, A1O, AMD, AUD = CI + "cia1_run1_C1_fallback.out", CI + "cia1.out", CI + "cia1_a1.out", CI + "AMENDMENT_A1.md", CI + "AUDIT_2026-11-28.md"
CO, A2O, AM2, AU2 = CI + "cia1_co76.out", CI + "cia1_a2.out", CI + "AMENDMENT_A2.md", CI + "AUDIT_CO76_2026-11-28.md"
GOV = "campaign_fresh_gravity/CFG942_alma_scoring_readiness/cfg942_gs4_RELEASE.out"
PLAN = "campaign_fresh_gravity/CFG809_gs4_24110_ci21_scoring/FROZEN_CRITERIA.md"
FN2 = "finish_2026_11_04/FN2_dated_tests/"
RES = FN2 + "RESULT_2026-11-28_GS4.md"
P46 = "qwen_claude_field_theory/papers_2026/PAPER46_prediction_ledger_2026.tex"
P46D = "qwen_claude_field_theory/papers_2026/PAPER46_DEPOSIT.md"
D4 = "doors_push_2026_10_22/D4_alma_status/README.md"
AG5 = "argon_push/AG5_november_alma_scoring/README.md"
B20 = "data_assembly/gs4_24110_lit/b20/boogaard-coladder.tex"
PAP = "closure_2026_11_28/GS4P1_gs4_24110_outcome_paper/"
IMP, SUM, V10 = PAP + "gs4p1_implied_a0.out", PAP + "gs4p1_v1_1_reading_summary.out", PAP + "GS4P1.zenodo.json"
A3O, AM3, S12, V11 = CI + "cia1_a3.out", CI + "AMENDMENT_A3.md", PAP + "gs4p1_v1_2_rows_summary.out", PAP + "GS4P1_v1_1.zenodo.json"
C571 = "campaign_fresh_gravity/CFG571_prereg_proprietary_alma/FROZEN_CRITERIA.md"
HAR = "campaign_fresh_gravity/CFG942_alma_scoring_readiness/cfg942_gs4.py"
A4O, AM4, V12 = CI + "cia1_a4.out", CI + "AMENDMENT_A4.md", PAP + "GS4P1_v1_2.zenodo.json"
A5O, AM5, LOOKF, V13 = CI + "cia1_a5.out", CI + "AMENDMENT_A5.md", CI + "LITERATURE_LOOKUP_2026-11-28.md", PAP + "GS4P1_v1_3.zenodo.json"
C572 = "campaign_fresh_gravity/CFG572_gs4_24110_gas_now/FROZEN_CRITERIA.md"

E = [
    # where and when it was sealed
    ("DOI 10.5281/zenodo.23303805", P46D, "DOI 10.5281/zenodo.23303805"),
    ("deposited on 2026-10-11", P46D, "deposited 2026-10-11"),
    ("SHA-256 be27457d", PLAN, "be27457db6bad870a734c52d2bad92c6669cde53ca7a81553e79154dbedc3714"),
    ("circular speed of 206 km/s at its half-light radius, 7.39 kpc", PLAN, "V_c(R_e) 206 km/s, R_e 7.39 kpc"),
    ("9.82 \\textbar{} 10.09", PLAN, "9.82 \\| 10.09"), ("9.46 \\textbar{} 9.73", PLAN, "9.46 \\| 9.73"),
    ("9.11 \\textbar{} 9.38", PLAN, "9.11 \\| 9.38"), ("10.43 \\textbar{} 10.69", PLAN, "10.43 \\| 10.69"),
    ("10.36 \\textbar{} 10.63", PLAN, "10.36 \\| 10.63"), ("10.33 \\textbar{} 10.60", PLAN, "10.33 \\| 10.60"),
    ("10.24 \\textbar{} 10.51", PLAN, "10.24 \\| 10.51"),
    ("counts against both rivals; negligible gas troubles the dark-energy-tracking branch", P46, "counts against both rivals; negligible gas troubles the dark-energy-tracking branch"),
    ("over $\\pm300$ km/s reaches S/N 5", PLAN, "Detected if S/N ≥ 5."),
    ("162 numbers in all", RUN2, "of 162"),
    ("Expected outcome: nothing is scored on either disc.", D4, "Expected outcome: nothing is scored on either disc."),
    ("the kill never fires", AG5, "the kill never fires"),
    # the governing result
    ("started at 18:25:31 UTC", RES, "started at 18:25:31 UTC"),
    ("SHA-256 c7653ba3", RES, "c7653ba38ca5f3298e882ac5e400c4953bdd560c3d28873ca8797998e013776a"),
    ("0.07153 Jy km/s", GOV, "S dv 0.07153 Jy km/s"),
    ("literal S/N 4.3", GOV, "-> S/N 4.3;"),
    ("decides, is $-0.3$", GOV, "-> S/N -0.3 -> NOT DETECTED"),
    ("$S\\Delta v<1.16305$ Jy km/s", GOV, "S dv < 1.16305 Jy km/s"),
    ("$\\log M_{\\rm gas}<11.200$", GOV, "log M_gas <11.200"),
    ("(11.002 on the", GOV, "/ 11.002 (3.0e-5)"),
    ("NO SIDE on 8 of 8 branches", GOV, "{'NO SIDE': 8}"),
    ("none lies above the limit", RUN2, "sealed requirements above the limit: 0 of 162"),
    ("as recorded on 2026-11-04", FN2 + "OWNER_APPROVAL_2026-11-04_GS4.md", "The frozen MUTATE cannot run on this window"),
    # the post hoc search
    ("peak S/N 6.1", GOV, "peak S/N 6.1"), ("half-light radius 0.78 kpc", GOV, "R_e 0.78 kpc"),
    ("FWHM $248\\pm44$ km/s at $z=1.9975\\pm0.0002$", B20, "1.9975 $\\pm$ 0.0002 & 248 $\\pm$ 44 & CO(6--5)"),
    ("largest S/N $+2.77$", RUN1, "largest S/N at the target: +2.77"), ("p\\_global = 0.0863", RUN1, "p_global = 0.0863"),
    ("$0.371''$ from the catalogue position", RUN2, '= 0.371" from C0'),
    ("reads S/N $+2.41$, not detected", RUN2, "S/N +2.41 -> NOT DETECTED"),
    ("$\\log M_{\\rm gas}<10.94$ inside that", RUN2, "log M_gas < 10.94 (X_CI 1.9e-5)"),
    ("S/N $+5.88$ at the continuum peak, radius $0.20''$, $\\pm100$ km/s", RUN2, 'largest S/N at the target: +5.88 in centre C1, radius 0.20", W 100, v0 +0'),
    ("$S\\Delta v=+0.2186$, $\\sigma=0.0372$", RUN2, "(S dv +0.2186, sigma 0.0372)"),
    ("largest 4.14 of 196", RUN2, "largest 4.14; positions at or above the target: 0"),
    ("With 980 off-source positions none reaches the target", A1O, "at 980 off-source positions"),
    ("(largest 4.58)", A1O, "largest 4.58; at or above the target: 0"),
    ("p\\_global = 0.00102", A1O, "p_global = 0.00102"),
    ("the cell reads S/N $+5.30$", A1O, "mode E: S dv +0.1917, sigma 0.0362, S/N +5.30"),
    ("largest other $|$S/N$|$ is 2.39", A1O, "largest other |S/N| 2.39"),
    ("read $+2.66$ and $+5.30$", A1O, "S dv +0.0623, sigma 0.0234, S/N +2.66"),
    ("read $+2.66$ and $+5.30$", A1O, "S dv +0.1295, sigma 0.0244, S/N +5.30"),
    ("$0.035''$ from the continuum peak", A1O, 'centroid offset 0.035"'),
    ("the cell reads $+5.17$ ($+4.44$ with the", A1O, "S/N +5.17 mode E: S dv +0.3203, sigma 0.0721, S/N +4.44"),
    ("The candidate survives all four graded checks.", A1O, "CANDIDATE SURVIVES A1"),
    ("reproduced the cell exactly", AUD, "reproduced exactly"),
    ("S/N between 4.9 and 6.7", AUD, "Across continuum choices: 4.9 to 6.7"),
    ("below $3.5\\times10^{-4}$", AUD, "p < 3.5e-4"),
    ("Calling it a candidate is fair; calling it a detection is not.", AUD, "Calling it a candidate is fair; calling it a detection is not."),
    # the CO(7-6) rule and its outcome
    ("observed 269.108 GHz", AMD, "observed 269.108 GHz"),
    ("``CONFIRMED BY A SECOND LINE''", AMD, '"CONFIRMED BY A SECOND LINE"'),
    ("the line ratio is not fixed in advance", AMD, "line ratio is not fixed in advance"),
    ("(7,018,934,400 bytes; SHA-256 d826a6bf", AMD, "7,018,934,400 bytes"),
    ("SHA-256 d826a6bf", CO, "cube sha256 d826a6bf4892a774432c3cfede0472669e3a59bbd5ec4805838a1768503837fa"),
    ("$S\\Delta v=+0.4759$ Jy km/s. Against 196 off-source positions $\\sigma=0.0372$ and S/N is $+12.78$", CO, "S dv +0.4759 Jy km/s, sigma 0.0372 (196 positions), S/N +12.78"),
    ("against 980 positions $\\sigma=0.0377$ and S/N is $+12.61$", CO, "S dv +0.4759 Jy km/s, sigma 0.0377 (980 positions), S/N +12.61"),
    ("Label: CONFIRMED BY A SECOND LINE.", CO, "*** CONFIRMED BY A SECOND LINE ***"),
    ("S/N 12.8 and 12.6", CO, "S/N +12.78"), ("S/N 12.8 and 12.6", CO, "S/N +12.61"),
    ("the cell reads S/N $+12.49$", CO, "S dv +0.4616, sigma 0.0370, S/N +12.49"),
    ("read $+8.72$ and $+10.91$", CO, "half [-100, 0): S dv +0.2077, sigma 0.0238, S/N +8.72"),
    ("read $+8.72$ and $+10.91$", CO, "half [0, +100]: S dv +0.2682, sigma 0.0246, S/N +10.91"),
    ("read at most $+1.31$", CO, "vc +1200: S dv +0.0415, sigma 0.0318, S/N +1.31"),
    ("read low by construction", CO, "read low by construction"),
    ("its maximum, $+13.24$, at the continuum peak, radius $0.15''$, $\\pm100$ km/s", CO, 'largest S/N +13.24 at C1, radius 0.15", W 100, v0 +0'),
    ("(largest 4.50)", CO, "off-source (980): median 1.84, largest 4.50; p_global 0.00102"),
    ("also peaked (S/N $+6.27$)", A1O, 'target maximum S/N +6.27 at C1, radius 0.15", W 100, v0 +0'),
    ("in the rule's cell is 2.18", CO, "+0.4759 / +0.2186 = +2.18"),
    ("$+0.462$ Jy km/s with no continuum subtraction", AU2, "S dv +0.462 Jy km/s"),
    ("(this lane: $+0.4616$)", AU2, "This lane's value with no continuum subtraction is +0.4616"),
    ("S/N 12.2, or 14.4", AU2, "sigma 0.0378, S/N 12.2"), ("S/N 12.2, or 14.4", AU2, "sigma 0.0320, S/N 14.4"),
    ("$0.37''\\times0.22''$ against a beam of $0.150''\\times0.102''$", AU2, '0.37" x 0.22" FWHM (beam 0.150" x 0.102")'),
    ("centred at $+10\\pm8$ km/s with FWHM $280\\pm19$ km/s", AU2, "centre +10 +- 8 km/s, FWHM 280 +- 19 km/s"),
    ("all 46 channels positive", AU2, "All 46 channels are positive"),
    ("at 872 other positions", AU2, "None of 872, 395 or 218 lattice positions reaches the cell's flux"),
    ("The weakest point is position, not significance.", AU2, "The weakest point is position, not significance."),
    ("$0.083''$ from the phase centre", AU2, 'C1 is 0.083" from the pointing and phase centre'),
    ("about 60 per cent of a line 280 km/s wide", AU2, "holds about 60 per cent of the line"),
    # the omission and the published fluxes
    ("CO(7--6) at $0.63\\pm0.17$ Jy km/s", B20, "CO(7--6) & 269.106 $\\pm$ 0.018 & 0.63 $\\pm$ 0.17"),
    ("[CI](2--1) at $0.47\\pm0.17$ Jy km/s", B20, "\\CI(2--1) & 270.004 $\\pm$ 0.018 & 0.47 $\\pm$ 0.17"),
    ("was not a risky test of existence", AM2, "A1-8 was not a risky test of whether CO(7-6) exists."),
    ("already published at 3.7 sigma", AM2, "The line was already published at 3.7 sigma."),
    ("Its pass was the likely outcome", AM2, "It was the likely outcome."),
    ("already published, at 2.8 sigma", AM2, "[CI](2-1) itself was already published at 2.8 sigma"),
    ("used only the CO(6--5) row of that table", AM2, "used only the CO(6-5) row"),
    ("holds 0.47 of the published flux as measured, and 0.71 after", A2O, "the candidate cell holds 0.47 of the published [CI](2-1) flux as measured (0.71 after the window correction)"),
    ("is 0.6426 and 0.6794 Jy km/s", CO, '0.30" +0.6426 (S/N +10.2); 0.50" +0.6794 (S/N +6.1)'),
    ("is $0.4736\\pm0.0916$ Jy km/s", A2O, "corrected for the window +0.4736 +- 0.0916, difference +0.02"),
    ("also lists the CO(6--5) row and not these two", "campaign_fresh_gravity/CFG572_gs4_24110_gas_now/FROZEN_CRITERIA.md", "CO(6-5) at 1.09 ± 0.22 Jy km/s, FWHM 248 ± 44 km/s, z 1.9975;"),
    # what it means
    ("$\\log M_{\\rm gas}=10.47$", A1O, "candidate cell as measured (mode P): S dv 0.2186 +- 0.0353 Jy km/s -> log M_gas 10.47"),
    ("(10.42 with the independent continuum", A1O, "candidate cell as measured (mode E): S dv 0.1917 +- 0.0362 Jy km/s -> log M_gas 10.42"),
    ("10.66 if corrected for a 248 km/s line", A1O, "S dv 0.3323 +- 0.0537 Jy km/s -> log M_gas 10.66"),
    ("in 12 of 12 branches", A1O, "{'FRAMEWORK SIDE': 12}"),
    ("$\\log M_{\\rm gas}=10.81$, and 10.61 to 10.94 over its error", A2O, "S dv 0.4700 +- 0.1700 Jy km/s -> log M_gas 10.81 (X_CI 1.9e-5, T_ex 25 K) / 10.61 (3.0e-5) / 10.56 (T_ex 40 K)"),
    ("10.61 to 10.94 over its error", A2O, "S dv 0.3000 +- 0.1700 Jy km/s -> log M_gas 10.61"),
    ("10.61 to 10.94 over its error", A2O, "S dv 0.6400 +- 0.1700 Jy km/s -> log M_gas 10.94"),
    ("11 of 12 branches and no side in 1", SUM, "Reading D | published [CI](2-1) flux 0.47 | branches 12 | sides {'FRAMEWORK SIDE': 11, 'NO SIDE': 1}"),
    ("at the low end 12 of 12", SUM, "Reading D | published minus its error, 0.30 | branches 12 | sides {'FRAMEWORK SIDE': 12}"),
    ("at the high end 7, with no side in 5", SUM, "Reading D | published plus its error, 0.64 | branches 12 | sides {'FRAMEWORK SIDE': 7, 'NO SIDE': 5}"),
    ("$+0.25$ to $+2.15$ sigma above its requirement and is in tension in 1 branch of 12", SUM, "F-DESI Delta from +0.04 to +0.36 dex; Delta/sigma from +0.25 to +2.15; T in 1 of 12"),
    ("at the top of the flux error in 5 of 12", SUM, "F-DESI Delta from +0.09 to +0.45 dex; Delta/sigma from +0.62 to +2.70; T in 5 of 12"),
    ("227.0 km/s at the higher stellar mass", A2O, "10.89 0.47 Jy km/s 10.81 227.0 -0.33"),
    ("210.3 km/s at the lower", A2O, "10.76 0.47 Jy km/s 10.81 210.3 -0.08"),
    ("$1.861\\times10^{-10}$ m\\,s$^{-2}$", IMP, "g_obs = 1.861e-10 m/s^2"),
    ("from $-0.57\\times10^{-10}$ to $+1.62\\times10^{-10}$", IMP, "a0 implied from -0.57e-10 to +1.62e-10 m/s^2"),
    ("would be $2.77\\times10^{-10}$", IMP, "would be 2.77e-10 (canonical)"),
    ("the range is $-0.83\\times10^{-10}$ to $+0.95\\times10^{-10}$", A2O, "a0 implied from -0.83e-10 to +0.95e-10 m/s^2"),
    ("canonical value ($0.94\\times10^{-10}$) sits at its upper edge, and the alt footing's ($1.13\\times10^{-10}$)", IMP, "holds the framework's 0.94e-10 and 1.13e-10"),
    # assumptions
    ("moves $\\log M$ by $+0.022$ and $+0.019$ dex", A1O, "log M shifts +0.022 dex"),
    ("moves $\\log M$ by $+0.022$ and $+0.019$ dex", A1O, "log M shifts +0.019 dex"),
    ("by $-0.011$ and $-0.009$ dex", A1O, "log g_obs shifts -0.011 dex"),
    ("by $-0.011$ and $-0.009$ dex", A1O, "log g_obs shifts -0.009 dex"),
    ("by $-0.249$ dex", A1O, "shifts log M_gas by -0.249 dex"),
    ("by $-0.198$ dex", A1O, "instead of 1.9e-5 by -0.198 dex"),
    ("they give 10.56 and 10.61 in place of 10.81", A2O, "log M_gas 10.81 (X_CI 1.9e-5, T_ex 25 K) / 10.61 (3.0e-5) / 10.56 (T_ex 40 K)"),
    # against interest and record
    ("of 10.51 from dust", IMP, "dust (public) 10.51"), ("10.95 from CO(4--3)", IMP, "CO(4-3) (public) 10.95"),
    ("already scored on other public data", P46, "part already scored on other public data"),
    ("public archive data on 2026-10-09", "campaign_fresh_gravity/CFG572_gs4_24110_gas_now/FROZEN_CRITERIA.md", "older public ALMA data on it exist (found 10-09)"),
    ("rests on S/N 5.3 to 5.9 in one small cell", A1O, "mode E: S dv +0.1917, sigma 0.0362, S/N +5.30"),
    ("fixed by the rows where the public CO(4--3) and dust routes disagree", A2O, "per-model robustness against CO43 and dust: {'NOT ROBUST': 11, 'ROBUST': 37}"),
    ("CFG809 (commit 966d50a87)", GOV, "(966d50a87)"),
    ("Version 1.0 of this note: DOI 10.5281/zenodo.24636575", V10, '"doi": "10.5281/zenodo.24636575"'),
    ("ADS/JAO.ALMA\\#2025.1.01377.L", RES, "2025.1.01377.L"),
    # version 1.2: what the seal registers, amendment A3 and its rows
    ("version 1.1: DOI 10.5281/zenodo.24640373", V11, '"doi": "10.5281/zenodo.24640373"'),
    ("version 1.1: DOI 10.5281/zenodo.24640373", V11, '"new_version_of": "10.5281/zenodo.24636575"'),
    ("though neither is one of the four sealed rows", AM3, "is not one of the four sealed rows"),
    ("never scored the $\\Lambda$CDM reference that the seal itself registers", AM3, "The sealed ΛCDM reference was never scored."),
    ("did not say that both rival rows were sealed as FLOOR", AM3, "The note does not say that both rival rows were sealed as FLOOR in all four rows of the table"),
    ("168.0 or 144.7 km/s at $R_e$", A3O, "stars alone give 168.0"), ("168.0 or 144.7 km/s at $R_e$", A3O, "stars alone give 144.7"),
    ("ask the baryons for 122.9 to 133.5", A3O, "R-H 122.9, L-fb(RAR-eq) 125.8"), ("ask the baryons for 122.9 to 133.5", A3O, "R-H 130.6, L-fb(RAR-eq) 133.5"),
    ("labelled ``not a kill line''", C571, "ΛCDM reference (not a kill line):"),
    ("disc, 0.56, with its baryon mass of $10^{10.76}\\,M_\\odot$", C571, "RC100's f_DM(Re) = 0.56"),
    ("disc, 0.56, with its baryon mass of $10^{10.76}\\,M_\\odot$", C571, "logM_bar 10.76"),
    ("is 10.43 (dark-energy-tracking) and 10.36 (constant $a_0$) for a gas disc of scale $R_d$, and 10.69 and 10.63 for $1.5R_d$", PLAN, "10.43 \\| 10.69 | 10.36 \\| 10.63"),
    ("at the higher stellar mass it is 9.82 and 9.46", PLAN, "9.82 \\| 10.09 | 9.46 \\| 9.73"),
    ("from 161.5 to 282.8 km/s (174.5 to 244.9 for the plan's primary gas shape)", S12, "V_bar from 161.5 to 282.8 km/s; for R_g = R_d from 174.5 to 244.9; sigma from 0.15 to 0.19 dex"),
    ("The plan's sigma is 0.15 to 0.19 dex", S12, "sigma from 0.15 to 0.19 dex"),
    ("when its offset exceeds 2 sigma", HAR, 'w = "consistent with" if abs(D) <= 2 * s else "in tension with"'),
    ("169.4, 175.1 & 6 of 72 & 6 of 72 & $-0.42$ to $+2.70$", A3O, "F-DESI T by 2 sigma alone 6 of 72; with the FLOOR rule 6 of 72; Delta/sigma from -0.42 to +2.70"),
    ("165.1, 171.1 & 9 of 72 & 23 of 72 & $-0.30$ to $+2.84$", A3O, "F-flat T by 2 sigma alone 9 of 72; with the FLOOR rule 23 of 72; Delta/sigma from -0.30 to +2.84"),
    ("122.9, 130.6 & 56 of 72 & 72 of 72 & $+1.11$ to $+4.39$", A3O, "R-H T by 2 sigma alone 56 of 72; with the FLOOR rule 72 of 72; Delta/sigma from +1.11 to +4.39"),
    ("125.8, 133.5 & 53 of 72 & 72 of 72 & $+1.00$ to $+4.27$", A3O, "L-fb(RAR-eq) T by 2 sigma alone 53 of 72; with the FLOOR rule 72 of 72; Delta/sigma from +1.00 to +4.27"),
    ("136.6 & 42 of 72 & no FLOOR rule & $+0.88$ to $+3.83$", A3O, "L-ref T by 2 sigma alone 42 of 72 ; Delta/sigma from +0.88 to +3.83"),
    ("206.0 & 0 of 72 & no FLOOR rule & $-1.28$ to $+1.67$", A3O, "N0 T by 2 sigma alone 0 of 72 ; Delta/sigma from -1.28 to +1.67"),
    ("Speeds asked are for the alt and the canonical footing", A3O, "alt 1.13e-10 : F-DESI 169.4, F-flat 165.1, R-H 122.9, L-fb(RAR-eq) 125.8, L-ref 136.6, N0 206.0 km/s"),
    ("Speeds asked are for the alt and the canonical footing", A3O, "canon 9.36e-11 : F-DESI 175.1, F-flat 171.1, R-H 130.6, L-fb(RAR-eq) 133.5, L-ref 136.6, N0 206.0 km/s"),
    ("a framework row is the nearest to the measured baryons in 72 of 72", A3O, "nearest row, registered rows only: {'F-DESI': 66, 'F-flat': 6}"),
    ("dark-energy-tracking row in 66 and the constant-$a_0$ row in 6", A3O, "nearest row, registered rows only: {'F-DESI': 66, 'F-flat': 6}"),
    ("a framework row is the nearest of the registered rows in all 72", S12, "nearest of the registered rows is a framework row in 72 of 72"),
    ("the dark-energy-tracking row is in tension in 6", A3O, "F-DESI T by 2 sigma alone 6 of 72"),
    ("are in tension in 56 and 53 by the 2 sigma rule alone", A3O, "R-H T by 2 sigma alone 56 of 72"),
    ("are in tension in 56 and 53 by the 2 sigma rule alone", A3O, "L-fb(RAR-eq) T by 2 sigma alone 53 of 72"),
    ("they are in tension in 56 and 53 of 72", A3O, "R-H T by 2 sigma alone 56 of 72; with the FLOOR rule 72 of 72"),
    ("Their offsets are positive in every branch-reading", A3O, "R-H T by 2 sigma alone 56 of 72; with the FLOOR rule 72 of 72; Delta/sigma from +1.11 to +4.39"),
    ("Their offsets are positive in every branch-reading", A3O, "L-fb(RAR-eq) T by 2 sigma alone 53 of 72; with the FLOOR rule 72 of 72; Delta/sigma from +1.00 to +4.27"),
    ("0.56, is in tension in 42; the measured baryons leave at most 0.39", S12, "dark fraction the measured baryons leave, six readings: -0.88 to +0.39; positive in 38 of 72"),
    ("A dark fraction of 0.56 asks the baryons for 136.6 km/s", A3O, "L-ref 136.6"),
    ("it is in tension in 42 of 72 (10 of 12 at the published flux)", A3O, "L-ref (sealed LCDM reference, not a kill line) Delta +0.25 to +0.55 dex; Delta/sigma +1.62 to +3.26; T by 2 sigma alone 10 of 12"),
    ("of $-0.88$ to $+0.39$, positive in 38 of 72", S12, "dark fraction the measured baryons leave, six readings: -0.88 to +0.39; positive in 38 of 72"),
    ("at most $\\log M_\\star=10.57$", S12, "at most log M* 10.57; the gas alone exceeds what L-ref allows in 24 of 72"),
    ("in 24 of 72 the gas alone exceeds what the reference allows", S12, "the gas alone exceeds what L-ref allows in 24 of 72"),
    ("fraction of 0.51 against the published 0.56", A3O, "a dark fraction of 0.51 against the published 0.56"),
    ("It is never in tension, and it is the nearest of all six rows in 53 of 72", A3O, "nearest row, all six rows: {'N0': 53, 'F-DESI': 13, 'F-flat': 6}"),
    ("(in 12 of 12 at the top of the published flux's error)", A3O, "nearest row by |Delta|/sigma, all six rows: {'N0': 12} -> a framework row in 0 of 12"),
    ("nearer the readings than the framework rows in 53 of 72", S12, "nearest of all six rows is N0 in 53 of 72"),
    ("either framework row in 53 of 72 branch-readings", S12, "nearest of all six rows is N0 in 53 of 72"),
    ("lies 0.9 to 3.8 sigma from the registered", A3O, "L-ref T by 2 sigma alone 42 of 72 ; Delta/sigma from +0.88 to +3.83"),
    ("lies 0.9 to 3.8 sigma from the dark-matter fraction published for it", A3O, "L-ref T by 2 sigma alone 42 of 72 ; Delta/sigma from +0.88 to +3.83"),
    ("ask the baryons for 165.1 to 175.1 of the 206 km/s", A3O, "F-DESI 175.1, F-flat 171.1"), ("ask the baryons for 165.1 to 175.1 of the 206 km/s", A3O, "F-DESI 169.4, F-flat 165.1"),
    ("states what it expects before the run", AM3, "Stated before the script is run"),
    ("thin discs, which give more speed per unit mass than thick discs", AM3, "thin Freeman discs, which give more speed per unit mass than a thick disc"),
    ("registered as not a kill line", AM3, "It stays what the seal called it: not a kill line."),
    # version 1.3: amendment A4 and its table
    ("version 1.2: DOI 10.5281/zenodo.24640714;", V12, '"doi": "10.5281/zenodo.24640714"'),
    ("version 1.2: DOI 10.5281/zenodo.24640714", V12, '"new_version_of": "10.5281/zenodo.24640373"'),
    ("asked for 0.127 to 0.359 Jy km/s at the lower of the seal's two stellar masses and 0.009 to 0.090 at the higher", A4O, "M* 10.76: framework rows ask for 0.127 to 0.359 Jy km/s (8 entries)"),
    ("asked for 0.127 to 0.359 Jy km/s at the lower of the seal's two stellar masses and 0.009 to 0.090 at the higher", A4O, "M* 10.89: framework rows ask for 0.009 to 0.090 Jy km/s (6 entries; 1 framework row FLOOR)"),
    ("both rival rows allowed no gas", A4O, "R-H and L-fb: no gas allowed (FLOOR)"),
    ("0.22 in the candidate cell and 0.36 in a wider one", A4O, 'candidate cell (0.20", +-100 km/s), a lower bound on the total: 0.2186 +- 0.0353 Jy km/s'),
    ("0.22 in the candidate cell and 0.36 in a wider one", A4O, 'literature-matched cell (0.30", +-124 km/s), a lower bound on the total: 0.3604 +- 0.0697 Jy km/s'),
    ("and 2.4 to 5.2 times the top of the second", A4O, "candidate cell 0.219 is above the range by 0.128 (3.63 of its error; 2.4 times its top)"),
    ("and 2.4 to 5.2 times the top of the second", A4O, "published unresolved flux 0.470 is above the range by 0.380 (2.23 of its error; 5.2 times its top)"),
    ("version 1.3 added the table of item 3 (amendment A4)", AM4, "Committed alone, before its script."),
    ("& 0.127 to 0.359 & no gas allowed & candidate cell $0.2186\\pm0.0353$; wider cell $0.3604\\pm0.0697$; published total $0.47\\pm0.17$", A4O, "published unresolved flux (Boogaard et al. 2020): 0.4700 +- 0.1700 Jy km/s"),
    ("& 0.009 to 0.090 (one row: no gas allowed) & no gas allowed & the same fluxes, 2.4 to 5.2 times the top of the range", A4O, "F-flat no gas allowed (FLOOR)"),
    ("& 165.1 to 175.1 & 125.8 to 136.6 & 161.5 to 282.8 (174.5 to 244.9 for the plan's primary gas shape)", A4O, "framework rows together: 165.1 to 175.1 km/s, share 0.28 to 0.36"),
    ("& 165.1 to 175.1 & 125.8 to 136.6 & 161.5 to 282.8 (174.5 to 244.9 for the plan's primary gas shape)", A4O, "the two registered LCDM numbers together (feedback scale, published decomposition): 125.8 to 136.6 km/s, share 0.56 to 0.63"),
    ("& 0.28 to 0.36 & 0.56 to 0.63 & $-0.88$ to $+0.39$; negative in 34 of 72", A4O, "measured baryons, 72 branch-readings: 161.5 to 282.8 km/s (174.5 to 244.9 for R_g = R_d); share -0.88 to +0.39, negative in 34 of 72"),
    ("not detected, $S\\Delta v<1.16305$ Jy km/s: no verdict", A4O, "NOT DETECTED, S dv < 1.16305 Jy km/s"),
    ("asks 122.9 to 130.6 km/s and leaves a share of 0.60 to 0.64", A4O, "R-H asks 122.9 to 130.6 km/s; share 0.60 to 0.64"),
    ("The candidate cell's flux lies inside the predicted range", A4O, "M* 10.76, predicted 0.127 to 0.359: candidate cell 0.219 is inside the range"),
    ("(above it by 0.001 Jy km/s)", A4O, "literature-matched cell 0.360 is above the range by 0.001 (0.02 of its error; 1.0 times its top)"),
    ("above the range by 0.111 Jy km/s, which is 0.65 of its own error", A4O, "published unresolved flux 0.470 is above the range by 0.111 (0.65 of its error; 1.3 times its top)"),
    ("the cell by 3.63 of its error and the published total by 2.23 of its error", A4O, "M* 10.89, predicted 0.009 to 0.090: candidate cell 0.219 is above the range by 0.128 (3.63 of its error; 2.4 times its top)"),
    ("the cell by 3.63 of its error and the published total by 2.23 of its error", A4O, "M* 10.89, predicted 0.009 to 0.090: published unresolved flux 0.470 is above the range by 0.380 (2.23 of its error; 5.2 times its top)"),
    ("$+0.23\\pm0.16$ dex at the published flux", A2O, "published [CI](2-1) flux 0.47 | M* 10.89 | Rg=Rd | canon 9.36e-11: F-DESI +0.23+-0.16 C"),
    ("rises by a factor 1.579, and at an excitation temperature of 40 K by 1.774", A4O, "every predicted flux rises by a factor 1.579 with X_CI 3.0e-5 and 1.774 at T_ex 40 K"),
    ("becomes 0.201 to 0.567 or 0.226 to 0.637 Jy km/s", A4O, "with X_CI 3.0e-5 0.201 to 0.567; at T_ex 40 K 0.226 to 0.637"),
    ("and the higher 0.015 to 0.142 or 0.017 to 0.160", A4O, "with X_CI 3.0e-5 0.015 to 0.142; at T_ex 40 K 0.017 to 0.160"),
    ("fitted with a model that includes a halo", C571, "These are the authors' halo decompositions with their gas assumptions."),
    ("The measured fluxes are 2.4 to 5.2 times the top of that range", A4O, "published unresolved flux 0.470 is above the range by 0.380 (2.23 of its error; 5.2 times its top)"),
    ("Its numbers were worked out before the amendment was written", AM4, "the numbers were first worked out in conversation, with the same formula, before this amendment was written"),
    ("what MOND with the same $a_0$ and the same interpolating function asks", C571, "F-flat: w = −1, so a0 is constant."),
    # version 1.4: amendment A5, the third stellar mass and the look-up record
    ("version 1.3 (DOI 10.5281/zenodo.24640922)", V13, '"doi": "10.5281/zenodo.24640922"'),
    ("version 1.3: DOI 10.5281/zenodo.24640922", V13, '"new_version_of": "10.5281/zenodo.24640714"'),
    ("(amendment A5, committed before its script)", AM5, "Committed alone, before its script."),
    ("$\\log M_\\star=11.10$, was left out of versions 1.0 to 1.3", A5O, "Branch M_star 11.10 (ASPECS; reported only, NOT a sealed branch)"),
    ("with it the stars alone give 214.0 km/s, more than the measured 206", A5O, "M* 11.10 214.0 km/s; measured circular speed 206 km/s"),
    ("($10^{10.51}$ and $10^{10.68}\\,M_\\odot$)", A5O, "M_Mol,SED 3.2e10 Msun = log 10.51"), ("($10^{10.51}$ and $10^{10.68}\\,M_\\odot$)", A5O, "M_Mol,RJ 4.8e10 Msun = log 10.68"),
    ("gives $10^{10.84}$ to $10^{10.96}$", A5O, "scaling relation for this disc: log M_gas 10.84 to 10.96"),
    ("seal's two stellar masses, 10.76 and 10.89; a third published value, 11.10, is item 6", C571, "Stellar branches 10.89 (KMOS3D SED) / 10.76 (RC100's baryon mass, used as an upper stellar mass); never pooled."),
    ("the ASPECS value, $\\log M_\\star=11.1\\pm0.1$", B20, "1.997 & $11.1 \\pm 0.1$ & $2.04 \\pm 0.10$"),
    ("list it as a reported-only branch", C572, "Post-freeze stellar branch (reported only, not a verdict): Boogaard's log M★ = 11.1"),
    ("With it the stars alone give 214.0 km/s at $R_e$, 8.0 km/s above the measured 206", A5O, "at M* 11.10 the stars alone exceed the measured speed by 8.0 km/s"),
    ("Every row is then FLOOR in 36 of 36 branch-readings", A5O, "F-DESI FLOOR (stars alone already exceed it) in 36 of 36"),
    ("Every row is then FLOOR in 36 of 36 branch-readings", A5O, "N0 (zero extra acceleration; not sealed) FLOOR (stars alone already exceed it) in 36 of 36"),
    ("With the gas added the baryons give 225.7 to 312.3 km/s", A5O, "the baryons give 225.7 to 312.3 km/s"),
    ("is in tension in 17 of 36 and the constant-$a_0$ row in 21", A5O, "Delta/sigma +1.22 to +3.44; T by 2 sigma alone 17 of 36"),
    ("is in tension in 17 of 36 and the constant-$a_0$ row in 21", A5O, "Delta/sigma +1.33 to +3.59; T by 2 sigma alone 21 of 36"),
    ("rows and the $\\Lambda$CDM reference in 36 of 36; the zero-acceleration row in 2", A5O, "Delta/sigma +2.63 to +5.25; T by 2 sigma alone 36 of 36"),
    ("rows and the $\\Lambda$CDM reference in 36 of 36; the zero-acceleration row in 2", A5O, "Delta/sigma +2.52 to +5.12; T by 2 sigma alone 36 of 36"),
    ("rows and the $\\Lambda$CDM reference in 36 of 36; the zero-acceleration row in 2", A5O, "Delta/sigma +2.41 to +4.65; T by 2 sigma alone 36 of 36"),
    ("rows and the $\\Lambda$CDM reference in 36 of 36; the zero-acceleration row in 2", A5O, "Delta/sigma +0.44 to +2.34; T by 2 sigma alone 2 of 36"),
    ("still the nearest in 36 of 36, and the zero-acceleration row is nearer than it in all 36", A5O, "nearest row by |Delta|/sigma, all six rows: {'N0': 36}; registered rows only: {'F-DESI': 36}"),
    ("found no registered prediction for this disc by anyone else", LOOKF, "None was found."),
    ("That is the absence of a find in a short search, not proof that none exists.", LOOKF, "That is the absence of a find in a short search, not proof that none exists."),
    ("$3.2\\times10^{10}$ and $4.8\\times10^{10}\\,M_\\odot$", LOOKF, "M_Mol,SED 3.2 (-1.0/+0.8) e10 Msun | M_Mol,RJ 4.8 +- 0.5 e10 Msun"),
    ("the second equals this record's own dust route of October", LOOKF, "gives log M_gas 10.68 with the Scoville calibration unscaled, which is log10(4.8e10)"),
    ("that is $\\log M_{\\rm gas}=10.51$ and 10.68", A5O, "M_Mol,SED 3.2e10 Msun = log 10.51"),
    ("10.24 to 10.69, and above its range at the higher, by 0.42 and 0.59 dex", A5O, "M* 10.76 range 10.24 to 10.69: inside; M* 10.89 range 9.11 to 10.09: above by 0.42 dex"),
    ("10.24 to 10.69, and above its range at the higher, by 0.42 and 0.59 dex", A5O, "M* 10.76 range 10.24 to 10.69: inside; M* 10.89 range 9.11 to 10.09: above by 0.59 dex"),
    ("The gas depletion-time relation of Tacconi et al.", LOOKF, "At +0.09 +- 0.05 | Bt -0.62 +- 0.13 | Ct -0.44 +- 0.04 | Dt +0.09 +- 0.05"),
    ("gives $\\log M_{\\rm gas}=10.84$ to 10.96 over the three stellar masses", A5O, "scaling relation for this disc: log M_gas 10.84 to 10.96"),
    ("2.8 to 10.8 $a_0$ at the half-light radius, MOND gives phantom fractions of 0.04 to 0.26", A5O, "his six discs: accelerations 2.8 to 10.8 a0 at the half-light radius; MOND fractions 0.04 to 0.26"),
    ("``all but exclude'' a MOND constant near $4a_0$ at $z\\sim2$", LOOKF, '"all but exclude a value of the MOND constant of ~ 4a0 at z ~ 2"'),
    ("GS4\\_24110 is not among his six", LOOKF, "GS4_24110 is not among the six."),
    ("after their rotation curves were published", LOOKF, "The analysis was made after the rotation curves were published."),
    ("give 0.37 and 0.39; the framework rows give 0.28 to 0.36, and the measured baryons leave at most 0.39", A5O, "MOND fraction 0.37 (function b) and 0.39 (function a)"),
    ("give 0.37 and 0.39; the framework rows give 0.28 to 0.36, and the measured baryons leave at most 0.39", A4O, "framework rows together: 165.1 to 175.1 km/s, share 0.28 to 0.36"),
    ("its dark fractions are too high by a factor of about 2 (provisional)", LOOKF, '"at fixed R_e the TNG50 dark matter fractions are too high by a factor of ~2."'),
    ("has a median dark fraction of $0.27\\pm0.18$ at $z\\sim2$", LOOKF, '"At z~1 (z~2) the median DM fraction is 0.38 +- 0.23 (0.27 +- 0.18)"'),
    ("is a dust-imaging survey of the Hubble Ultra Deep Field", LOOKF, "A dust-imaging programme."),
    ("(the seal's two values with a 0.2 dex systematic; a third published value is item 6 of Section 6)", C571, "Stellar branches 10.89 (KMOS3D SED) / 10.76"),
    ("value is the kinematic study's total baryon mass, which the seal uses as an upper stellar mass", C571, "10.76 (RC100's baryon mass, used as an upper stellar mass)"),
    ("Some values in Section 7 are provisional, as marked there", LOOKF, "Status: PROVISIONAL"),
]
COMMITS = ("966d50a87", "0c6d990ab2", "c99f30e86b", "c0d1e01665", "8d0df255d8", "0b2a6839fb", "1f6c519da2", "1bda4858a2", "1c02fb6c2d", "d16b9da837", "7b9567c305", "3e952412dd", "80708c006a", "8b282329a1")
LEAN = (("compile.txt", "compile_MUTATE.txt", "CIA1_MUTATE.lean"), ("compile_CO76.txt", "compile_CO76_MUTATE.txt", "CIA1_CO76_MUTATE.lean"),
        ("compile_A3.txt", "compile_A3_MUTATE.txt", "CIA1_A3_MUTATE.lean"),
        ("compile_A4.txt", "compile_A4_MUTATE.txt", "CIA1_A4_MUTATE.lean"),
        ("compile_A5.txt", "compile_A5_MUTATE.txt", "CIA1_A5_MUTATE.lean"))


def norm(s):
    return re.sub(r"\s+", " ", s.replace("*", "")).strip()


def main():
    mut = "--mutate" in sys.argv
    tex = norm(TEX.read_text(encoding="utf-8"))
    fails = 0
    for frag, path, lit in E:
        body = norm((ROOT / path).read_text(encoding="utf-8"))
        L = norm(lit)
        if mut:
            L = L[:-1] + ("X" if L[-1] != "X" else "Y")
        ok_t, ok_f = norm(frag) in tex, L in body
        if not (ok_t and ok_f):
            fails += 1
            if not mut:
                print(f"FAIL  tex:{ok_t} file:{ok_f}  {frag[:60]!r}  <- {path}")
    extra = 0
    if not mut:
        raw = TEX.read_text(encoding="utf-8")
        if not PDF.exists() or PDF.stat().st_mtime < TEX.stat().st_mtime:
            print("FAIL  the PDF is missing or older than the TeX"); extra += 1
        if "/Users/" in raw or str(Path.home()) in raw:
            print("FAIL  a home path is in the TeX"); extra += 1
        for c in COMMITS:
            if c not in raw or subprocess.run(["git", "-C", str(ROOT), "cat-file", "-e", c + "^{commit}"], capture_output=True).returncode != 0:
                print(f"FAIL  commit {c} is not named in the TeX or does not exist"); extra += 1
        for cf, tf, sf in LEAN:
            comp = (ROOT / (CI + cf)).read_text(); twin = (ROOT / (CI + tf)).read_text()
            src = (ROOT / (CI + sf)).read_text().split("\n")
            starts = [i + 1 for i, l in enumerate(src) if l.startswith("theorem")]; ends = starts[1:] + [len(src) + 1]
            errs = {int(m) for m in re.findall(re.escape(sf) + r":(\d+):\d+: error", twin)}
            if not comp.strip().endswith("exit 0") or "error" in comp or "sorry" in comp:
                print(f"FAIL  the Lean certificate behind {cf} did not compile clean"); extra += 1
            if not twin.strip().endswith("exit 1") or not all(any(a <= e < b for e in errs) for a, b in zip(starts, ends)):
                print(f"FAIL  a theorem of the Lean twin {sf} did not fail"); extra += 1
    n = len(E)
    if mut:
        print(f"MUTATE: {fails} of {n} entries fail (all must)"); sys.exit(1 if fails == n else 0)
    print(f"AUDIT: {n - fails} of {n} entries pass; extra checks failed: {extra}")
    sys.exit(0 if fails == 0 and extra == 0 else 1)


if __name__ == "__main__":
    main()
