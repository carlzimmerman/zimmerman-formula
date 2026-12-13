# QW8_BULLET_PREREG · SOURCES

Every file this lane read, with the commit pin of the version read (from
`git log -1 --format=%h -- <path>`), and what was taken from it. Read-only throughout;
no record file was edited, and no file was deleted.

## 1 · The lane's own frozen and delivered files

| file | commit | what it is |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW8_BULLET_PREREG/FROZEN_CRITERIA.md` | e78040fdf9 | the frozen question, inputs, estimator, pass rule, predictions, words; committed ALONE first |
| `bullet_prereg_inputs.json` (this lane) | *this commit* | every transcribed number with its carrier and its literature origin |
| `bullet_prereg.py`, `bullet_prereg.out` | *this commit* | the estimator and its captured run |
| `bullet_prereg_check.py`, `bullet_prereg_check.out` | *this commit* | the frozen-rule checker and its captured run over the deliverable, the 7 twins and the 5 controls |
| `QW8_BULLET_PREREG_results.json` | *this commit* | the numbers, the 20 verdict rows, the provenance block, the checks |
| `twins/`, `twins/controls/` | *this commit* | 7 mutations (each fails exactly one rule) and 5 legal controls (each passes) |

## 2 · The record files the inputs come from

| file | commit | what was taken |
|---|---|---|
| `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` | f6b9c00084 | pillar 26: the systems, the 150–200 kpc summary, the ~85% gas fraction, the two readings (L7–L12) |
| `qwen_4_push/neon_suggestions/11_TWENTY_FIVE_CLOSURE_IDEAS.md` | caa534e752 | idea 1's definition of the object: "classical pressureless (c_s = 0) coherent scalar wave condensate … cuspy inward NFW-like profiles" |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | the law, kappa = 1/2, the footings 9.3603e-11 / 1.1312e-10, the house rules |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | 6dfecff195 | wave-5 dispatch, the termination line, criteria-first |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | 939194d20c | the wave's board format and the standing of the cluster rows |
| `rebuild_2026_10_22/MG1_merger_sample/README.md` | 773208734f | T1–T8: the per-subcluster offsets, σ and masses (Clowe 2006; Bradač 2008; Kim 2021), and the record's own "NO NUMBERS" rule for El Gordo |
| `hunt_2026/h57_bullet_peaks.py` | f33d4e86a9 | the Plummer baryon model T10, the estimator recipe, the map recipe, the z-grid |
| `hunt_2026/h57_bullet_peaks.out` | f33d4e86a9 | T11–T14 and R1–R6: aperture baryons, observed masses, Route A totals, shortfalls, the residual, the convergence peak and the kappa reference values |
| `fable_independent_2026/L85_BULLET_CLUSTER_LENSING.md` | fa575e12ba | T15–T18: gas:stars 13:1, component masses, the QUMOND phantom split, the 6.8 dark/baryon row, the two centroid readings 0.929 / 0.612 |
| `opus_48_extended_research/reviews/ROUTE3_BULLET_OFFSET_LENSING_2026-06-15.md` | b4066de4d7 | T19 (the 0.15 reproduction tolerance, quoting arXiv:2604.10811) and T20 (the ~1.1e15 total lensing mass) |
| `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` | 61b5a0982e | F1–F3: rule 4 `g^2/(a0+g) = g_Newton`; rules 2/5, X = 5.41; rule 6 |
| `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` | 41eb929f95 | row 19 "The Bullet" and the G13c record file |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths.json` | 9364cf72fe | row G13c verbatim: frozen rule, words, measured, requirement, record file |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md` | 2bda0187b7 | F7: the formation-set normalisation is transport and selects no amount; the total charge is an integration constant |
| `rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md` | 1996555bf2 | F8: the cold sector is retired as a candidate; "A result can't reinstate the cold sector; only the owner can" |
| `qwen_38_experiment/FRONTIER_BRIEF.md` | 86861f925a | "the cold sector is the field equation's OWN Noether charge (shift symmetry), NOT a particle species" |
| `closure_2026_11_10/R541B_early_symmetry_breaking/RESULT.md` | 35cfd71c0a | F6: "(A) has c_s = 0 at Q = 1" |
| `closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean` | 5f0bfd7bbd | L28: "G13b, G13c, G13d NOT DECIDED" |
| `closure_2026_12_07/CLX1_closure_ledger/STEP_MAP.md` | 1bd95db7f7 | step 41: "Form B itself has no El Gordo number"; MACS J0025 appears only in MG1's list — the standing gap this lane fills partially |
| `qwen_4_push/AGENTS_2026_12_12/QW8_LAMBDA_A0/FROZEN_CRITERIA.md` | a8ac14e752 | the lane-format template and the Form B/rule-4 identification (`gbar = g^2/(g+a0)`) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/FROZEN_CRITERIA.md` | 9364cf72fe-family | the house format for a frozen file (sections, words, twins, hygiene) |
| `hunt_2026/hunt_lib.py` | f33d4e86a9 (tree) | the carrier's constants G, Msun, kpc and its rounded footings (D6: not used for the footings) |
| `hunt_2026/h5_h95_h58.out` | c887b1f02b | context only, not an input: El Gordo merger masses/velocity from a different lane |

## 3 · Literature the record cites (not fetched; transcribed through the carriers)

- Clowe, Gonzalez & Markevitch 2006, ApJ 648 L109, astro-ph/0608407 — the Bullet offsets and masses (through MG1 and L85).
- Bradač et al. 2008, arXiv:0806.2320 — MACS J0025 SE/NW offsets and masses (through MG1).
- Kim et al. 2021, arXiv:2106.00031 — El Gordo SE/NW X-ray and mass positions (through MG1).
- Famaey 2026, arXiv:2605.10022 — the Bullet's Plummer baryon model, the residual analysis, and the 3.5e14 / 2.3e14 lensing masses as read from Rihtaršič+2026 (through `h57`).
- Rihtaršič et al. 2026 — the JWST lens model the masses are read from (through Famaey 2026 → `h57`).
- "A consistent MOND modelling of the Bullet Cluster", arXiv:2604.10811 — the QUMOND phantom split, the ~1.1e15 total mass and the "residuals below 0.15" (through L85 and ROUTE3).
- Paraficz et al. 2016, A&A 594 A121 — the stellar mass fraction (through L85).
- Milgrom 1999 / Klinkhamer & Kopp 2011 — the dS–Unruh balance law (through `QW8_LAMBDA_A0`'s criteria, for the K2 identity only).

## 4 · Files read and NOT used as inputs

| file | why not |
|---|---|
| `qwen_4_push/neon_suggestions/10_POST_BOGOLIUBOV_PIVOT.md`, `04_TWENTY_LANES_FOR_QWEN4.md` | context on related lanes; no number taken |
| `fable_independent_2026/FINDINGS.md` | cited elsewhere; the L7/L18 numbers reach this lane through L85's own table |
| `opus_48_extended_research/reviews/BULLET_CLUSTER_FRAMEWORK_EDITION_2026-06-20.md`, `reviews/bullet/*` | earlier framework editions; superseded by L85 and `h57`, neither re-run nor quoted |
| `qwen_4_push/AGENTS_2026_12_12/QW8_SYNTHESIS/FROZEN_CRITERIA.md` | a sibling lane's criteria; read only to confirm it does not cover pillar 26 |
| `_external_data/`, `data_assembly/` | data catalogues; not used, no download |

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
