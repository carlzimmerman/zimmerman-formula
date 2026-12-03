# DR4VAR1: the registration's reported sample variants on Gaia DR4 (FROZEN CRITERIA)

Written 2026-12-03, committed alone before any variant catalogue is built or any variant gamma-hat is seen.
Information only. The registered result stays as recorded: gamma-hat 1.1375 +- 0.0475 (canonical a0 9.36e-11) /
1.1575 +- 0.0487 (alt a0 1.13e-10), 7,416 pairs, catalogue sha256 43badf73ec687097..., label UNDECIDED on both footings
(`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md`). A reported variant is
printed beside it and never substituted for it. No variant gets a verdict word. kappa = 1/2 and 5.41 FITTED. Footings
never pooled. Rule 6 stays ADOPTED. Adopts nothing.

Source of the open task: `closure_2026_12_02/DR4TL1_master_task_list/TASKS.md` rows 29 (W9) and 30 (W10), and
`inventory_wide_binaries.md` section 4 ("Reported variants (A15(c), A16(a) ap_*, A16(b) orbit-aware, CFG825 variant
catalogue) have no wrapper command; run by hand or record as not run").

Seen before freezing (stated so the reader knows): the A17 report `release_2026_12_02/G8_a17.json` already prints, at
candidate level (307,244 stage-F pairs), the pairs each cut-12 reading rejects: A17_primary 4,746; V17a 4,746 (0
own-pair entries of any type); V17b 4,526; A17_six_tables 4,657. No variant gamma-hat and no variant final count has
been seen.

## 1. Inventory (P = `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md`; line numbers of the committed file)

| id | registered variant | defining sentence (file:line) | status at freezing |
|---|---|---|---|
| L1-L5 | strictness ladder | P:563-566 "each run alongside the primary, never substituted for it): RUWE 1.4 -> 1.2; R_chance 0.01 -> 0.001; separation 2-30 -> 3-20 kAU; RV-screened subsample only; NSS screen OFF" | ALREADY RUN for four rungs: R_chance < 0.001, 3-20 kAU, NSS-off (O12, `sigma_sys_dr4.json`, commit 8dd8f50f84), RUWE < 1.2 (O12r, `sigma_sys_dr4_ruwe_info.json`, information). The RV-screened rung is NOT IMPLEMENTED: `seed_sweep_manifest_dr4_g50.json` "RV-screened subsample only (definition not fixed in code)"; not a fetch question, it needs a definition, and none is chosen here. Not rerun. |
| A15c | all_source base | P:1567-1569 "(c) A sample-definition variant, reported and never substituted. The same cuts are applied with the `all_source_*` tables as the base (all ~2.8 billion sources)." Systematic rule P:1578-1579 "A difference between (a) and (c) larger than sigma_fit is reported as a systematic and never used to pick one." | NOT RUNNABLE WITHOUT A NEW FETCH: the base extract is `gaiadr4.gaia_source` only (`release_2026_12_02/G3_queries.adql`); `real_research/data/widebinaries/dr4_extract_allsource_15c/` does not exist; needs the frozen G3 WHERE run on `all_source_astrometry` + `all_source_photometry` + `all_source_flags` (+ `all_source_rvs`) for the 12 source_id chunks, plus its own stage-G correlations and cones for any new candidates. |
| A16a | ap_* extinction for cut 9 | P:1604 "The `ap_*` extinction of Amendment 15(a) is a reported variant only, never substituted." Manifest `cut9_extinction.variant_table`: "gaiadr4.gaia_source.ag / ebpminrp with extinction_origin (reported only; SFD98 stays primary, A16(a))" | NOT RUNNABLE WITHOUT A NEW FETCH: the extract carries no extinction column (columns: source_id ... radial_velocity_error); needs `gaia_source.ag` (or `ebpminrp` with `extinction_origin`, or `ap_xp.ag_gspphot`) for the sample components. The cut-9 variant quantity is also still unstated: the registered cut reads A_V < 0.5, the named column is A_G (audit R6); the conversion must be stated before any value is opened. Neither is done here. |
| A16b | orbit-aware cut 13 | P:1606 "The pipeline's orbit-aware bound (`dmu < orb + 2*sdmu`) runs alongside as a reported variant, never substituted ... A difference between primary and variant larger than sigma_fit is reported as a systematic and not used to choose." | RUNNABLE NOW: the bulk cones cover every pair that reaches cut 13 in the primary, and the orbit form changes nothing before cut 13. |
| V17a | own-pair linear entries also reject | P:1654 "Variant V17a: own-pair linear entries also reject (the literal reading)." P:1656 "Both variants are reported beside the primary with gamma-hat." | RUNNABLE NOW (G8_a17.json shows 0 own-pair entries, so the catalogue is expected identical to the primary; it is built and fitted anyway). |
| V17b | nss_resolved_pair not counted | P:1655 "Variant V17b: `nss_resolved_pair` is not counted at all (the strict reading of row 12's parenthesis)." | RUNNABLE NOW with one caveat: pairs that V17b keeps and the primary rejected at cut 12 may reach cut 13 without a cone; they take the extract fallback (the G11 rung's rule, decision 11-15b Q2), counted and flagged. A cone fetch would remove the caveat; none is made. |
| A17six | six-table set | `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02b_DR4_CUT12_ADDENDUM.md`:13 "the six-table set is kept as a reported variant (reading `A17_six_tables` in the manifest ...; never substituted)" | RUNNABLE NOW, same cone caveat as V17b. |
| VARI | vari_* placement | 12-02b:26 "`vari_compact_companion` and `vari_eclipsing_binary`: not counted (frozen list) ... open to the owner"; manifest `cut12_nss.excluded` | NO REGISTERED VARIANT: the frozen list governs and counts neither; no reading that counts them is registered. Counting them would need an owner amendment and a fetch of their id files (neither table is in `dr4_extract/nss_ids/`). Not run. |
| VRUWE | per-star RUWE fallback | `OWNER_DECISION_2026-12-02h_DR4_RUWE_FALLBACK_VARIANT.md`:10 "Variant V-RUWE, information only, never substituted" | ALREADY RUN: 7,454 pairs, 1.1075 +- 0.0425 / 1.1150 +- 0.0412 (extract-builder cut 13), `release_2026_12_02/vruwe/`, commit f1e9d9db8d. Not rerun. |
| CFG825 | R-analysis variant catalogue | `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/CATALOGUE_VARIANT_2026-10-18.md`:3 "the NSS screen (cut 12) is removed and '2 < s < 30 kAU' becomes '2 < s < 50 kAU'. It exists only as the input of the R statistic"; runbook `RELEASE_DAY_RUNBOOK_DR4.md`:62 "information only, no verdict weight" | RUNNABLE NOW as a catalogue (its own command line, offline). Only the catalogue and its counts are reported: R is once-only (`cfg816_r.py` refuses a second run) and the catalogue is not a gamma-hat input, so no R and no gamma-hat are computed from it. |
| A3e | orientation-resolved fit | P:188 "(e) ADDED STATISTIC ... Alongside - never substituted for - the frozen scalar fit" | ALREADY RUN inside the primary fit (`pipeline_dr4.log` aniso lines); carries no reading (`NOTE_2026-12-02_ANISOTROPY_FRAME_DEFECT.md`). Not a sample variant; not rerun. |
| A18 | build-seed sweep | P Amendment 18 (c) | ALREADY RUN (G10, K = 50; sigma_build 0.0096 / 0.0090). Not rerun. |

## 2. Build rules (runnable rows), all offline, outputs only in this folder

Common to every build (the primary's G8 command, `release_2026_12_02/G8_a17.json` "target", with the network removed):
`dp6_with_a17.py --a17-manifest release_2026_12_02/manifest_dr4.json --reading <R> -- dry_run_driver.py --release dr4
--manifest release_2026_12_02/manifest_dr4.json --cut13 <K> --neighbours-manifest release_2026_12_02/neighbours_manifest_dr4.json
--stage-dir <the SF1 stage-F dir the primary used> --out-csv <here>`, no `--allow-network` (the socket guard is on).
Stage-G correlations then come from `dr4_extract/stage_G_corr_primary.npz` (the driver's offline rule).

- A16b: K = cones-orbit, R = A17_primary.
- V17a: K = cones-literal, R = V17a.
- V17b: K = cones-literal, R = V17b, `--missing-cones extract-fallback`.
- A17six: K = cones-literal, R = A17_six_tables, `--missing-cones extract-fallback`.
- CFG825: `build_variant_catalogue.py --release dr4 --manifest release_2026_12_02/manifest_dr4.json --out <here>` (its own
  command line: extract-builder cut 13, default stage F), offline.

Correlation coverage: if a variant's stage G asks for ids the primary cache lacks, the driver gives them zero
correlation and counts them. If that count is nonzero, the variant is rebuilt once through a launcher in this folder
that points the driver's offline cache at the union of the on-disk DR4 stage-G caches (the primary cache plus the
G10 / G11 / G11S per-build caches, read-only; one DR4 `gaia_source` value per id); ids still uncovered keep the
driver's zero and are reported. The launcher is admitted only if it passes gate G0c.

Fit: `wide_binary_pipeline.py --catalog <csv>` by its command line, the registered fit seed, one run per catalogue (it
prints both footings; they are read separately and never pooled). Reported per footing: N, gamma-hat, sigma_fit, kappa,
Delta = gamma-hat(variant) - gamma-hat(registered), and Delta / sigma_fit(registered). For A16b only, the registration's
own sentence applies: |Delta| > sigma_fit is "reported as a systematic"; that is stated yes or no per footing. For the
other rows no systematic rule is registered and none is applied.

## 3. Gate (before any variant)

- G0a: the common build with K = cones-literal, R = A17_primary reproduces `wide_binaries_dr4.csv` byte for byte
  (7,416 pairs, sha256 43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3) with 0 uncovered correlation ids,
  and its fit prints 1.1375 +- 0.0475 / 1.1575 +- 0.0487.
- G0b (information for CFG825): the same build with the default extract stage F (not the SF1 dir) is compared by sha256;
  CFG825's own command line uses the default stage F. A mismatch is reported, not repaired.
- G0c (only if the union launcher is needed): the launcher with K = cones-literal, R = A17_primary reproduces the same
  sha256.
If G0a fails, no variant is run and RESULT.md says why.

## 4. Twins

- T1 (switch off reproduces): A16b's cones-orbit route with the orbit allowance set to zero and the sdmu multiplier set
  to 5 (in memory, in a launcher here; no file edited) is the literal criterion; it must reproduce the primary sha256.
- T2 (mutation caught): the literal route with `cut13._MUTATE = True` (the module's own inversion switch) must give a
  pair count different from 7,416.
- T3 (cut-12 switch off): V17b's route with R = A17_primary is G0a itself; V17a's route is expected to reproduce the
  primary sha256 because 0 own-pair entries exist (if it does not, that is reported).

## 5. Outputs and words

RESULT.md: one table of every inventory row (status, N, gamma-hat per footing, Delta in sigma_fit, the A16b systematic
yes/no) and a plain paragraph. No row is called a confirmation, support, exclusion or closure of anything; the
registered labels stay UNDECIDED. Departures go in DEPARTURES.md, append-only. Large CSVs stay out of git (manifests,
reports, fit logs and sha256 lists are committed).
