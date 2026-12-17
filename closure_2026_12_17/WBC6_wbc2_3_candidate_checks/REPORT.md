# WBC6 — decoy, epoch and novelty checks on the six clean WBC2/WBC3 companion candidates (2026-12-17)

Criteria frozen and committed alone before any result: `FROZEN_CRITERIA.md` (commit cc23482187).
Rules are WBC5's (closure_2026_12_17/WBC5_more_companions/FROZEN_CRITERIA.md sections 3-6).

## Verdict

**Two of the six survive every check:** Gaia DR4 6798197072173560320 (WBC2 c10-994) and
1363126412484710656 (WBC2 c02-89). Both are reliable and claim-grade (Q), bound, with zero decoy
matches in their own cones. Pan-STARRS DR2 places each where its DR4 proper motion predicts, closer
than a zero-motion position. Every novelty lookup returns no match. They are strong candidates, not
discoveries: projected separation and on-sky velocity only, no radial velocity, photometric masses.

The other four do not reach "survives":

| target | outcome | reason |
|---|---|---|
| w3_ch03_346 (1683531286297878528, G 11.9) | catalogued | in SIMBAD as GPM 182.275286+69.239826, a single star with no companion designation; passes every other check |
| w3_ch09_80 (5641219336032982144) | candidate | Dec −30.9: outside Pan-STARRS; no Legacy Surveys DR10 coverage, so no imaging check |
| w3_ch09_567 (5929389823190005504) | candidate | Dec −55.5: same, no imaging coverage |
| w3_ch09_973 (6175059719104616064) | weak candidate | fails Q (ipd_frac_multi_peak 6 > 5); 0.70″ from host B; DR3 2-parameter only; DR2 merged it with B; Legacy DR10 fits it as an extended source |

## Decoy control (`WBC6_control_summary.csv`, `WBC6_counts_by_decoy.csv`, `WBC6_decoy_hits.csv`)

The four chunks holding the targets (c10 and c02 from WBC2; ch03 and ch09 from WBC3; 4,415 cones)
were re-run with the nearer-component proper motion shifted by 10 and 20 km/s in ±RA and ±Dec
(8 decoys, 35,320 decoy cones), then given fresh DR4 flags from ESA TAP.

| set | decoy cones | reliable+bound decoy matches | claim-grade (Q) decoy matches | real reliable+bound / Q |
|---|---|---|---|---|
| WBC2 chunks | 19,320 | 0 | 0 (95% UL 1.6e-4 per cone) | 7 / 6 |
| WBC3 chunks | 16,000 | 15 | 0 (95% UL 1.9e-4 per cone) | 27 / 3 |
| pooled | 35,320 | 15 | 0 (95% UL 8.5e-5 per cone) | 34 / 9 |

- Reliable+bound decoy rate in the WBC3 chunks is 9.4e-4 per cone (about 9 chance rows over the
  10,000-cone wave). 8 of the 15 rows are one star (pair 875, ch03), bound at every shift because
  its tiny separation makes v_esc huge. The rest have RUWE > 1.4, ipd > 5 or ϖ/σ < 3. **None passes Q.**
- All six targets have 0 decoy matches in their own cones (kinematic decoy rows 2 to 84, none bound).
- Some pairs give NaN masses (non-positive mean parallax); they drop out as not bound, as in WBC2/WBC3.

## Epoch / imaging (`WBC6_epoch_imaging.csv`)

Residuals are against the DR4 position propagated with the DR4 proper motion, and against zero motion.

| target | survey, epoch | vs DR4 PM | vs zero motion | status |
|---|---|---|---|---|
| c10-994 | PS1 DR2 mean, 2012.33 (68 detections) | 3.8 mas | 97 mas | CONSISTENT |
| c02-89 | PS1 DR2 mean, 2012.82 (60 detections) | 14 mas | 35 mas | CONSISTENT |
| ch03-346 | PS1 DR2 mean, 2011.32 (64 detections) | 41 mas | 129 mas | CONSISTENT |
| ch09-80, ch09-567 | Legacy Surveys DR10 | – | – | NO_COVERAGE |
| ch09-973 | Legacy Surveys DR10 | – | – | NOT_INDEPENDENT (Gaia-fixed astrometry) |

The proper-motion lever arms are 35-106 mas, below the 300 mas at which the frozen rule calls the
test a motion test, so the PS1 result confirms the stars exist where expected and favours the DR4
motion over none. It does not independently test common motion. DR3 and DR2 positions are listed
but are not independent of DR4.

## Novelty (`WBC6_novelty_status_run1.csv`, `WBC6_novelty_status_retry_wbc2.csv`)

`WBC5_novelty.py` was run unchanged: WDS, SUPERWIDE, ER21, ER18 and Tian+2020 through the CfA VizieR
mirror; SIMBAD through CfA TAP; Gaia DR4 NSS; Skydex wide-binary pages (358 pages from `llms.txt`).

- The Skydex page "gaia-dr4-uncatalogued-wide-companions" (posted 2026-12-17 under Carl's name) lists
  these stars. It is this repository's own posting, so it was set aside and not counted as prior cataloguing.
- SIMBAD returned FAILED for c10-994 in both script runs and for c02-89 in the first. By-hand queries
  to the same CfA endpoint (cone at the tolerance radius, and `ident` for the Gaia DR3/DR2 id)
  returned no rows for c10-994. The retry returned NO_MATCH for c02-89.
- **WBC5_novelty.py quirk:** for ch09-973 the script reports MATCH in ER21, ER18 and Tian+2020 because
  `gaiadr3.dr2_neighbourhood` maps C's DR3 id to DR2 6175059719105641728, which is host B's id (DR2 did
  not resolve C from B). The cached tables contain only A and B, so C itself is not catalogued. The
  script takes the first DR3/DR2 neighbour without ordering by distance or checking that it is not A/B.
- WBC3 reported that the ch03-346 star has only a GPM name. Under WBC5's rule any SIMBAD object at C
  counts as catalogued; it is not listed as a companion anywhere checked.

## Files

| file | content |
|---|---|
| `FROZEN_CRITERIA.md` | criteria, committed before results |
| `WBC6_decoys.py` | decoy control over the four chunks (needs the WBC2/WBC3 scratch inputs via `--work`) |
| `WBC6_epoch.py` | DR4/DR3/DR2 positions, PS1 DR2 (VizieR II/389; the MAST API returned HTTP 500), Legacy DR10 (Data Lab TAP) |
| `WBC6_counts_by_decoy.csv`, `WBC6_control_summary.csv`, `WBC6_decoy_hits.csv` | decoy results |
| `WBC6_targets_decoy_Q.csv` | per-target R, Q, bound ratio, own-cone decoy counts |
| `WBC6_epoch_imaging.csv` | epoch and imaging rows |
| `WBC6_novelty_targets.csv`, `WBC6_novelty_status_run1.csv`, `WBC6_novelty_status_retry_wbc2.csv` | novelty inputs and raw outputs |
| `WBC6_outcomes.csv` | one row per target with the outcome and the corrections above |

Reproduce: `WBC_WORK=<scratch> python3 closure_2026_12_17/WBC6_wbc2_3_candidate_checks/WBC6_decoys.py --work $WBC_WORK --out-dir <dir>`,
then `WBC6_epoch.py --out-dir <dir>` and
`closure_2026_12_17/WBC5_more_companions/WBC5_novelty.py <dir>/WBC6_novelty_targets.csv <out.csv> --work <dir>/nov`.
Information only; adopts nothing; changes no gate word.

## Addendum (2026-12-17): WBC7 clean candidate wb7_10-5

Criteria: `ADDENDUM_wb7_10_5_CRITERIA.md` (committed before the run, 004d03235b). Run after the
WBC9 chunks finished: `WBC6_decoys.py --chunks wb7_10`.

**Gaia DR4 6233808717027514624 passes.** Real run: recovered as R and Q (RUWE 0.98, ipd 0,
ϖ/σ 42.5), bound (v_rel/v_esc 0.55). Own cone: 15 kinematic decoy rows over the 8 decoys, 0 bound.

Chunk wb7_10 (1,000 cones, 8,000 decoy cones): 7 reliable+bound decoy matches (8.8e-4 per cone,
about 9 per 10,000-cone wave), **0 at claim-grade quality** (95% UL 3.8e-4 per cone). The 7 fail Q
on ipd (51-65), RUWE 2.38 or ϖ/σ near 3 (`ADD_wb7_10_decoy_hits.csv`).

Also on record (same day, not part of the frozen pass rule): PS1 DR2 at 2011.83 is 12 mas from
the DR4-motion position vs 158 mas for zero motion (164 mas lever); hosts' parallaxes 6.48 and 6.50
vs 6.52 ± 0.15 mas. SIMBAD lists the star as 2MASS J15524513-2705560 (single star, no companion
designation), which under WBC5's rule counts as a SIMBAD match, as for ch03-346. Strong
candidate, not a discovery: projected separation, 2-D velocity, photometric masses, no RV.
Files: `ADD_wb7_10_counts_by_decoy.csv`, `ADD_wb7_10_control_summary.csv`,
`ADD_wb7_10_target_decoy_Q.csv`, `ADD_wb7_10_decoy_hits.csv`.

## Addendum 2 (2026-12-17): WBC8 clean candidate wb8_07-900

Criteria: `ADDENDUM2_wb8_07_900_CRITERIA.md` (committed before the run, 5dbd6b0ced).
`WBC6_decoys.py --chunks wb8_07`.

**Gaia DR4 5083637095296287488 passes.** Real run: R and Q (RUWE 1.01, ipd 0, ϖ/σ 456), Newtonian
bound (v_rel/v_esc 0.64). Own cone: 0 kinematic decoy rows over the 8 decoys.

Chunk wb8_07 (1,000 cones, 8,000 decoy cones): 4 reliable+bound decoy matches (5.0e-4 per cone,
about 5 per 10,000-cone wave), **0 claim-grade** (95% UL 3.8e-4 per cone)
(`ADD2_wb8_07_decoy_hits.csv`).

Recorded alongside, not part of the pass rule: PS1 DR2 (VizieR II/389) mean position at 2012.59
(61 detections) is 5 mas from the DR4-motion position vs 148 mas for zero motion. SIMBAD was
unavailable on 2026-12-17, so the star has no SIMBAD check yet. The pair sits at y_fw ≈ 1 (a0-line
boost 1.19), but this check is Newtonian and says nothing about the boost. Strong candidate, not a
discovery: projected separation, 2-D velocity, photometric masses, no RV.
Files: `ADD2_wb8_07_counts_by_decoy.csv`, `ADD2_wb8_07_control_summary.csv`,
`ADD2_wb8_07_target_decoy_Q.csv`, `ADD2_wb8_07_decoy_hits.csv`.

## Addendum 3 (2026-12-17): WBC8 clean candidate wb8_09-46

Criteria: `ADDENDUM3_wb8_09_46_CRITERIA.md` (committed before the run, 8e6978eb68).
`WBC6_decoys.py --chunks wb8_09`.

**Gaia DR4 6736271134195442304 passes.** Real run: R and Q (RUWE 1.06, ipd 0, ϖ/σ 94.8), Newtonian
bound (v_rel/v_esc 0.355). Own cone: 102 kinematic decoy rows over the 8 decoys (crowded field at
Dec −33.9), 0 bound.

Chunk wb8_09 (1,000 cones, 8,000 decoy cones): 9 reliable+bound decoy rows (1.1e-3 per cone; 5
distinct stars, one of them in 4 decoys), **0 claim-grade** (95% UL 3.8e-4 per cone). All fail Q
on ipd (19-84), RUWE (1.9-6.4) or ϖ/σ 3.4 (`ADD3_wb8_09_decoy_hits.csv`).

Not checked: imaging (outside Pan-STARRS) and SIMBAD (unavailable on 2026-12-17). WBC8's eight
binary catalogues had no match. The a0-line boost here is 1.02, so the star says nothing about the
law. Strong candidate, not a discovery: projected separation, 2-D velocity, photometric masses, no RV.
Files: `ADD3_wb8_09_counts_by_decoy.csv`, `ADD3_wb8_09_control_summary.csv`,
`ADD3_wb8_09_target_decoy_Q.csv`, `ADD3_wb8_09_decoy_hits.csv`.
