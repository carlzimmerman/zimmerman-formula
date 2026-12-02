# DR4TL1, Milky Way family: every registered entry, its status and the task left (2026-12-02)

Read-only inventory written on Gaia DR4 release day. Nothing was computed or scored, and no data were compared with any
prediction. The full record, with a file path and section behind each field, is in `inventory_milky_way.json` (same
folder). kappa = 1/2 is FITTED and the share 5.41 is FITTED. Footings are never pooled (canonical a0 = 9.36e-11, alt
a0 = 1.13e-10 m/s^2). A tie (LEVEL, NOT DIAGNOSTIC, NO VERDICT) is a win for neither side.

**State today.**
- Published DR4 analyses: none. `closure_2026_12_02/DR4LIT1_release_literature_scan/SCAN.md` section 3 (provisional)
  found no DR4 rotation curve, K_z, local density, Oort constants, escape speed or halo profile, and section 5 says "no
  product today could feed MWB1".
- The self-built curve: the SPM1 fetch (`GO SPM1` on record, `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md`
  line 11) is retrying against a saturated ESA archive and has no data, as the caller reports. No `sb1_dr4.*` exists in
  `closure_2026_11_25/SB1_self_built_dr4_curve/`.
- Hash pins checked with `shasum` today, all equal: the CFG553 JSON (f8bea44f), decision 11-24b (f060081b),
  `mwb1_score.py` (661cc415), `sb1_curve_a2.py` (4b431be2), `sb1_curve.py` (2a8f29f9) and the S3 seal (15b7e6ff).

**DOIs used below.**
- DR4REC1 v1.0 = 10.5281/zenodo.24248715. Holds CFG553, S3, GD1, the falsifier matrix, deepseek Amendment 12, DR4MAP,
  DR4DS1 and decision 11-15b.
- DR4OC1 v1.0 = 10.5281/zenodo.24540577. Holds CFG553, all of MWB1 and decision 11-24b.
- DR4OC1 v1.1 = 10.5281/zenodo.24640777. Adds SB1 A2, `sb1_curve_a2.py` and decision 11-28.
- DR4OC1 v1.2 = 10.5281/zenodo.24641587. Adds the LFL1 lane and decision 11-28b. Each version carries the earlier
  version's files.
- SBP1 v1.0 / v1.1 / v1.2 = 10.5281/zenodo.24547878 / 24548133 / 24548465. These hold CFG553, SB1 (criteria, A1, gate,
  `sb1_curve.py`) and decisions 11-24b and 11-25. v1.1 and later add the predicted halo's inputs; v1.2 adds the display
  curve.
- SPM1, SMF1, DPR1, G026 and the dwarf forecast: no DOI found.

## 1. The map's rows M1-M9, brought up to date

| id | what | theory | status today (decision) | scorer | needs | crisp a/b/c/d | task |
|---|---|---|---|---|---|---|---|
| M1 | matrix row 2, double-map (kill: single-scale z-profile; positive dark mass at 300-560 pc) | September phantom slab (deepseek) | SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS (11-15b Q9; 11-24b section 6) | none runnable (`dr4_scorer.py` needs a catalogue DR4 does not supply) | published DR4 vertical map | y / n / y / matrix claims 3.5-6.2 sigma | later lane, by hand, as history |
| M2 | matrix row 3, funnel z_c(R) 34.7 / 140.6 / 1357 pc (kill: z_c flat or random) | same | as M1 | none | DR4 vertical profiles at R = 4, 8.2, 15 kpc | y / n / y / n | as M1 |
| M3 | matrix row 26, dark column < 68.5 Msun/pc^2 | deepseek ZD07 | as M1 | none | DR4 total column | y / n / y / n | as M1 |
| M4 | matrix row 29, Oort A / B (kill: \|dlnVbar/dlnR + 0.41\| > 0.15 at R0) | deepseek ZD10 | as M1 | none | DR4 Oort A / B and a baryon model | y / n / y / n | as M1 |
| M5 | matrix row 31, rho_dark(R0) 0.008 +- 0.002; column vs 68.5 | deepseek ZD13 | as M1 | none | DR4 vertical Jeans | y / n / y / n | as M1 |
| M6 | CFG553 P1-P5 (RM-v, RM-phi, PD vs NFW) | **split by 11-24b**: in-plane RM-v rows are form B's (MW1-MW10); vertical rows are form B's as a kill-only bracket (MW11-MW14); the per-form readings belong to the retired round rule | form B rows IN FORCE (scored); the rest SCORED AS HISTORY ONLY WHEN A PUBLISHED ANALYSIS EXISTS | MWB1 (form B rows) | see MW rows | see MW rows | see MW rows |
| M7 | S3 v3 seal: CFG553 rows for v3, plus P6 azimuthal asymmetry 1.8-8.2 % at 15-60 kpc | v3 (the outer slope was already SHAPE EXCLUDED on DR3) | HISTORY (Q9) | none | published DR4 analyses; P6 needs azimuthal resolution | y / n / y / y (already excluded on DR3) | as M1 |
| M8 | GD1 route E: V_c(R0) 200-210 km/s; K_z 67-70 | route E (retired 11-01) | HISTORY (Q9), RETIRED THEORY | none | published DR4 V_c(R0) / K_z | n (no frozen rule) / n / y / already 4-6 sigma low | as M1, saying no frozen rule exists |
| M9 | glm53 G026 E1-E4 (slab 140.6 pc, exponents) | September equilibrium identification | **STALE-UNRESOLVED**: Q9 does not name G026; the map says "as M2" | none | DR4 vertical profile | n / n / n / n | owner text item, or leave unresolved |

First commits: matrix file 14a237c04d (2026-09-16); rows 26 / 29 / 31 text 9938809646, 1f06e9de74, 5717375b97
(2026-09-23); Amendment 12 ae3ebf6ece (2026-09-15); CFG553 43fb646121 and JSON 8fb1f2c622 (2026-10-10); S3 seal
ec0c57d236 (2026-10-23); GD1 2eeff4935d (2026-10-26); G026 5f1dd42e6d (2026-09-14).

## 2. Registered since the map: form B's sealed rows (scorer MWB1)

Form B's in-plane reading is CFG553's RM-v. The rival is CFG553's NFW, with M200 and c fitted to Ou+24 (DR3) and
refitted at every baryon value. Bands are the stored [min, max] over the five s values, km/s unless stated.

| id | row | canonical band (central) | alt band (central) | NFW | status | d: what the record says it can show |
|---|---|---|---|---|---|---|
| MW1 | P2 V_c(R) vector, chi^2 with a 2 % floor, s minimised | RM-v curve | RM-v alt curve | fitted NFW | IN FORCE (scored) | DR3 rehearsal: chi^2 8.3 / 7.9 vs NFW 6.6 over 37 points, NOT DIAGNOSTIC; A2.8 expects SB1 "likely ... NOT DIAGNOSTIC" |
| MW2 | P2_Vc_R0 | 217.6-234.7 | 222.9-240.0 | 233.9-234.6 | IN FORCE (scored) | DR3 NOT DIAGNOSTIC |
| MW3 | P2_V20 | 193.9-204.8 (199.5) | 200.9-212.0 (206.6) | 207.2-207.3 | IN FORCE (scored) | needs about 2.6 km/s (11-24b section 5) |
| MW4 | P2_slope_15_22 | -0.172..-0.149 | -0.160..-0.138 | -0.176..-0.163 | IN FORCE (scored) | slopes vs NFW need sigma <= 0.009, "not realistic" (CFG553 README) |
| MW5 | P2_slope_15_27.5 | -0.157..-0.137 (-0.148) | -0.145..-0.126 (-0.136) | -0.182..-0.163 | IN FORCE (scored) | **against form B by the record's own forecast**: "form B's weak row", Z -3.63 / -3.90 on Ou+Jiao (CFG532); with sigma <= 0.04 "BOTH EXCLUDED (a framework fail)". Under MWB1's encoding, DR3 reads NOT DIAGNOSTIC (-0.325 +- 0.074) |
| MW6 | P5_V30 | 184.7-193.8 (189.4) | 192.1-201.5 (196.9) | 191.7-194.0 | IN FORCE (scored) | not named a discriminator |
| MW7 | P5_V40 | 179.4-188.0 (183.8) | 187.0-195.9 (191.6) | 180.2-184.5 | IN FORCE (scored) | vs the fitted NFW only, alt |
| MW8 | P5_V50 | 176.1-184.5 (180.4) | 183.8-192.4 (188.2) | 171.0-176.9 | IN FORCE (scored) | vs the fitted NFW only |
| MW9 | P5_V60 | 173.9-182.1 (178.1) | 181.6-190.1 (186.0) | 163.6-170.5 (166.5) | IN FORCE (scored) | vs the fitted NFW: sigma_req 2.0-2.5 (canonical), 4.6-5.2 (alt) |
| MW10 | P5_mean_30_60 (published scalar only) | 178.2-186.7 (182.6) | 185.8-194.6 (190.3) | 176.2-181.1 | IN FORCE (scored) | canonical 0.5 km/s needed; alt 1.6-3.1 |
| MW11 | P1 K_z(R0, 1.1)/2 pi G, kill-only bracket RM-v ∪ RM-phi ∪ PD | RM-v 68.2-79.9; RM-phi 64.8-75.8; PD 84.6-95.5 (the union has a gap) | RM-v 69.7-81.4; RM-phi 66.1-77.2; PD 89.2-100.3 | n/a | IN FORCE (scored) | kill-only; DR3 66.4 +- 2.2 reads NO VERDICT; not separable from the NFW |
| MW12 | P1 K_z(R, \|z\|) 36-cell vector, kill-only | per cell | per cell | n/a | IN FORCE (scored) | **no MWB1 code path**: score by hand (11-24b section 6) |
| MW13 | P3 local dark density, Sigma_1.1, Oort limit, kill-only | e.g. rho_dark GeV/cm^3: RM-v 0.310-0.335; RM-phi 0.246-0.263; PD 1.98-2.04 | RM-v 0.345-0.373; RM-phi 0.277-0.297; PD 2.32-2.37 | n/a | IN FORCE (scored) | kill-only; not separable from the NFW |
| MW14 | P4 sigma_z (scalar coded, vector not coded), kill-only | sigz_thin_R0: RM-v 16.21-17.43; RM-phi 15.97-17.17; PD 18.77-19.74 | RM-v 16.31-17.53; RM-phi 16.06-17.26; PD 19.27-20.23 | n/a | IN FORCE (scored) | kill-only; tracer-conditional |

Common to MW1-MW14:
- Registered in decision 11-24b (8c5637703b, 2026-11-24), on CFG553 (above), with MWB1's criteria (4126da29dc) and A1
  (71ecf67a7b).
- DOIs: DR4OC1 v1.0 (and the later versions), SBP1 v1.0-v1.2, DR4REC1 v1.0 (CFG553 only).
- Scorer: `python3 -B closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py --score A.json [B.json ...]` (MWB1
  README). The input is MWB1's JSON schema, and it is REFUSED unless `gaia_release` is "DR4". **Output goes to stdout
  only.**
- Labels:
  - In-plane rows: FRAMEWORK-SUPPORTED vs the NFW fitted to DR3 (never "confirmed", never "LambdaCDM excluded"),
    FRAMEWORK-EXCLUDED, BOTH EXCLUDED (a framework fail) and NOT DIAGNOSTIC, plus "(R0 dependent)" and "(analysis
    dependent)".
  - Vertical rows: EXCLUDED (vertical) or NO VERDICT FOR FORM B; never support.
- Rule 6 (adopted 2026-11-29) leaves all of them as frozen: `closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md`
  line 63.

## 3. Registered since the map: the self-built curve chain, LFL1, and information rows

| id | entry | status today | scorer and command | needs | a / b / c / d | task |
|---|---|---|---|---|---|---|
| MW15 | SB1, the self-built DR4 curve, one qualifying analysis for P2 only (decision 11-25; SB1 criteria, A1, A2) | IN FORCE (scored, through MW1-MW5, MW21, MW22) | `sb1_curve_a2.py --catalog OU --run dr4 --pm OUT/sb1_pm_dr4.csv`, writing `sb1_dr4.out/.json` in the SB1 folder (SPM1 README step 5) | SPM1's file, then K4 | y / y / **n** (the SPM1 and SMF1 NOT READY words have no owner ruling) / n (A2.8: likely NOT DIAGNOSTIC) | release-day session, after the fetch: K4, the curve, the A2.6 counts; report every output |
| MW16 | SB1 DR3 gate | DONE: GATE PASS (chi^2/N 0.72, worst bin 2.34 sigma, 37 of 37 radii, slope -0.354 +- 0.162 against Ou's -0.343); sealed 2026-11-26T02:47Z | not rerun | none | y / y / y / y (MUTATE fails the gate) | cite it |
| MW17 | A2.7 single-candidate variant | IN FORCE (information, no weight) | the same script **from a copy of the folder** with `--pm OUT/sb1_pm_dr4_single.csv` | SPM1 | y / y / n / n | release-day session |
| MW18 | A2.8 random-errors-only variant | IN FORCE (information, no weight) | `mwb1_score.py --score <OUT>/sb1_dr4_mwb1_random_only.json` and the same with `lfl1_score.py`, in separate calls | SMF1 | y / y / n / n | release-day session |
| MW19 | SPM1 fetch readiness | frozen word **SPM1 NOT READY: T2** (only the tolerance test failed; RESULT: "No DR4 run depends on this tolerance"); GO SPM1 recorded 31 minutes later | `caffeinate -i python3 -B .../spm1_fetch_pm.py --catalog OU --release dr4 --out-dir OUT --owner-go-recorded "<GO line>"` | archive; GO (on record) | y / y / n / y | release-day session: finish the fetch; check names against G1's data model |
| MW20 | SMF1 file-builder readiness | frozen word **SMF1 NOT READY: twin 1 does not bite** (K1-K5 9 of 9 pass) | `smf1_build.py --run dr4 --input closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json --out-dir <OUT>` | `sb1_dr4.json` | y / y / n / y | release-day session |
| MW21 | LFL1 vector: form B vs the halo predicted in advance (decision 11-28b; criteria a191b4f001; scorer 8085f60556) | IN FORCE (scored; its own label, printed beside the sealed one) | `lfl1_score.py --score a.json ...`; stdout only | the same files as MWB1 | y / y / n / **two readings** (section 5) | print it beside every MWB1 label, with the parameter counts |
| MW22 | LFL1 scalar rows: R0, 20, 30, 40, 50, 60 kpc | IN FORCE (scored; its own label) | as MW21 | as MW21; 30-60 kpc only from a published analysis | y / y / n / n (from 40 to 60 kpc the halo band contains form B canonical's) | as MW21 |
| MW23 | the halo predicted in advance (0.85 / 1.01 / 1.17 / 1.38e12, contracted) | IN FORCE (information, no weight) outside LFL1 (D4; 11-28b section 2) | none outside LFL1 | none | n / n / y / n | show it only as deposited |
| MW24 | escape speed from 30 kpc. Form B: 376 / 408 / 490 (canonical) and 394 / 427 / 507 (alt) to 300 / 460 / infinity kpc. NFW reference: 383 / 401 / 451 | IN FORCE (information, no verdict weight) (D1) | none | a DR4 escape-speed paper | n / n / y / n (the sign of the difference flips with the outer radius) | post hoc information only |
| MW25 | clusters and tidal tails | NOT SCORED BY DECISION (D2) | none | none | n / n / y / n | report without a label |
| MW26 | falsifier matrix row 32: d ln M / d ln r over 100-200 kpc, 0.963 / 0.967 vs NFW 0.618; kill if <= 0.75 | IN FORCE (an armed kill), not a DR4 product (no instrument; 11-12b, 11-28b section 5) | none | a 100-200 kpc enclosed-mass profile | y / n / y / y | none on DR4 |
| MW27 | dwarf sigma(y_eff) DR4 forecast (June) | RETIRED THEORY (modified inertia; DR4MAP section 6 quoting the scorecard) | none | none | n / n / n / n (its own text: "a low-power null" in Dec 2026) | none |
| MW28 | the D(R, z) force-direction diagnostic (October review, untracked) | NOT REGISTERED | none | none | n / n / n / n | none; it cannot become a pre-data prediction now |

First commits:
- decision 11-25: db5e9c5bc8 (2026-11-25)
- SB1 criteria: 76de9a3cd8; A1: 3004ed1287; gate seal: 83fca56e6f (all 2026-11-25)
- SB1 A2: 340c642e9d; `sb1_curve_a2.py`: d6be873447 (2026-11-28)
- decision 11-28: d54789322f; decision 11-28b: d454d3b5a0; LFL1 criteria: a191b4f001; LFL1 scorer and RESULT:
  8085f60556 (all 2026-11-28)
- SPM1 criteria: 8f257831ae; SPM1 RESULT: d27fbf156b; SMF1 criteria: 3181e05a15; SMF1 RESULT: ce34b57f4f (all
  2026-12-01)
- DPR1: 2114feaa93 (2026-11-12); row 32 decision: b423c07b4b (2026-11-12); dwarf forecast: c9d333ddd3 (2026-06-27)
- predicted-halo inputs: df9e342f6e; display curve: 7c8ac0139a (2026-11-25)

**Release-day order for the SB1 path** (SPM1 README steps 1-7, then SMF1 RESULT):
1. Map the names against G1's saved data model.
2. Run the fetch and check K4.
3. Run `sb1_curve_a2.py --run dr4` and hash its output.
4. Run the A2.7 variant from a copy of the folder.
5. Run `smf1_build.py`.
6. Run `mwb1_score.py --score` and `lfl1_score.py --score` on `sb1_dr4_mwb1.json`, capturing stdout.
7. Score the random-only variant in separate calls.
8. Print K4 and the A2.6 counts beside every output.
9. Add "self-built only; not independent of the theory's author" if SB1 is still the only analysis when the window
   closes on 2027-12-31.

## 4. Like for like (wherever form B meets a halo)

- **Fitted rival (the sealed one):** two parameters (M200, c) fitted to the Ou+24 DR3 curve and refitted at every
  baryon value. At the central baryons M200 = 5.71e11 and c = 18.3, which is 1.8 / 3.6 / 4.0 sigma below the Milky Way
  masses the seal note cites. Form B's mass inside 200 kpc, 1.37 / 1.51e12, is 1.0-2.1 sigma above them.
- **Form B:** no parameter fitted to any rotation curve. The baryon scale s is a census-band nuisance that every model
  gets.
- **Predicted halo:** no parameter fitted to any rotation curve, but it takes the best of four masses for each analysis
  and footing.
- **Prediction against prediction (DR3, non-scoring, MWB1 encoding):**

  | curve | form B (canonical / alt) | predicted halo (0.85 / 1.01 / 1.17 / 1.38e12) | fitted NFW |
  |---|---|---|---|
  | Ou+24 | 8.29 / 7.91 | 9.60 / 8.21 / 7.89 / 8.52 | 6.62 |
  | Eilers+19 | 8.57 / 8.82 | 9.95 / 8.35 / 7.94 / 8.60 | 7.22 |

  All four rows read LEVEL.
- **Seal note v1.1 convention** (2 % floor, best baryon value): form B 32.4 / 33.3; the predicted halo 37.4 / 40.2 /
  34.0 / 32.3; the fitted halo 23.0. At the central baryons, form B canonical gives 134.1.
- Sources: `closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md` section 0 and `RESULT.md` sections 2-4;
  decision 11-28b sections 0 and 3.

## 5. Open items

1. **SPM1 has no DR4 data.** The ESA archive is saturated. This blocks MW15, MW17, MW18 and MW20, and SB1's input to
   MW1-MW5, MW21 and MW22.
2. **SPM1 NOT READY: T2** is the frozen word (committed 10:16 EST on 2026-12-01); `GO SPM1` came at 10:48. No file rules
   whether a NOT READY word allows the run. The script itself checks only for the GO line (it exits 10 without one).
3. **SMF1 NOT READY: twin 1 does not bite.** No owner ruling found.
4. **The external-field dipole question in MWB1's README is unanswered.** For a one-direction measurement the model can
   be off by up to about 3 % at 60 kpc. The question is whether to widen the P5 floor or to state the dipole beside the
   label.
5. **MWB1 does not code everything its criteria name:** there is no code for the vertical vector rows (P1 grid, P4
   sigma_z(R)) or for the tracer-robustness rule. Decision 11-24b section 6 allows these to be scored by hand, with the
   lead saying so.
6. **`mwb1_score.py --score` and `lfl1_score.py --score` write no file.** The session must capture stdout and hash it.
7. **Two readings of what LFL1 can read inside 27 kpc.**
   - Committed and deposited (RESULT.md, decision 11-28b, the DR4OC1 v1.2 description): it "cannot come out for form B".
   - Uncommitted (the untracked LFL1 `README.md` of 2026-11-29 and `reviews/november_claim_audit_2026_11_29/`): at the
     low edge of the s band, with 2 % + 0.5 % errors, the gaps are +32.78-37.34 (canonical) and +11.24-11.69 (alt), so
     FORM B PREFERRED is reachable. With MWB1-like errors it reads LEVEL.
   - No dated correction has been committed or deposited. Not resolved here.
8. **The recorded arXiv search** that decision 11-24b section 4 requires, running to the end of 2027 with every hit
   listed, has had only its first provisional pass (DR4LIT1).
9. **The radial range of the P2 vector.** Decision 11-24b says 5-27 kpc; `mwb1_score.py` fits every point from 5 to
   60 kpc. The two agree for SB1, which is cut at 27.5 kpc, and differ for a published curve that reaches past 30 kpc.
   Not resolved here.
10. **The A2.7 variant can overwrite the scored output.** If it is run inside the SB1 folder it overwrites the scored
    `sb1_dr4.*`.
11. **ESA known issues.** About 3 million NSS sources lack astrometry in `gaia_source`, which also affects
    `dr3_neighbourhood`. A2.2's fallback table covers this, no rule may change, and the A2.6 counts must be reported.
12. **M9 (G026) is not named in Q9.**
13. **Every final row label waits for the window to close on 2027-12-31.** A label from SB1 alone before then is
    provisional under the common-label rule.

## 6. Found but not in the map

- **MW1-MW28 above.** The largest additions:
  - the CFG553 rows re-attributed to form B with MWB1 as scorer;
  - the SB1 chain (SB1, gate, variants, SPM1, SMF1);
  - LFL1 and the predicted halo;
  - D1 and D2 (escape speed; clusters and tails);
  - matrix row 32;
  - the June dwarf forecast;
  - the unregistered D(R, z) diagnostic.
- **A lane-id collision:** SMF1 is used by both `closure_2026_11_10/SMF1_smooth_frame_parent` and
  `closure_2026_12_01/SMF1_sb1_mwb1_measurement_file`.
- **Untracked files that bear on this family:**
  - the LFL1 `README.md` (the 11-29 correction) and `LFL1_lane_2026.zip`;
  - `reviews/november_claim_audit_2026_11_29/`;
  - `reviews/GAIA_DR4_DISCRIMINATORS_2026-10-26.md`.

## 7. Not determined

- Whether DR4REC1 v1.1 (10.5281/zenodo.24517096) carries v1.0's archive.
- How many parameters DPR1's R1 NFW halo has fitted.
- Whether the owner saw the NOT READY words before giving GO SPM1.
- The live state of the fetch beyond the caller's report. OUT lies outside the repository and was not opened.
- Whether rule 6 changes row 32's numbers beyond R_3.
