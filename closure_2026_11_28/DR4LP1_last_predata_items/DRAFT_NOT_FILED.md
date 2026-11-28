# DR4LP1 DRAFT, NOT FILED: the last pre-data items for Gaia DR4

**Status: a draft for the owner's review, written 2026-11-28. Nothing here is filed, committed or deposited, and it
changes no rule until the owner answers.** ESA's release page lists Gaia DR4 for 2 December 2026; a search summary of
ESA's news gives 12:00 CET and says the archive has been closed since 25 November (both PROVISIONAL). No DR4 byte exists. This file edits no frozen file: not PREREGISTRATION_DR4.md or its 22
amendments, not CFG553's sealed files, not any owner decision, scorer, wrapper or runbook, not SB1's criteria or code.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

If the owner accepts it, the parts would be filed as:
- Part 1 as `closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md`, committed alone;
- Part 2, with the owner's answers in his words, as
  `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md`, committed alone;
- Parts 3 and 4 inside a short public note, version 1.1 of the outcome-complete registration
  (DOI 10.5281/zenodo.24540577), which must be public before the release time above.
Each of those three steps needs its own go.

## 0. Why this exists

A review on 2026-11-28 compared every Gaia DR4 file in the repository with the three public records
(10.5281/zenodo.24517096, 10.5281/zenodo.24540577, 10.5281/zenodo.24548465). The public checksums equal the local files,
and every tracked file of the wide-binary pre-registration, the release-day lanes, the Milky Way seal, its scorer, the
branch registry and the self-built curve is in one of them. Four things were found outside a formal registration. This
draft closes them. Items marked **[lead's proposal]** are choices the lead made while drafting; the owner can change any
of them before filing, and none after the data.

---

## Part 1. SB1 AMENDMENT A2 (pre-data): how the self-built curve takes its Gaia DR4 proper motions

### Why
SB1's criteria fix the DR4 step in one sentence each: "For the DR4 run: the same columns from Gaia DR4 by the same
query" (FROZEN_CRITERIA.md section 2) and "DR4 run: the same file's ids (`GAIAEDR3_SOURCE_ID_x`) joined to Gaia DR4
proper motions by ADQL; every other column unchanged" (AMENDMENT_A1.md). The hashed code (`sb1_curve.py`, sha256
2a8f29f9..., GATE_SEAL.md) matches the `source_id` column of the proper-motion file to the star's DR3 identifier. Left
as written, a DR3 star would be matched to whatever DR4 source carries the same number.

ESA's DR4 content page (cosmos.esa.int/web/gaia/dr4, read 2026-11-28) says of the table `dr3_neighbourhood`
(2,448,832,159 rows): "Users wishing to look up the DR4 record for an astrophysical source identified in E/DR3 must not
simply extract the record from DR4 having the same source identifier. Within the neighbourhood of a given DR4 source
there may be none, one or (rarely) several possible counterparts in E/DR3 sources indicated by rows in this table."
The same page says the DR4 source list "should be treated as independent from Gaia DR3".

So five choices are open today: which table gives the counterpart, which counterpart when there are several, which
table gives the proper motion, what happens to a star with no counterpart, and how SB1's output is handed to the
scorer. A2 fixes them. It changes no cut, no estimator, no bin, no solar parameter, no line of `sb1_curve.py`, and
nothing about the DR3 gate, which has already passed (GATE_SEAL.md).

### A2.1 The counterpart of each star
For each of the 120,309 DR3 identifiers of Ou+24's file, the DR4 counterpart is read from ESA's DR3-to-DR4 cross-match
table (`dr3_neighbourhood` on the content page). **[lead's proposal]** for the selection:
1. If the table carries ESA's own flag for the probable counterpart, and at least one row of that star is flagged, only
   flagged rows are candidates. Otherwise every row of that star is a candidate.
2. Among the candidates, the one with the smallest angular distance is taken.
3. A tie is broken by the smallest absolute magnitude difference. A star still tied is dropped.
4. A star with no row in the table is dropped.
If DR4 is published with no such table under any name, the exact identifier is used, and every SB1 output says so.

### A2.2 The proper motion
`pmra`, `pmdec`, their errors and their correlation are read for the counterpart from `gaiadr4.gaia_source`. If the
counterpart is not in that table, they are read from `all_source_astrometry` **[lead's proposal]**. The order (the
curated table first, the all-source table otherwise) is the one Amendment 15(a) of the pre-registration uses for
quantities; here it is applied to stars, so that a giant left out of the curated subset is not lost. A counterpart with
no proper motion in either table is dropped (the code's finite test already does this).

### A2.3 The file handed to the hashed code
One CSV with the columns `source_id, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr`, where **`source_id` is the
star's DR3 identifier** (the join key the code matches) and the counterpart's DR4 identifier is kept in an extra column
`dr4_source_id`, with `n_candidates`, the angular distance, the magnitude difference and the table the proper motion
came from. `sb1_curve.py --run dr4 --pm FILE` is run unchanged; its sha256 must equal GATE_SEAL.md's.

### A2.4 What is not applied
No quality cut on the DR4 astrometry (no RUWE cut, no cut on astrometric errors or on the number of observations), no
proper-motion zero point and no frame correction. None was applied in the DR3 gate run, and the code applies none.
Positions, distances and radial velocities are Ou+24's file's, as A1 says.

### A2.5 New check K4, before any velocity is computed **[lead's proposal]**
Over all matched stars, the median absolute difference between the DR4 and the DR3 proper motion must be below
0.1 mas/yr in each component. A failure means the join is wrong (not that the sky moved); the run stops, the join's
transport is repaired, and the rule above is not changed. K4 reads no velocity, no curve and no slope.

### A2.6 What is reported, and no threshold
Counts, overall and in each of SB1's bins from 15 kpc outward: stars with no counterpart, with one, with several; stars
whose DR4 identifier differs from the DR3 one; stars taken from each table; stars dropped. **There is no match-fraction
threshold below which SB1 does not count.** Stated against interest: SB1 is expected to read against form B on the
outer slope (criteria section 0), so a rule that could void SB1 would be a way out. SB1 runs on whatever A2.1 matches.

### A2.7 One variant, reported, no weight
The same run restricted to stars with exactly one candidate. It is printed beside the scored run and decides nothing.

### A2.8 The measurement file for MWB1
Decision 2026-11-25 section 3 says "systematics by Ou+24's own list, propagated as CFG553 section 4 reads them" and
gives no numbers. They are fixed here as MWB1's frozen DR3 rehearsal already encodes Ou+24 (MWB1 criteria section 4,
"CFG532's error model as stat, a 3 % normalisation as the correlated systematic"):
- `id` "SB1 self-built (Gaia DR4)", `R0_kpc` 8.178, `gaia_release` "DR4";
- `curve.R` and `curve.V`: SB1's bins with R <= 27.5 kpc and a finite, positive V; no bin beyond 27.5 kpc is passed,
  because SB1 counts for row P2 only (decision 2026-11-25 section 1);
- `curve.sigma_stat` per bin: the half-width (84th minus 16th bootstrap percentile, divided by 2) in quadrature with
  3 % of V for R <= 22 kpc and 15 % of V beyond;
- `curve.norm_frac` 0.03, `curve.R_stretch_frac` 0.0; no scalars.
MWB1 derives V(20 kpc), V_c(R0) and the two slopes from the curve by its own frozen rules. SB1's own slope and
bootstrap error are printed as information.

### A2.9 Transport and approval
The fetch is one archive step and needs the owner's approval with table names, row count and size before it runs
(about 120,309 rows). The identifiers are sent in batches (at most 1,999 per synchronous query, as Amendment 19 does for
the wide binaries) or as one uploaded list; the choice is transport and changes no row. Table and column names are read
from the data model ESA publishes with the release; a renamed table or column is mapped by name only.

---

## Part 2. Four items for the owner (options; the lead's recommendation is option (a) of each)

### D1. The Milky Way escape speed
**What exists.** Lane DPR1 (2026-11-12) computed the speed needed to climb out of the Milky Way from 30 kpc, for form
B, for the record's cold reference halo (R1) and, crudely, for the bare law (R2). Its table names "Gaia DR4; analysis
has no date" and its class is "NO DATED DATA; depends on the escape convention". Its result states: "Nothing was
sealed." The numbers (canonical / alt):

| from 30 kpc to | form B | R1 (reference halo) | R2 (bare law, crude) |
|---|---|---|---|
| 300 kpc | 376 / 394 km/s | 383 | 376 / 392 |
| 460 kpc | 408 / 427 | 401 | 401 / 416 |
| infinity | 490 / 507 | 451 | 443 / 457 |

The sign of form B minus the reference halo changes with the outer radius (canonical: -7, +7, +39 km/s). No escape
speed at the Sun was computed. The file sits in the supplement of PAPER72 v1.7 (10.5281/zenodo.24249046) as a lane
result, not as a Gaia DR4 registration.

- **(a) Register as information, not scored.** The table above is stated in the public note as computed on 2026-11-12.
  No DR4 escape-speed measurement is scored for form B, in either direction, because no like-for-like quantity (a local
  escape speed with a stated outer radius) was computed before the data.
- **(b) Compute and seal before the data.** A short lane (criteria committed alone first) computes form B's escape
  speed at the Sun under a stated convention, with a kill line. It would have to finish and be public before the
  release time.

### D2. Star clusters and tidal tails
**What exists.** No form B number for open clusters, globular clusters or their tidal tails. PAPER72's rule 5 reads
"A body that brought no charge has no halo." Decision 2026-11-15 says of wide binaries that rule 5 "gives the same
Newtonian number and stays unsealed". The screening margin behind the sealed wide-binary prediction (CQ2, CQB1) was
computed for binaries out to 30 kAU only, not at the parsec scale of a cluster. Gaia DR4 papers on open-cluster tidal
tails are likely.

- **(a) State it as not computed, not scored.** The public note says: form B has no computed prediction for star
  clusters or tidal tails; rule 5 reads as "no halo, Newtonian"; no DR4 cluster or tidal-tail result is scored for form
  B, in either direction.
- **(b) Seal "Newtonian", kill-only.** A robust non-Newtonian signal in cluster dynamics or tail asymmetry would count
  against form B (as it would against LambdaCDM); a Newtonian result would be survival only. This needs a short
  pre-data lane first, to check that the screening margin holds at cluster scales; without it the seal would rest on
  an uncomputed claim.

### D3. What runs if the release-day chain stops for the owner
**What exists.** Decision 2026-11-24 ("Undecided, no fallback") says the wide-binary word is UNDECIDED on each footing
while the seed-mean entry is missing, and lists as not decided "Whether the chain continues past the stop to the
once-only R rule (G14), the final scoring step (O15) and the report-only step O16". As written, the wrapper stops
(exit 7) before all three. The branch naming of the outcome-complete registration needs O16's output, so today a
stopped chain also names no branch.

- **(a) Labels stop; reports continue.** While the chain is stopped: O15 is not run (it needs the missing error term)
  and the word stays UNDECIDED. Run by hand, with the wrapper's own command lines, each recorded under Departures as
  "run outside the wrapper, decision 2026-11-28": the pair table and the once-only R rule G14 (still only on `GO G14`;
  R uses its own fixed 0.02 and does not read the missing term); O16, the separation-resolved statistic; and the branch
  naming, given the label UNDECIDED with the pipeline's gamma-hat and sigma_fit on each footing. The branch registry
  already says what an UNDECIDED label does (its row BU: "assigned by the profile rule"). If the sweep finishes later,
  O15 runs as registered and the branch naming is run again with the frozen labels; both namings are reported.
  Stated against interest: R and the profile can only count against form B or name another branch; holding them back
  would hide them.
- **(b) Nothing runs past the stop.** No R, no profile and no branch until the sweep finishes.

Checked on 2026-11-28, DR3, non-scoring, code path only: the naming tool accepts a file with those three fields per
footing and the label UNDECIDED (it named BM on canonical and no branch on alt for the DR3 dry-run numbers; that says
nothing about DR4).

### D4. The predicted, contracted halo as a rival for the Milky Way rows
**What exists.** The sealed rival is CFG553's NFW fitted to Gaia DR3 (decision 2026-11-24b section 3). The seal note's
versions 1.1 and 1.2 added a halo predicted in advance (M200 0.85 to 1.38e12, contracted), marked "post hoc,
informational"; on DR3 its chi-squared ranges from about 37 to 116 with its mass.

- **(a) It stays information.** The sealed rival is unchanged. The predicted halo's curve is printed beside every P2
  and P5 score for its three masses and carries no label weight.
- **(b) Seal it as a second rival.** This needs new bands in the scorer and a rule for two rivals, built and checked
  before the release time.

---

## Part 3. Rows of other theory versions, listed so none can be claimed later (no decision needed)

None of these is form B's, and none is scored for form B. They are listed because each names a quantity Gaia DR4 or a
paper built on it could measure, and none appears by name in the DR4 registry map or the outcome-complete registration.

| row | what it says | theory version, date | where it is on record |
|---|---|---|---|
| Outer enclosed-mass slope, 100-200 kpc (falsifier matrix row 32) | kill at d ln M / d ln r <= 0.75; the framework line gives 0.964 / 0.967 (DPR1); status ARMED; needs a mass profile with its covariance, which is not a release-day product | re-scoped 2026-11-12 | matrix in the DR4 pre-data record's archive (10.5281/zenodo.24248715); decision of 2026-11-12b in PAPER72 v1.7's supplement |
| Falsifier matrix rows 10, 14, 18 (outer slope floor 20-100 kpc; break width at 6.33 kpc from streams; break F(e_N)) | each with its own kill line | September identification | same archive |
| Stream potential flattening, GD-1 / Pal 5 | lane CFG514's row O3: q_Phi 0.77 / 0.89 / 0.94 / 0.97 at 10 / 20 / 30 / 50 kpc (its "framework F0" column) against 0.88 / 0.96 / 0.98 / 0.995 (round halo); PAPER46 lists it as a Gaia DR4 row, "Round-rule shapes from CFG514", with the phantom disc as the rival | October, cold sector (retired 2026-11-01) | PAPER46, 10.5281/zenodo.23303805; lane CFG514 |
| Halo flattening at GD-1 | q_F = 0.891 | October, cold sector | lane CFG513, no DOI found |
| Dwarf dispersion against Galactocentric radius | CANDIDATE-CONDITIONAL row using Gaia orbits | October | PAPER46, same DOI |
| Dwarf dispersion against orbital phase | +90 to 130 % at a carrier's pericentre peak, about +7 to 8 % for the named carriers near apocentre; names Gaia DR4 proper motions | modified inertia (June), retired | 10.5281/zenodo.21249302 |
| Oort-cloud comets and wide binaries moving together | conditional joint signature with Gaia DR4 | August, retired | 10.5281/zenodo.21966646 |
| Embedded systems (globular clusters, tidal dwarfs, wide binaries) Newtonian | class statement | hierarchical ownership (October), retired | PAPER35, 10.5281/zenodo.23142564 |
| Open-cluster tidal radius | 1.11 times the Newtonian value at the Sun's external field | September exploratory hunt | `hunt_2026/h39_open_cluster_tails.out`, no DOI |
| Open-cluster dynamical mass | boost 1.269 / 1.344; the lane's own fit already reads 11.1 / 12.5 sigma against it | September exploratory hunt | `hunt_2026/k_cross-scale_opencluster.out`, no DOI |
| Wide-binary orbit shape | raises the mean of cos^2 gamma by 0.012 to 0.019 beyond 2 kAU; the lane's verdict: "NOT SEPARABLE in practice" | September exploratory hunt | `hunt_2026/h41_wide_binary_eccentricity.out`, no DOI |
| LMC mass | 3.2e9 Msun of baryons, recorded there as an open liability | September exploratory hunt | `hunt_2026/h37_lmc_bound.out`, no DOI |
| Oort constants C and K | a double null | September exploratory hunt | `predictions_2026/SECOND_LAW_HUNT_2026.md` row 98, no DOI |

The three September hunt rows that predict a boost (tidal radius, dynamical mass, orbit shape) use an unscreened law
with the Galactic external field. They would matter only if the
sky named the bare law (branch BL), and even then they would have to be recomputed with that branch's own kernel before
they counted.

The sweeps behind this table were sampled, not exhaustive (for example about 20 of 507 files mentioning globular
clusters were opened). A row missing here is not evidence that none exists.

## Part 4. A pointer that is wrong today

The README's badge "Gaia DR4 Pre-registration" and its line on Gaia DR4 point to 10.5281/zenodo.21702746. That record
is version 4 of the cubic-separation-law preprint; its version 6 (10.5281/zenodo.21744811) withdrew the branch and
demoted the result to a conditional one. The
pre-registration with its 22 amendments is held by 10.5281/zenodo.24248715 (version 1.1: 10.5281/zenodo.24517096). The
README lists neither the outcome-complete registration (10.5281/zenodo.24540577) nor the Milky Way seal note
(10.5281/zenodo.24548465). The repository is held still until DR4, so the README is not edited here; the public note
would state the right DOIs.

## Sources read for this draft

`closure_2026_11_25/SB1_self_built_dr4_curve/` (FROZEN_CRITERIA.md, AMENDMENT_A1.md, GATE_SEAL.md, sb1_curve.py,
sb1_dr3.json); `closure_2026_11_24/MWB1_milky_way_dr4_scorer/` (FROZEN_CRITERIA.md, mwb1_score.py);
`prep_2026/gaia_dr4_prep/` (PREREGISTRATION_DR4.md Amendment 15; the owner decisions of 2026-11-15, 11-24, 11-24b and
11-25); `closure_2026_11_25/DR4BR1_outcome_branch_registry/` (FROZEN_CRITERIA.md, AMENDMENT_A3.md, dr4br1_name.py);
`dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh`; `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r.py`;
`closure_2026_11_12/DPR1_distinctive_predictions/` (RESULT.md, dpr1_candidates.out);
`campaign_fresh_gravity/OWNER_DECISION_2026-11-12b_ROW32_KILL.md`; `deepseek_push/FALSIFIER_MATRIX.md`; the files named
in Part 3; ESA's pages cosmos.esa.int/web/gaia/dr4 and cosmos.esa.int/web/gaia/release as they stood on 2026-11-28. PROVISIONAL:
the cross-match table's column names (not on those pages; fixed only when the data model is published), the release
time of day and the archive's closing date (from a search summary, not read on ESA's page).
