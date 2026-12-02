# DR4MWA: audit of the Milky Way DR4 path (SPM1 fetch -> SB1 curve -> SMF1 file -> MWB1 / LFL1), before the data

Written 2026-12-02 (Gaia DR4 release day) by an Opus 5.5 subagent of a lead session, while the SPM1 fetch was still
retrying against ESA's archive and had received no DR4 row. Read-only on the repository except this folder. No DR4
row was fetched, read or opened. No archive (TAP / ADQL) query was sent. The fetch, the release-day wrapper and the
scorers were not run on anything but scratch copies with synthetic inputs. No verdict about any theory; nothing here
says what DR4 will show. kappa = 1/2 FITTED; footings never pooled. No frozen rule is proposed for change: where a rule
is silent or ambiguous on a DR4 fact, it is marked as a question for the owner.

Evidence used: ESA's DR4 data model as fetched by the lead (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/
datamodel/vosi_tables.xml`, read only); ESA's DR4 documentation and known-issues pages read today by plain HTTP GET
(manifest at the end); `closure_2026_12_02/DR4LIT1_release_literature_scan/SCAN.md`; the code and frozen files named
below; two offline test scripts in this folder.

## Result in one paragraph

**No BLOCKING finding.** Every table and column the fetch queries exists in ESA's DR4 data model under the name and
type the code assumes; identifiers are integer-safe from the catalogue to the curve; NULL proper motions in
`gaia_source` (known issue i) take the A2.2 fallback to `all_source_astrometry` as intended; the whole chain ran end to
end on a synthetic catalogue through a fake archive (no network) and the measurement file was accepted by both scorers.
There are eight RECORD findings: four are DR4 facts the frozen rules did not anticipate and leave silent (questions for
the owner, to be decided or written down before the data are read), two are output words the code does not print
although a frozen rule or decision asks for them, and two are reporting obligations of Amendment A2 that no script
carries. Six INFO items follow.

---

## RECORD findings (write down or decide before the data are read)

### R1. `dr3_neighbourhood` is built from `gaia_source` only, so A2.2's "not in gaia_source" branch cannot fire, and a star whose true counterpart is missing is matched to the nearest other source within 2 arcsec, with no cap
- **Evidence (ESA).** Documentation section 21.1: the table "contains the results of a cone search between the Gaia
  DR4 and Gaia DR3 gaia_source tables"; section 21.2: DR3 matches are sought "within a 2'' radius"; the reproduction
  query on the `dr3_neighbourhood` data-model page selects from `gaiadr4.gaia_source` only. Section 21.3: 99.88 % of DR3
  sources have a row; 98.76 % have a probable match (< 60 mas and -0.25 <= dG <= 0.35); "the number of spurious
  counterparts surpasses genuine matches at angular distances around 120 mas".
- **Evidence (code).** `spm1_fetch_pm.py` lines 83-93 (`choose`): smallest `angular_distance` wins with no upper
  limit; lines 96-103 (`pick_pm`): the all-source table is used when the counterpart is absent from `gaia_source` or has
  a null. AMENDMENT_A2.md A2.1 item 1 ("No flag or ranking column is used") and A2.2 ("so that a giant left out of the
  curated subset is not lost").
- **Why it matters.** Every candidate the cross-match returns is by construction a `gaia_source` source, so A2.2's
  protection of a giant "left out of the curated subset" never operates through absence: such a giant either has no row
  (dropped, counted) or has a row only to a different `gaia_source` source up to 2 arcsec away, which A2.1 then takes,
  and its proper motion enters the curve as that star's. The code follows A2.1 exactly; this is a property of ESA's
  table that A2.1 (written before the table was published) did not know. A2.1 closes the use of `probable_match` for
  *selection* (its item 1); it does not forbid *reporting* how many chosen counterparts lie beyond 60 mas or outside
  ESA's dG window, and the file already carries `ang_dist` and `mag_diff` for every row (A2.3). **Question for the
  owner:** should that count (overall and per bin, information only, no rule change) be printed beside the run?
  Synthetic test case G (`dr4mwa_e2e_synthetic.out`): a star whose only row is a 900 mas neighbour with dG = 1.8 is
  written with the neighbour's proper motion, and K4 still passes.

### R2. For some stars `gaia_source.pmra/pmdec` is not a single-star AGIS solution; A2.2 is silent and no check notices
- **Evidence (ESA).** `gaia_source` data-model page: `astrometry_origin` names the module whose astrometry was
  consolidated: `all_source_astrometry` (AGIS single-star), `gaia_source_environment` (SEAPipe), `crowded_field_source`,
  or the non-single-star tables `nss_acceleration_astro` ("acceleration and jerk terms"), `nss_two_body_orbit`,
  `nss_vim_fl`, `nss_multiple_orbits`. `winning_source_id_astro` differs from `source_id` when the astrometry came from
  SEAPipe or the crowded-field module. The table description: its parameters "do not correspond to those of a
  homogeneous module". Known issue (iv) (lead's reading) and the duplicates issue: CF astrometry "is used to supersede
  that of all matched sources".
- **Evidence (code).** `spm1_fetch_pm.py` lines 33-40 (only the five quantities, `ra`, `dec`, `phot_g_mean_mag` are
  selected; `astrometry_origin` and `astrometric_params` are not), 96-103 (any finite set from `gaia_source` is taken);
  `pm_table` records only the table name ("gaia_source").
- **Why it matters.** A star whose DR4 astrometry is an acceleration or orbital solution gets that model's proper
  motion, a different estimand from the DR3 five-parameter value Ou+24 used; for SEAPipe / CF stars it is another
  module's source. A2.2 says only "read from `gaiadr4.gaia_source`", so the code does what the rule says; the rule did
  not anticipate a consolidated `gaia_source`. K4 (median over all stars, 0.1 mas/yr) cannot see a small fraction of
  such stars, and no SB1 output can say how many there were. **Question for the owner:** is a report-only count of the
  chosen counterparts by `astrometry_origin` (one extra column read, no row changed) allowed, or is the run to be
  reported without it, with this stated?

### R3. The A2.2 fallback to `all_source_astrometry` can return AGIS cycle 1-3, IDU or IGSL astrometry, labelled as DR4
- **Evidence (ESA).** `all_source_astrometry` data-model page, `astro_pipeline`: if no AGIS cycle-4 solution exists
  "the astrometry will be populated by that of either an earlier version of AGIS, or that of another module (IDU), which
  can also be of an earlier processing cycle"; value 10 = IGSL. Values 0-3 = AGIS cycles 1-4 (cycle 3 is the DR3
  processing). Known issue (i): ~3.5 million NSS-astrometry sources have NULL parallax and proper motion in
  `gaia_source` (2,995,624 JerkColour, 539,790 OrbitalPoorlyConstrained, 1,108 AstroSpectroSB2); ESA points to
  `nss_acceleration_astro` / `nss_two_body_orbit` for the values, not to `all_source_astrometry`.
- **Evidence (code).** `spm1_fetch_pm.py` lines 259-263 and 96-103: the fallback takes any finite five; `astro_pipeline`
  is not read; `pm_table` = "all_source_astrometry".
- **Why it matters.** The code handles known issue (i) as A2.2 intends (traced below under "clean"), but a fallback row
  may hold a pre-DR4 or IGSL proper motion and is written into a file the curve treats as DR4. A2.2 is silent on
  `astro_pipeline`. The count `from_all_source` (A2.6) bounds the number of stars this can touch. **Question for the
  owner:** report the fallback rows' `astro_pipeline` distribution as information, or state the silence as it stands?

### R4. Zero proper motions from SEAPipe pass the finite test silently
- **Evidence (ESA).** Known issue "Source Environment Analysis: zero values for either proper motion and parallax for
  21,584 gaia_source_environment sources": pmra = 0 for 1,608, pmdec = 0 for 615 (2 with both parallax and pmra zero),
  "while they should have taken physically meaningful value". Whether `gaia_source` inherits these for sources with
  `astrometry_origin = gaia_source_environment` is not stated on the page (could not check without data).
- **Evidence (code).** `spm1_fetch_pm.py` line 102 (`math.isfinite`); synthetic case F: pmra 0.0 written from
  `gaia_source`, K4 passes.
- **Why it matters.** A zero component for a giant at 10-25 kpc changes its v_phi or v_R by tens to hundreds of km/s;
  in a sparse outer bin one such star moves the second moment. The frozen rules have no check for it. Expected number
  in Ou's 120,309 stars is small (21,584 of roughly two billion sources), but it is zero only by assumption.
  **Suggested information line, no rule change:** the number of written rows with pmra == 0 or pmdec == 0 exactly.

### R5. LFL1 does not print "self-built only", which its own frozen criteria require when SB1 is the only analysis
- **Evidence.** `closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md` section 3: "If SB1 is the only
  analysis, the label carries 'self-built only'." `lfl1_score.py` lines 168-175 (`common`) and 273-281 (`--score`) never
  add it; the synthetic run's COMMON line carries no qualifier (`dr4mwa_e2e_synthetic.out`).
- **Why it matters.** On release day SB1 is the only DR4 Milky Way curve, so every LFL1 label printed today should carry
  the words and the script will not print them. The code departs from its own frozen rule in its words; the lead must
  add the qualifier by hand in every place an LFL1 label is reported.

### R6. MWB1 prints the sealed labels with no qualifier; decision 2026-11-25 attaches words only "when the window closes"
- **Evidence.** `OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md` section 2: "If SB1 is the only qualifying analysis
  for P2 when the window closes, the row's label is SB1's, printed with the words 'self-built only; not independent of
  the theory's author'." The window closes 2027-12-31 (decision 2026-11-24b section 4). `mwb1_score.py` lines 363-371
  print SB1's labels and a "COMMON" line, with no qualifier (it was written before SB1 existed).
- **Why it matters.** Today MWB1 will print a "COMMON" label computed from SB1 alone, which reads like a row label,
  while the window is open and other qualifying analyses may still appear. No frozen word covers "SB1's label while the
  window is open". Two rules also use different words for the same situation (LFL1: "self-built only"; decision
  2026-11-25: "self-built only; not independent of the theory's author"), though they attach to different labels.
  **Question for the owner:** how is a P2 label printed today (for example "SB1's label, window open, provisional"),
  and should both qualifiers be printed beside both scorers' lines?

### R7. A2.5 asks for K4's two values "beside every SB1 output"; no script carries them past the fetch report
- **Evidence.** AMENDMENT_A2.md A2.5 ("If no error is found, the run goes ahead and K4's two values are printed beside
  every SB1 output"). K4 is printed only in `spm1_dr4_report.out/.json` (`spm1_fetch_pm.py` lines 294-301);
  `sb1_curve_a2.py` (lines 88-165), `smf1_build.py` (lines 21-38, `sb1_info`) and the scorers do not read or print it.
- **Why it matters.** The sentence is conditional on a K4 failure, but on either reading the obligation is manual. A
  lead step should copy K4 into the SB1 / SMF1 / scorer reports.

### R8. A2.6 asks for counts "in each of SB1's bins"; the fetch reports them in the DR3 gate's bins over all 120,309 stars
- **Evidence.** AMENDMENT_A2.md A2.6; `spm1_fetch_pm.py` lines 285-293 bin by Ou's `RGC` with the DR3 gate's edges
  (`sb1_dr3.json`), over every catalogue star, not the disc sample. SPM1 FROZEN_CRITERIA section 1 item 6 states this
  choice openly. SB1's DR4 bins are built inside `sb1_curve_a2.py` (`bins_for`, lines 63-70) from the DR4 disc sample
  and may differ.
- **Why it matters.** Disclosed by SPM1, so not a hidden departure, but no script produces the counts A2.6 literally
  asks for. Worth one sentence in the result, or a by-hand count from the CSV against `sb1_dr4.json`'s `edges`.

---

## INFO

- **I1. One NaN `sigma_stat` turns every P2 row into NOT DIAGNOSTIC with no warning.** `smf1_build.py` lines 21-35 do
  not check that `(hi - lo)/2` is finite; in `mwb1_score.py` `chi2_min` (lines 131-141) a NaN chi-squared is never
  replaced (`c2 < best[0]` is false), p is NaN and `label` (lines 100-107) falls to NOT DIAGNOSTIC; the slopes and
  scalars follow. Probe: `dr4mwa_nan_sigma_probe.out` (synthetic file, one NaN: every P2 row on both footings reads
  NOT DIAGNOSTIC; chi2 nan). A NaN percentile needs a bin empty in all 100 bootstrap resamples, which SB1's minimum of
  5 stars per bin makes very unlikely. A read-only check that every sigma in `sb1_dr4_mwb1.json` is finite before
  scoring costs nothing.
- **I2. Dormant path departs from A2.1 wording.** If a `dr3_neighbourhood` distance were NULL, `spm1_fetch_pm.py`
  lines 178 and 265-267 compute it from Ou's `RA`/`DEC` (APOGEE positions), not the DR3 catalogue position (`ra_g3`,
  `dec_g3`, also in the file) that A2.1 item 2 ("the two catalogue positions as published") names. SPM1's criteria state
  `RA`/`DEC`. ESA's generating query computes `angular_distance` for every pair, so the path should not run; the run's
  log would show it (a "need_pos" run fetches every candidate rather than only the chosen ones).
- **I3. Known issue (ii) and epochs.** ESA's `angular_distance` propagates DR4 positions to J2016.0 with DR4 proper
  motions where they exist (`proper_motion_propagation`); for the ~3.5 million NSS sources with NULL proper motion it is
  not propagated, so the distance carries 1.5 yr x pm. For Ou's distant giants (a few mas/yr) that is a few mas. ESA
  says fewer than 20 high-proper-motion sources lost their row. The curve itself combines DR3-epoch positions
  (`ra_g3`, `dec_g3`) with DR4 proper motions; a 1.5-year position offset has no effect on the velocities at the
  precision that matters, and nothing in the curve code depends on the epoch.
- **I4. Exact ties.** About 8,000 `gaia_source` pairs have identical astrometry (known issue iii); both members of such
  a pair, if near an Ou star, have the same `angular_distance` and go to the magnitude tie-break; if the G magnitudes
  are equal too the star is dropped (`tie_unbroken`), although both candidates carry the same proper motion. This is
  A2.1 item 3 as frozen; synthetic case I shows it. `angular_distance` and `magnitude_difference` are 32-bit floats;
  equality is tested on those values (`spm1_fetch_pm.py` lines 87-93), which is what A2.1 means by a tie.
- **I5. A truncated cross-match batch would read as "no counterpart".** `fetch` (lines 61-74) splits only a result of
  exactly the cap (2,000 rows). If ESA's anonymous synchronous limit today were below the ~700 rows a 500-id batch
  returns, missing stars would be counted `no_counterpart` silently. ESA's own figure is 0.12 % of DR3 sources with no
  row; a `no_counterpart` count far above that would point at the transport. (The rehearsals ran on the Heidelberg
  mirror, SPM1 departure D1, so ESA's endpoint and its column-name casing were not exercised by SPM1.)
- **I6. Procedural traps already documented.** Running the A2.7 single-candidate variant in the SB1 folder overwrites
  the scored `sb1_dr4.*` (`sb1_curve_a2.py` line 23 `TAG`, lines 167-169; SPM1 README step 6 says to use a copy). Passing
  the A2.8 random-only variant in the same `--score` call as the scored file would make it a second "analysis" in the
  common-label rule (`mwb1_score.py` 209-217; `lfl1_score.py` 168-175); SMF1's criteria say to score it separately.
  MWB1's criteria name a preference only at |Delta chi2| >= 9; the script prints the number but no preference word.

---

## Answers to the brief's questions

**A. Names and shapes.** Clean. `gaiadr4.dr3_neighbourhood`: `source_id` (long), `dr3_source_id` (long, indexed),
`angular_distance` (float, mas), `magnitude_difference` (float, mag, DR4 minus DR3), plus two columns A2.1 did not
name: `proper_motion_propagation` (boolean) and `probable_match` (boolean). A2.1 item 1 closes their use for selection
("whatever the table carries"); reporting is not addressed (R1). `gaiadr4.gaia_source`: `source_id`, `pmra`, `pmdec`
(double, mas/yr), `pmra_error`, `pmdec_error` (float, mas/yr), `pmra_pmdec_corr` (float), `ra`, `dec` (double, deg),
`phot_g_mean_mag` (float). `gaiadr4.all_source_astrometry`: `source_id` (long, primary), the same five and `ra`, `dec`.
Every selected column exists under its default name; no `--spec-json` remap is needed. All three key columns are
indexed in the VOSI metadata.

**B. NULLs.** A `gaia_source` row with NULL `pmra`/`pmdec` arrives as a masked value; `sync` (line 220) stores None;
`num` (line 152) turns it into NaN; the row is in `curated` but fails the finite test, so it enters `miss` (line 260),
is queried in `all_source_astrometry` (line 261) and, if all five are finite there, is written with
`pm_table = all_source_astrometry`; if not, the star is dropped as `pm_null` and gets no row. No NaN is ever written to
the CSV (`build` writes only rows that passed `pick_pm`), so `sb1_curve_a2.py`'s reader (lines 93-103) never sees a NaN
proper motion from the fetch; stars without a row get NaN there and are removed by the finite test (line 104). A2.6
counts them under `from_all_source` or `dropped.pm_null`; K4 includes the fallback rows. Synthetic cases A, B, H
confirm each branch. What the fallback row holds is R3.

**C. Which proper motion.** For non-AGIS `astrometry_origin` the `gaia_source` value is the other module's (R2). The
registered rule says only "gaia_source first"; K4 does not notice a small fraction; nothing else checks.

**D. Counterpart choice.** The nearest-then-magnitude rule always returns an answer (a choice or a drop): exact ties in
both are dropped (`tie_unbroken`), a NaN magnitude among tied candidates is dropped, a star with no row is dropped
(`no_counterpart`). No distance cap exists (R1). Known issue (ii) affects fewer than 20 sources sky-wide, all high
proper motion.

**E. The curve code on DR4 input.** Integer-safe end to end: the fetch reads ids as int64 (line 176), writes them with
`str(int())` (line 139); the curve reads them with `int()` from the text (lines 95-97) and the catalogue's as int64
(line 61). Synthetic run: 2,990 of 3,000 synthetic 19-digit ids change under float64, and all 2,980 written rows were
matched by the curve. Units (mas/yr), errors and correlation (sign and meaning as in DR3; Monte Carlo at line 128
gives corr(pa, pd) = rho) are as DR3. Epoch: see I3. Distances, positions and radial velocities stay Ou's
(`spec_parallax`, `ra_g3`, `dec_g3`, `VHELIO_AVG`), as AMENDMENT_A1 and A2.4 register.

**F. Measurement file and scorers.** On the synthetic DR4 run SMF1 wrote `id` "SB1 self-built (Gaia DR4)",
`gaia_release` "DR4", R0 8.178, bins to R <= 27.5 kpc with 3 % / 15 % at 22 kpc and norm 0.03, and both scorers
accepted it and printed labels on both footings. The only DR3/DR4 key either scorer reads is `gaia_release`; nothing in
the scoring is keyed to a DR3-specific value. SMF1's `--run dr4` id has no "REHEARSAL" tag, as A2.8 fixes. The
27.5 kpc edge is applied to SB1's bin mean radius in the measurement frame before MWB1 rescales radii by
8.122 / R0_used, as SMF1's criteria say.

**G. Words.** MWB1 can print FRAMEWORK-SUPPORTED, FRAMEWORK-EXCLUDED, BOTH EXCLUDED, NOT DIAGNOSTIC, NOT DIAGNOSTIC (R0
dependent) and, across analyses, NOT DIAGNOSTIC (analysis dependent). LFL1 can print FORM B PREFERRED, PREDICTED HALO
PREFERRED, LEVEL, BOTH EXCLUDED, LEVEL (R0 dependent), LEVEL (analysis dependent). Every combination of inputs maps to
one of these. Gaps: the qualifiers of R5 and R6, and the provisional status of a release-day "COMMON" label (R6). A
row that cannot be computed (fewer than 3 bins in a slope window) is simply absent from the output; SB1's DR3 curve had
many bins in both windows.

---

## Checked and found clean
- Every table and column the fetch selects exists in `vosi_tables.xml` with the type and unit the code assumes; key
  columns indexed.
- A2.1 order (distance, then |magnitude difference|, then drop) and A2.2 order and five-together rule, implemented as
  written (`spm1_fetch_pm.py` 83-103, 106-129).
- NULL handling through masked value -> None -> NaN -> fallback or drop; no NaN reaches the CSV.
- Identifier integrity from the FITS file through the fetch, its JSON cache, the CSV and the curve reader.
- Units, error columns, correlation sign; positions, distances, RVs remain Ou's as registered.
- K4 computed over matched stars as A2.5 says; Ou's DR3 proper motions are finite for all 120,309 stars (the DR3
  rehearsal's K4 is finite, which a single NaN would have prevented).
- SMF1 output schema and the error model of A2.8 against MWB1's and LFL1's reading; `gaia_release` refusal is the only
  release-keyed test.
- Scorer hash gates: in the repository `mwb1_score.py` is 661cc415..., the sealed JSON f8bea44f..., the decision
  f060081b..., `sb1_curve_a2.py` 4b431be2..., LFL1's pinned SBP1 files match; working tree clean for every script of
  the path.
- End-to-end synthetic run through the real scripts (scratch copies, fake archive, sockets disabled): fetch exit 0,
  curve exit 0, SMF1 exit 0, MWB1 and LFL1 `--score` exit 0.

## Could not check
- What `all_source_astrometry` actually holds for the NSS sources of known issue (i), and how many Ou stars fall under
  R1-R4: needs DR4 rows.
- Whether `gaia_source` inherits the SEAPipe zero proper motions (R4).
- K4's real margin: it depends on Ou's per-star DR3 proper-motion errors, which sit in Ou's FITS file outside the
  repository (`_external_data`), which this audit was told not to touch.
- ESA's anonymous synchronous row limit and the column-name casing astroquery returns from ESA's DR4 endpoint today
  (I5); SPM1's rehearsals used a mirror.
- Whether the live fetch's spec, approval line and output folder match the README; nothing outside the repository was
  read.

## How the test was run
`dr4mwa_e2e_synthetic.py <WORK>`: scratch copies of `spm1_fetch_pm.py`, `sb1_curve_a2.py` (+ `sb1_dr3.json`,
`ou24_table1.json`), `smf1_build.py`, `mwb1_score.py`, `lfl1_score.py` and the sealed / pinned files they hash-check,
laid out under `<WORK>/repo` as in the repository, with a scratch approval file holding a synthetic `GO SPM1` line (not
an owner line; it exists only in the scratch tree). A synthetic catalogue of 3,000 stars (toy rotating disc in Ou's
frame, 19-digit ids) and a fake `astroquery.gaia` that answers the fetch's own ADQL text from in-memory tables typed as
ESA's (masked NULLs). Cases: A gaia_source pm NULL, all-source finite; B NULL in both; C no row; D exact tie in
distance and magnitude; E distance tie broken by magnitude; F gaia_source pm exactly 0; G only a 900 mas, dG 1.8
neighbour; H gaia_source correlation NULL; I zero-separation duplicates with equal magnitudes; J NULL magnitude
difference, single candidate (forces the computed-position path). Output: `dr4mwa_e2e_synthetic.out` (scratch paths
replaced by `<WORK>`). `dr4mwa_nan_sigma_probe.py` / `.out`: MWB1 on the synthetic file with one NaN sigma. All numbers
are code-path numbers from synthetic data: not DR4 numbers, not scores.

## Network requests made (plain HTTP GET, documentation only; 2026-12-02 about 13:17-13:21 UTC; no TAP, no data)
Pages were read and not committed; sha256 of the bytes received:
- https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html (ea50133a...)
- https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html (bdb2c242...)
- https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_cross_match/ssec_dm_dr3_neighbourhood.html (06b81e85...)
- https://www.cosmos.esa.int/web/gaia/dr4-known-issues (a4cdd01b...)
- https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9dr3xm/sec_cu9dr3xm_motivation/ (55e29e12...)
- https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9dr3xm/sec_cu9dr3xm_table_generation/ (b9f8b474...)
- https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9dr3xm/sec_cu9dr3xm_quick_inspection/ (85f22d50...)
All seven returned HTTP 200 on the first try.
