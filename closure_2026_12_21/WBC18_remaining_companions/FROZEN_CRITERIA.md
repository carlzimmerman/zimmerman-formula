# WBC18: remaining checks on the 185 audited, never published companions. FROZEN CRITERIA

Frozen 2026-12-21, committed alone before any check of this lane was run. Information only: publishes nothing, deposits
nothing, adopts nothing, moves no gate word.

## Targets and inputs

`closure_2026_12_21/WIN1_wins_and_publishing/`: `win1_candidates_185.csv` (sha256 d244d00c…2159d), `win1_gaia_dr4_values.csv`
(6194ab5f…cd477), `win1_duplicates_14.csv` (ab66d8cf…df227). Published lists: `WBC14_new_v1_1.csv` (262, 93775864…77df3) and
`WBC16_new.csv` (98, a791bcb7…b22af5). A companion is called C, its host pair A and B.

Every Gaia id is text from file to file. No id is ever parsed as a number.

## Already known before this freeze

- WIN1: 179 of 185 pass the published parallax rule; 64 of 67 with velocities agree with their hosts.
- The audit (WBC_VER1): 0 of the 185 found in the five catalogues (nearest-neighbour id chain, SUPERWIDE tables 4 and 5 only),
  in the WDS, in Gaia's non-single-star tables or in Gonzalez-Payo+2023; groups 169 Newtonian-bound and 16 framework-only.
- Pan-STARRS for the 31 WBC9 stars (WBC10): 21 consistent, 10 outside its sky.
- `SKYDEX_SUBMISSIONS.md` suggests that three of the 185 (from WBC2 and WBC7) are already in this programme's own Skydex entries.
- Catalogue headers and the README of the triples catalogue (step 4). No star has been compared with that catalogue.

## Steps

**0. Parallax.** `WBC14/ADDENDUM_B_PARALLAX.md`, unchanged. Failures are reported separately and are not part of the 179.

**1. Already in the published lists.** C against the companions and hosts of the 262, the 98 and the withdrawn version 1.0
list (304), by DR4, DR3 and DR2 id and by position (1").

**2. The five catalogues, two independent paths.** Tian+2020, El-Badry & Rix 2018, El-Badry+2021 (full catalogue),
Moschella+2022, SUPERWIDE (tables 4, 5, 7 and 8).
- *Id path.* DR4 id, then every DR3 id listed for it in `gaiadr4.dr3_neighbourhood`, then every DR2 id listed for those in
  `gaiadr3.dr2_neighbourhood`. Every id of the chain is looked up in every id column of every catalogue.
- *Position path.* No ids. C's DR4 position moved to the catalogue's epoch, 1.0" radius.
- A hit counts if the catalogue star is C: within 1.0" of C at the catalogue's epoch and nearer to C than to A or B. Where a
  catalogue gives no position, the id decides if G agrees within 0.5 mag. Id hits that fail this are listed, not counted.
- One counted hit on either path, with any partner, means `CATALOGUED`.

**3. Washington Double Star catalogue (WDS).** WBC14 check 1 with the same thresholds (host within 60", separation within
max(1.0", 15 %), angle within 15 degrees). Two additions that can only remove stars: the same test with C as the WDS primary and
the host as the secondary, and C within 5" of any WDS component position (first or last measure).

**4. Extra catalogues (new; can only remove stars).** Main one: Shariat, El-Badry & Naoz 2025 (PASP 137, 094201), resolved
triples from Gaia DR3 within 500 pc. El-Badry+2021 leaves out triples by design, and none of our lists was ever checked against
this catalogue. Files: high-confidence triples, all candidate triples, resolved quadruples, higher-order systems. Also NESSI
(J/AJ/170/91), Gonzalez-Payo+2023, Kervella+2022 (companion tables), the Gaia nearby-star catalogue's multiples (J/A+A/649/A6
table 3), Tokovinin's Multiple Star Catalog and Heintz+2022. Same rule as step 2; Gonzalez-Payo and Tokovinin by position (3").
A hit is `CATALOGUED_EXTRA`. The count without this step is also given, so that it can be compared with the published lists.

**5. SIMBAD.** WBC14 check 4: 3" cone at J2000; a "** ", "WDS J" or "CCDM J" name means catalogued. No answer means
`SIMBAD_PENDING`, never "not listed". Only a position search answered by a SIMBAD server counts as an answer.

**6. Literature.** WBC14 addendum A: DR4 and DR3 id (here also DR2, if different) as exact strings in Zenodo, OpenAlex and the
Skydex findings. A hit is `ALREADY_PUBLIC`; hits in this programme's own entries are named as such.

**7. Decoys in the star's own field.** WBC14 check 2: same cone, same screen, same 8 shifted motions, same reliability flags,
same `recovered` and `BUSY_FIELD` rules. Host values are fresh DR4 values for all hosts (the older host table held absolute
instead of apparent magnitudes for three of them). If ESA does not return a field, GAVO's copy of DR4 is used and marked, but
only if both give the same screen result on at least 10 fields. The published `screen` function is run on the same files as a
code check; its rows must match.

**8. Pan-STARRS.** WBC14 check 3, same thresholds. A failed lookup is `PS1_PENDING`, never "no detection".

**9. Radial velocity (flag only).** The WBC17 rule and classes. `NOT_BOUND_3D` stars keep their verdict and carry a flag, as
Carl decided for Zimmerman 266; the count is given with and without them.

## Verdicts

One verdict per star; all failing reasons are listed. Order of the main reason: parallax, in a published list, catalogued, WDS,
SIMBAD double, already public, extra catalogue, not recovered, busy field, Pan-STARRS.
- `NEW`: passes everything and SIMBAD answered.
- `PASS_SIMBAD_PENDING`: passes everything except that SIMBAD did not answer.
- `PENDING_<check>`: another lookup did not answer.
- otherwise the main reason.

## Gravity groups (never merged)

Recomputed from fresh DR4 values with the published formulas (velocity against the nearer host star).
- Newtonian-bound: v_rel < v_esc, v_esc = 42.1 sqrt(M / s) km/s (solar masses, projected AU).
- Framework-only: v_rel >= v_esc but below the framework's value, a0 = 9.36e-11 m/s^2 (canonical). The alternative
  a0 = 1.13e-10 is reported separately.

Sensitivity, declared now; it moves no star between the groups, but every star it would move is listed:
- S1: velocity and separation against the centre of mass of A + B instead of the nearer star. A host star's own orbit can shift
  its motion by about as much as the escape speed of a wide companion; the published method ignores this.
- S2: v_rel moved by plus or minus 2 sigma of its measurement error.
- S3: distance from the error-weighted host parallax.

Both groups rest on motion and separation in the plane of the sky only.

## Controls (the lane fails without them)

- **Required:** the code of step 2, given only the DR4 ids and DR4 values of the 14 stars of `win1_duplicates_14.csv`, flags all 14
  by the id path. The `older_gaia_id` column is not read.
- Mutation: with the chain cut after the DR4 id, the same code must flag 0 of the 14 (the original error).
- Position path with all positions shifted by 60": 0 matches.
- Parallax rule: returns the published verdict for all 304 stars of version 1.0.
- WDS code: flags the 18 WBC14 and 7 WBC16 stars that those lanes rejected for the WDS.
- Pan-STARRS code: same verdict as WBC14 on at least 10 stars it passed and 10 it rejected.
- SIMBAD: at least 5 known doubles come back as doubles. Literature: a known id is found on Zenodo.
- Catalogue downloads: row counts equal the numbers the servers report.

## Side product

Steps 2 and 4 are also run on the 262 and the 98 published stars, for information. Those records are not touched; the result goes
into the hand-over note.

## Output

`WBC18_verdicts.csv` (185 rows: verdict, reasons, group), `WBC18_clean_list.csv`, evidence tables per step, scripts, `README.md`.
Raw downloads stay out of the repository. Nothing is published without Carl's explicit yes.
