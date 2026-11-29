# SB1 AMENDMENT A2 (pre-data): how the self-built curve takes its Gaia DR4 proper motions

Written 2026-11-28, after the DR3 gate passed (GATE_SEAL.md) and before any Gaia DR4 byte exists (ESA's release page
lists DR4 for 2 December 2026). Filed to be committed alone, on the owner's go, and never edited after commit. It
changes no cut, no estimator, no bin, no solar parameter and nothing about the DR3 gate, and it edits no sealed file.
It records one error in the sealed code's DR4 path, found before the data, and names a corrected copy (A2.10).
The owner was shown this file on 2026-11-28 and answered "Yes, as written"; this sentence was added afterwards and
nothing else changed.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## Why

SB1's criteria fix the DR4 step in one sentence each: "For the DR4 run: the same columns from Gaia DR4 by the same
query" (FROZEN_CRITERIA.md section 2) and "DR4 run: the same file's ids (`GAIAEDR3_SOURCE_ID_x`) joined to Gaia DR4
proper motions by ADQL; every other column unchanged" (AMENDMENT_A1.md). The hashed code (`sb1_curve.py`, sha256
2a8f29f9e7c8f587414664858544603d1300d5dd4e78254c04e82753b741db34, GATE_SEAL.md) matches the `source_id` column of the
proper-motion file to the star's DR3 identifier. Left as written, a DR3 star would be matched to whatever DR4 source
carries the same number.

ESA's DR4 content page (cosmos.esa.int/web/gaia/dr4, read 2026-11-28) says of the table `dr3_neighbourhood`
(2,448,832,159 rows): "Users wishing to look up the DR4 record for an astrophysical source identified in E/DR3 must not
simply extract the record from DR4 having the same source identifier. Within the neighbourhood of a given DR4 source
there may be none, one or (rarely) several possible counterparts in E/DR3 sources indicated by rows in this table."
The same page says the DR4 source list "should be treated as independent from Gaia DR3".

So five choices were open: which table gives the counterpart, which counterpart when there are several, which table
gives the proper motion, what happens to a star with no counterpart, and how SB1's output is handed to the scorer. A2
fixes them. Three of them have no earlier source in the record and are this lane's own choices, made here before the
data: the selection order of A2.1, the table order of A2.2 and the limit of A2.5. The numbers of A2.8 are those of
MWB1's frozen DR3 rehearsal.

## A2.1 The counterpart of each star

For each of the 120,309 DR3 identifiers of Ou+24's file, the DR4 counterpart is read from ESA's DR3-to-DR4 cross-match
table (`dr3_neighbourhood` on the content page).
1. Every row of that star in the table is a candidate. No flag or ranking column is used, whatever the table carries:
   none is known today, and recognising one after the release would be a choice made after the data.
2. Among the candidates, the one with the smallest angular distance is taken (the distance the table gives; if it
   gives none, the distance between the two catalogue positions as published, with no epoch propagation).
3. A tie is broken by the smallest absolute magnitude difference (the difference the table gives; if it gives none,
   the difference of the two releases' G-band mean magnitudes). A star still tied is dropped.
4. A star with no row in the table is dropped.

If DR4 is published with no such table under any name, the exact identifier is used, and every SB1 output says so.

## A2.2 The proper motion

`pmra`, `pmdec`, their errors and their correlation are read for the counterpart from `gaiadr4.gaia_source`. If the
counterpart is not in that table, they are read from `all_source_astrometry`. The order (the curated table first, the
all-source table otherwise) is the one Amendment 15(a) of the pre-registration uses for quantities; here it is applied
to stars, so that a giant left out of the curated subset is not lost. The five quantities are taken together from one
table: if any of the five is null in `gaia_source`, the counterpart is read from `all_source_astrometry`; if any is
null there too, the star is dropped and gets no row in the file (the code's finite test covers the proper motions
only, so this is done in the file).

## A2.3 The file handed to the hashed code

One CSV with the columns `source_id, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr`, where **`source_id` is the
star's DR3 identifier** (the join key the code matches) and the counterpart's DR4 identifier is kept in an extra column
`dr4_source_id`, with `n_candidates`, the angular distance, the magnitude difference and the table the proper motion
came from. The DR4 run is `sb1_curve_a2.py --catalog OU.fits --run dr4 --pm FILE` (A2.10), with Ou+24's file as the
catalogue; the script's sha256 must equal the one stated in A2.10. The sealed `sb1_curve.py` is not edited and is not
used for the DR4 run.

## A2.4 What is not applied

No quality cut on the DR4 astrometry (no RUWE cut, no cut on astrometric errors or on the number of observations), no
proper-motion zero point and no frame correction. None was applied in the DR3 gate run, and the code applies none.
Positions, distances and radial velocities are Ou+24's file's, as A1 says.

## A2.5 New check K4, before any velocity is computed

Over all matched stars, the median absolute difference between the DR4 and the DR3 proper motion must be below
0.1 mas/yr in each component. K4 reads no velocity, no curve and no slope. A failure stops the run while the transport
is checked (the queries, the file, the mapping of column names). An error found there is repaired and the run is
repeated; the rule of A2.1 is never changed. If no error is found, the run goes ahead and K4's two values are printed
beside every SB1 output. K4 can never be the reason SB1 does not count.

## A2.6 What is reported, and no threshold

Counts, overall and in each of SB1's bins from 15 kpc outward: stars with no counterpart, with one, with several; stars
whose DR4 identifier differs from the DR3 one; stars taken from each table; stars dropped. **There is no match-fraction
threshold below which SB1 does not count.** Stated against interest: SB1 is expected to read against form B on the
outer slope (criteria section 0), so a rule that could void SB1 would be a way out. SB1 runs on whatever A2.1 matches.

## A2.7 One variant, reported, no weight

The same run restricted to stars with exactly one candidate. It is printed beside the scored run and decides nothing.

## A2.8 The measurement file for MWB1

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

Where the 3 % and 15 % come from: CFG532's criteria, "systematic fraction 3% at R <= 22 kpc and 15% beyond", with
"the authors state 1-5% to 22 kpc and 15% beyond". As in the rehearsal, the 3 % enters twice, once per bin and once as
the normalisation.

What this error model does, stated plainly because it cuts both ways. With it, MWB1's DR3 rehearsal of Ou+24's own
published curve reads NOT DIAGNOSTIC on every P2 row on both footings (`mwb1_dr3_rehearsal.out`): the 15-27.5 kpc
slope is -0.3251 +- 0.0737 against form B's band -0.1573 to -0.1374 (canonical), 2.3 sigma away, and the whole curve
gives chi-squared 8.3 for form B and 6.6 for the fitted NFW over 37 points. So under the sealed scorer the DR3 curve
does not separate form B from the NFW. The "Z -3.63 / -3.90" of criteria section 0 is CFG532's number for Ou+24
combined with Jiao+23 under CFG532's own convention; it is not this scorer's. With these errors SB1 on DR4 is likely
to read NOT DIAGNOSTIC as well, for and against, unless DR4 moves the curve.

**One variant, reported, no weight:** the same file with `curve.sigma_stat` set to the bootstrap half-width alone
(random errors only, CFG532's S1 convention), scored by MWB1 and printed beside the scored run. It decides nothing.

## A2.9 Transport and approval

The fetch is one archive step and needs the owner's approval with table names, row count and size before it runs
(about 120,309 rows). The identifiers are sent in batches (at most 1,999 per synchronous query, as Amendment 19 does for
the wide binaries) or as one uploaded list; the choice is transport and changes no row. Table and column names are read
from the data model ESA publishes with the release; a renamed table or column is mapped by name only.

## A2.10 An error in the sealed code's DR4 path, found before the data, and the corrected copy

Found on 2026-11-28 while this amendment was being written. `sb1_curve.py` reads the proper-motion file with every
column as a floating-point number, the identifier included. A Gaia identifier has up to 19 digits and a float64 holds
about 16, so most identifiers change when read and no longer match the catalogue's. The DR3 gate never ran that path
(it runs `--run dr3`). The path was tested on DR3 only, by a self-join (`sb1_a2_check.py`, output
`sb1_a2_check.out`): a proper-motion file built from Ou+24's own DR3 columns, in A2.3's layout, handed to the DR4 path.
- **A, the sealed code:** it matched 47,106 of 120,309 stars and went on with no error, on a disc sample of 20,372
  instead of 33,743. Of the 120,309 identifiers, 73,203 change when passed through float64.
- **The correction:** `sb1_curve_a2.py`, sha256
  4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa. It is `sb1_curve.py` with the identifier column
  read as exact integers (five lines in place of one, in the DR4 branch) and one line added to its header. `diff`
  shows those lines and no other.
- **B, the corrected copy on the DR3 gate:** `sb1_curve_a2.py --run dr3` reproduces the sealed gate outputs byte for
  byte (`sb1_dr3.json` sha256 d93125f1..., `sb1_dr3.out` sha256 d68e6832..., both as listed in GATE_SEAL.md): GATE
  PASS, chi2/N 0.72.
- **C, the corrected copy's DR4 path on the self-join file:** all 120,309 stars matched, and the curve, its
  percentiles, bins and slopes equal the DR3 gate run exactly (40 bins, largest difference 0 km/s).

**Decided here:** the DR4 run uses `sb1_curve_a2.py`. `sb1_curve.py`, GATE_SEAL.md and the gate outputs are not
edited. No Gaia DR4 byte existed when the error was found and corrected. Stated plainly: had it not been found, the
DR4 run would have built its curve from 39 % of the stars with no warning. These are DR3 code-path tests and say
nothing about DR4.

## Unchanged

FROZEN_CRITERIA.md, AMENDMENT_A1.md, GATE_SEAL.md, `sb1_curve.py` (kept as sealed; used for no DR4 run), the gate's
PASS, the timing rule of criteria section 7, and decision 2026-11-25: SB1 is one analysis among the qualifying ones for
row P2, never overrules a published analysis, and every SB1 output is reported, whatever it says.

## Sources

This folder (FROZEN_CRITERIA.md, AMENDMENT_A1.md, GATE_SEAL.md, `sb1_curve.py`, `sb1_curve_a2.py`,
`sb1_a2_check.py`, `sb1_a2_check.out`);
`closure_2026_11_24/MWB1_milky_way_dr4_scorer/` (FROZEN_CRITERIA.md, `mwb1_score.py`);
`prep_2026/gaia_dr4_prep/` (PREREGISTRATION_DR4.md Amendments 15 and 19; OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md);
ESA's page cosmos.esa.int/web/gaia/dr4 as it stood on 2026-11-28. PROVISIONAL: the cross-match table's column names,
which are not on that page and are fixed only when the data model is published.
