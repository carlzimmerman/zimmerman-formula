# WBC18: the 185 audited companions that were never published

Checked 2026-12-21 and 22 with the checks of the published lists (WBC14) and a wider search of older catalogues. The rules were
committed first (`FROZEN_CRITERIA.md`, 71dbd513d0; four addenda, 09008edcba, ddc8a3e99f, bafcaaec63 and e78803c678, each before its own
numbers). Nothing here is published, and the published records were not touched.

## Result

**79 of the 185 stars pass**, listed in `WBC18_clean_list.csv`:

| group (never merged) | stars |
|---|---|
| bound to the host pair under Newton | **71** |
| bound only under the framework's law, as the published method measures it | **8** |

**One check is still open for all 79.** SIMBAD's position search failed on all three of its servers (last try 2026-12-21, 23:47), so
the verdict reads `PASS_SIMBAD_PENDING`, not `NEW`. I expect little change. The check looks for double-star names, and SIMBAD takes
those from two catalogues, the Washington one and CCDM; none of the 79 is in either (`WBC18_wds.csv`, `WBC18_ccdm.csv`). SIMBAD's name
service has answered for all 79 (addendum B): 58 have no entry, 21 have one, none with a double-star name. The same questions bring
back all 10 known doubles and 87 of 91 other known entries. Only an entry without a Gaia id could still turn up by position.

| outcome of the 185 | stars |
|---|---|
| pass | 79 |
| already in SUPERWIDE, tables 7 and 8 (one of the five catalogues named in the task) | 24 |
| already in another public catalogue, 66 of them in the resolved triples of Shariat+2025 | 70 |
| already public in this programme's own Skydex entry | 3 |
| Pan-STARRS position does not fit the Gaia motion | 3 |
| fail the parallax rule (below) | 6 |

`WBC18_verdicts.csv` has one row per star with the verdict, every reason, the group and the values behind it.

**The 8 framework-only stars do not support the framework's law.** The published method measures a companion's speed against the
nearer star of the host pair. In these 8 systems that star itself moves around its own partner at 0.3 to 1.1 km/s, while the
companions exceed the Newtonian escape speed by at most 0.12 km/s. Measured against the centre of mass of the pair, 7 of the 8 are
ordinary Newtonian companions and 1 (2165408058356361728, speed error 0.19 km/s) is bound under neither law. This test (S1) was
announced in the criteria; it moves no star between the groups above.

**The published lists used a narrower search.** With the same five catalogues but without SUPERWIDE 7 and 8 and without the extra ones,
170 stars would pass here; with SUPERWIDE 7 and 8, 147; with everything, 79. The same wider search finds **130 of the published 262 and
52 of the published 98** in older lists (stars that Kervella+2022 only names as unrelated neighbours are not counted there).
`WBC18_published_lists_check.csv` has one row per published star, `WBC18_published_lists_hits.csv` one row per listing, counted or not,
with the partner's id and the separation. Two of the 52, 3622911017048663936 and 972890704787531520, are in Nagarajan & El-Badry 2024
only.

## The 6 parallax failures (not part of the 179)

| star | companion parallax | host parallax | why |
|---|---|---|---|
| 5303232725839701760 | 7.314 ± 0.005 | 7.516 ± 0.005 | differ by 4.0 sigma |
| 220613370278272000 | 5.842 ± 0.043 | 5.580 ± 0.029 | differ by 3.6 sigma |
| 2728913196429068416 | 8.018 ± 0.080 | 8.350 ± 0.020 | differ by 3.4 sigma |
| 5774053466086265600 | 6.201 ± 0.016 | 6.364 ± 0.009 | differ by 3.1 sigma (framework-only) |
| 1834966129443690112 | 1.03 ± 1.45 | 5.073 ± 0.010 | parallax too uncertain (below 5 sigma) |
| 4520329869337870336 | 1.85 ± 1.08 | 4.929 ± 0.026 | parallax too uncertain (below 5 sigma) |

Milliarcseconds; the sigma includes the rule's 0.05 mas floor.

## Controls

| check | control | result |
|---|---|---|
| **catalogues, id chain DR4 to DR3 to DR2** | **the 14 known duplicates must be flagged** | **14 of 14** |
| same, by position only | the 14 | 14 of 14 |
| same, chain cut after the DR4 id (the old error) | must miss them | 0 of 14 found |
| same, positions shifted by 60" | must find nothing | 0 matches |
| parallax rule | the 304 stars of version 1.0 | 304 of 304 verdicts agree |
| Washington Double Star catalogue | 18 and 7 stars rejected by WBC14 and WBC16 | all 25 flagged, 0 of 430 others (published rule) |
| decoys in the star's own field | 8 shifted motions, 184 fields | 0 chance companions; all 185 real ones recovered |
| ESA and GAVO copies of DR4 | same result needed in 10 fields | same in 38 of 38 |
| Pan-STARRS | 12 passed and 19 rejected stars of WBC14 | 31 of 31 agree |
| velocities | 261 published classes of WBC17 | 261 of 261 agree |
| literature | known id found in Zenodo and OpenAlex | found |
| eight more tables (addendum C) | 5 published stars that the session for the corrected records had found there | 5 of 5 found again; 0 with positions shifted by 60" |
| published lists, listing by listing | that session's own tables, made with separate code | all 292 pairs of star and publication are the same |
| three lists of companions of TESS host stars (addendum D) | complete tables, 5 test rows each | complete; 5 of 5 found again; 0 with positions shifted by 60" |
| SIMBAD by name (addendum B) | the 10 known doubles of WBC14 | 10 of 10 come back as doubles |

Second look with separately written code: astropy positions against the big catalogues (0 of the 79 found, known repeats found
again; only 3 of the 79 have a Washington system nearby, each time the host pair itself), 10 random stars of the clean list and 4 known
repeats asked directly at the catalogue server (as expected), the DR2 ids of all 185 confirmed by position (within 0.004"), groups
recomputed in SI units (184 of 185 agree; 569339597744890624 sits on the line), and the count of 79 redone from the evidence tables.

## Things to know

- **SUPERWIDE 7 and 8** list pairs with uncertain parallaxes. They are published, so they count, as the criteria say. 15 stars fail for
  this reason alone.
- **5586786565496589824** fails only because Kervella+2022 lists it as an unrelated neighbour of two other stars (scores 0.010 and
  0.000). The rule is literal, so it stays out; put back, the count is 80. It is the only one of the 185 that is framework-only
  both ways, but at 0.35 ± 0.08 km/s against 0.32 it is within error of Newtonian.
- **3066292635695752576** (magnitude 8.5) stays in although Kervella+2022 names it: only as a star that survey looked at, with no
  partner. I settled this reading after seeing the case. It is Newtonian-bound to the nearer host star but not to the centre of mass.
- **Velocities:** 22 of the 79 have usable velocities on both sides, and all 22 agree with their hosts. Among all 185 one disagrees,
  3332940045271981056 (82 against 16 km/s); it is catalogued anyway, so the count is the same with and without the velocity flag. The
  earlier quick test counted 67 testable stars; the published rule accepts 50 (velocity error at most 5 km/s, clean flags).
- **Pan-STARRS:** 30 of the 79 lie south of -30 degrees, outside its sky (`NO_PS1`), which the published rule allows. The control was
  extended to all 32 stars WBC14 had rejected.
- **One pair, two companions:** 5970999977423427840 and 5971001592334974848 share a host pair, so this may be a quadruple.
- **Other people's lists of this month:** 50 small files from two GitHub projects and four Zenodo records on Gaia DR4 companions name
  none of the 185 stars or their hosts. This was a quick look, not a search of everything published since the data came out.
- **Eight more tables (addendum C), added after the result was known:** none of the 185 is in them with its host, so the count is 79
  with and without them. Medan & Lepine 2023, a list of pairs closer than 2.5", puts 5 of the 79 next to another star, with
  contamination factors of 1.2 to 2.6 against the authors' limit of 0.00193: chance neighbours by their own measure.
- **6778010592741413376 is TOI-168**, a star TESS listed as a possible planet host. Lists of companions of such stars name the planet
  host first, so they would name our host pair as the companion. Three of them (addendum D: Behmard+2022, Mugrauer+2022 and 2023)
  contain no star of any of the 545 systems, these 185 and the 360 published ones; nor do the four lists of addendum C that give no
  primary. Behmard+2022 does not say for which year its positions hold, so 2000 and 2016 were both tried; the addendum said 2000 only,
  and a second try can only add matches.
- **A look-up that was incomplete, now repaired:** Kervella's largest table is asked star by star. The part in which a companion is the
  survey's own target had stopped after 4 of 12 requests, and the script did not notice. Asked again in full (23:22): one row more, for
  one published star, and no verdict changed. The script now refuses an incomplete set.
- **Data routes:** 146 of the 184 fields come from GAVO's copy of DR4 because ESA answered slowly. The 737 MB pair file of Zavada &
  Piska was not downloaded; their own short version was used.

## How firm the groups are (79 stars)

| test | what changes |
|---|---|
| S1, centre of mass of the pair | framework-only to Newtonian: 883786346895699712, 1018164126852111488, 764654850436172160, 6307971841471500416, 6037165602193991168, 5971001592334974848, 6641632839787760256. To not bound: 2165408058356361728 and, from Newtonian, 3066292635695752576 |
| S2, speed 2 sigma lower | framework-only to Newtonian: 2165408058356361728, 883786346895699712, 6037165602193991168, 5971001592334974848 |
| S2, speed 2 sigma higher | Newtonian to framework-only: 4899003082670348928, 2881631723690061440, 2394018039261076864, 4638340967718594176. Framework-only to not bound: 2165408058356361728, 6307971841471500416 |
| S3, error-weighted host distance | framework-only to Newtonian: 2165408058356361728 |
| alternative a0 (1.13e-10) | nothing |

All 185 stars: columns `S1_group` to `S3_group` of `WBC18_verdicts.csv`. Speeds and separations are in the plane of the sky only.

## Open points

1. SIMBAD by position, when a server is back: `wbc18_simbad.py CACHE ask`, then `wbc18_final.py`. In the published run this step
   removed nothing that the Washington catalogue had not removed already.
2. WBC14 dropped 13 stars for "no Pan-STARRS detection". Asked again, 11 are there and fit: those look-ups had failed. They would need
   the wider catalogue search first (`WBC18_ps1_control.csv`).

## Files

Evidence per step: `WBC18_*.csv`. Scripts, in order: `wbc18_get_gaia.py`, `wbc18_get_catalogues.py`, `wbc18_extract_er21.py`,
`wbc18_kervella3.py` (downloads); `wbc18_groups.py` (steps 0 and 9, groups), `wbc18_published.py` (1), `wbc18_catalogues.py` (2, 4),
`wbc18_wds.py` (3), `wbc18_simbad.py` (5), `wbc18_literature.py` (6), `wbc18_fields.py` (7), `wbc18_ps1.py` (8), `wbc18_more.py`
(addendum A), `wbc18_simbad_name.py` (addendum B), `wbc18_eight.py` (addendum C), `wbc18_toi.py` (addendum D), `wbc18_ccdm.py`
(information only), `wbc18_final.py` (verdicts, no network), `wbc18_published_check.py` (the published lists, information only). Each
script states its usage at the top. Raw downloads are not in the repository. Gaia ids are text in every file. In
`WBC18_simbad_by_name.csv`, `NO_ANSWER` stands for 61 stars that fail anyway and were not asked by every name.
