# OORT2S: scouting a larger catalogue of original cometary orbits

**PROVISIONAL.** A look-up, not a result. No catalogue data file, table or archive was downloaded; only landing pages,
abstracts, catalogue descriptions and column listings were read. Every claim below carries the URL or arXiv id it came
from. Web page summaries can be wrong; each line should be checked at its source before a fetch is approved.

- Scan time (UTC): 2026-12-04, 02:14 to 02:17
- Purpose: OORT1 (`../OORT1_oort_cloud_efe_test/RESULT.md`, addendum) ended NO POWER at N = 81 (JPL SBDB proxy) and
  N = 87 (J/MNRAS/472/4634, original orbits). Its forecast puts a decisive run near N = 230 dynamically new comets after
  cuts, each with an original barycentric 1/a, a quality class and the angular elements for the aphelion direction.
- Web searches run (generic wording only):
  1. CODE catalogue of cometary orbits and their dynamical evolution Krolikowska Dybczynski
  2. Oort spike comets original 1/a catalogue VizieR Krolikowska
  3. VizieR J/A+A/640/A97 cometary orbits dynamical evolution
  4. Marsden Williams Catalogue of Cometary Orbits 2008 17th edition original 1/a quality class
  5. Nakano Notes original reciprocal semimajor axis long-period comets compilation
  6. Minor Planet Center CometEls.txt comet orbital elements file format original future 1/a
- Pages opened: arXiv 2508.20780 (abstract and HTML), arXiv 2005.09698 (ar5iv HTML), arXiv 1901.01722 (abstract),
  arXiv 2308.03886 (abstract); `https://apollo.astro.amu.edu.pl/CODE/` (index, about.php, search.php, changelog.php);
  `https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/633/A80` and the column pages of its `table1` and
  `tablea4`; `https://dc.g-vo.org/rr/q/lp/custom/CDS.VizieR/J/A+A/633/A80`; the MNRAS landing page of 472, 4634;
  `https://tamkin3.eps.harvard.edu/services/CCat.html`; `https://www.oaa.gr.jp/~oaacs/nk.htm` (first third only);
  `https://docs.minorplanetcenter.net/mpc-ops-docs/orbits/comet-orbit-format/`.
- Could not open: the primary CDS archive ReadMe files (`cdsarc.cds.unistra.fr/ftp/J/A+A/633/A80/ReadMe` and
  `.../J/MNRAS/472/4634/ReadMe` both HTTP 404, as OORT1 also found on 12-03); the CDS catalogue page (redirects to a
  script-only viewer at `vizier.idia.ac.za` that shows no metadata); a CfA VizieR metadata page for J/MNRAS/484/3463
  (server database error, so its existence is UNKNOWN); a CfA keyword listing for the author name (returned empty, unlike
  OORT1's listing on 12-03). The full text of the MNRAS 472, 4634 page was only partly read.

## Candidates

| # | Catalogue, reference | Host, landing page | Comets; Oort spike with original orbits | Columns (as stated) | Format, size | Licence / terms | Overlap with the 100 of J/MNRAS/472/4634 |
|---|---|---|---|---|---|---|---|
| 1 | **CODE, Catalogue of Cometary Orbits and their Dynamical Evolution**, v3.4.0 (2025-07-31). Krolikowska & Dybczynski 2020, A&A 640, A97 (arXiv 2005.09698); update Dybczynski & Krolikowska 2025, A&A 702, A143 (arXiv 2508.20780, doi 10.1051/0004-6361/202556678) | IOA UAM / CBK PAN. `https://apollo.astro.amu.edu.pl/CODE/` (answered 12-04); mirror `https://code.cbk.waw.pl/` (named in arXiv 2508.20780 data statement; timed out for OORT1 on 12-03; not tried here). Older address `http://pad2.astro.amu.edu.pl/comets` (arXiv 2005.09698) | 369 comets, 983 solutions (arXiv 2508.20780 abstract; changelog). Oort spike (1/a_ori < 100e-6 au^-1): 277 bound + 18 hyperbolic = 295; bound split 138 at q < 3.35 au and 139 at q >= 3.35 au (arXiv 2508.20780 Sect. 2 and Table 2, as summarised). "Almost complete" for a_ori > 10,000 au, discovered 1900-2021 (about.php) | Five orbit stages per solution (previous, original at 250 au barycentric, osculating, future, next) with uncertainties from a 5,001-clone swarm (about.php; arXiv 2005.09698 Sect. 3, 5). Original 1/a with uncertainty: yes (arXiv 2508.20780 Table 4). Browse table: designation, model, class, n obs, data interval, epoch, T, q, e, omega, Omega, i, 1/a (osculating, heliocentric, reduced precision). "class" codes look like 11a+, 21a, 42a, 63a; reading the tail as the Krolikowska-Dybczynski 2013 quality class (1a+, 1a, 1b, 2a ...) is MY GUESS, not stated on any page read. Preferred-orbit flag: yes. NG category (1-4): yes (arXiv 2005.09698 Sect. 6). Discovery year: in the designation. Search form filters original stage, q, e, i, Omega, omega, a, data arc, model | Search results download as plain text "at full precision" with uncertainties; clone swarms as text (about.php; arXiv 2005.09698 Sect. 5.2). No bulk file named. Size: UNKNOWN | Not stated. Anonymous users see "a slightly narrowed subset"; some objects "might be partially embargoed"; login by request to the authors (about.php) | Probably almost all: KD2017 is one of the series that built CODE (arXiv 2005.09698 Sect. 1) and its sample (q > 3.1 au, discovered 1901-2010, plus 6 later) lies inside CODE's coverage. Not counted |
| 2 | **J/A+A/633/A80**, "122 long-period comets non-gravitational param.", Krolikowska 2020, A&A 633, A80 | CDS VizieR; CfA mirror page `https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/633/A80` (answered); VO record `https://dc.g-vo.org/rr/q/lp/custom/CDS.VizieR/J/A+A/633/A80` | Oort-spike comets with q < 3.1 au. Tables: table1 122 rows (comet list); table3 107; tablea1 76, tablea2 52, tablea3 120, tablea4 167 rows (a1-a4 = 415 rows, several models per comet). Distinct comets across a1-a4: UNKNOWN | tablea4 columns: designation, osculating q, T, NG key z (1-4), data arc, N obs, model GR/NG, Q*GR, Q*NG, **Qlnew** (KD 2013 quality class), RMS, preferred-orbit flag, **1/a_ori and its error, 1/a_fut and its error** (unit shown as 1e-8 au^-1 by the summary; to check, OORT1's twin table used 1e-6). **No i, Omega, omega** in tablea4. table1: designation, sample A/B/C, model, quality, preferred "new"/"old" | Tab-separated via VizieR ASU, as OORT1 used. Size UNKNOWN (likely tens of kB, by analogy with OORT1's 20-23 kB tables: an inference) | CDS standard terms; not read | None by construction (q < 3.1 au here, q > 3.1 au there) |
| 3 | **J/A+A/567/A126**, Warsaw Catalogue of cometary orbits, Krolikowska 2014 (arXiv 1407.0553) | CDS VizieR (seen by OORT1 on the CfA mirror, 12-03; not reopened here) | 119 near-parabolic comets of all q, several models per comet (OORT1 Amendment A1, from the mirror's metadata) | Quality table and original barycentric orbits (per OORT1 A1) | VizieR; size UNKNOWN | CDS standard terms; not read | Partial; 2006-2010 observed comets, mixed q. Superseded by CODE |
| 4 | **Marsden & Williams, Catalogue of Cometary Orbits, 17th ed. (2008)** | IAU CBAT. `https://tamkin3.eps.harvard.edu/services/CCat.html` | 3,815 orbit sets, 2,844 comets; original and future 1/a for 426 highest-quality long-period comets (CBAT page) or 499 (CBET 1415, per a search summary, not opened) | Quality classes of Marsden-Sekanina-Everhart 1978 (1A, 1B, ...), not the KD 2013 scale (search summary) | Printed volume; 1/a table "by e-mail". Not machine-readable as stated | Sold: US$60 printed, US$80 by e-mail (CBAT page) | Large, through mid-2008. Out of date (pre-2008), paid, and not a public download: not a candidate for an approval line |
| 5 | **MPC comet orbit files** (CometEls.txt and the export formats) | Minor Planet Center. Format page `https://docs.minorplanetcenter.net/mpc-ops-docs/orbits/comet-orbit-format/` | All comets (osculating) | Osculating heliocentric elements only; **no 1/a field and no quality class** in either documented format. MPC gives original 1/a in individual MPECs (arXiv 2308.03886, per summary), not as a bulk table | Text; size not read | Not read | Not useful as a source of original orbits |
| 6 | **Nakano Notes** (S. Nakano) | `https://www.oaa.gr.jp/~oaacs/nk.htm` (index; only the first third of the page was read) | One note per orbit; no compilation file seen; a secondary paper puts C/ comets at 439, some with 1/a and no uncertainties (search summary of arXiv 1901.01722; not checked) | Original 1/a for some comets, no uncertainty for some; values reported systematically lower by about 10e-6 au^-1 than CODE (Krolikowska & Dones 2023, per a search summary of arXiv 2407.06166; not checked) | HTML notes, one per comet; no bulk download seen | Not read | Unknown. Would need scraping of thousands of pages and has no KD-style quality class: not recommended |
| 7 | Krolikowska & Dybczynski 2019, MNRAS 484, 3463 (arXiv 1901.01722), LPCs discovered 1801-2017 with original semimajor axes | Paper; any VizieR table UNKNOWN (CfA metadata page errored) | "Full sample" 1801-2017 (abstract); count not in abstract | Not seen | UNKNOWN | UNKNOWN | Its comets feed CODE |
| 8 | Krolikowska & Dones 2023, A&A 678, A113 (arXiv 2308.03886) | Paper only | 32 Oort cloud comets with q > 3 au discovered far from the Sun | Not seen | None stated | - | Small; in CODE |

## Recommendation (PROVISIONAL)

**CODE alone** (candidate 1) is the only public source found that can plausibly pass 230 comets after OORT1-like cuts. It
lists 295 Oort-spike comets (1/a_ori < 100e-6 au^-1, hyperbolic included) out of 369, with original barycentric orbits
at 250 au, 1/a uncertainties and a preferred solution per comet, across all perihelion distances, discovered 1900-2021.

Expected count after cuts like OORT1's (original 1/a in [-200, +100) x 1e-6 au^-1, good quality classes, one preferred
solution per comet): **about 250-290**, if the quality cut removes 2-15 % (an estimate, not checked: the quality mix of
CODE was not seen). At q >= 3.35 au alone (the cleanest half, closest to OORT1's large-q sample) about 139-160, which
would NOT reach 230. So the 230 gate is passed only by keeping the small-q comets, whose original 1/a depends on the
non-gravitational model (Krolikowska 2020 reports a shift of about 10e-6 au^-1 in the 1/a_ori distribution between
gravitational and NG models; VO record of J/A+A/633/A80).

Runner-up combination, all on VizieR (already used): J/MNRAS/472/4634 (100 comets, q > 3.1 au) + J/A+A/633/A80 (Oort
spike at q < 3.1 au, with Qlnew and 1/a_ori). Distinct comets in J/A+A/633/A80's appendix tables are UNKNOWN, so the
total is UNKNOWN, likely near or under 230; it lacks i, Omega, omega, which would have to come from the JPL SBDB table
OORT1 already holds (osculating, not original, angles).

### Main risks

1. **Directional selection by discovery epoch and survey.** CODE is "almost complete" by discovery, so the aphelion
   directions carry the sky coverage of the discovery surveys (more comets found from one hemisphere in recent decades).
   OORT1's test is a pattern in Galactic latitude, so this is the confounder that matters most; the twins and mocks would
   need a discovery-selection model, not an isotropic one.
2. **Small-q comets and non-gravitational forces.** Half the spike is at q < 3.35 au, where 1/a_ori moves with the NG
   model. A cut by NG category (1-4) or a q split would be needed, and each cut pulls N back toward 140-200.
3. **Quality class is not documented on the pages read.** The "class" column codes (11a+, 21a, 63a ...) have no legend
   on the site; reading them as KD 2013 classes is a guess. J/A+A/633/A80 and J/MNRAS/472/4634 carry Qlnew explicitly
   and could cross-check it for the comets they share.
4. **Access.** Anonymous users get "a slightly narrowed subset" and some objects may be embargoed; the anonymous row count
   is UNKNOWN. There is no bulk file; the download is a search-form result whose exact URL and size were not seen. The
   mirror `code.cbk.waw.pl` timed out for OORT1.
5. **Overlap.** CODE contains (almost certainly) all 100 comets of J/MNRAS/472/4634, so a CODE run is not independent of
   the OORT1 addendum; it is a superset, and its large-q half largely repeats N = 87.
6. **Dynamically old contamination.** CODE also holds comets with a_ori 1,300-5,000 au; the 1/a cut removes them, but
   its window ([-200, +100) x 1e-6) should be frozen before the fetch.

### The line the owner would need to approve (recommended source only)

> fetch the CODE "Search" result as plain text (original-stage orbits, preferred solutions, all comets visible to an
> anonymous user; exact query URL UNKNOWN) from apollo.astro.amu.edu.pl/CODE (IOA UAM / CBK PAN), about UNKNOWN size,
> about 369 rows (one per comet; up to 983 if all solutions; anonymous subset count UNKNOWN)

## What this scout did not check

- The CODE download itself (format, columns of the text file, whether the original-stage angular elements are in it,
  size, anonymous row count). The papers say all elements of each stage are in the database; that the text export
  carries them is UNKNOWN.
- The legend of the CODE "class" column.
- The number of distinct comets in J/A+A/633/A80 tables a1-a4, and the 1/a unit there (the summary said 1e-8 au^-1).
- The CDS primary ReadMe files (404 at scan time).
- Whether a VizieR table accompanies MNRAS 484, 3463 or A&A 640, A97 (none found).
- Terms of use of CODE (not stated on the pages read).
