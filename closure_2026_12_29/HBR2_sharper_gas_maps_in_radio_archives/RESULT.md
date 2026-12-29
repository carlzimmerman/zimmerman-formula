# HBR2: are there sharper gas maps of the 143 ultra-diffuse galaxies than those on disk?

2026-12-29. A search, not a test: no frozen rules, no word. Follows [HBR1](../../closure_2026_12_27/HBR1_gas_maps_of_the_143/RESULT.md), which left the archives of the VLA, MeerKAT and GMRT unasked. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Lists of scans, catalogue rows and paper titles were read; **no map and no raw data were fetched, and no number of ours moves.**

## Answer
**Yes, there is unread data. The GMRT archive holds pointed observations of 18 of the 143 galaxies: 16 for certain on the gas line, two very likely. Sixteen of the 18 are new to our record.** For one of them a tilted-ring fit is already in print. The rest we found in no paper. They are raw telescope data, not maps: someone has to calibrate and image them before a tilt can be read.

The VLA archive could not be asked: NRAO has closed all its public services since 22 December 2026. The MeerKAT archive lists nothing without an account.

## The bar, fixed before any archive was asked
Sharp enough = 6 beams or more across the gas disc. UGC 8055, the one galaxy HBR1 could read a tilt from, has 6 to 10; [TLT1](../../closure_2026_12_10/TLT1_hud_tilt_audit/RESULT.md) found 2 to 3 too few. The size of each gas disc is taken from its gas mass (`hbr2_ask.py sizes`).

| beam | telescope that gives it | galaxies of 143 with 6 beams across |
|---|---|---|
| 16 arcsec | VLA as on disk (15 to 18) | 5 |
| 12 arcsec | MeerKAT, about 8 to 12 | 12 |
| 6 arcsec | VLA in its wider setting, or GMRT | 132 |
| 3 arcsec | GMRT, whole array | 143 |

The gas discs are 33 to 177 arcsec across, 47 in the middle. 136 of the 143 lie south of +30 degrees.

## What the GMRT archive holds
Its public search, asked at all 143 places (`hbr2_gmrt.py`): scans within 15 arcmin, at the galaxy's own gas line.

| galaxy | sample | across (arcsec) | proposal | minutes on it | channel (km/s) | note |
|---|---|---|---|---|---|---|
| AGC 252652 | C | 80 | 36_062 | 1858 (counted more than once, see the correction) | 1.7 | |
| AGC 749401 | A | 75 | 34_099 | 335 | 1.7 | **in print:** arXiv 2107.13630, a pilot study "for a larger survey" |
| AGC 181474 | C | 65 | 36_062 | 897 | 1.7 | listed there under the name AGC218147, same place |
| AGC 100288 | C | 64 | 36_062 | 918 | 1.7 | |
| AGC 232008 | A | 62 | 35_062 | 446 | 1.7 | |
| AGC 111947 | A | 61 | 35_062 | 441 | 1.7 | |
| AGC 334315 | A | 61 | 35_062 | 403 | 1.7 | a VLA cube of it is on disk: a cross-check |
| AGC 229200 | C | 60 | 36_062 | 910 | 1.7 | |
| AGC 191708 | C | 60 | 36_062 | 874 | 1.7 | |
| AGC 253921 | A | 53 | 37_037 | 815 | 1.3 | |
| AGC 239062 | A | 51 | 33_023 | 932 | 1.7 | |
| AGC 198563 | A | 48 | 39_003 | 329 | 1.7 | |
| AGC 198596 | A | 46 | 33_023 | 1158 | 1.7 | the VLA could make no image of it (HBR1) |
| AGC 219150 | A | 45 | 33_023 | 582 | 1.7 | |
| AGC 220258 | C | 135 | 28_056 | 256 | 1.7 | pointed at as VCC 169, a galaxy of the Virgo cluster's catalogue |
| AGC 748801 | A | 72 | 37_037 | not counted | | pointed at by name, in a wide band set 14 MHz off our line; very likely covers it |
| AGC 219247 | A | 54 | 37_037 | not counted | | the same, 13 MHz off |
| UGC 8055 | C | 177 | 08ABA01 | 613 | 1.6 | known: the FIGGS map HBR1 used |

Others: AGC 208457 lies in a mosaic of the NGC 3166/9 group (17_004, known from its papers). AGC 219641 and AGC 333253 lie 11 and 13 arcmin off other pointings, near the edge of the dish's view. AGC 114634 has a scan with channels too wide (13 km/s).

By their cycle numbers the proposals are from about 2015 to 2021, so they should be past the archive's closed time; that was not checked galaxy by galaxy. Fetching needs a free account there. How large the files are was not looked up.

## Correction, the same day: the minutes of proposal 36_062, and the file sizes
- **AGC 252652 is not "the deepest", and the first set named below does not have 31 hours on it.** The archive's minutes for proposal 36_062 count more than one recorder: observation 11202 has files from two recorders, each listed twice in the archive's cart, and 1858 minutes cannot be one sitting of a telescope. The same holds for the about 900 minutes of AGC 181474, 100288, 229200 and 191708. Their true time on the galaxy is probably about 7.5 hours each, like the galaxies of proposal 35_062; it is not known exactly until a file is read.
- **File sizes, read in the archive's cart with an account (nothing fetched):**

| galaxy | observation | file | GB |
|---|---|---|---|
| AGC 749401 | 10329 | 34_099_10jun2018.lta | 12.5 |
| AGC 334315 | 10862 | 35_062_02feb2019_gsb.lta | 7.1 |
| AGC 334315 (with AGC 111947) | 10868 | 35_062_04feb2019_gsb.lta.1 | 7.9 |
| AGC 334315 (with AGC 111947) | 10868 | 35_062_04feb2019_gsb.lta | 9.2 |
| AGC 252652 | 11202 | 36_062_23jun2019_gsb.lta | 15.8 |
| AGC 252652 | 11202 | 36_062_23jun2019_gwb.GWB1.lta | 63.4 |

- Each is offered raw in the telescope's own format or as raw FITS. **Calibrated data and images are not offered for any of them**, so each needs calibrating and imaging in full. The account's limit is 1024 GB a month.
- Proposal 34_099 holds three galaxies: AGC 749401, AGC 121790 and AGC 242019 (the last two are not among the 143).

## What is in print about them
- **AGC 749401** (and AGC 121790, not one of ours): arXiv 2107.13630 fits tilted rings to its GMRT cube and shows a rotation curve. The tilt and the curve stand in figures; they were not read off here. It is the second galaxy of the 143 with a tilt from its own gas in print.
- A search of arXiv abstracts since 2019 for ultra-diffuse galaxies with GMRT found no paper on the other fifteen. Such a search can miss papers.
- NED lists papers for 124 of the 143 (`hbr2_ask.py ned`); SIMBAD did not answer. Among the 40 papers that name only a few of ours, none but the above brings a new gas map of an ultra-diffuse galaxy.

## Seen in passing, in titles only, not checked
These bear on whether a galaxy belongs in a sample of lone galaxies at rest:
- AGC 208457 (C) is called a tidal dwarf candidate of the NGC 3166/9 group (arXiv 1605.04386).
- AGC 229398 (C) is called a likely tidal dwarf, with VLA data (arXiv 2304.08552).
- AGC 220258 (C) is VCC 169 and is named in a paper on gas stripped from diffuse galaxies in the Virgo cluster.
- AGC 191708 (C) is named in the lists of the SAGA survey of satellites; as a satellite or as a background galaxy was not looked up.

## What it would take
1. An account at the GMRT archive, and the raw data of a first few. A good first set: AGC 749401 (a curve in print to check our reduction against), AGC 334315 (a VLA cube on disk to check against), AGC 252652.
2. Calibrating and imaging each: heavy work, days for the first one. Rules for reading a tilt, and tests on made-up skies, come before any real cube is looked at, as for the Apertif cube in HBR1.
3. Not known until one is reduced: whether the data are deep enough to hold 6 beams across. The paper in print did get a tilted-ring fit from 335 minutes.

## Not looked at
- **VLA archive:** NRAO's status page tells of an incident declared on 22 December 2026; every public service answers "offline". Unpublished VLA observations would not show here.
- **MeerKAT archive:** its list of observations asks for a sign-in.
- **Apertif:** the second release adds one cube within half a degree of one galaxy (AGC 321442, near an edge). Its storage server was not tried again.
- Westerbork's older years; the reduced cubes of the GMRT archive survey (GARCIA).

## Files
`hbr2_ask.py` (`sizes`, `books`, `apertif`, `ned`) with `hbr2_sizes.out`, `hbr2_books.out`, `hbr2_apertif.out`, `hbr2_ned.out`; `hbr2_gmrt.py`, `hbr2_gmrt.out`; `hbr2_titles.out`, `hbr2_arxiv.out` (titles only).
Sources: GMRT Online Archive (public search); NED; OpenAlex and arXiv (titles, abstracts); ASTRON's Virtual Observatory; arXiv 2107.13630, 1605.04386, 2304.08552.
