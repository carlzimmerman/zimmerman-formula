# GLN1C: second, independent reference check for the GLN1 draft note (2026-12-04)

> **PROVISIONAL.** Every page below was read through a web summariser (a small model answering questions about a
> fetched page) or seen as a search-engine result. Summarisers can drop, reorder or re-type characters. Each MATCH
> below is two reads agreeing: the first look-up (`closure_2026_12_04/QAC4_glide_prior_art/PRIOR_ART.md`, plus
> `closure_2026_12_04/QAC3_collaboration_glide_paper_read/READ.md` for [1]), which read arXiv abstract and HTML pages,
> and this one, on a different page wherever one could be read (Crossref public record, ar5iv HTML, ESA page). Where
> only an arXiv page exists, the arXiv page was re-read and the entry says "same site". **A person should still check
> every entry before publication.** Nothing here was filled from memory. No file was downloaded (no PDF, no data file);
> no account, log-in, form or terms. Neither the note's kit nor the first look-ups were edited. Each paper's
> statements are given as the page shows them; nothing is graded.

Note checked: `closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_quasar_glide_2026.tex` (26 numbered references;
the bracketed labels after each entry are the first look-up's status words and are not checked as fields).

## Pages used as second sources (abbreviations)

| tag | page | what it is |
|---|---|---|
| CR | `https://api.crossref.org/works/<DOI>` | Crossref public metadata record (abstract included for MacMillan et al. 2019) |
| ar5iv | `https://ar5iv.labs.arxiv.org/html/<id>` | HTML rendering of the arXiv text (different host from the first look-up's arxiv.org pages) |
| ESA-papers | `https://www.cosmos.esa.int/web/gaia/dr4-papers` | ESA list of official Gaia DR4 papers (titles and arXiv numbers; no authors shown) |
| arXiv-abs | `https://arxiv.org/abs/<id>` | arXiv abstract page (same site as the first look-up) |
| arXiv-HTML | `https://arxiv.org/html/<id>v1` | arXiv HTML full text (same site as the first look-up) |
| search | web-search result summary | not a page read; used only to find DOIs |

Pages that failed or were refused: the Semantic Scholar metadata service (the request was refused by this session's
permission layer before any request was sent; not retried); one Crossref record call returned HTTP 429 and succeeded
on the single retry; ar5iv for 2612.03621 redirects to the arXiv abstract page (no ar5iv rendering of December 2026
papers); a Crossref bibliographic search returned unrelated items. The A&A publisher pages were not tried (the first
look-up recorded HTTP 403 there).

Verdict words: **MATCH** (second page agrees; "case only" = same words, different capitalisation or punctuation),
**DIFFERS** (both readings given), **NOT READ** (no second page reached for that field). "(same site)" marks a MATCH
whose second read was on arxiv.org, the first look-up's site. Fields the note does not print are listed separately as
"not printed; seen".

---

## A. Reference list as printed (26 items), field by field

| # | printed | authors | year | label / title | journal | vol | art. / page | DOI | arXiv | other printed field | pages used |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | Gaia Collaboration (Klioner et al.) 2026, DR4 (arXiv 2612.06165) | MATCH (arXiv-abs: "Gaia Collaboration", then S.A. Klioner, E. Gerlach, L. Lindegren, ...; 452 authors) (same site) | MATCH (v1 3 Dec 2026) | MATCH ("Gaia Data Release 4: Global patterns in the quasar proper motions", arXiv-abs; ESA-papers lists "Global Patterns in the Quasar Proper Motions" as a DR4 paper) | n/a | n/a | n/a | n/a | MATCH (ESA-papers and arXiv-abs) | - | ESA-papers, arXiv-abs |
| 2 | Akhmetov, Crosta, Lattanzi et al. 2026 (arXiv 2612.03621, submitted 2026-12-02) | MATCH (arXiv-abs: V. Akhmetov, M. Crosta, M. G. Lattanzi, B. Bucciarelli, L. Filipello, W. Beordo, U. Abbas) (same site) | MATCH | not printed; seen: "Low-frequency stochastic gravitational-wave background searches with Gaia DR4: astrometric systematics and sensitivity" | n/a (no journal-ref) | n/a | n/a | n/a | MATCH (same site; ar5iv redirects to arXiv-abs) | submitted 2026-12-02: MATCH (v1 Wed 2 Dec 2026) | arXiv-abs, arXiv-HTML |
| 3 | Gaia Collaboration (Klioner et al.) 2021, EDR3, A&A 649, A9; arXiv 2012.02036 | MATCH (CR: "Gaia Collaboration" group author, then Klioner, S. A.; 417 authors) | MATCH (CR: online 2021-04-28) | MATCH ("Gaia Early Data Release 3", subtitle "Acceleration of the Solar System from Gaia astrometry", CR and ar5iv) | MATCH | MATCH (649) | MATCH (A9) | not printed; seen on CR: 10.1051/0004-6361/202039734 | MATCH (ar5iv) | - | CR, ar5iv |
| 4 | Titov, Lambert & Gontier 2011, A&A 529, A91; arXiv 1009.3698 | MATCH (CR, ar5iv: O. Titov, S. B. Lambert, A.-M. Gontier) | MATCH (CR: 2011-04-08) | not printed; seen: "VLBI measurement of the secular aberration drift" | MATCH | MATCH | MATCH | not printed; seen on CR: 10.1051/0004-6361/201015718 | MATCH (ar5iv, same title and authors as CR) | - | CR, ar5iv |
| 5 | Titov & Lambert 2013, A&A 559, A95; arXiv 1310.2723 | MATCH (CR: O. Titov, S. Lambert) | MATCH (CR: online 2013-11-19) | not printed; seen on CR: "Improved VLBI measurement of the solar system acceleration" (a search summary gave "On the VLBI measurement of the Solar System acceleration", the arXiv title; not read on a page here) | MATCH | MATCH | MATCH | not printed; seen on CR: 10.1051/0004-6361/201321806 | **NOT READ** (CR gives no arXiv id; only a search summary links 1310.2723 to this DOI) | - | CR |
| 6 | Xu et al. 2012; MacMillan 2014; Titov & Lambert 2016 | Xu et al.: MATCH (CR: M. H. Xu, G. L. Wang, M. Zhao). MacMillan 2014: **NOT READ**. Titov & Lambert 2016: **NOT READ** | Xu 2012: MATCH (CR: 2012-08). MacMillan 2014: **NOT READ** (a search summary names a 2014 AGU talk by MacMillan, a PDF, not opened). Titov & Lambert 2016: **NOT READ** (a search found no 2016 paper by them) | not printed; Xu et al. seen on CR: "The solar acceleration obtained by VLBI observations" | not printed; Xu: A&A (CR) | not printed; Xu: 544 | not printed; Xu: A135 | not printed; Xu: 10.1051/0004-6361/201219593 (CR) | n/a | - | CR, search |
| 7 | Truebenbach & Darling 2017 (arXiv 1710.02099) | MATCH (ar5iv: Alexandra E. Truebenbach, Jeremy Darling) | MATCH (by the arXiv id 1710 only; no date returned) | not printed; seen: "The VLBA Extragalactic Proper Motion Catalog and a Measurement of the Secular Aberration Drift" | not printed (ar5iv: "Submitted to ApJS"; no journal record read) | - | - | - | MATCH (ar5iv) | - | ar5iv |
| 8 | Titov & Krasna 2018 (arXiv 1802.05347; A&A, accepted 30 Nov 2017) | MATCH (CR, ar5iv: O. Titov, H. Krásná; the note drops the accent) | MATCH (CR: 2018-02) | not printed; seen: "Measurement of the solar system acceleration using the Earth scale factor" | MATCH (CR: A&A) | not printed; seen on CR: 610 | not printed; seen on CR: A36 | not printed; seen on CR: 10.1051/0004-6361/201731901 | MATCH (ar5iv) | accepted 30 Nov 2017: MATCH (ar5iv: "Accepted 30 November 2017") | CR, ar5iv |
| 9 | MacMillan et al. 2019 (IVS WG8), A&A 630, A93 | MATCH (CR: D. S. MacMillan first of 11) | MATCH (CR: 2019-09-27) | MATCH ("Galactocentric acceleration in VLBI analysis: Findings of IVS WG8", CR) | MATCH | MATCH | MATCH | not printed; seen on CR: 10.1051/0004-6361/201935379 | not printed (none seen) | - | CR |
| 10 | Charlot et al. 2020, ICRF3, A&A 644, A159; arXiv 2010.13625 | MATCH (CR, ar5iv: P. Charlot first; CR 20 authors) | MATCH (CR: 2020-12) | MATCH ("The third realization of the International Celestial Reference Frame by very long baseline interferometry", CR, ar5iv) | MATCH | MATCH | MATCH | not printed; seen on CR: 10.1051/0004-6361/202038368 | MATCH (ar5iv) | - | CR (after one 429), ar5iv |
| 11 | Kouvelis, Heinesen, Shalgar, Korzynski 2025 (arXiv 2508.02810) | MATCH (arXiv-HTML v1: Andreas Tsigkas Kouvelis, Asta Heinesen, Shashank Shalgar, Mikołaj Korzyński; the note drops the diacritic) (same site) | MATCH (4 Aug 2025) | not printed; seen: "Position drift with Gaia" | n/a (none shown) | - | - | - | MATCH (same site) | - | arXiv-HTML |
| 12 | Nguyen & Murray 2026, A&A 714, A263 (arXiv 2605.30367) | MATCH (CR: Phu Huy Nguyen, Calum Murray) | MATCH (CR: online 2026-10-20) | not printed; seen: "Observing the peculiar acceleration of our Solar System with quasar proper motions" (CR; arXiv title case differs, case only) | MATCH | MATCH | MATCH | not printed; seen on CR and as arXiv-abs related DOI: 10.1051/0004-6361/202660989 | MATCH (arXiv-abs related DOI equals the CR record's DOI; same site for the id itself) | - | CR, arXiv-abs |
| 13 | Bovy 2020/2021; arXiv 2012.02169 | MATCH (ar5iv: Jo Bovy) | 2020: MATCH (arXiv id 2012, December 2020; search result names an ADS record 2020arXiv...). 2021: **NOT READ** (no journal record found; ar5iv shows none) | not printed; seen: "A purely acceleration-based measurement of the fundamental Galactic parameters" | not printed (none found) | - | - | - | MATCH (ar5iv) | - | ar5iv, search |
| 14 | Review 2501.04075 | not printed; seen: Jason A. S. Hunt, Eugene Vasiliev | not printed; seen: 2025 | "Review": MATCH (arXiv-abs comments: review article, New Astronomy Reviews special issue); title not printed, seen: "Milky Way dynamics in light of Gaia" | not printed; seen: New Astronomy Reviews | not printed; seen: 100 | not printed; seen: 101721 | - | MATCH (arXiv-abs; first look-up read arXiv-HTML v1) (same site) | - | arXiv-abs |
| 15 | Gaia DR4 astrometric solution; arXiv 2612.03167 | not printed (ESA-papers shows ADS id 2026arXiv261203167H; QAC3 names Hernandez, Lindegren, Klioner et al.) | not printed (2026 by the ADS id) | MATCH (ESA-papers: "The astrometric solution") | - | - | - | - | MATCH (ESA-papers) | - | ESA-papers |
| 16 | GRAVITY 2019 (R0 8.178); arXiv 1904.05721 | MATCH (ar5iv: "The GRAVITY Collaboration", R. Abuter first listed) | MATCH (by the arXiv id 1904 only; no journal shown) | not printed; seen: "A geometric distance measurement to the Galactic Center black hole with 0.3% uncertainty" | not printed | - | - | - | MATCH (ar5iv) | R0 8.178: see section B | ar5iv |
| 17 | GRAVITY 2018 (R0 8.122); arXiv 1807.09409 | MATCH (ar5iv: GRAVITY Collaboration) | MATCH (ar5iv: accepted A&A Letters 29 June 2018) | not printed; seen: "Detection of the gravitational redshift in the orbit of the star S2 near the Galactic centre massive black hole" | not printed (ar5iv: A&A Letters) | - | - | - | MATCH (ar5iv) | R0 8.122: see section B | ar5iv |
| 18 | GRAVITY 2021/2022 (R0 8.275 / 8.277); arXiv 2101.12098; arXiv 2112.07478 | MATCH (ar5iv both; CR for 2112.07478: "GRAVITY Collaboration") | 2021: MATCH (2101.12098, arXiv id). 2022: MATCH (CR for the journal version of 2112.07478: A&A 657, L12, 2022-01; title on CR equals the ar5iv title) | not printed; seen: "Improved GRAVITY astrometric accuracy from modeling of optical aberrations"; "Mass distribution in the Galactic Center based on interferometric astrometry of multiple stellar orbits" | not printed | - | - | not printed; seen on CR: 10.1051/0004-6361/202142465 (2112.07478) | MATCH (ar5iv, both) | R0: see section B | ar5iv, CR |
| 19 | Reid & Brunthaler 2020; arXiv 2001.04386 | MATCH (ar5iv: M. J. Reid, A. Brunthaler) | MATCH (ar5iv: 13 January 2020) | not printed; seen: "The Proper Motion of Sagittarius A*: III. The Case for a Supermassive Black Hole" | not printed | - | - | - | MATCH (ar5iv) | - | ar5iv |
| 20 | Reid et al. 2019; arXiv 1910.03357 | MATCH (ar5iv: M. J. Reid, K. M. Menten, A. Brunthaler, X. W. Zheng, T. M. Dame, ...) | MATCH (ar5iv: 2019) | not printed; seen: "Trigonometric Parallaxes of High-Mass Star Forming Regions: Our View of the Milky Way" | not printed | - | - | - | MATCH (ar5iv) | - | ar5iv |
| 21 | Eilers et al. 2019; arXiv 1810.09466 | MATCH (CR, ar5iv: Anna-Christina Eilers, David W. Hogg, Hans-Walter Rix, Melissa K. Ness) | MATCH (CR: 2019-01-20; ar5iv shows only a December 2018 revision) | not printed; seen: "The Circular Velocity Curve of the Milky Way from 5 to 25 kpc" | not printed; seen on CR: ApJ | not printed; 871(1) | not printed; 120 | not printed; seen on CR: 10.3847/1538-4357/aaf648 | MATCH (ar5iv) | - | CR, ar5iv |
| 22 | Schoenrich et al. 2010; arXiv 0912.3693 | MATCH (CR, ar5iv: Ralph Schönrich, James Binney, Walter Dehnen; the note spells "Schoenrich") | MATCH (CR: 2010-04-21; ar5iv shows a 2009 draft date) | not printed; seen: "Local kinematics and the local standard of rest" | not printed; seen on CR: MNRAS | not printed; 403(4) | not printed; 1829–1833 | not printed; seen on CR: 10.1111/j.1365-2966.2010.16253.x | MATCH (ar5iv) | - | CR, ar5iv |
| 23 | Poder et al. 2023; Fedorov et al. 2025; Feng et al. 2025; Zavada & Piska 2026; arXiv 2309.02895, 2511.22295, 2512.21780, 2611.21042 | MATCH x4 (arXiv-abs: Sven Põder et al. [diacritic dropped in the note]; P. N. Fedorov et al.; Qikang Feng et al.; Petr Zavada, Karel Píška) (same site) | MATCH x4 (submissions 6 Sep 2023; 27 Nov 2025; 25 Dec 2025; 16 Nov 2026). Fedorov's journal-ref reads "Mon Not R Astron Soc (2026)" | not printed; seen: see section E | not printed; seen: A&A 676, A134 (Põder); MNRAS 2026 (Fedorov); "Accepted for publication in MNRAS" (Feng); Galaxies 14(6), 101 (Zavada & Píška) | - | - | not printed; seen (arXiv-abs related DOIs): 10.1051/0004-6361/202346474; 10.1093/mnras/stag1310; none; 10.3390/galaxies14060101 | MATCH x4 (same site) | - | arXiv-abs |
| 24 | Eilers et al. 2020 (spirals); arXiv 2003.01132 | MATCH (ar5iv: Eilers, Hogg, Rix, Frankel, Hunt, Fouvry, Buck) | MATCH (ar5iv: revision 3 August 2020) | "spirals": MATCH (ar5iv title "The Strength of the Dynamical Spiral Perturbation in the Galactic Disk") | not printed | - | - | - | MATCH (ar5iv) | - | ar5iv |
| 25 | Gaia Collaboration, 2016, "The Gaia mission", A&A, 595, A1, doi:10.1051/0004-6361/201629272, arXiv:1609.04153 | MATCH (CR: "Gaia Collaboration" group author, then T. Prusti, J. H. J. de Bruijne) | MATCH (CR: online 2016-11-25) | MATCH (CR) | MATCH (CR) | MATCH (CR: 595, now a stated field, not only a bibcode) | MATCH (CR: A1) | MATCH (CR record resolves at this DOI) | MATCH (ESA-papers) | - | CR, ESA-papers |
| 26 | Gaia Collaboration, A. G. A. Brown, A. Vallenari, et al., 2026, "Gaia Data Release 4: Content and properties", A&A (accepted, no volume), arXiv:2612.06191 | MATCH (arXiv-abs: "Gaia Collaboration", then A.G.A. Brown, A. Vallenari, J. Sahlmann, ...) | MATCH (v1 3 Dec 2026) | MATCH on ESA-papers ("Gaia Data Release 4: Content and properties"); arXiv-abs "Gaia Data Release 4. Content and Properties" (case and punctuation only, as the note itself says) | MATCH (arXiv-abs comments: "Accepted for publication in A&A"; no journal-ref) | n/a | n/a | n/a | MATCH (ESA-papers and arXiv-abs) | - | ESA-papers, arXiv-abs |

**Field count** (printed fields only; the first look-up's status labels and "not printed" cells are not counted):
MATCH **116**, DIFFERS **0**, NOT READ **6** ([5] arXiv id; [6] MacMillan 2014 authors and year, Titov & Lambert 2016
authors and year; [13] the "2021" of "2020/2021"). Of the 116 MATCHES, 28 rest on arxiv.org only (same site):
[1] authors, year and label; [2] all four; [11] all three; [12] arXiv id; [14] label and arXiv id; [23] all twelve;
[26] authors, year and journal status.

---

## B. Numbers and statements the note attributes to a reference

| n | ref | note's value or wording | second page shows | page | verdict |
|---|---|---|---|---|---|
| 1 | [1] | a_X = 8.46 ± 0.20 km/s/Myr | Table 2: a_X 8.46 ± 0.20 km/s/Myr | arXiv-HTML (chars 100,000–200,000) (same site as QAC3) | MATCH |
| 2 | [1] | amplitude 5.83 ± 0.14 µas/yr | 5.83 ± 0.14 µas/yr (abstract and Table 2); abstract also (2.69 ± 0.06) × 10⁻¹⁰ m/s² | arXiv-abs, arXiv-HTML (same site) | MATCH |
| 3 | [1] | towards (l, b) = (358.2, −3.2)° | (358.2 ± 1.7, −3.2 ± 1.9)° | arXiv-HTML (same site) | MATCH |
| 4 | [1] | 1,677,317 sources with G* ≤ 20.5 | "1 677 317 sources with G* ≤ 20.5" | arXiv-HTML (same site) | MATCH |
| 5 | [1] | l_max = 10, chosen "somewhat arbitrarily" | "Somewhat arbitrarily we decided to use lmax=10." | arXiv-HTML (same site) | MATCH |
| 6 | [1] | bootstrap errors; only one error given | not asked in this pass | - | NOT READ |
| 7 | [1] | a_X is the component towards the Galactic centre | the summariser reported that the text read does not say a_X points towards the Galactic centre (glide longitude near 0°) | arXiv-HTML (same site) | NOT READ (label not seen in this pass; QAC3 reported it) |
| 8 | [1] | "close to the value assumed by the ICRF3" | same phrase | arXiv-HTML (same site) | MATCH |
| 9 | [1] | "significantly higher than expected from the theoretical considerations in Sect. 4 of" | same phrase | arXiv-HTML (same site) | MATCH |
| 10 | [1] | "in the general direction of the LMC and SMC" | "in the general direction of the LMC and SMC systems" | arXiv-HTML (same site) | MATCH (the note's quote stops before "systems") |
| 11 | [1] | 5.83 against EDR3 5.05 ± 0.35: difference 0.78, 2.1 × the combined uncertainty; authors suspect unaccounted astrometric systematics affecting the glide, its uncertainty or both | about 0.78 µas/yr, 2.1 × the combined uncertainty, "formally significant at the 4% level"; "some unaccounted systematic errors in the astrometry affect the estimates of the glide and/or its uncertainties" | arXiv-HTML (same site) | MATCH |
| 12 | [2] | 2.577 ± 0.051 × 10⁻¹⁰ m/s² | "a⊙=(2.577±0.051)×10−10 m s−2" (pixelised sample amplitude 5.594 ± 0.110 µas/yr) | arXiv-HTML (same site) | MATCH |
| 13 | [2] | amplitude "consistent with previous determinations" | abstract: "global rotation and glide estimates consistent with previous determinations" | arXiv-abs (same site) | MATCH |
| 14 | [2] | "with the direction offset attributed to the non-axisymmetric Galactic potential" | the offset (about 6.4°) "may reflect the non-axisymmetric structure of the Galactic gravitational potential"; the LMC named as a likely contributor | arXiv-HTML (same site) | **DIFFERS (wording)**: see section C |
| 15 | [3] | expected 6.98 ± 0.12 km/s/Myr = 4.80 ± 0.08 µas/yr | "−6.98±0.12 km s−1 Myr−1" (R′ direction); "4.80±0.08 μas yr−1" (Sect. 3.1) | ar5iv (chars 100,000–200,000) | MATCH (sign: the page's value is negative along R′) |
| 16 | [3] | inputs R0 = 8.178 kpc [16], Sgr A* 6.411 mas/yr along the plane [19], V_sun 12.24 km/s [22] | 8.178 ± 0.013 (stat) ± 0.022 (syst) kpc (GRAVITY 2019); −6.411 ± 0.008 mas/yr (Reid & Brunthaler 2020); 12.24 ± 2 km/s (Schönrich et al. 2010) | ar5iv | MATCH (the note prints 6.411 without the page's minus sign) |
| 17 | [3] | non-axisymmetric and external terms move the radial component by −1.3 to +2.7 % | expected vector "(+6.89, −0.20, −0.20) to (+7.17, −0.48, −0.40)" km/s/Myr; this check's arithmetic: (6.89 − 6.98)/6.98 = −1.29 %, (7.17 − 6.98)/6.98 = +2.72 % | ar5iv | MATCH (percentages are the first look-up's arithmetic on the page range; re-done here) |
| 18 | [3] | bar 0.04–0.09 km/s/Myr, azimuthal | about 0.04 (most models, negative φ′ direction); 0.09 (Pérez-Villegas et al. 2017) | ar5iv | MATCH |
| 19 | [3] | spiral arms 0.10 km/s/Myr, azimuthal | 0.10 (Eilers et al. 2020), opposite sense to the bar; systematic about ± 0.05 | ar5iv | MATCH |
| 20 | [3] | LMC 0.18–0.45 km/s/Myr in total | "0.18 to 0.45" | ar5iv | MATCH |
| 21 | [3] | LMC term "towards the LMC" | direction not returned in this pass | - | NOT READ |
| 22 | [3] | EDR3 amplitude 5.05 ± 0.35 µas/yr | 5.05 ± 0.35 µas/yr; (2.32 ± 0.16) × 10⁻¹⁰ m/s² = 7.33 ± 0.51 km/s/Myr | ar5iv | MATCH |
| 23 | [4] | "Within the error bars, the magnitude and the direction of the dipole component agree with predictions." | same sentence in the abstract (Sect. 3.2 words it slightly differently); dipole 6.4 ± 1.5 µas/yr; predicted 4–6 µas/yr | ar5iv | MATCH |
| 24 | [7] | detection "at a lower amplitude than expected or previously measured" | same phrase in the abstract; 6.3σ; 1.69 ± 0.27 µas/yr (TL13 convention), sqrt(power) 4.89 ± 0.77 | ar5iv | MATCH |
| 25 | [8] | 5.2 ± 0.2 µas/yr | 5.2 ± 0.2 µas/yr, sources with more than 50 observations, (281 ± 3, −35 ± 3)° | ar5iv | MATCH |
| 26 | [8] | expected 3.8 from the IAU values | about 3.8 µas/yr from V = 220 km/s, R = 8.5 kpc | ar5iv | MATCH |
| 27 | [9] | VLBI estimates 5.1–6.4 close to independent estimates of 4.8–5.4 µas/yr from maser proper motions and parallaxes | abstract: "are in the range 5.1–6.4 μas yr−1"; "independent estimates of 4.8–5.4 μas yr−1 that can be derived from astrometric measurements" | CR (abstract in the record) | MATCH on the numbers; the record's abstract says "astrometric measurements", not "maser proper motions and parallaxes" (the first look-up's NASA page wording was not re-read) |
| 28 | [10] | 5.83 ± 0.23 µas/yr | 5.83 ± 0.23 µas/yr, 25σ; 5.8 adopted for ICRF3 | ar5iv | MATCH |
| 29 | [10] | maser-based estimates "point to somewhat lower values, from 4.8 to 5.4" | "point to somewhat lower values, from 4.8 to 5.4 μas/yr" | ar5iv | MATCH |
| 30 | [13] | V0 = 244 ± 8 km/s from the EDR3 glide | 244 ± 8 km/s with R0 = 8.275 ± 0.034 kpc | ar5iv | MATCH |
| 31 | [13] | "the observed value of a~ is at the high end of that implied by previous measurements of V0" | same phrase (rendered "ã") | ar5iv | MATCH |
| 32 | [16] | R0 8.178 kpc | 8178 ± 13 (stat) ± 22 (sys) pc | ar5iv | MATCH |
| 33 | [17] | R0 8.122 kpc | 8122 ± 31 pc (Table A.1, fit with Schwarzschild precession; 8127 ± 31 without) | ar5iv | MATCH (the first look-up saw this only via the Eilers page; here it is on the paper's own HTML) |
| 34 | [18] | R0 8.275 / 8.277 kpc | 8275 ± 9 (stat) ± 33 (sys) pc (2101.12098); 8277 ± 9 pc stat, syst about ± 30 pc (2112.07478) | ar5iv | MATCH |
| 35 | [19] | Sgr A* 6.411 mas/yr along the plane | −6.411 ± 0.008 mas/yr (longitude); −0.219 ± 0.007 towards the NGP | ar5iv | MATCH (sign as in n 16) |
| 36 | [20] | Θ0 = 236 ± 7 km/s | R0 = 8.15 ± 0.15 kpc; Θ0 = 236 ± 7 km/s; Θ0 + V_sun = 247 ± 4 km/s (fit A5) | ar5iv | MATCH |
| 37 | [22] | V_sun 12.24 km/s | V = 12.24 (+0.47/−0.47) km/s; systematics about (1, 2, 0.5) km/s | ar5iv | MATCH |
| 38 | [23] | recent V_c(R0) values 229.63–236.8 km/s | Põder 233 ± 7; Fedorov 229.63 ± 0.30; Feng 236.8 ± 0.8; Zavada & Píška 234 ± 4 km/s | arXiv-abs (same site) | MATCH (lowest and highest of the four) |

Also re-done here (not a page value): 4.74047 × 6.411 × 8.178 − 12.24 = 236.30 km/s, and 236.3² / 8.178 kpc =
6.98 km/s/Myr, as the note states for QAC4's implied circular speed.

**Number count:** 38 attributed values or statements: MATCH **34**, DIFFERS **1** (n 14, wording), NOT READ **3** (n 6,
7, 21). MATCHES read on arXiv only (same site as the first look-ups): n 1–5, 8–13, 38.

---

## C. Every DIFFERS (both readings; not resolved here)

1. **[2] Akhmetov et al. 2026, attribution of the direction offset (n 14).** Note: "with the direction offset
   attributed to the non-axisymmetric Galactic potential". arXiv-HTML (2612.03621v1): the offset of about 6.4° "may
   reflect the non-axisymmetric structure of the Galactic gravitational potential", followed by the LMC as a likely
   contributor to a transverse component. The page's wording is hedged ("may reflect"); the note's is not.

No field of the reference list DIFFERS.

Smaller observations, not counted as DIFFERS: the note prints 6.411 mas/yr without the pages' minus sign ([3], [19]) and
6.98 without the sign of [3]'s R′ component; diacritics dropped in Krásná, Schönrich, Põder, Píška, Korzyński; the
[1] quote ends before "systems"; for [9] the Crossref abstract says "astrometric measurements" where the note says
"maser proper motions and parallaxes".

## D. Fields the note does not print but that a page showed (for the person to add after checking)

Titles for all entries (section A). DOIs: [3] 10.1051/0004-6361/202039734; [4] 10.1051/0004-6361/201015718; [5]
10.1051/0004-6361/201321806; [6] Xu et al., A&A 544, A135, 10.1051/0004-6361/201219593; [8] A&A 610, A36,
10.1051/0004-6361/201731901; [9] 10.1051/0004-6361/201935379; [10] 10.1051/0004-6361/202038368; [12]
10.1051/0004-6361/202660989; [14] Hunt & Vasiliev, New Astronomy Reviews 100, 101721 (2025); [18] A&A 657, L12,
10.1051/0004-6361/202142465 (2112.07478); [21] ApJ 871(1), 120, 10.3847/1538-4357/aaf648; [22] MNRAS 403(4),
1829–1833, 10.1111/j.1365-2966.2010.16253.x; [23] the journal DOIs listed in row 23. Each was seen on one page in
this check.

## E. Titles seen for [23] (arXiv-abs, same site)

Põder et al.: "A Bayesian estimation of the Milky Way's circular velocity curve using Gaia DR3". Fedorov et al.:
"Galaxy rotation curve based on RGB stars from the Gaia DR3 catalogue". Feng et al.: "The rotation curve of the Milky
Way measured by Classical Cepheids from Gaia DR3". Zavada & Píška: "The Velocity Curves and Three-Dimensional
Kinematics of the Milky Way from Gaia DR3".

---

## What could not be read

- [5] arXiv id 1310.2723: no page tied it to the A&A record (search summary only).
- [6] MacMillan 2014 and Titov & Lambert 2016: no page found; a 2014 AGU talk by MacMillan exists as a PDF (not
  opened); a search found no 2016 Titov & Lambert paper. Their values in the note's sources are secondary quotes.
- [13] a 2021 journal version of Bovy's paper: none found; ar5iv shows only the arXiv identifier.
- [1] the bootstrap-error statement and the "towards the Galactic centre" label for a_X (n 6, 7); [3] the LMC term's
  direction (n 21).
- December 2026 arXiv papers ([1], [2], [15], [26]) have no ar5iv rendering and no journal record yet; their fields and
  numbers were re-read on arxiv.org (same site as the first look-ups) or on the ESA list (arXiv numbers and titles
  only, no authors).
- The Semantic Scholar metadata service: the request was refused by this session's permission layer; not retried.
- [7], [16]: years rest on the arXiv identifier only (no date or journal returned).
- Publisher pages (aanda.org, OUP, IOP) were not read; journal fields rest on Crossref records.
- Text addressed to an automated reader: none reported on any page. The Fedorov et al. arXiv page carries a link to
  `arxiv.org/IgnoreMe`, which the summariser described as an empty navigation element; it carried no instruction and
  nothing was done with it.

## Summary

Over the note's 26 references, 122 printed fields were checked: 116 MATCH a second read (28 of them on arxiv.org only,
the first look-ups' site, because the December 2026 and recent arXiv-only papers have no other page), 0 DIFFER, and 6
were NOT READ (the arXiv id of [5]; authors and years of MacMillan 2014 and Titov & Lambert 2016 in [6]; the "2021" of
Bovy's "2020/2021"). Of 38 numbers and statements the note attributes to a reference, 34 MATCH (12 on arxiv.org only),
1 DIFFERS in wording (Akhmetov et al.: the note says the direction offset is "attributed" to the non-axisymmetric
potential; the page says it "may reflect" it), and 3 were NOT READ (the Collaboration's bootstrap-error statement and
the "towards the Galactic centre" label for a_X; the LMC term's direction in the EDR3 paper). The GRAVITY 2018 R0 of
8.122 kpc, which the first look-up saw only on another paper's page, was read on the paper's own HTML (Table A.1).
Many entries print only authors, year and arXiv number; titles, DOIs and journal fields seen on a page are listed in
section D for a person to check and add. Everything here is PROVISIONAL.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
