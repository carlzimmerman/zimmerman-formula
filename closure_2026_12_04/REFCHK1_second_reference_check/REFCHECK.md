# REFCHK1: second, independent reference check for the KIL1 and OORT1E draft kits (2026-12-04)

> **PROVISIONAL.** Every page below was read through a web summariser (a small model answering questions about a
> fetched page), not copied by a person. Summarisers can drop, reorder or re-type characters. A person should still
> check every entry before publication, but each MATCH below is two independent reads agreeing: the first look-up
> (`KIL1C_citation_lookup/CITATIONS.md`, `OORT1EC_citation_lookup/CITATIONS.md`) and this one, on a different page
> wherever one could be read. Nothing here was filled from memory. No DIFFERS is resolved here: both versions are given.
> No file was downloaded (HTML pages and the DOI Foundation's text citation formatter only); no account, log-in, form
> or terms. Neither kit nor either earlier look-up was edited.

## Pages used as second sources (abbreviations)

| tag | page | what it is |
|---|---|---|
| DOI-fmt | `https://citation.doi.org/format?doi=<DOI>&style=apa&lang=en-US` | DOI Foundation citation formatter: the registered DOI metadata (Crossref) rendered as one APA citation, read as page text |
| CR | `https://search.crossref.org/search/works?q=<DOI or title>&from_ui=yes` | Crossref public search page (title, authors, journal, year, DOI; no volume/page shown) |
| IOP | `https://iopscience.iop.org/article/<DOI>` | publisher page (AAS journals) |
| OUP | `https://academic.oup.com/mnras/article-lookup/doi/<DOI>` | publisher page (MNRAS) |
| ar5iv / arXiv-HTML | `https://ar5iv.labs.arxiv.org/html/<id>` or `https://arxiv.org/html/<id>` | HTML rendering of the arXiv full text (the first look-up for kit 2 and for most of kit 1 read the arXiv abs page instead) |
| Portals | Macquarie (`researchers.mq.edu.au`), Groningen (`research.rug.nl`), Leiden (`scholarlypublications.universiteitleiden.nl/handle/1887/83164`), Duke (`scholars.duke.edu/publication/1600213`, `/1600271`, `/1600276`) | university research-portal records |
| KiDS-ack | `https://kids.strw.leidenuniv.nl/DR4/acknowledgments.php`; also `.../DR4/lensing.php`, `.../DR4/KiDS-1000_shearcatalogue.php`, `.../DR4/brightsample.php`, `.../DR4/index.php` | KiDS official pages |
| DESI | `https://data.desi.lbl.gov/doc/acknowledgments/`; `.../doc/releases/dr1/vac/bgs-groups/`; `.../doc/releases/dr1/vac/fastspecfit/` | DESI official pages |
| FSF-dm | `https://fastspecfit.readthedocs.io/en/latest/fastspec.html` | FastSpecFit data model ("latest" documentation) |

Pages that failed: A&A abstract pages (aanda.org, HTTP 403), ADS and SciX abstract pages (empty to the fetcher), HAL
(bot-protection page), Utrecht DSpace (403), DataCite Commons (429), a paperswithcode page (redirected off-site; not
followed).

Verdict words: **MATCH** (second page agrees; "case only" = same words, different capitalisation or punctuation
style), **DIFFERS** (both versions given), **NOT SEEN ON A SECOND PAGE** (only the first look-up's page, or the same
page re-read, shows it), **not printed** (the kit prints no such field).

---

## Kit 1: KIL1 (reference list as printed in `KIL1_kids_isolation_leakage_2026.tex`, 12 items)

| # | reference (as printed, short) | authors | year | title | journal | vol | issue | pages / art. | DOI | arXiv | second pages |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | Brouwer et al., A&A 650 A113 (2021) | MATCH ("Margot M. Brouwer"; MQ portal lists all 25 in KIL1C's order) | MATCH | MATCH, case only (DOI-fmt / CR / MQ: lower case "weak lensing radial acceleration relation: Constraining modified gravity and cold dark matter theories with KiDS-1000") | MATCH | MATCH (650) | not printed (none shown) | MATCH (A113) | MATCH | MATCH (arXiv-HTML title and text) | DOI-fmt, CR, MQ portal, arXiv-HTML |
| 2 | Kuijken et al., A&A 625 A2 (2019) | MATCH ("K. Kuijken"; Leiden "Kuijken, K.H.") | MATCH | MATCH | MATCH | MATCH (625) | not printed | MATCH (A2) | MATCH | MATCH (ar5iv title) | DOI-fmt, Leiden portal, KiDS-ack ("Kuijken et al. (2019, A&A 625, A2)"), ar5iv |
| 3 | Giblin et al., A&A 645 A105 (2021) | MATCH | MATCH | MATCH | MATCH | MATCH (645) | not printed | MATCH (A105) | MATCH | MATCH (ar5iv) | DOI-fmt, RUG portal, ar5iv, KiDS pages (arXiv id) |
| 4 | Wright et al., A&A 637 A100 (2020) | MATCH | MATCH | **DIFFERS** (see list) | MATCH | MATCH (637) | not printed | MATCH (A100) | MATCH | MATCH (ar5iv) | DOI-fmt, CR, ar5iv, KiDS pages (ADS bibcode 2020A&A...637A.100W) |
| 5 | Hildebrandt et al., A&A 647 A124 (2021) | MATCH | MATCH | MATCH | MATCH | MATCH (647) | not printed | MATCH (A124) | MATCH | MATCH (ar5iv; Duke 1600213) | DOI-fmt, Duke 1600276 and 1600213, ar5iv |
| 6 | Bilicki et al., A&A 653 A82 (2021) | MATCH | MATCH | MATCH, case only (Duke: "...Data Release 4: Selection, photometric redshifts, and physical properties"); DOI-fmt and ar5iv show only the main title "Bright galaxy sample in the Kilo-Degree Survey Data Release 4" | MATCH | MATCH (653) | not printed | MATCH (A82; DOI-fmt, KiDS bright page) | MATCH | MATCH (ar5iv) | DOI-fmt, Duke 1600271, KiDS bright page, ar5iv |
| 7 | Arnouts et al., MNRAS 310 540-556 (1999) | MATCH | MATCH | MATCH, case only (OUP / DOI-fmt: "Measuring and modelling the redshift evolution of clustering: the Hubble Deep Field North") | MATCH | MATCH (310) | not printed (OUP / DOI-fmt: issue 2) | MATCH (540-556) | MATCH | MATCH (ar5iv) | OUP, DOI-fmt, ar5iv |
| 8 | Ilbert et al., A&A 457 841-856 (2006) | MATCH | MATCH | MATCH, case only (CR / DOI-fmt: "...CFHT legacy survey ... VIMOS VLT deep survey") | MATCH | MATCH (457) | not printed (DOI-fmt: issue 3) | MATCH (841-856) | MATCH | MATCH (ar5iv) | DOI-fmt, CR, ar5iv |
| 9 | DESI Collaboration, AJ 171(5) 285 | MATCH (IOP author line begins "DESI Collaboration"; DOI-fmt metadata begins "Abdul Karim, M.") | not printed (IOP / DOI-fmt: 2026; published 13 April 2026 on IOP) | MATCH | MATCH | MATCH (171) | MATCH (5) | MATCH (285) | MATCH | MATCH (arXiv-HTML title) | IOP, DOI-fmt, arXiv-HTML, DESI acknowledgments page (DR1 citation) |
| 10 | DESI DR1 BGS Galaxy Group Catalog, bgs-groups-dr1-v1.0.fits, Williams and Tinker, URL | MATCH, same page re-read (contacts "Ian Williams", "Jeremy Tinker") | not printed | MATCH, same page re-read | n/a | n/a | n/a | n/a | not printed (none on page) | n/a | the bgs-groups page itself (no other page exists for it): NOT SEEN ON A DIFFERENT PAGE |
| 11 | Williams, Tinker, Wang, et al., arXiv 2610.20919 | MATCH (arXiv-HTML: "I. Williams, J. Tinker, Kai Wang"; 48 authors) | not printed | MATCH (arXiv-HTML) | MATCH ("none yet ... submitted to ApJ"; abs page re-read: comments "32 pages, 26 Figures, submitted to ApJ", no journal-ref) | n/a | n/a | n/a | NOT SEEN ON A SECOND PAGE (10.48550/arXiv.2610.20919 seen again on the arXiv abs page, the first look-up's page; DataCite returned 429) | MATCH | arXiv-HTML, arXiv abs re-read |
| 12 | Hahn et al., AJ 165(6) (2023) | MATCH ("ChangHoon Hahn") | MATCH | MATCH (IOP / DOI-fmt include "The"; ar5iv title omits it, as KIL1C noted) | MATCH | MATCH (165) | MATCH (6) | **not printed by the kit; now seen on two pages: 253** (IOP, DOI-fmt) | MATCH | MATCH (ar5iv) | IOP, DOI-fmt, ar5iv |

**Kit 1 count:** fully matched on a second page **9** (1, 2, 3, 5, 6, 7, 8, 9, 12; 12 with the article number missing
from the kit, 9 with no year printed); **with a DIFFERS 1** (4, title form); **not seen twice on a different page 2**
(10: the only page re-read; 11: the DOI field only).

## Kit 2: OORT1E (reference list as printed in `OORT1E_oort_erratum_2026.tex`, 11 items)

| # | reference (as printed, short) | authors | year | title | journal | vol | issue | pages / art. | DOI | arXiv | second pages |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | NASA/JPL SBDB Query API, URL, retrieved 2026-12-03 | MATCH ("NASA/JPL Solar System Dynamics", the SSD About page's citation form; same page as the first look-up) | n/a | MATCH ("SBDB Query API", the API documentation page `ssd-api.jpl.nasa.gov/doc/sbdb_query.html`) | n/a | n/a | n/a | n/a | n/a | n/a | URL MATCH (the doc page gives `https://ssd-api.jpl.nasa.gov/sbdb_query.api`); retrieval date not checkable |
| 2 | Królikowska, Dybczyński (2017), MNRAS 472(4) 4634-4658 | MATCH | MATCH | MATCH | MATCH | MATCH (472) | MATCH (4) | MATCH (4634-4658) | MATCH | MATCH (ar5iv) | DOI-fmt, ar5iv |
| 3 | CODE Catalogue ver 3.4.0, 2025-07-31, URL | n/a | n/a | MATCH, same page re-read ("CODE Catalogue ver 3.4.0, 2025-07-31"; no citation request on the page) | n/a | n/a | n/a | n/a | n/a | n/a | NOT SEEN ON A DIFFERENT PAGE (only the catalogue's own page); "fetched from apollo.astro.amu.edu.pl" not checked |
| 4 | Królikowska, Dybczyński (2020), A&A 640 A97 | MATCH | MATCH | MATCH, case only (DOI-fmt: "The catalogue of cometary orbits and their dynamical evolution") | MATCH | MATCH (640) | not printed | MATCH (A97) | MATCH | MATCH (ar5iv) | DOI-fmt, ar5iv |
| 5 | Dybczyński, Królikowska (2025), A&A 702 A143 | MATCH | MATCH | MATCH | MATCH | MATCH (702) | not printed | MATCH (A143) | MATCH | MATCH (arXiv-HTML) | DOI-fmt, arXiv-HTML |
| 6 | Heisler, Tremaine (1986), Icarus 65(1) 13-26 | **DIFFERS** (see list) | MATCH | MATCH | MATCH | MATCH (65) | MATCH (1) | MATCH (13-26) | MATCH | n/a | DOI-fmt; Arizona portal re-read (the first look-up's page) |
| 7 | Paučo, Klačka (2016), A&A 589 A63 | MATCH | MATCH | MATCH, case only (DOI-fmt: "...surrounding the solar system...") | MATCH | MATCH (589) | not printed | MATCH (A63) | MATCH | MATCH (ar5iv abstract) | DOI-fmt, ar5iv |
| 8 | Paučo, Klačka (2017), arXiv 1705.09273, preprint, no journal seen | MATCH | MATCH | MATCH (ar5iv) | MATCH: no journal (arXiv abs re-read: comments "8 pages, 4 figures, 2 tables; submitted to A&A, comments are welcome", journal-ref none, only one version, v1 24 May 2017; Crossref title search: no journal record by these authors) | n/a | n/a | n/a | n/a | MATCH | ar5iv, CR title search, arXiv abs re-read |
| 9 | Vokrouhlický, Nesvorný, Tremaine (2024), ApJ 968(1) 47 | MATCH | MATCH | MATCH | MATCH | MATCH (968) | MATCH (1) | MATCH (47) | MATCH | MATCH (ar5iv) | DOI-fmt, ar5iv |
| 10 | Milgrom (2009), MNRAS 399, 474 | MATCH | MATCH | MATCH, case only (DOI-fmt: "MOND effects in the inner Solar system") | MATCH | MATCH (399) | not printed (DOI-fmt: issue 1) | MATCH as a start page (DOI-fmt gives 474-486) | MATCH | MATCH (ar5iv) | DOI-fmt, ar5iv |
| 11 | Iorio (2010), Open Astron. J. 3 156-166 | MATCH | MATCH | MATCH, case only (DOI-fmt / CR: "MOND Orbits in the Oort Cloud") | MATCH (DOI-fmt: "The Open Astronomy Journal") | MATCH (3) | not printed (DOI-fmt: issue 1) | MATCH (156-166) | MATCH | MATCH (ar5iv) | DOI-fmt, CR, ar5iv |

**Kit 2 count:** fully matched on a second page **8** (2, 4, 5, 7, 8, 9, 10, 11); **with a DIFFERS 1** (6, authors in the
DOI metadata); **not seen twice on a different page 2** (1: author / citation form only on the SSD About page, the first
look-up's page, retrieval date uncheckable; 3: the catalogue's own page only).

---

## Every DIFFERS (both versions; neither resolved here)

1. **KIL1 [4] Wright et al. 2020, title.**
   Kit prints: "Photometric Redshift Calibration with Self Organising Maps" (= arXiv abs, KIL1C; ar5iv shows the same).
   Second pages: "Photometric redshift calibration with self-organising maps" (DOI-fmt and CR, the journal's registered
   title: hyphenated "self-organising", sentence case). The difference is the hyphen and case; a person should decide
   which form the note cites.
2. **OORT1E [6] Heisler and Tremaine 1986, authors.**
   Kit prints: "Julia Heisler, Scott Tremaine" (= University of Arizona research portal, read by OORT1EC and re-read
   here: "Julia Heisler and Scott Tremaine").
   Second page: the DOI's registered metadata (DOI-fmt) gives a single author: "Heisler, J. (1986). The influence of the
   Galactic tidal field on the Oort comet cloud. Icarus, 65(1), 13–26." The publisher page (ScienceDirect) and ADS were
   not readable. Two authors are shown on one page, one author in the DOI record.

Differences in fields the kits do not print (information for the person checking):
- KIL1C E2 says Kuijken et al. 2019 has "53 authors per the arXiv page"; the Leiden portal record lists 23 authors.
  The kit prints "et al.", so nothing printed is affected.
- KIL1C E17 lists the FastSpecFit software as "Moustakas, Buhler, Scholte, Dey, Khederlarian (2023)" (from the
  FastSpecFit acknowledgements page); the ASCL record page `https://ascl.net/2308.005` lists one author, "Moustakas,
  John", bibcode 2023ascl.soft08005M, no DOI. The kit cites no FastSpecFit reference.
- KIL1C E18 reports "DR4.1" NOT FOUND; it is defined on the KiDS DR4 index page (section C below).
- The B21 caption KIL1C calls "Fig. A.3" (ar5iv) is "Figure 13" on arxiv.org/html; the kit cites only "Appendix A".
- Duke holds two records for Hildebrandt et al.: 1600213 (preprint, 2020, arXiv 2007.15635) and 1600276 (A&A 647,
  2021); both carry DOI 10.1051/0004-6361/202039018.

---

## Section B: what the kits say a paper says

### KIL1

| kit statement | source sentence (second page: arxiv.org/html/2106.11677, the arXiv HTML; first look-up used ar5iv) | verdict |
|---|---|---|
| Quotation: "When testing these models, we can only use the ESD profile of isolated KiDS-bright lenses within $R<0.3\,h_{70}^{-1}$\,Mpc." (B21, arXiv version, Appendix A) | "When testing these models, we can only use the ESD profile of isolated KiDS-bright lenses within R<0.3 h70−1 Mpc." — body text of Appendix A, "Isolated galaxy selection and validation" | FAITHFUL (verbatim; symbols rendered by the summariser; the A&A journal text was again not readable, 403) |
| Quotation: "our sample is accurate to $\sim$80\%, in spite of it being flux-limited." | "our sample is accurate to ∼80%, in spite of it being flux-limited." — Section 3.3, "Selecting isolated lens galaxies with accurate redshifts and stellar masses" | FAITHFUL (verbatim) |
| Quotation of B21's rule: "In short: $r_{\rm sat}(f_{M_\star} > 0.1) > 3\,h_{70}^{-1}$\,Mpc." | "In short: r_sat(f_M⋆>0.1) > 3 h₇₀⁻¹ Mpc." — Section 3.3 (summariser rendered LaTeX to plain text) | FAITHFUL (symbols as typeset; check typography against the source) |
| "B21's 0.3 Mpc caveat" (Not-blind paragraph) | Also on the second page: "We therefore take extra care with KiDS-bright results at R>0.3 h70−1 Mpc (light blue shaded region)." (Figure 13 caption); Section 5.4 sentence beginning "Therefore, even at the scales where isolation is certain" (parenthetical on R<0.3 h70⁻¹ Mpc) | FAITHFUL |
| bgs-groups LOGMSTAR unit "listed as $\log L_\odot/h^2$" | Second read of the bgs-groups page: row "LOGMSTAR \| float64 \| \\(\\log L\_\\odot / h^2\\) \| Stellar mass estimated from the [fastspecfit VAC](../fastspecfit/)." | FAITHFUL (same page re-read; see section C for the FastSpecFit data model) |
| KiDS bright: "LePhare stellar masses [7,8]" | KiDS bright page: physical properties "derived with LePhare (Arnouts et al. 1999; Ilbert et al. 2006)"; MASS_BEST "The best-fit stellar mass estimated by LePHARE." | FAITHFUL (same page as the first look-up, re-read) |

### OORT1E "Prior work" paragraph (second page: ar5iv abstracts; first look-up used arXiv abs pages)

| kit statement | source sentence(s) quoted | verdict |
|---|---|---|
| [7] Paučo and Klačka 2016: in QUMOND, the EFE "can change a comet's perihelion distance significantly within one revolution and that this torquing of perihelia stays significant in the inner cloud" | "the EFE can induce significant change in perihelion distance during one revolution of a comet around the Sun." / "However, EFE torquing of perihelia still play a significant role in the inner parts of the cloud." / model "assuming QUMOND, a modified gravity theory of MD." | FAITHFUL |
| [8] Paučo and Klačka 2017: "a characteristic external-field imprint on the distribution of Oort-cloud comet aphelia" | "We demonstrated characteristic imprint of the EFE on the distribution of aphelia of candidate outer OC comets" "that migrated down to r=10 000 au." | FAITHFUL (the source narrows it to candidate outer-cloud comets that migrated to 10,000 au; the kit's one-line summary omits that qualifier) |
| [9] Vokrouhlický, Nesvorný, Tremaine 2024: MOND (AQUAL) runs "do not reproduce the binding-energy distribution of observed long-period and Oort-cloud comets and that theories with screening may survive" | Formulation: "Using the Bekenstein–-Milgrom AQUAL formulation" (as rendered). The binding-energy sentence: the summariser would only give the fragment "MOND-based simulations do not" and a paraphrase (Newtonian simulations reproduce the binding-energy distribution of long-period and Oort-cloud comets detectable from Earth; MOND-based ones do not). Screening: "non-Newtonian effects are screened on small spatial scales" (sentence says the results do not rule out more elaborate MOND theories in which this happens) | FAITHFUL in substance; the full binding-energy sentence was not quoted whole on the second page |
| [10] Milgrom 2009: "gave the anomalous quadrupole that the external field induces near the Sun" | "a byproduct of the MOND external-field effect"; "Near the sun, this anomaly appears as a quadrupole field" | FAITHFUL |
| [11] Iorio 2010: "found Oort-cloud orbits strongly distorted by MOND with the external field" | "MOND produces highly distorted trajectories with respect to the Newtonian case"; "the MOND paths in the ecliptic plane get shrunk extending over much smaller spatial regions than in the Newtonian case" | FAITHFUL on the distortion. The "with the external field" part was not in the sentences the summariser returned from ar5iv (ar5iv may render an earlier version than v8); it rests on the first look-up's abs page only |
| [6] Heisler and Tremaine: "The Galactic tide's injection mechanism" | "The tidal force from the disk produces a slow drift of a comet's orbital angular momentum, J." / "If J is reduced below a critical value, J*, then the comet enters the planetary system." | FAITHFUL; read only on the Arizona portal (the first look-up's page, re-read); no second abstract page readable |

---

## Section C: items the first look-ups could not finish

### C1. DESI required acknowledgement (KIL1)

URL: https://data.desi.lbl.gov/doc/acknowledgments/ (page title "Data License and Acknowledgments - DESI Data"; heading
"DESI Data License and Acknowledgments"). Read twice in pieces; the two reads agree word for word. One text, no long /
short versions:

> This research used data obtained with the Dark Energy Spectroscopic Instrument (DESI). DESI construction and
> operations is managed by the Lawrence Berkeley National Laboratory. This material is based upon work supported by
> the U.S. Department of Energy, Office of Science, Office of High-Energy Physics, under Contract No. DE–AC02–05CH11231,
> and by the National Energy Research Scientific Computing Center, a DOE Office of Science User Facility under the same
> contract. Additional support for DESI was provided by the U.S. National Science Foundation (NSF), Division of
> Astronomical Sciences under Contract No. AST-0950945 to the NSF's National Optical-Infrared Astronomy Research
> Laboratory; the Science and Technology Facilities Council of the United Kingdom; the Gordon and Betty Moore
> Foundation; the Heising-Simons Foundation; the French Alternative Energies and Atomic Energy Commission (CEA); the
> National Council of Humanities, Science and Technology of Mexico (CONAHCYT); the Ministry of Science and Innovation of
> Spain (MICINN), and by the DESI Member Institutions: www.desi.lbl.gov/collaborating-institutions. The DESI
> collaboration is honored to be permitted to conduct scientific research on I'oligam Du'ag (Kitt Peak), a mountain with
> particular significance to the Tohono O'odham Nation. Any opinions, findings, and conclusions or recommendations
> expressed in this material are those of the author(s) and do not necessarily reflect the views of the U.S. National
> Science Foundation, the U.S. Department of Energy, or any of the listed funding agencies.

(Dashes in "DE–AC02–05CH11231" and the apostrophes are as the summariser rendered them; a person should copy the
characters from the page.) The page also says: users must cite the release paper (for DR1, "DESI Collaboration et al.
(2026)", "Data Release 1 of the Dark Energy Spectroscopic Instrument" = KIL1 [9]); cite papers from its Technical
Papers section if they cover material used (not listed in what was read); data are under CC BY 4.0; changes must be
indicated when redistributing; the acknowledgement must be included in any publication or derived work.

### C2. KiDS required acknowledgement (KIL1)

URL: https://kids.strw.leidenuniv.nl/DR4/acknowledgments.php (the page the bright-sample page links as "KiDS DR4
acknowledgments"). The same text was read on https://kids.strw.leidenuniv.nl/DR4/lensing.php and
https://kids.strw.leidenuniv.nl/DR4/KiDS-1000_shearcatalogue.php; three reads agree. One version only:

> Based on observations made with ESO Telescopes at the La Silla Paranal Observatory under programme IDs 177.A-3016,
> 177.A-3017, 177.A-3018 and 179.A-2004, and on data products produced by the KiDS consortium. The KiDS production team
> acknowledges support from: Deutsche Forschungsgemeinschaft, ERC, NOVA and NWO-M grants; Target; the University of
> Padova, and the University Federico II (Naples).

(A targeted re-read confirmed that the only text between "NWO-M grants;" and "the University of Padova" is "Target;".)
The acknowledgments page also asks for the citation "Kuijken et al. (2019, A&A 625, A2)". The bright-sample page asks:
"If you use any of these data, please cite Bilicki et al. (2021, A&A 653, A82, DOI:10.1051/0004-6361/202140352) and
include the KiDS DR4 acknowledgments" (as summarised). The lensing and shear-catalogue pages ask for citations of
Kuijken et al. 2019 (ADS 2019A&A...625A...2K), Wright et al. 2020 (2020A&A...637A.100W), Hildebrandt et al. 2021
(arXiv 2007.15635), Giblin et al. 2021 (arXiv 2007.01845), and for cosmology Asgari et al. 2021 (2007.15633), Heymans
et al. 2021 (2007.15632), Tröster et al. 2021 (2010.16416), Joachimi et al. 2021 (2007.01844).

### C3. Unit and definition of LOGMSTAR (KIL1)

- **The group catalogue's own page** (https://data.desi.lbl.gov/doc/releases/dr1/vac/bgs-groups/, second read): the row
  is `| LOGMSTAR | float64 | \(\log L_\odot / h^2\) | Stellar mass estimated from the [fastspecfit VAC](../fastspecfit/). |`
  (markdown as served). Other units on the same page: M_HALO `M_\odot / h`; L_GAL and L_TOT `L_\odot / h^2`. So the
  page labels the column a stellar mass in its description and gives a luminosity unit in its units column.
- **The catalogue it takes the column from**: the DESI DR1 FastSpecFit VAC page
  (https://data.desi.lbl.gov/doc/releases/dr1/vac/fastspecfit/) describes no columns itself and points to the data
  model at https://fastspecfit.readthedocs.io/en/latest/fastspec.html, whose SPECPHOT row reads:
  `| LOGMSTAR | float32 | Msun | Logarithmic stellar mass (h=1.0, Chabrier+2003 initial mass function). |`
  This is the "latest" FastSpecFit documentation, not a version pinned to DR1 ("Iron"); whether the DR1 data model
  reads the same was not checked.
- **The group-catalogue paper** (arXiv 2610.20919, arXiv-HTML, first 100,000 characters): no explicit statement of
  stellar-mass units or h convention found; it says "we use some derived galaxy properties from the FastSpecFit
  Value-Added Catalog".
- Both versions are reported; neither is resolved here: group page `log Lsun/h^2`; FastSpecFit data model `Msun`,
  logarithmic, h = 1.0, Chabrier IMF.

### C4. Does any official page define "KiDS DR4.1"? YES (KIL1C's E18 NOT FOUND is superseded)

URL: https://kids.strw.leidenuniv.nl/DR4/index.php, heading "KiDS DR 4.1", dated "(April 16 2020)". Text, read in
pieces:

> Due a small bug in the alignment of the mask images during the multi-band catalogue production, a small percentage
> of sources on 196 tiles has incorrect photometry flags. Updated catalogues for these tiles have been provided as KiDS
> DR4.1. A file listing the affected tiles can be found here. Users who have previously downloaded DR4.0 data should
> download the DR4.1 data only, which supersede the DR4.0 data for these tiles. Users who are new to DR4 data can
> download the complete release (DR4.1 where it exists, DR4.0 otherwise). We provide links on the Data access page.

("Due a small bug" is as read.) No separate DR4.1 paper was seen. The string "DR4.1" also occurs in the SOM-gold file
name on the shear-catalogue page (`KiDS_DR4.1_ugriZYJHKs_SOM_gold_WL_cat.fits`); it does not occur on lensing.php.

### C5. Was Paučo and Klačka (2017), arXiv 1705.09273, published in a journal? NOT SEEN

arXiv abs page re-read: journal-ref none, non-arXiv DOI none, one version (v1, 24 May 2017), comments "submitted to A&A".
Crossref title search: no journal record by these authors with that title (the only close hits were Iorio 2010 and an
unrelated 2024 preprint). No evidence of journal publication was seen on any page. ADS could not be read.

### C6. Full fields for entries the first look-ups marked PARTLY READ

| entry | fields now seen on a second page | page(s) |
|---|---|---|
| KIL1C E12 Hahn et al. 2023 | AJ 165(6), article **253**, 2023 (IOP: published 2023 May 26), DOI 10.3847/1538-3881/accff8; first author "ChangHoon Hahn" | IOP, DOI-fmt |
| KIL1C E15 Tinker 2022 | "A Self-calibrating Halo-based Galaxy Group Finder: Algorithm and Tests" (capitalisation as on IOP and CR; KIL1C wrote "Self-Calibrating Halo-Based"), Jeremy L. Tinker, The Astronomical Journal **163**, issue 3, article **126**, published 2022 February 11 (IOP), DOI **10.3847/1538-3881/ac37bb** | IOP, CR |
| KIL1C E16 Tinker 2021 | "A Self-Calibrating Halo-Based Group Finder: Application to SDSS", Jeremy L. Tinker, The Astrophysical Journal **923**, issue 2, article **154**, published 2021 December 17, DOI 10.3847/1538-4357/ac2aaa (MATCH) | IOP, CR |
| KIL1C E17 FastSpecFit paper | "FastSpecFit: Spectrophotometric Modeling of 38 Million Extragalactic Targets" + "from the Dark Energy Spectroscopic Instrument Second Data Release" (summariser split); John Moustakas and 69 others (70 authors; first five Moustakas, Buhler, Scholte, Aguilar, Ahlen); comments "Submitted to AJ; 73 pages, 13 figures, 7 tables"; no journal-ref; arXiv DOI 10.48550/arXiv.2611.22914 "pending registration"; submitted 17 Nov 2026 | arXiv abs 2611.22914 |
| KIL1C E17 FastSpecFit software | "FastSpecFit: Fast spectral synthesis and emission-line fitting of DESI spectra", ascl:2308.005, bibcode 2023ascl.soft08005M, author shown "Moustakas, John" (DIFFERS from the five names on the acknowledgements page; see the DIFFERS list), no DOI, no preferred-citation text | ascl.net/2308.005 |
| KIL1C E6 / E8 KiDS data products | no author, version or DOI for either data product seen; cite through the papers (E2-E5, E7) | KiDS pages re-read |
| OORT1EC A4 News in the CODE Catalogue | Królikowska, Dybczyński; comments "4 pages, 1 figure, Internet address: https://pad2.astro.amu.edu.pl/CODE"; journal-ref none; non-arXiv DOI none; v1 7 Nov 2023 | arXiv abs re-read |
| OORT1EC A5 CODE web catalogue | "CODE Catalogue ver 3.4.0, 2025-07-31"; no citation request on the page | catalogue page re-read |
| OORT1EC A6 JPL SBDB | SSD About page citation guidance: "NASA/JPL Solar System Dynamics. Data retrieved on (Downloaded Year, Month, Date)." then "(Title of the Page)." and the site address; the SBDB Query API doc page has no citation text | ssd.jpl.nasa.gov/about, ssd-api.jpl.nasa.gov/doc/sbdb_query.html |
| OORT1EC B4 Wiegert and Tremaine 1999 | "The Evolution of Long-Period Comets", Paul Wiegert, Scott Tremaine, Icarus **137**(1), **84–121**, 1999, DOI **10.1006/icar.1998.6040** | CR (title search), DOI-fmt |
| OORT1EC C3 Paučo and Klačka 2017 | see C5 | |
| OORT1EC C8 Desmond 2025 | "Modified Newtonian Dynamics: Observational Successes and Failures", Harry Desmond; comments "8 pages, 3 figures; invited contribution to the 2025 Gravitation session of the 59th Rencontres de Moriond"; journal-ref none; v1 27 May 2025 | arXiv abs re-read |

---

## Section D: the classical papers on the Galactic-latitude pattern of new-comet aphelia (OORT1E)

Only bibliographic records were read; **no abstract of any of these three papers was read on a page**, so nothing
here confirms what they say about the latitude pattern.

- **Matese and Whitman (1989).** DOI record (DOI-fmt): "Matese, J. J., & Whitman, P. G. (1989). The galactic disk tidal
  field and the nonrandom distribution of observed Oort cloud comets. Icarus, 82(2), 389–401.
  https://doi.org/10.1016/0019-1035(89)90046-8". This agrees with the fields OORT1EC saw only in a search summary
  (it adds issue 2).
- **Matese and Lissauer (2004).** CR title search: "Perihelion evolution of observed new comets implies the dominance of
  the galactic tide in making Oort cloud comets discernable", John J. Matese, Jack J. Lissauer, Icarus, 2004 (August),
  DOI 10.1016/j.icarus.2004.03.019. DOI-fmt: "Icarus, 170(2), 508–513." Agrees with OORT1EC's search-summary fields
  (adds issue 2 and the DOI).
- **Delsemme (1987).** No record page found: Crossref search returned no 1987 Delsemme record on its first page; ADS
  not readable; a search summary quoting a Cambridge IAU proceedings reference list gave "Delsemme, A. H. 1987, A&A,
  187, 913". Title, end page and DOI: not seen on any page. Status unchanged: NOT FOUND.

---

## What could not be checked

- The A&A journal text of B21 (aanda.org 403); both B21 quotations were confirmed on the arXiv HTML only.
- Any A&A, ADS, SciX or ScienceDirect abstract page (403 or empty); A&A journal fields rest on the DOI record
  (DOI-fmt) plus university portals and KiDS pages.
- KIL1 [10] (bgs-groups catalogue) and OORT1E [3] (CODE web catalogue): no page other than their own exists or was
  found; only re-reads.
- KIL1 [11] arXiv-issued DOI on a page other than the arXiv abs page (DataCite Commons 429).
- OORT1E [1] retrieval date (2026-12-03) and OORT1E [3] "fetched from apollo.astro.amu.edu.pl": not checkable on a page.
- Heisler and Tremaine: author list on a page other than the Arizona portal (see DIFFERS 2).
- The full binding-energy sentence of Vokrouhlický et al. (summariser gave a fragment and a paraphrase); the
  "external field" clause of Iorio's abstract on the second page.
- Whether the DR1 ("Iron") FastSpecFit data model gives the same LOGMSTAR unit as the "latest" documentation.
- The abstracts (and so the latitude-pattern statements) of Delsemme 1987, Matese and Whitman 1989, Matese and
  Lissauer 2004; Delsemme's title and end page.
- The group finder's satellite purity / completeness on DESI DR1 (not in scope here; the arXiv-HTML first 100,000
  characters of 2610.20919 give no figure).
- **Text addressed to an automated reader:** none seen on any page read in this check (each official page was asked;
  each said no). No mirror sites were opened; the small-body-database mirror the earlier look-up flagged was avoided.
- The DOI Foundation formatter returns plain citation text rather than an HTML page; it was used as the "DOI resolver"
  record for journal fields. A person may prefer the publisher's page.
