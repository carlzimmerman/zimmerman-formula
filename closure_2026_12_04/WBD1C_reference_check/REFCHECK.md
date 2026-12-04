# WBD1C: second, independent reference check for the WBD1 draft note (2026-12-04)

> **PROVISIONAL.** Every page below was read through a web summariser (a small model answering questions about a
> fetched page), except five ESA pages whose HTML text was read directly to the terminal (not saved) because the
> summariser would not return the acknowledgement verbatim. Summarisers can drop, reorder or re-type characters. Each
> MATCH below is two independent reads agreeing: the first look-up
> (`closure_2026_12_04/DR4WBP1_wide_binary_distance_prior_art/PRIOR_ART.md`, which read arXiv abstract and HTML pages)
> and this one, on a different page wherever one could be read (publisher page, Crossref record, ar5iv, journal page).
> **A person should still check every entry before publication.** Nothing here was filled from memory. No DIFFERS is
> resolved here: both versions are given. No file was downloaded (no PDF, data or tarball); no account, log-in, form or
> terms; no archive query interface. Neither the kit nor the first look-up was edited. Each paper's result is given as
> its authors state it; nothing is graded.

## Pages used as second sources (abbreviations)

| tag | page | what it is |
|---|---|---|
| OUP | `https://academic.oup.com/mnras/article-lookup/doi/<DOI>` | publisher page (MNRAS), metadata, abstract and full text (summariser saw the first 100,000 characters per call; offsets used where stated) |
| IOP | `https://iopscience.iop.org/article/10.3847/1538-4357/ace101` | publisher page (ApJ) |
| OJAp | `https://astro.theoj.org/article/142887` (and its long-slug URL) | journal page (Open Journal of Astrophysics) |
| CR | `https://api.crossref.org/works/<DOI>` | Crossref public metadata record |
| ar5iv | `https://ar5iv.labs.arxiv.org/html/<id>` | HTML rendering of the arXiv text (title and authors) |
| arXiv-HTML-v | `https://arxiv.org/html/<id>v<n>` | arXiv HTML of a version other than the one the first look-up read (same site: not counted as a different page) |
| ESA-credit | `https://www.cosmos.esa.int/web/gaia-users/credits` | ESA Gaia users' credit page |
| GDR4-cite | `https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/` | Gaia DR4 documentation, credit and citation instructions (generated 30 Nov 2026 per its footer) |
| ESA-papers | `https://www.cosmos.esa.int/web/gaia/dr4-papers` | ESA list of official Gaia DR4 papers |

Pages that failed: the DOI Foundation citation formatter (`citation.doi.org`, HTTP 404 for every DOI tried), Crossref
search page (timeout), Crossref API once (HTTP 429, later succeeded), ScienceDirect and OUCI (HTTP 403), the ESA DOI
landing page for DR4 (`esdcdoi.esac.esa.int/...gaia_data_release_4_gaia_dr4.html`, HTTP 503 "maintenance downtime" on
two tries), arXiv HTML of 2408.13618 (404) and ar5iv for 2408.13618 (redirects to the arXiv abs page).

Verdict words: **MATCH** (second page agrees; "case only" = same words, different capitalisation or punctuation),
**DIFFERS** (both versions given), **NOT SEEN ON A SECOND PAGE** (only the first look-up's page, the same site, or the
same page re-read shows it), **not printed** (the note prints no such field; the value seen is given for the person
to add).

---

## A. Reference list as printed (11 items, `WBD1_wide_binary_distance_2026.tex`), with titles now recorded

| # | printed (short) | authors | year | title (now recorded, as on the second page) | journal | vol | issue | pages / art. | DOI | arXiv | second pages |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | Hernandez, Cookson, Cortés, 2022, MNRAS, doi stab3038, arXiv 2107.14797 | MATCH (OUP "X Hernandez, S Cookson, R A M Cortés") | MATCH as issue year (OUP: issue dated January 2022; published online 27 October 2021) | "Internal kinematics of *Gaia* eDR3 wide binaries" (OUP); ar5iv: "Internal kinematics of GAIA eDR3 wide binaries." (case only) | MATCH | not printed (OUP: 509) | not printed (OUP: 2) | not printed (OUP: 2304–2317) | MATCH | MATCH (ar5iv title and authors agree with OUP) | OUP, ar5iv |
| 2 | Hernandez, 2023, MNRAS 525, 1401, doi stad2306, arXiv 2304.07322 | MATCH ("X Hernandez") | MATCH | "Internal kinematics of *Gaia* DR3 wide binaries: anomalous behaviour in the low acceleration regime" (OUP); ar5iv "GAIA DR3" (case only) | MATCH | MATCH (525) | not printed (OUP: 1) | MATCH as start page (OUP: 1401–1415) | MATCH | NOT SEEN ON A SECOND PAGE (ar5iv re-read; the first look-up also read ar5iv; OUP shows no arXiv id) | OUP, ar5iv (re-read) |
| 3 | Chae, 2023, ApJ 952, 128, arXiv 2305.04613 | MATCH ("Kyu-Hyun Chae") | MATCH | "Breakdown of the Newton–Einstein Standard Gravity at Low Acceleration in Internal Dynamics of Wide Binary Stars" (IOP; ar5iv same, hyphen for en dash) | MATCH | MATCH (952) | not printed (IOP: 2) | MATCH (128) | **not printed; seen on IOP: 10.3847/1538-4357/ace101** (one page only) | MATCH (ar5iv) | IOP, ar5iv |
| 4 | Chae, Lee, Hernandez, Orlov, Lim, Turnshek, Lee, 2026, submitted to ApJ, arXiv 2601.21728 | MATCH on arXiv-HTML-v3 ("K.-H. Chae, B.-C. Lee, X. Hernandez, V. G. Orlov, D. Lim, D. A. Turnshek, Y.-W. Lee"), same site | MATCH (same site) | "Detection of Gravitational Anomaly at Low Acceleration from a Highest-quality Sample of 36 Wide Binaries with Accurate 3D Velocities" (arXiv-HTML-v3) | NOT SEEN ON A SECOND PAGE ("submitted to ApJ": v3 HTML shows no journal reference) | n/a | n/a | n/a | n/a | MATCH (same site only) | arXiv-HTML-v3 only: NOT SEEN ON A DIFFERENT SITE |
| 5 | Banik, Pittordis, Sutherland, Famaey, Ibata, Mieske, Zhao, 2024, MNRAS 527, 4573, arXiv 2311.03436 | **DIFFERS between the two pages** (see list): note = OUP order; ar5iv order differs | MATCH (OUP: vol 527 issue 3, January 2024; online 3 November 2023) | "Strong constraints on the gravitational law from *Gaia* DR3 wide binaries" (OUP and ar5iv) | MATCH | MATCH (527) | not printed (OUP: 3) | MATCH as start page (OUP: 4573–4615) | **not printed; seen on OUP: 10.1093/mnras/stad3393** (one page only) | MATCH (ar5iv title) | OUP, ar5iv |
| 6 | Cookson, 2024, MNRAS, doi stae1820, arXiv 2408.13618 | MATCH (OUP "S A Cookson") | MATCH | "Influence of selection criteria on the interpretation of rotational behaviour of wide-binary star systems" (OUP; arXiv abs same) | MATCH | not printed (OUP: 533) | not printed (OUP: 1) | not printed (OUP: 110–119) | MATCH | NOT SEEN ON A SECOND PAGE (only the arXiv abs page, the first look-up's page, which lists related DOI 10.1093/mnras/stae1820; arXiv HTML 404, ar5iv redirects) | OUP, arXiv abs (re-read) |
| 7 | Cookson, Banik, El-Badry, Sutherland, Penoyre, Pittordis, Clarke, 2026, MNRAS 547, stag342, arXiv 2602.24035 | MATCH (OUP and CR, same order) | MATCH (CR: online 2026-02-25, print 2026-03-03) | "A quality framework for testing gravity with wide binaries: no evidence for MOND" (OUP, CR); arXiv HTML title case (case only) | MATCH | MATCH (547) | not printed (OUP, CR: 2) | MATCH (stag342; OUP permissions link: pages 1–22) | **not printed; seen on OUP and CR: 10.1093/mnras/stag342** | NOT SEEN ON A SECOND PAGE (arXiv HTML re-read, the first look-up's page; OUP and CR give no arXiv id) | OUP, CR, arXiv HTML (re-read) |
| 8 | Pittordis, Sutherland, Shepherd, 2025, OJAp 8, 109, doi 10.33232/001c.142887, arXiv 2504.07569 | MATCH (OJAp, CR) | MATCH (OJAp, CR: 2025-08-01) | "Wide Binaries from GAIA DR3: testing GR vs MOND with realistic triple modelling" (OJAp, CR; the long-slug OJAp page and arXiv-HTML-v1 put a space before the colon) | MATCH | MATCH (8) | not printed (none shown) | **NOT SEEN ON A SECOND PAGE (109): OJAp and CR show no article number** | MATCH | MATCH (OJAp page lists 2504.07569) | OJAp, CR, arXiv-HTML-v1 |
| 9 | Belokurov, Penoyre, Oh et al., 2020, MNRAS, doi staa1522, arXiv 2003.05467 | MATCH (OUP: 12 authors, first three as printed; ar5iv same list) | MATCH | "Unresolved stellar companions with *Gaia* DR2 astrometry" (OUP, ar5iv) | MATCH | not printed (OUP: 496) | not printed (OUP: 2) | not printed (OUP: 1922–1940) | MATCH | MATCH (ar5iv) | OUP, ar5iv |
| 10 | Shepherd, Sutherland, Pittordis, 2026, arXiv 2612.01848 | MATCH on arXiv-HTML-v1 ("P. Shepherd, W. Sutherland, C. Pittordis"), same site | MATCH (same site) | "Wide Binary Gravity Test: Detectability and Impact of Triple System Contamination" (arXiv-HTML-v1; "Submitted to Open Journal of Astrophysics, 2026 Dec 1") | n/a | n/a | n/a | n/a | n/a | MATCH (same site only) | arXiv HTML only: NOT SEEN ON A DIFFERENT SITE |
| 11 | El-Badry, 2024, arXiv 2403.12146 | MATCH (CR record of the journal version: "Kareem El-Badry") | MATCH (CR: 2024-06) | "Gaia's binary star renaissance" (CR, arXiv HTML) | **not printed: CR shows a journal version, New Astronomy Reviews 98, 101694, DOI 10.1016/j.newar.2024.101694** (CR; a web-search summary of ADS gave the same; doi.org resolves to an Elsevier page that returned 403) | not printed (CR: 98) | not printed (none in CR) | not printed (CR: 101694) | not printed (CR: 10.1016/j.newar.2024.101694) | NOT SEEN ON A SECOND PAGE (arXiv HTML only; CR gives no arXiv id) | CR, arXiv HTML (re-read) |

**Count:** fully matched on a second page **3** (1, 3, 9); **with a DIFFERS 1** (5: author order differs between the
publisher and arXiv pages; the note follows the publisher); **not seen twice on a different page 7** (2, 6, 7: every
bibliographic field matches, only the arXiv identifier is on arXiv pages alone; 4, 10: arXiv only; 8: article number
109 on neither OJAp nor Crossref; 11: arXiv id on arXiv only, and a journal version exists that the note does not
print).

## Every DIFFERS (both versions; neither resolved here)

1. **[5] Banik et al. 2024, author order.** OUP (publisher page for 10.1093/mnras/stad3393): "Indranil Banik,
   Charalambos Pittordis, Will Sutherland, Benoit Famaey, Rodrigo Ibata, Steffen Mieske, Hongsheng Zhao". ar5iv
   (2311.03436): "Indranil Banik, Will Sutherland, Charalambos Pittordis, Benoit Famaey, Rodrigo Ibata, Steffen Mieske,
   Hongsheng Zhao". The note prints the OUP order.

Fields the note does not print but that were seen on a page (for the person to add after checking): titles (all 11);
[1] 509(2) 2304–2317; [2] issue 1, end page 1415; [3] DOI 10.3847/1538-4357/ace101, issue 2; [5] DOI
10.1093/mnras/stad3393, issue 3, end page 4615; [6] 533(1) 110–119; [7] DOI 10.1093/mnras/stag342, issue 2; [9]
496(2) 1922–1940; [11] New Astronomy Reviews 98, 101694, DOI 10.1016/j.newar.2024.101694. Each of these was seen on
one page in this check (two for [7] and [11] where stated), so each is itself a single read.

---

## B. Statements in the note about what a paper says (abstract and section 6)

| # | note's statement | source sentence on a second page (exact, as the summariser returned it) | page | verdict on the note's wording |
|---|---|---|---|---|
| B1 | Unresolved companions of a wide pair's stars inflate its measured relative velocity [9] | "We also illustrate how unresolved hierarchical triples inflate the relative velocity signal in wide binaries." | OUP (abstract) | FAITHFUL (the paper says hierarchical triples) |
| B2 | Hernandez (2023) restricts to D < 125 pc "because kinematic contaminants grow as the mean distance grows" [2]; section 6: "D < 125 pc with a 125-170 pc comparison sample, chosen because contaminants grow with distance" | Cut: "for a distance cut of D < 125 pc leaves only 1352 binary pairs." Crowding: "within that distance the data show no overcrowding." Distance test: "kinematic contaminants necessarily grow in importance as the mean distance of the binaries considered increases"; comparison: "This time the distance cut is 125 < (D/pc) < 170."; conclusion (part): "render wide binary samples with mean distances even 64 per cent larger than 125 pc" (inadequate for inferring fine kinematic details). The summariser reports the paper "gives no direct justification for choosing 125 pc". | OUP (body) | PARTLY FAITHFUL: the paper's words on contaminants growing with distance and on the 125–170 pc comparison sample are on the page; that the 125 pc limit was *chosen because of* them is the note's (and the first look-up's) reading, not a sentence seen on this page. The 450 binaries / 1352 pairs counts at different selection stages were not reconciled here |
| B3 | Cookson et al. (2026) write that a faint close companion is harder to find farther out [7] | "It is more difficult to identify a faint CB companion at a larger heliocentric distance"; also "which are harder to detect further out because they become fainter and have a smaller angular separation" | OUP (body, Section 3.2.5 and later) | FAITHFUL |
| B4 | A review states RUWE is most sensitive to binaries that are nearby [11] | "ruwe is thus most sensitive to binaries that are nearby" (fragment, Section 4.1); Figure 1 caption fragment "this leads to increased sensitivity at close distances" | arXiv HTML (same site as the first look-up) | FAITHFUL on the page, but NOT SEEN ON A DIFFERENT PAGE |
| B5 | within 130 pc of the sun [1] | "Our final high-purity sample consists of 423 binary pairs within 130 pc of the sun" | OUP (abstract) | FAITHFUL |
| B6 | within 130 pc [6] | "any observed anomalous behaviour in solar neighbourhood wide binaries within 130 pc" (fragment) | OUP (abstract) | FAITHFUL |
| B7 | d < 150 pc [4] | "Distance of the binary system from the Sun is less than 150 pc." | arXiv-HTML-v3 (same site) | FAITHFUL, NOT SEEN ON A DIFFERENT SITE |
| B8 | within 250 pc, with a fitted close-binary fraction of 62.81 % [5] | "We investigate this with a detailed statistical analysis of *Gaia* DR3 data on 8611 WBs within 250 pc of the Sun." Table 3 nominal row f_CB "62.81 (+1.05/−1.20)"; text "our nominal 63 ± 1 per cent" | OUP (abstract; body offset 100,000) | FAITHFUL |
| B9 | d < 300 pc [8] | "(i.e. estimated distance <300 pc)"; "This reduces the sample to 23,223 wide-binary candidates" | arXiv-HTML-v1 (first look-up read v2); OJAp page did not show these sentences | FAITHFUL, NOT SEEN ON A DIFFERENT SITE |
| B10 | Chae (2023) [3]: within 80 and within 200 pc, bin x0 = −10.3, δ = 0.088 ± 0.034 and 0.109 ± 0.013, calibrated multiplicity fractions 0.43 and 0.65; calls the two consistent; ties the higher fraction to more hidden companions at larger distance | Table 2 as returned: "<80 pc, clean": f_multi 0.43, δ(x0 = −10.3) 0.088 ± 0.034; "<200 pc, clean": 0.65, 0.109 ± 0.013 (strict: 0.41, 0.092 ± 0.036; 0.61, 0.096 ± 0.014). "The results are consistent with those for the benchmark samples." "Thus, there are more unresolved hidden companions at larger distances." Abstract: "from the main sample of 26,615 wide binaries within 200 pc"; "the multiplicity fraction is calibrated so that binary internal motions agree statistically with Newtonian dynamics." | IOP (abstract; body offset 100,000) | FAITHFUL (the note's numbers are the "clean" samples; the note does not say so) |
| B11 | Hernandez (2023) sets a 125–170 pc comparison sample beside its main one [2] | "This time the distance cut is 125 < (D/pc) < 170."; "the Δ_V versus m_B scalings have disappeared" | OUP (body) | FAITHFUL |
| B12 | Cookson et al. (2026) compare 130 and 150 pc; at d_h < 150 pc without an ipd filter the likelihood ratio turns from Newton to MOND; recommend 150 pc with an ipd_frac_multi_peak filter [7] | "We therefore extend our sample out to 150 pc in Fig. 12a. MOND is now 12× more likely than Newton." (the ipd_frac_multi_peak = 0 requirement is introduced only for the next panel); "The best-fitting Newtonian model is now 88× more likely than the best-fitting MOND model."; Fig. 12 caption fragment "we can get a fake MOND signal if we extend our sample out to 150 pc"; Section 6.10: "Moreover, the sample went out to 250 pc, much higher than our recommended limit of 150 pc with an ipd_frac_multi_peak filter."; Section 3.3: "For the highest-purity samples, we recommend using this filter in conjunction with a conservative distance limit."; "Here we show results for 130 pc (Fig. 4a) and 150 pc (Fig. 4b)." Abstract: "Newtonian gravity is up to 1500× more likely than MOND for our cleanest sample." | OUP (body, offsets 0 and 100,000) | FAITHFUL |
| B13 | Chae et al. (2026) [4]: share with ṽ > 1.4 is 0.053 in its d < 150 pc basic-cut sample, 0.075 in a comparable 150 pc literature sample, 0.108 in the full 300 pc literature sample | "The occurrence rate of v~>1.4 in our basic-cut sample is P(v~>1.4)=0.053."; "Probability of P(v~>1.4)=0.053 in our basic-cut sample is lower than 0.075 in the PSS sample."; "The PSS sample for the whole distance range d<300 pc has a higher value of P(v~>1.4)=0.108."; Fig. 8 caption fragment: a "PSS" sample "satisfying the same distance limit d<150pc and a similar sky-plane separation limit"; conclusion fragment "contains a smaller fraction of systems with hidden tertiaries" | arXiv-HTML-v3 (first look-up read v4; same site) | FAITHFUL, NOT SEEN ON A DIFFERENT SITE. The summariser once attributed the PSS sample's reference [59] to "Hernandez et al." and then said the reference's authors were "not named in the captured text"; who "PSS" are was not established on any page |
| B14 | Shepherd et al. (2026) find RUWE detection of simulated triples 15–20 % better at the closer of 125 pc vs 300 pc [10] | fragments: "In particular RUWE detection success is 15 - 20% higher than for the"; "which reflects the closer 125 pc vs 300 pc sample distance limit" | arXiv-HTML-v1 (same site as the first look-up) | FAITHFUL as far as the fragments go; NOT SEEN ON A DIFFERENT SITE |
| B15 | "Two papers compare two distance limits ... A third, Cookson et al. (2026), compares 130 and 150 pc" | as B10, B11, B12 | IOP, OUP | FAITHFUL to the pages read (whether other papers do so is a literature claim, not checked here) |

---

## C. Gaia acknowledgement and how to cite Gaia DR4 (as the official pages state on 2026-12-04)

**Acknowledgement text** (GDR4-cite, read as page text; the ESA-credit page links to it and says "When using Gaia
data, please acknowledge the people and institutes that were involved in making the data available to you."):

> This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

LaTeX version as given on the same page:

```
This work has made use of data from the European Space Agency (ESA) mission
{\it Gaia} (\url{https://www.cosmos.esa.int/gaia}), processed by the {\it Gaia}
Data Processing and Analysis Consortium (DPAC,
\url{https://www.cosmos.esa.int/web/gaia/dpac/consortium}). Funding for the DPAC
has been provided by national institutions, in particular the institutions
participating in the {\it Gaia} Multilateral Agreement.
```

URL: https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/ (page
footer: generated Mon Nov 30 11:10:53 2026). The same page also says the data are free to use "provided credit is
given to 'ESA/Gaia/DPAC'".

**How to cite Gaia DR4** (same page, exact): "If you have used Gaia DR4 data in your research, please cite both the
Gaia mission paper and the Gaia DR4 release paper:" then "Gaia Collaboration et al. (2016b): The Gaia mission" and
"Gaia Collaboration et al. (2026b): Gaia Data Release 4: content and properties." It adds: "In addition, please cite
(some of) the following papers ... as appropriate:" "Fabricius (2026): Gaia Data Release 4: Catalogue validation;" and
points to https://www.cosmos.esa.int/web/gaia/dr4-papers. The page gives no journal, volume or DOI for these. Fields
found on other pages:

| paper | fields seen | pages |
|---|---|---|
| The Gaia mission | "Gaia Collaboration"; title "The Gaia mission"; ADS bibcode 2016A&A...595A...1G (ESA-papers; A&A 595, A1 read from the bibcode, not a stated field); journal DOI 10.1051/0004-6361/201629272 (arXiv abs related DOI); arXiv 1609.04153 (ESA-papers and arXiv abs) | ESA-papers, arXiv abs |
| Gaia DR4 release paper | arXiv title "Gaia Data Release 4. Content and Properties" (ESA-papers: "Gaia Data Release 4: Content and properties"; citation page: "content and properties"; punctuation/case differ between pages); authors begin "Gaia Collaboration, A.G.A. Brown, A. Vallenari, J. Sahlmann, J.H.J. de Bruijne, T. Prusti, F. Arenou" et al.; arXiv 2612.06191 (ESA-papers and arXiv abs), v1 3 Dec 2026; comments "Accepted for publication in A&A, 38 pages, 10 figures"; no journal volume or DOI yet (arXiv DOI 10.48550/arXiv.2612.06191, registration pending) | arXiv abs, ESA-papers |
| Catalogue validation (optional) | "C. Fabricius, C. Babusiaux, X. Luri, M. Manteiga, T. Muraveva, C. Reylé, F. Spoto, A. Vallenari" and 25 more; arXiv 2612.02792 (ESA-papers and arXiv abs), v1 1 Dec 2026, "submitted to Astronomy and Astrophysics" | arXiv abs, ESA-papers |

**DR4 archive DOI:** NOT FOUND. GDR4-cite gives none; ESA-credit links to a "DOI information" page
(`https://esdcdoi.esac.esa.int/esdc-dois/doi/html/data/astronomy/gaia/gaia_data_release_4_gaia_dr4.html`) that
returned HTTP 503 twice; the ESA DR4 page says "Each release comes with its own credit lines and DOI" without giving
it.

**Wide-binary catalogue the samples were built from:** the note names none (it says "Gaia DR4 extracts built with the
same cuts"). If the samples derive from a published pair catalogue, that catalogue's citation must be added; the EDR3
catalogue's fields are in D1.

---

## D. References a referee would expect that the note does not print

| # | entry | full fields seen | what the abstract reports (from the page) | pages | status |
|---|---|---|---|---|---|
| D1 | Gaia EDR3 catalogue of a million wide binaries (first look-up: PARTLY READ, fields missing) | Kareem El-Badry, Hans-Walter Rix, Tyler M Heintz; 2021; "A million binaries from *Gaia* eDR3: sample selection and validation of *Gaia* parallax uncertainties"; MNRAS 506(2) 2269–2295; DOI 10.1093/mnras/stab323; arXiv 2101.05282 (first look-up) | "We construct from *Gaia* eDR3 an extensive catalogue of spatially resolved binary stars within ≈1 kpc of the Sun"; "The catalogue contains 1.3 (1.1) million binaries with >90 per cent (>99 per cent) probability of being bound" | OUP | READ ON THE PAGE |
| D2a | Paper introducing RUWE as a binary indicator: Belokurov et al. 2020 (already printed as [9]) | as row 9 of section A | as B1; the abstract names the "renormalized unit weight error (RUWE), provided as part of Gaia DR2" | OUP, ar5iv | READ ON THE PAGE |
| D2b | Technical note defining RUWE: GAIA-C3-TN-LU-LL-124-01 | identifier only. ESA DR2 known-issues page: "When using the data given in "DR2_RUWE_V1.zip" we ask you to cite the technical note GAIA-C3-TN-LU-LL-124-01." Author, title and date not seen on any HTML page (the note itself is a PDF, not opened; a search summary was unsure of the author) | ESA page: the re-normalised unit weight error is described there; no abstract | `https://www.cosmos.esa.int/web/gaia/dr2-known-issues` | PARTLY READ |
| D3a | Detectability of unresolved companions in Gaia (since 2023): Castro-Ginard et al. 2024 | Alfred Castro-Ginard, Zephyr Penoyre, Andrew R. Casey, Anthony G.A. Brown, Vasily Belokurov, Tristan Cantat-Gaudin, Ronald Drimmel, Morgan Fouesneau, Shourya Khanna, Evgeny P. Kurbatov, Adrian M. Price-Whelan, Hans-Walter Rix, Richard L. Smart; "Gaia DR3 detectability of unresolved binary systems"; A&A 688, A1 (2024); DOI 10.1051/0004-6361/202450172; arXiv 2404.14127 | "We compute the maximum ruwe value which is compatible with single-source solutions as a function of their location on-sky." The abstract as returned does not discuss distance; a search summary (not the page) says detectability falls with distance, about half detectable near 100 pc | arXiv abs | READ ON THE PAGE (fields); distance dependence PARTLY READ (search summary only) |
| D3b | Guerriero, Penoyre, Brown 2025/2026 | F. Guerriero, Z. Penoyre, A. G. A. Brown; "Nominal thresholds for good astrometric fits, and prospects for binary detectability, for the full extended Gaia mission"; journal-ref "Mon Not R Astron Soc (2026)"; DOI 10.1093/mnras/stag654; arXiv 2511.02476 | "the number of detectable short-period binaries increases by 5-10% with each subsequent data release" (fragment); the abstract does not discuss distance | arXiv abs | READ ON THE PAGE (no distance result) |
| D3c | Shepherd et al. 2026 (already printed as [10]) and Manchanda et al. 2023 (first look-up, READ ON THE PAGE) | not repeated | - | - | see section A / first look-up |
| D4a | Follow-up with RVs: Saglia et al. 2025 (first look-up READ, DOI missing) | R. Saglia, L. Pasquini, F. Patat, H.-G. Ludwig, R. Giribaldi, I. Leao, J. R. de Medeiros, Michael T. Murphy; "Testing gravity with wide binaries -- 3D velocities and distances of wide binaries from Gaia and HARPS"; A&A 699, A151 (2025); DOI 10.1051/0004-6361/202555115; arXiv 2506.05049 | "Of the 44 pairs observed with HARPS, 27% show sign of multiplicity or are not suitable for the test." 32 kept | arXiv abs | READ ON THE PAGE |
| D4b | Follow-up with RVs: Pasquini et al. 2026 (first look-up READ, title missing) | L. Pasquini, R. Saglia, F. Patat, L. Berni, D. Bossini, L. Magrini, H. Ludwig, M. T. Murphy, J.R. de Medeiros, J. Chanamé; "Wide binaries without viable bound Newtonian orbits"; arXiv 2602.04661 (4 Feb 2026); no journal reference | as in the first look-up (A18) | arXiv abs | READ ON THE PAGE |
| D4c | Speckle and RV follow-up of a gravity-test sample: Chae et al. 2026 (already printed as [4]) | as row 4 | controls hidden companions with multi-epoch RVs and speckle (first look-up A8) | - | see section A |
| D4d | SOAR speckle (first look-up C6, PARTLY READ) | Andrei Tokovinin, Brian D. Mason, Rene A. Mendez, Edgardo Costa; "Speckle Interferometry at SOAR in 2023"; "Accepted by The Astronomical Journal" (no journal ref); arXiv 2405.10071 | "1913 measurements of 1533 resolved pairs or subsystems"; the abstract does not describe a wide-pair sample within 100 pc | arXiv abs | READ ON THE PAGE (fields); not a wide-binary gravity-test follow-up as far as the abstract shows |

---

## Ready-to-use reference block (only fields seen on a page in this check or the first look-up; single-page fields marked †)

1. X. Hernandez, S. Cookson, R. A. M. Cortés, 2022, "Internal kinematics of Gaia eDR3 wide binaries", MNRAS, 509(2), 2304–2317†, doi:10.1093/mnras/stab3038, arXiv:2107.14797.
2. X. Hernandez, 2023, "Internal kinematics of Gaia DR3 wide binaries: anomalous behaviour in the low acceleration regime", MNRAS, 525(1)†, 1401–1415†, doi:10.1093/mnras/stad2306, arXiv:2304.07322.
3. K.-H. Chae, 2023, "Breakdown of the Newton–Einstein Standard Gravity at Low Acceleration in Internal Dynamics of Wide Binary Stars", ApJ, 952(2)†, 128, doi:10.3847/1538-4357/ace101†, arXiv:2305.04613.
4. K.-H. Chae, B.-C. Lee, X. Hernandez, V. G. Orlov, D. Lim, D. A. Turnshek, Y.-W. Lee, 2026, "Detection of Gravitational Anomaly at Low Acceleration from a Highest-quality Sample of 36 Wide Binaries with Accurate 3D Velocities", arXiv:2601.21728 (submitted to ApJ; arXiv only).
5. I. Banik, C. Pittordis, W. Sutherland, B. Famaey, R. Ibata, S. Mieske, H. Zhao, 2024, "Strong constraints on the gravitational law from Gaia DR3 wide binaries", MNRAS, 527(3)†, 4573–4615†, doi:10.1093/mnras/stad3393†, arXiv:2311.03436. [author order DIFFERS on arXiv; see list]
6. S. A. Cookson, 2024, "Influence of selection criteria on the interpretation of rotational behaviour of wide-binary star systems", MNRAS, 533(1)†, 110–119†, doi:10.1093/mnras/stae1820, arXiv:2408.13618.
7. S. A. Cookson, I. Banik, K. El-Badry, W. Sutherland, Z. Penoyre, C. Pittordis, C. J. Clarke, 2026, "A quality framework for testing gravity with wide binaries: no evidence for MOND", MNRAS, 547(2), stag342, doi:10.1093/mnras/stag342, arXiv:2602.24035.
8. C. Pittordis, W. Sutherland, P. Shepherd, 2025, "Wide Binaries from GAIA DR3: testing GR vs MOND with realistic triple modelling", OJAp, 8, [article number 109 not seen on a second page], doi:10.33232/001c.142887, arXiv:2504.07569.
9. V. Belokurov, Z. Penoyre, S. Oh, et al., 2020, "Unresolved stellar companions with Gaia DR2 astrometry", MNRAS, 496(2)†, 1922–1940†, doi:10.1093/mnras/staa1522, arXiv:2003.05467.
10. P. Shepherd, W. Sutherland, C. Pittordis, 2026, "Wide Binary Gravity Test: Detectability and Impact of Triple System Contamination", arXiv:2612.01848 (submitted to OJAp; arXiv only).
11. K. El-Badry, 2024, "Gaia's binary star renaissance", New Astronomy Reviews, 98, 101694, doi:10.1016/j.newar.2024.101694 (Crossref record; ADS via a search summary), arXiv:2403.12146.
12. Gaia Collaboration, 2016, "The Gaia mission", A&A, 595, A1 (from an ADS bibcode on the ESA page), doi:10.1051/0004-6361/201629272†, arXiv:1609.04153.
13. Gaia Collaboration, A. G. A. Brown, A. Vallenari, et al., 2026, "Gaia Data Release 4: Content and properties" (title form differs between pages), A&A (accepted; no volume), arXiv:2612.06191.
14. (optional) C. Fabricius, et al., 2026, "Gaia Data Release 4: Catalogue validation", submitted to A&A, arXiv:2612.02792.
15. (if the samples rest on it) K. El-Badry, H.-W. Rix, T. M. Heintz, 2021, "A million binaries from Gaia eDR3: sample selection and validation of Gaia parallax uncertainties", MNRAS, 506(2)†, 2269–2295†, doi:10.1093/mnras/stab323, arXiv:2101.05282.

Acknowledgement: the text quoted in section C, verbatim.

---

## What could not be checked

- The DOI Foundation citation formatter (404 for every DOI) and Crossref search (timeout); Crossref's public record was
  read only for 10.1093/mnras/stag342, 10.33232/001c.142887 and 10.1016/j.newar.2024.101694.
- arXiv identifiers of [2], [6], [7], [11]: seen only on arXiv pages (no publisher page or Crossref record showed them).
- [4] and [10]: arXiv only (another version of the same site); no journal record exists for either, as far as the pages
  show.
- [8] OJAp article number 109: not on the OJAp page nor in the Crossref record.
- [11] journal version: the publisher page (ScienceDirect) returned 403; fields come from Crossref and a search summary.
- B2: whether Hernandez 2023 states a reason for its 125 pc cut beyond the overcrowding sentence; the summariser read
  the first 100,000 of 148,943 characters of the OUP page.
- B13: who the "PSS" sample's authors are (reference [59] of Chae et al. 2026 not resolved on the page).
- Gaia DR4 data DOI: the ESA DOI landing page returned HTTP 503 twice; not found anywhere else.
- Gaia DR4 release paper: no journal volume, pages or DOI yet (accepted to A&A per arXiv comments).
- RUWE technical note GAIA-C3-TN-LU-LL-124-01: author, title and date not seen on an HTML page.
- Castro-Ginard et al. 2024's distance dependence: only in a search summary, not on the abstract page as returned.
- The full texts on OUP were read in 100,000-character windows; sections not asked about were not read.
- Five ESA pages (GDR4-cite, ESA-papers, the ESA DR4 page, the DR2 known-issues page, and the RUWE technical note page)
  were read as HTML text printed to the terminal, not saved, because the summariser would not reproduce the
  acknowledgement verbatim. The GDR4-cite page states that use of the archive website "constitutes acceptance" of its
  general terms; nothing was accepted, clicked or submitted.
- No page contained text addressed to the reader as instructions.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
