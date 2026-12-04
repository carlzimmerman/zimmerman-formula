# OORT1 fetch log (the one download authorised by the owner decision of 2026-12-03)

- URL: `https://ssd-api.jpl.nasa.gov/sbdb_query.api?fields=full_name,pdes,prefix,epoch,e,q,i,om,w,tp,data_arc,n_obs_used,condition_code&sb-kind=c`
- Date (UTC): 2026-12-03T19:53:37Z, after the criteria commit 91d02eee0e and the code commit 0291ddca24
- Request: anonymous HTTPS GET, generic client name, no sign-in, no personal or project detail
- HTTP 200; size 497,901 bytes
- sha256 9f13ce76403012c9f2f901c5afc00df973b8158c27af96a84348a862af5f7680
- Saved as `_external_data/oort1_comets/sbdb_comets.json` (new folder, out of git via its own `.gitignore`)
- Content: JSON, signature "NASA/JPL SBDB (Small-Body DataBase) Query API" version 1.0; 4,092 comets (prefix C 3,206,
  P 847, D 39); the 13 fields requested. Parsed with `python3 -I` and `json` only; treated as untrusted data.
- Precision note (seen on opening, before the test ran): e and q are given to 4 and 3 decimals. At q >= 3 AU that limits
  1/a to about +-2e-5 AU^-1 (rounding of e), recorded as departure D-OORT1-01.
- No second table was fetched.

## Second fetch (Amendment A1, owner decision 2026-12-03 "Yes, fetch it"), after the amendment commit 68b5729387

- Catalogue: J/MNRAS/472/4634 (Krolikowska+ 2017, large-perihelion Oort-spike comets), served by the CfA VizieR mirror as
  two tables (the one catalogue). Anonymous HTTPS GET, generic client name, no sign-in, no personal or project detail.
- `https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/472/4634/tablea1&-out.all&-out.max=unlimited`
  - 2026-12-03T20:26:30Z, HTTP 200, 20,191 bytes, sha256-a1 e924a6240f94c43577d5574ee713d2b022b8619fda6c362e93393a9380fd1e23
- `https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/472/4634/tablec1&-out.all&-out.max=unlimited`
  - 2026-12-03T20:26:31Z, HTTP 200, 23,431 bytes, sha256-c1 82c5426a9272f5d900c889e5ef657c49c2cd0ef5a7a467a36656c20216afa29e
- Saved in `_external_data/oort1_comets_original/` (new folder, out of git via its own `.gitignore`). Tab-separated text,
  101 data rows each; original 1/a in 1e-6 AU^-1 (header unit "10-6AU-1", as the amendment assumed). Parsed with
  `python3 -I`; treated as untrusted data. No other table fetched.

## Third fetch (Amendment A2, owner decision 2026-12-03 "Yes, fetch it"), after the A2 commit 589a90f4fa

- Catalogue: CODE, Catalogue of Cometary Orbits and their Dynamical Evolution (Krolikowska and Dybczynski), ver 3.4.0
  (2025-07-31, as the site's footer states). Host apollo.astro.amu.edu.pl only; anonymous HTTPS, generic client name, no
  sign-in, no personal or project detail. No account, log-in, terms page or challenge page was met (the pages show
  "access level 0" and a Login link, not used). No terms of use are stated on the pages read. No other host was tried.
- Documentation read (not kept in the external folder): `search.php` (24,754 bytes), `about.php` (43,843 bytes),
  `index.php` (429,943 bytes, Browse table header only), 2026-12-04T02:32-02:35Z, HTTP 200 each.
- Export 1, the search itself: POST `https://apollo.astro.amu.edu.pl/CODE/results.php` with orbit=original,
  orbit_preferred=1 and no other filter (no 1/a, q, e, class, data or model filter); 2026-12-04T02:33:07Z, HTTP 200,
  429,811 bytes, 7,612 lines (HTML; it says "369 results found among original orbits", "only preferred orbits").
  Saved as `results_original_preferred.html`. sha256-code-html 987a790914e2904b115209dfab5295da19d6aa2d19c37e9a7a4478693fa86936
- Export 2, the plain-text download that page links (`https://apollo.astro.amu.edu.pl/CODE/tmp/codec_results_<session>.txt`,
  session id of that one request); 2026-12-04T02:33:17Z, HTTP 200, 77,330 bytes, 370 lines (1 header + 369 data rows).
  Saved as `codec_results_original_preferred.txt`. sha256-code-txt 96ab1ecd94cfe7f69749041a8c045c473bc36cca567f3e9612520350582eff94
- **CAP EXCEEDED: the fetch and the lane STOP here.** A2 section 7 caps each file at 5,000 data lines counted with `wc -l`
  before any parsing. `wc -l` gave 7,612 for the HTML page (export 1; one table row per comet, 369 comets, but 7,612 lines
  of markup) and 370 for the text export (export 2, within the cap). Sizes (0.43 MB and 0.08 MB; 0.51 MB in all) and the
  number of exports (2 of 6) are within their caps. The 7,612 count was printed at download time but was not checked
  against the cap then: the HTML page was opened to find the link to the text export, and its table header, its "class"
  column markup and the first rows were read, as were the header and three rows of the text export. Nothing was
  computed: no V, no cut, no count of kept comets, no quality-branch test. Under the stricter reading the HTML file is
  over a cap, so no run follows; the question goes back to the owner / coordinating session. No other file was fetched.
- Seen while finding the export (recorded, not used): the text export has no "class" column; the class appears only on
  the HTML page, as a hidden sort digit followed by a visible class such as "2a" or "1a" (column title "new quality orbit
  assessment"); the text export's recip(a) is in 1e-6 au^-1 by its own (1 - e)/q; the HTML table header reads "osculating
  orbit in heliocentric frame (ecplitic J2000)" while its epochs (e.g. 1588 for a 1886 perihelion) are those of original
  orbits.
- Saved in `_external_data/oort1_comets_code/` (new folder, out of git via its own `.gitignore`). Parsed with `python3 -I`,
  string splitting and regular expressions only; treated as untrusted data; nothing executed.
