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
