# PRG1 fetch log

All fetches 2027-01-01, UTC; files kept outside the repository in a new, empty scratch directory; parsed with `python3 -I`.
The local DNS resolver returned SERVFAIL for the ATNF host; a public resolver gave 150.229.22.39 (CNAME www-atnf.lbext.csiro.au), and curl was pointed at that address with `--resolve` (same host name and TLS certificate).

| UTC | URL (query part abridged to its columns and condition) | result | sha256 |
|---|---|---|---|
| 12:36:37 | https://www.atnf.csiro.au/research/pulsar/psrcat/proc_form.php, version 2.7.0, columns JName RaJ DecJ GL GB PX Dist Dist_DM Dist_A PB BinComp Type Assoc Survey, condition exist(PB), style "Long with errors" | 601,773 bytes, HTML with reference links; only the first 12 lines of its table were looked at (the listed columns) | `771199eaea91a90916e84c356acab70db76746017ee69fb3f138419edd947a44` |
| 12:36:56 | same, style "Long csv with errors" | 571 rows; parsed by `prg1_parse.py` into `prg1_atnf_input.csv` | `66746421f77aa16005ee487cb99cc11a9989c4cc3559ab870eac9bcf89c02e40` |

Columns returned: exactly the listed ones (and their errors and reference codes). No spin period, no period derivative, no acceleration, no proper motion was requested or returned. No BLIND_NOTE was needed for the fetch.
