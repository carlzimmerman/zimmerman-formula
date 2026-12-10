# BHR1 addendum A1 RESULT: Gaia's dormant black holes (item 7)

Criteria: ADDENDUM_A1_DORMANT_BH.md (origin 98d882868a), committed alone before any query or Gaia row. Carl's decision
(2026-12-10): item 7 added. Carl's decision (2026-12-10): GO on the DR4 black-hole fetch. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* FITTED. Footings never pooled.

## Verdict in plain words

The DR4 dormant black holes give Newtonian orbits, as predicted, and no wide companion to test the law.
- **7a, inner orbits:** CONSISTENT. Bare-law shifts are 1e-11 to 7e-8. Every orbit with a period error measures that
  error at 4.7e-5 or above, so the shift lies at least 600 times below any measurement. This is the Newtonian/PN
  limit (DRV1 S12d) holding where it must, not a test that could fail.
- **7b, wide companions:** NONE FOUND for Gaia BH1 and BH3. BH2 has 4 faint co-movers against a background of 3.8 per
  offset cone; each is NOT EVALUABLE or unbound under Newton, so they read as interlopers. Over all 33 systems,
  co-movers in 5 r_M total 3,273 against 3,280 in the offset cones. There is no excess anywhere, so every
  "companion" is a field or cluster interloper. Form B's prediction (Newtonian) is not challenged; the bare law is not
  tested.
  - Geometry is no obstacle: r_M is 20-78 arcsec for BH1-3.
  - The law's proper-motion signal at r_M, 0.10-0.28 mas/yr, is 2-50 times BH1-3's proper-motion errors.
  - What is missing is a bound tertiary.
- **7c, population:** none. There is no form-B-specific prediction (frozen); the distribution is described only.
- a0 appears: yes in 7a and 7b (as a vanishing correction and as r_M), no in 7c.

## 0. Blind-read check

Done before the addendum was committed (section 0 there): no conflict. Safeguard applied: rows whose source_id is in
the wide-binary G5 superset (45,944 ids) were dropped before inspection. The count dropped is 0 in the co-mover cones
and 1 in the 2,686 merged candidate rows.

## 1. Fetch (manifest `bhr1_a1_fetch_manifest.jsonl`: endpoint, query, sha256, bytes, rows, UTC time per query)

- Endpoint: anonymous ESA Gaia TAP, one connection, sequential, generic client name. There are 207 successful
  queries, 4.77 MB in all (cap 2 GB).
- Raw rows are kept outside the repository and never committed. They were read with `python3 -I`.

| query | rows | note |
|---|---|---|
| Q0 schema | 254 | all needed columns present under the frozen names |
| Q2 BH1-3 | 4 | all three DR3 ids exist in DR4: BH1 Orbital (P 185.33 d), BH2 SB1 + Orbital (P 1276.9 d), BH3 AstroSpectroSB1 (P 4143 d, e 0.726) |
| Q1 as frozen (one join) | aborted | the sync query returned 408 and the async job was ABORTED server-side (D-A1-2) |
| Q1a nss_masses, m2_lower > 3 | 2,688 | 2,684 distinct sources |
| Q1b gaia_source + nss_two_body_orbit by id (6 batches) | 2,980 | merged to 2,686 candidate rows (`bhr1_a1_merge.py`) |
| Q3 co-mover cones, 33 systems x (1 + 5 offset) | 198 queries | about 3,300 rows on and off source |

## 2. 7a table (from bhr1_a1.json; bare-law shift; the screened prediction is exactly 0)

| system | M_BH (Msun) | a_rel (AU) | g (m/s^2) | y canonical | dP/P canonical / alt | sigma_P/P |
|---|---|---|---|---|---|---|
| Gaia BH1 | 10.5 [10.0, 10.9] | 1.43 | 3.3e-2 | 3.5e8 | -1.4e-9 / -1.7e-9 | 7.3e-4 |
| Gaia BH2 | 10.2 [9.7, 10.6] | 5.15 | 2.5e-3 | 2.7e7 | -1.9e-8 / -2.3e-8 | 5.2e-4 |
| Gaia BH3 | 34.9 [34.4, 35.5] | 16.66 | 7.7e-4 | 8.2e6 | -6.1e-8 / -7.4e-8 | 2.3e-2 |
| 30 DR4 candidates | 22-2474 (mostly SB1 lower bounds) | 0.19-36 | 1.3e-3 to 83 | 1.4e7 to 8.9e11 | max 4.3e-8 | 4.7e-5 to 0.24 |

- Two eclipsing candidates have no period_error, so they are not evaluable. The other 31 are below error.
- BH masses use the DR4 photocentre orbit plus parallax and an assumed visible-star mass of 1.0 Msun (0.7-1.3
  bracket; D-A1-1). They sit 5-15 % above the published discovery values, which is enough here.
- K-a (Kepler on candidates with nss_masses m1, m2 and an astrometric orbit): N = 2, median a_Kepler/a_photocentre
  0.85. Reported, not graded.

## 3. 7b, per system (geometry and co-movers; Milky Way field for context only, form B has no EFE rule)

| system | d (kpc) | r_M canonical / alt (AU) | r_M (arcsec) | g_MW/a0 canonical / alt | law's dmu at r_M vs sigma_mu(BH) (mas/yr) | co-movers (background) | word |
|---|---|---|---|---|---|---|---|
| Gaia BH1 | 0.486 | 25,756 / 23,429 | 53 | 2.42 / 2.00 | 0.261 vs 0.018 | 0 (0.2) | NONE FOUND |
| Gaia BH2 | 1.271 | 25,388 / 23,094 | 20 | 2.53 / 2.09 | 0.099 vs 0.005 | 4 (3.8), G 19.6-21.2, R 6-11 | NOT EVALUABLE (interlopers) |
| Gaia BH3 | 0.602 | 47,058 / 42,806 | 78 | 2.40 / 1.98 | 0.284 vs 0.138 | 0 (0.0) | NONE FOUND |
| 30 DR4 candidates | 0.1-4.8 | 3e4-4e5 | 14-246 | 1.4-2.8 | | 3,273 in all vs 3,280 background | no excess; per-companion words in bhr1_a1.out |

- BH3 has no ED-2 stream member inside 5 r_M (about 1.1 pc) within 5 km/s. The stream test would need a wider
  footprint than the frozen cone, which this addendum does not include.
- All three known holes sit where the Milky Way's field is about 2-2.5 a0. Under a theory with an EFE that field
  would dominate the internal field beyond about r_M / 1.5. Form B has no EFE rule (EFH1), so its number stays
  Newtonian.

## 4. 7c description (no word)

- Counts: 2,681 systems with m2_lower > 3 Msun; 842 have m2 > 5.
- Quantiles (10 / 50 / 90 %):
  - m2: 3.2 / 4.1 / 8.1 Msun;
  - e: 0.02 / 0.25 / 0.58;
  - P: 4.8 / 418 / 1,887 d;
  - flux ratio: 0.02 / 0.15 / 0.53.
- Most m2 values are SB1 mass-function lower bounds with an m1 from the HRD. The top of the list (hundreds to
  thousands of Msun) is unphysical: a wrong m1 or a spurious orbit. It is not a population of real holes.

## 5. Controls

- MUTATE (bhr1_a1_MUTATE.*): a0 x 1e6 makes the predicted shift exceed the period errors. It bites (exit 0 on bite).
- K-b: the offset-cone background is in the table, and it absorbs every co-mover count.
- The frozen second MUTATE (velocity window x 0 gives zero companions) holds by construction of the strict `<`. It
  was not run as a query (D-A1-5).

## Against the by-hand guesses

- 7a: matched (shifts 1e-11 to 7e-8).
- 7b: matched for BH1 and BH2 (NONE FOUND or interlopers). Missed for BH3: no stream co-movers inside the frozen cone,
  where a few were expected.
- 7c: matched.

Files: bhr1_tap.py (fetch), bhr1_a1_merge.py, bhr1_a1_common.py, bhr1_a1_q3.py, bhr1_a1.py, bhr1_a1.json / .out,
bhr1_a1_MUTATE.json / .out, bhr1_a1_fetch_manifest.jsonl. Run (no network after the fetch):
`BHR1_RAW=<raw dir> python3 -I bhr1_a1.py`.
