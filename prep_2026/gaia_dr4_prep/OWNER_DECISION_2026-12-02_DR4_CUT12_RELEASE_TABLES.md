# OWNER DECISION, 2026-12-02 (pre-data): placement of the multiple-star tables ESA added at the DR4 release (cut 12)

**Status: filed.** Committed alone on 2026-12-02, after the DR4 archive opened and **before any cut-12 id file was
fetched or opened** (no `GO`-covered NSS query has returned data; the archive's anonymous queue refused every job until
this was written). The owner answered **"Option 2"** in chat to the question: count (1) the four supplementary tables
only, (2) the supplementary tables and every other orbit table, or (3) only the original six. It applies Amendment 17
(a)'s last bullet ("A table that ESA adds or renames at release is placed by this same rule, and the placement is
recorded in the fetch manifest before the data are opened"). It edits no frozen file. kappa = 1/2 FITTED; footings
never pooled; not theory closed. Nothing here says the data favour the framework.

## 1. Why the question arose

DR4 has tables of multiple-star solutions that were not in the draft data model Amendment 17 read. At G1 the session
first recorded them as "excluded, not in the frozen list". That misread A17 (a); it was withdrawn on the G1 blind audit's
finding R1 (`closure_2026_12_02/DR4G1A_g1_blind_audit/AUDIT.md`), and the placement was put to the owner.

## 2. What is decided (option 2: the literal reading of A17 (a))

**Counted** in the binding reading `A17_primary` and in variant `V17a`, every solution type, no quality threshold
(as A15 (b), A17 (a)):

| table | rows (ESA size) | note |
|---|---|---|
| `nss_acceleration_astro_supp` | 6,888 | ESA: solutions missing from the main table, mainly bright sources |
| `nss_multiple_orbits_supp` | 1,153 | same |
| `nss_two_body_orbit_supp` | 37,603 | same |
| `nss_resolved_pair_supp` | 5,666 | two-source; A17 (b)'s own-pair exemption (`ResolvedPairFixed`, `ResolvedPairLinear` only) applies as to `nss_resolved_pair` |
| `bh_two_body_orbit` | 126 | dormant black-hole orbits |
| `rvs_two_body_orbit` | 638,966 | RVS line-profile orbits; ESA warns some are unreliable; counted with no threshold |
| `resolved_pair_orbit` | 480 | two-source; no linear type, so an own-pair entry rejects (A17 (b)) |
| `rv_combined_orbital_solutions` | 163 | |
| `rv_constrained_multiple_systems` | 165 | |
| `rv_constrained_single_systems` | 546 | |

`V17b` (the variant without resolved pairs) counts the same list without `nss_resolved_pair_supp` and
`resolved_pair_orbit`.

**Not counted**, with reasons (A17 (a)'s rule: tables that carry solution parameters):
`nss_masses_supp` (derived masses), the three `nss_orbital_alternative_validation_criteria_*` tables (validation
statistics of solutions in counted tables), `gaia_exoplanet_candidates` (a candidate list; the solutions sit in counted
tables), `gbms_multiples` (a group-membership list, which would also list co-moving pairs themselves).

**Still to be placed by the owner** (outside the question asked): `vari_eclipsing_binary` (2,392,500 rows),
`vari_compact_companion` (6,224), `nearest_stars_dynamics` (1,077). No cut-12 id file is opened until they are placed.

## 3. Stated against interest

A stricter screen removes more hidden companions, and hidden companions can only raise the velocity ratio. So counting
more tables tends to move gamma-hat toward 1.000, which is the sealed v3s / form B prediction (CQ2). The choice was made
before any cut-12 data were seen, on the literal wording of A17 (a), and it is reported beside the six-table reading:
the frozen variants V17a / V17b are printed as before, and the six-table A17_primary (the reading the session first
recorded) is printed as information, never substituted.

## 4. Checks and recording

- The manifest (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/manifest_dr4.json`, list
  `_g1_corrections_2026_12_02`) carries the placement, the new two-source tables, the tables without `solution_type`
  (fetched without that column, DP5 departure D1), and the recorded type strings of `nss_resolved_pair_supp`.
- Offline check, no archive data: with planted files, `cut12_nss_union.run_a17` on this manifest keeps a clean pair and
  an own `ResolvedPairLinear` pair in the supplementary table, and rejects a pair with an `rvs_two_body_orbit` star, a
  supplementary entry pairing a component with a third source, and an own `ResolvedPairAcceleration` pair, in each
  reading as expected (A17_primary, V17a, V17b).
- Before any id file is opened: `SELECT DISTINCT solution_type` on `nss_resolved_pair` and `nss_resolved_pair_supp`
  must match the recorded strings exactly (audit R3).
