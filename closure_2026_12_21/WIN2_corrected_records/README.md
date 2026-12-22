# WIN2: corrected versions of four live Zenodo records

2026-12-21. **Prepared, not deposited.** Each is a new version of a live record and waits for Carl's yes. Corrections only: no new
result, no gate word moves, nothing is adopted. kappa = 1/2, 5.41 and L* are FITTED. Not peer reviewed.

| record | live now | prepared | what changes | where |
|---|---|---|---|---|
| Companion stars, 262 list | [10.5281/zenodo.25397900](https://doi.org/10.5281/zenodo.25397900), v1.1 | v1.2 | 133 of the 262 had been listed before; 129 are in none of the 29 lists checked | [WBC14_v1_2](WBC14_v1_2/NOTE.pdf) |
| Companion stars, 98 list | [10.5281/zenodo.25400156](https://doi.org/10.5281/zenodo.25400156), v1.0 | v1.1 | 54 of the 98 had been listed before; 44 are in none | [WBC16_v1_1](WBC16_v1_1/NOTE.pdf) |
| First measurements with Gaia DR4 | [10.5281/zenodo.24808043](https://doi.org/10.5281/zenodo.24808043), v1.0 | v1.1 | The Milky Way's speed at the Sun from Cepheids: 240.2 ± 7.2 km/s is withdrawn, 227.4 ± 6.9 is right. No label changes | [DR4FIRST1_v1_1](DR4FIRST1_v1_1/DR4FIRST1_gaia_dr4_first_measurements_2026.pdf) |
| Flagship | [10.5281/zenodo.25466771](https://doi.org/10.5281/zenodo.25466771), v1.21 | v1.22 | Gate card 9 / 4 / 4 with a maximum of 12/17, four references, the lower edge of the cutoff range, and the first published vote on the Milky Way gate, which goes against alt and is not yet scored | [paper folder](../../deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.pdf) |

## The two star lists

Both live records call all their companions uncatalogued. That is wrong, for two reasons, both ours. The comparison used Gaia DR4
identifiers against catalogues that carry older ones, which hid 3 and 11 stars. And several lists had not been searched at all, which
hid the other 130 and 43. The largest of these is the resolved triples of Shariat et al. 2025, with 90 and 14 of our stars.

| | 262 list | 98 list |
|---|---|---|
| listed before in a catalogue that vetted the system | 82 | 23 |
| listed before only in unvetted or candidate lists | 51 | 31 |
| **in none of the 29 lists** | **129** | **44** |
| of these, bound under Newton / only on the a0 line | 119 / 10 | 38 / 6 |
| of these, in a listed star cluster or moving group | 3 | 13 |

- **None of the four nicknamed stars is new** (Bandit, Smokey, Crispy Chicken, Fried Okra). Every star keeps its name, as a label only.
- **The group "a0 line only" is no evidence for that law.** The speeds are measured against a host star that itself moves around its
  partner. Against the centre of mass of the host pair, 6 of the 10 are ordinary Newtonian companions and 2 exceed both limits. In
  the 98 list the hosts' own velocities changed by far more than the excess that defines the group.
- The repeats are real companions. The search found them without those lists, so they test it. They are not discoveries.

**One known gap.** Of the pair list of Zavada & Píška 2020 we could read 78,811 of 80,560 pairs, those in the authors' public merged
list. 35 of our 360 stars are among those. The 1,749 missing pairs are the ones the authors call ambiguous, and our stars sit in
triples, so one or two more of our stars may be there. The full file is on
[their page](https://www.fzu.cz/~piska/Catalogue/) (`Catalogue3D-Zavada-ver03-binaries.zip`, 69,351,798 bytes) and was not
downloaded. Both notes state the gap.

## Files

- `catalogue_recheck/`: the search itself. `win2_status.csv` has one row per star, `win2_listings.csv` one row per star and list. Each
  search has a control with shifted positions (`*_SHIFT60.out`) that must find nothing. `win2_host_motion.py` is the centre-of-mass test.
- `win2_star_notes.py`: builds both star notes, their lists and archives. Set `WIN2_TMP` to a scratch folder first.
- `win2_star_audit.py`: recounts every number from the raw matching rows with separate code. Run by the small audit script in each
  record's folder; with `--mutate` every entry must fail.
- `win2_publish.py`: the deposit kit for the three records of this folder. The flagship has its own, `FLAGSHIP_publish_v1_22.py`.
- `drafts/`: the journal draft with the 129 stars, never submitted. It replaces the one in
  `closure_2026_12_18/WBC14_wbc13_verification/jdso/`, which is marked superseded.

`closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_spec.py` still builds version 1.0, with the withdrawn 240.2 km/s. Use
`DR4FIRST1_v1_1/dr4first1_v1_1_make.py`.

## State of the checks

| record | audit | mutated twin | deposit gates without the decision | live record still the one replaced |
|---|---|---|---|---|
| 262 list v1.2 | 48 of 48, extra 25 of 25 | fails 48 of 48 | pass | yes |
| 98 list v1.1 | 46 of 46, extra 24 of 24 | fails 46 of 46 | pass | yes |
| Gaia first measurements v1.1 | 9 of 9, extra 9 of 9 | fails 9 of 9 | pass | yes |
| Flagship v1.22 | 17 of 17, extra 6 of 6 | fails 17 of 17 | pass | yes |

A second session found the same earlier listings for all 360 stars with its own code (`closure_2026_12_21/WBC18_remaining_companions/`).
It counts 130 and 52 as listed before; the five others are listings that only the stricter rule here counts.

## To deposit, only on Carl's explicit yes

1. Write a dated decision file in the record's folder that names the record, the version and Zenodo, and commit it on its own.
2. `python3 -B win2_publish.py WBC14 --decision <file> --check` (or `WBC16`, `DR4FIRST1`), the file's path given from the top of the repository.
3. The same with `--publish`. Never run it to try the kit out.

Also prepared earlier and still not deposited: version 1.3 of 10.5281/zenodo.24641587, a correction to the Gaia DR4
pre-registration ([DR4OC1](../../closure_2026_12_18/DR4OC1_v1_3_correction/README.md)).
