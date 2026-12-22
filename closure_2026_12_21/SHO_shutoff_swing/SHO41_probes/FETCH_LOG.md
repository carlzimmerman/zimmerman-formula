# SHO41 fetch log

| what | source | licence | fetched |
|---|---|---|---|
| PROBES I: rotation curves and matched g, r, z, W1 (and GALEX) light profiles of 3,163 galaxies | Zenodo record 10456320, doi 10.5281/zenodo.10456320; paper: Stone, Courteau, Arora, Frosst, Jarrett 2022, https://arxiv.org/abs/2209.09912 | CC BY 4.0 | 2026-12-22, on Carl's decision of that day |

All eight files, about 101 MB; size and md5 of each agree with the record.

| file | bytes | md5 |
|---|---|---|
| README_tables | 187092 | 5bc64688231fab861334821913595cc2 |
| README_profiles | 2046 | 83879a196f84d664dc782c4e62566c5f |
| load_galaxy.py (not run) | 3219 | 27bc0a61bb95fcc96228f8bfbe5466d7 |
| read_galaxies.py (not run) | 3005 | 60e903cebe09606e7d2002acd1d99986 |
| structural_parameters.csv | 55256832 | 5ea0d6b808a4f55555737a960c35a001 |
| profiles.zip | 44773391 | 4ddaec794c8af7a0d1dfc4269412a740 |
| main_table.csv | 555205 | 059bda9a25f800f48bf9424e9b99bfe3 |
| model_fits.csv | 854748 | de23749c333a37eb2b89d86d8962f3e6 |

Kept out of the repository (`raw/`, 181 MB unpacked): fetch them again from the record to rerun.
Already on disk and used for gas masses: ALFALFA (Haynes et al. 2018) and FASHI DR2.

What the paper says about the curves (read for the rules): speeds are as published, not corrected for tilt or redshift; centre and systemic speed come from a fitted curve; almost all outside SPARC are H-alpha long-slit curves; missing errors were set from the scatter about that fit, 5 to 15 km/s.
