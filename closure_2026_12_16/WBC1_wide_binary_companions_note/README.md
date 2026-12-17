# WBC1 — wide-binary companion note (2026-12-16)

Discovery-note folder: a previously uncatalogued co-moving companion to the wide binary
**BD+17 3346** (pair_id 5762 of the DR4 wide-binary build), Gaia DR4 source **4550945633151517952**
(proposed **BD+17 3346 C** / **Zimmerman 1 C**).

## Files
| file | purpose |
|---|---|
| `NOTE.md`, `NOTE.pdf` | discovery note (draft for deposit / Zenodo DOI) |
| `WBC1_seven_systems.csv` | the seven reliable, bound third-star candidates found in the DR4 cones, with full A/B/C astrometry, separations, PAs, masses, v_rel, v_esc, and catalogue status |
| `WBC1_flagged28.csv` | all 28 (pair, third-star) rows flagged by the literal or orbit-aware cut-13 criteria in the cones, with reliability / bound / in-final-DR4 flags |
| `third_asa_flags.csv` | Gaia DR4 `all_source_astrometry` reliability flags for those 28 third-star candidates (ESA TAP query, 2026-12-16) |
| `WBC1_epoch_check.csv` | DR2/DR3/DR4 reference-epoch position consistency test for A, B, C of BD+17 3346 |
| `WBC1_ps1_check.csv` | Pan-STARRS DR2 cross-check (detection, colours, propagated position) for A, B, C |
| `WBC1_figure.png` | relative sky offsets of BD+17 3346 A/B/C and the v_rel/v_esc vs separation plane for the seven |
| `WBC1_search.py` | reproduction script |
| `ZENODO_DEPOSIT.md` | Zenodo metadata/text ready to paste (DOI is minted by Zenodo on upload) |

## How to reproduce
From the repository root:
```
python3 closure_2026_12_16/WBC1_wide_binary_companions_note/WBC1_search.py
```
(needs numpy, pandas, astropy; reads `stage_A_nss0.npz`, `candidates_dr4.csv`, `wide_binaries_dr4.csv`
and the Q1 DR4 neighbour FITS already in the repo). It prints: 8,769 cones; G<20 flagged pairs:
literal 19, orbit-aware 16, union 26, rows 28; reliable+bound rows 7 (7 pairs); in final DR4: 6.

## Summary of the finding
- The 8,769-pair candidate cones contain **26 pairs** with a G<20 co-moving third-star candidate
  under the literal or orbit-aware cut-13 criteria (28 candidate rows).
- Requiring reliable all-source astrometry and a physical bound (v_rel < v_esc) leaves **7
  companions**: pairs 1890, 4121, 5208, 5421, 5762, 6157, 7515. Six of their host pairs sit in
  the final `wide_binaries_dr4.csv` (the literal cut 13 missed them because the companion's proper
  motion differs by >5σ but within the orbital bound); 5208 was removed by a later cut.
- Six of the seven companions are already known multiples (WDS codes 04236-0534, 14462-3058,
  04519-3414, 11372+2107, 20253+0453; or SUPERWIDE/Tian+2020 pairs for 1890).
- **Pair 5762 = BD+17 3346** is the exception: A-B is the wide pair (in the final DR4 catalogue as
  row 4827, also listed in El-Badry & Rix 2018 and Tian+2020), while **C = Gaia DR4
  4550945633151517952** (G=16.41, 5.305″ = 757 AU from A, bound at v_rel/v_esc = 0.39) is in no
  pair in any catalogue searched (WDS, SUPERWIDE, El-Badry+2021, Tian+2020, Chae, NESSI,
  Moschella+2022, González-Payo+2023, Gaia DR4 NSS/optical_pair, SIMBAD). C also carries a 5.9σ
  Gaia DR4 astrometric acceleration (inner-companion candidate).
- **Independent cross-checks of C** (note §2, Table 4): Gaia DR2 (2015.5), DR3 (2016.0) and DR4
  (2017.5) place C on one linear trajectory (residuals 0.17 / 0.02 / 0.25 mas after propagating the
  DR4 proper motion); Pan-STARRS DR2 detects C (9 detections, 2012.54; i=15.75, z=14.84, y=14.36)
  at the DR4-propagated position (21 mas; PS1 field systematics 0.6–47 mas); the single DR4 RVS
  value (−555.9±16.1 km/s) is flagged invalid (`radial_velocity_single_is_valid=false`, outlier
  probability 0.92, S/N 2.9), so C has no valid RV yet.
- **One additional faint candidate** (not claimed; note §2): with the G<20 cut removed, pair 2747
  has a third star (Gaia DR4 1903325477461834624; G=20.92; plx 3.10±1.23 mas; 63.6″ ≈ 15.5 kAU)
  that passes the same reliability and bound tests (v_rel/v_esc=0.76) but at 2.5σ parallax.

## Status
Committed to the repo (information only; no gate word or verdict is changed). Ready to upload to
Zenodo (or arXiv) to mint the DOI — see `ZENODO_DEPOSIT.md`.
