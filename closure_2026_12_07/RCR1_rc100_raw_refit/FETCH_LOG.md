# RCR1 fetch log

**Nothing downloaded by this lane.** The only data source is RCZ1's untracked raw copy of Table B1
(`../RCZ1_rc100_constant_a0_test/raw/apjaca9cft3_ascii.txt`, 12862 bytes, sha256
0e1f7a2b78e8df321abcb35e379e8905b1e3dcce67363613943320de2682bee6). Its provenance is in RCZ1's `FETCH_LOG.md`.
`rcr1_split.py` checks that sha256 before it reads.

## Web look-up, 2026-12-07 (read only; one web subagent; anonymous; no account, no terms)
The subagent read pages and HTTP headers only. To read them, it saved the arXiv PDFs of three papers (RC100 2209.12199,
Tacconi et al. 2020 2003.06245, Moster et al. 2018 1705.05373) to a session temp folder outside the repo. It also
opened three dysmalpy test profiles (< 600 bytes each) to see their columns. No data product was downloaded.

| item | status | where | size (headers) |
|---|---|---|---|
| RC100 per-galaxy 1D v(R), sigma(R) | NOT PUBLIC (plotted in Fig. 2 only; no data statement; no author Zenodo/GitHub) | IOP article page, arXiv v1 | - |
| RC100 machine-readable tables | PUBLIC: Table 2, Table B1, Table C1 only | IOP suppdata | B1 12862 B |
| KMOS3D reduced cubes (flux, noise, exposure, PSF; no kinematic maps or curves) | PUBLIC | mpe.mpg.de/resources/KMOS3D/KMOS3D_cubes.tar.gz | 3,152,906,479 B |
| KMOS3D catalogue (LMSTAR, SFR, RHALF, Q, z; no Sersic n, no gas) | PUBLIC | .../KMOS3D/catalogs/k3d_fnlsp_table_v3.fits.tgz | 57,365 B |
| SINS/zC-SINF AO cubes (35 galaxies; no maps or curves) | PUBLIC | mpe.mpg.de/resources/SINS/SINS-ZCSINF_AO_release.tar.gz | about 3.8 GB |
| SINS seeing-limited reduced cubes | ON REQUEST (survey PI) | mpe.mpg.de/ir/SINS/SINS-zcSINF-data | - |
| NOEMA/ALMA CO and LBT reduced products for RC100 | NOT FOUND | - | - |
| dysmalpy test 1D profiles: GS4 43501, EGS4 24985 (two RC100 galaxies; not documented as the RC100 extraction) | PUBLIC | github.com/dysmalpy/dysmalpy tests/test_data | 476 / 545 / 435 B |
| van der Wel et al. 2014 Sersic n, R_e, q (3D-HST/CANDELS) | PUBLIC (not opened) | VizieR J/ApJS/203/24 | - |

Coefficients verified from the source PDFs:
- Tacconi et al. 2020, Table 2b: A = +0.06, B = -3.33, F = +0.65, C = +0.51, D = -0.41. No E term. MS from Speagle 2014,
  helium included (x 1.36).
- Moster et al. 2018, Table 8, "All Galaxies": the integrated m*/(f_b M) double power law at z = 0.1 to 8. Virial masses
  (Bryan & Norman), h = 0.6781. The Table 6 values are the instantaneous efficiency and are NOT the SMHM relation. They
  were nearly used, and caught by the look-up before the criteria froze.

Go/no-go: GO on Table B1's halo-free columns (log M*_SED, z, delta log SFR/SFR_MS, R_e). Rebuilding the curves from
cubes is a lane of its own (about 7 GB; beam-smeared forward models; 56 seeing-limited KMOS + 22 AO SINFONI targets
reachable, 22 not).
