# WB3D1 data manifest

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Third-party data, read as data. Source: Zenodo record 22803893 (DOI 10.5281/zenodo.22803893), licence CC-BY 4.0,
published 2026-09-17, the data and code deposit of arXiv:2601.21728 (Chae et al. 2026, "Detection of Gravitational Anomaly
at Low Acceleration from a Highest-quality Sample of 36 Wide Binaries with Accurate 3D Velocities"). Fetched 2026-12-11
from the record's file endpoint; kept outside version control in `_external_data/wb3d_zenodo_22803893/` (repository
root), read-only. Sizes and MD5 sums equal the record's own listing.

| file | bytes | SHA-256 |
|---|---|---|
| gaia_purewb_3D_valueadded_basic75_corrected.csv | 29852 | 605f002a4d576d9856bbca549a09f97b58044919088394a85ff58e60e604299c |
| gaia_purewb_3D_valueadded_basic75.csv | 29853 | f871a3f8e91b6b8d1b759b9e65f1a812586d876185b93883d3bd0eccaed9f477 |
| gaia_wb_RV_com2026.csv | 24813 | 9f939c4169229d342a9fe4a5d05d4e0da44574dc6419bf3ccdb53089d580889d |
| gaia_purewb_3D_valueadded_basic75_corrected_gridsol_general.csv | 5125 | 60f1598c3d7c556495b81759731527f9d72ff419f3100dafe797170e49ad4846 |
| gaia_purewb_3D_valueadded_basic75_corrected_gridsol_newton.csv | 4656 | 0df725774d971c1276962130f7a8f74a6c6961faf6f6e48de2e8cd4b897aee4e |
| gaia_purewb_3D_valueadded_basic75_corrected_gridsol_newton140.csv | 4659 | c9316b73153a836d4c21bafe8e167af38d08f4ba542a61d76038fea605f8d8fa |
| MCMCwb3D_general.py | 13592 | f41c4df6b1f219de1b502f694594eb280decfa74734fabce996af7318701de34 |
| MCMCwb3D_newton.py | 13236 | 93f9ed413c205fdbb8661a9114c69fb3d4e33837355ac9563ccba3a292a73988 |
| jobMCMCfit_wb3Dany_basic.py | 5000 | c6a1ed7653c50c2d95df8721e299b5388cd1c8d65d08a3d28d48ad9c1b908380 |

The three Python files are read as text only and are never executed by this lane. The three `gridsol` tables are the
authors' velocity-derived grid fits and are not used by this lane. The lane's own code reads the CSV files with
`python3 -I` from the lane folder.

The 36-row sample is not flagged in these files. It is taken from Table 2 of arXiv:2601.21728v5 (rows whose "merits"
entry is not None) and stored in `sample_ids.csv`; all 75 printed id pairs equal the CSV's id pairs row for row, in the
same order, with the same radial-velocity source code. The two pairs the abstract names as above the Newtonian escape
velocity are rows 3 and 59, located by Gaia DR3 id through the CDS name resolver, without reading any velocity.
