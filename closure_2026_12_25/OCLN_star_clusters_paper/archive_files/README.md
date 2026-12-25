# Nearby small star clusters look too slow for the radial acceleration relation: files

What stands behind the paper `star_clusters_2026`, version 1.0 (its PDF lies beside this archive): rules, programs, outputs, the second writers' work, the proofs. **AI-assisted; not peer reviewed.** Information only.

| folder in `closure_2026_12_25/` | what it is |
|---|---|
| `OCL1_do_star_clusters_follow_the_galaxy_law` | the main test, 264 clusters, motions across the sky (paper, sections 2 to 4) |
| `OCL2_clusters_along_the_line_of_sight` | speeds along the line of sight from Gaia DR4 (section 4) |
| `OCL3_star_clusters_with_gaia_dr4` | clusters not used before, with Gaia DR4 (section 5) |
| `OCLN_star_clusters_paper` | the paper's source, its figures, the looks made after review, `ocln_check.py`, and `lean/` |

In each test read `FROZEN_CRITERIA.md` first (the rules), then `RESULT.md`. `second_program/` holds the page its writer was given, the programs and `REPORT.md`. The folder names are those of the project's repository, so every program finds its files as it stands. "LCDM", "form B", "canonical / alt" and similar words belong to that project; the paper needs none of them. canonical and alt are the two values of a0, 9.36 and 11.3 x 10^-11 m/s^2.

## Three ways to check
1. **No data, a few seconds:** `python3 check.py`. Every file against its checksum, most numbers of the paper against the stored outputs (of 344 changed one at a time, 265 changes are caught; the rest are dates, headings, repeats and settings, compared by eye).
2. **The proofs, about a minute:** `python3 -I closure_2026_12_25/OCLN_star_clusters_paper/lean/build.py FOLDER`, FOLDER being any Lake project with Mathlib built at Lean v4.34.0-rc2 and Mathlib of the same tag. The pins used are in `fable_independent_2026/lean_2026/` (use them for the versions only; the lakefile names other modules of the project that are not here).
3. **From the data:** fetch it as below, then run the programs from the top of this archive. They ask for one to a few minutes each. Python 3.13, numpy 1.26, scipy 1.14, pandas 2.2, pyarrow 23, matplotlib 3.10 were used.

## The data are not in here
They belong to others and are free to fetch. `python3 -I check_data.py` tells which files are there and the same as ours.
- **Cluster table and member stars, Gaia DR3:** Hunt and Reffert 2024, Astron. Astrophys. 686, A42; VizieR J/A+A/686/A42. Table: save the answer to the request below as `real_research/data/oc_hunt2024_clusters.tsv`. Members: `python3 real_research/data/opencluster_hr24/fetch_members.py`.
- **Speeds along the line of sight, Gaia DR4:** `python3 closure_2026_12_25/OCL2_clusters_along_the_line_of_sight/ocl2_fetch.py` (Gaia Archive of ESA; Gaia data are under CC BY-NC 3.0 IGO).
- **New cluster catalogue, Gaia DR4:** Hunt and others, CCATS 26.1, doi 10.5281/zenodo.25562149, CC BY 4.0: `clusters.parquet` and `members.parquet` into `_external_data/ocl3/`.
- **Stars round 150 clusters, for the missing-star count:** `ocl3_missing_fetch.py` and `ocl3_missing_control.py` in the OCL3 folder.

Request for the cluster table:
```
https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/686/A42/clusters&-out.max=unlimited&-out=Name,Type,CST,N,Nt,GLON,GLAT,r50pc,rcpc,rtpc,s_pmRA,e_pmRA,s_pmDE,e_pmDE,Plx,s_Plx,e_Plx,dist16,dist50,dist84,X,Y,Z,RV,s_RV,e_RV,n_RV,logAge50,AV50,r50Jpc,rJpc,probJ,NJ,MassJ,e_MassJ,MassTot,e_MassTot,CMDCl50
```

Main readings, from the top of the archive (O1, O2, O3 = the three test folders):
```
mkdir -p _external_data/ocl1 _external_data/ocl2 _external_data/ocl3 _external_data/ocl3b
python3 O1/ocl1_read.py canonical main        python3 O1/ocl1_read.py alt main
python3 O2/ocl2_read.py canonical main        python3 O2/ocl2_read.py alt main
python3 O3/ocl3_read.py main
python3 O1/second_program/s_read.py main
python3 O3/second_program/s_sample.py         python3 O3/second_program/s_read.py
```
They write over the stored outputs (the second writers' programs print instead); keep a copy to compare. Tried on 25 December 2026 from an unpacked copy given only the source data: these eight runs gave the stored outputs again, byte for byte, and the proofs were accepted. So did the eight programs of the paper's own folder. The other rows and checks were not run again.

The looks made for the paper after the readings are `ocln_*.py` in the paper's folder. `ocln_totals.py` draws the report's plot with the report's own masses and radii (Table 1, Figure 1), `ocln_mass_trend.py` asks how the listed speeds go with mass. Run `ocln_after_review.py` before them.

## Order of the work
`HISTORY.txt` lists the public repository's commits for these folders. The times are when each was committed on our machine. The rules were committed before the readings, but went public only together with the results, the same day. Commit names inside some pages are those of our local copy and differ from the public ones.

Known slips are listed in the paper (section 8) and on the result pages. Pages and outputs from before the last review draw the report's plot with the mass and radius inside the Jacobi radius; the report used the totals. Two pages for second writers print Newton's width with 96 where 32 is right; the programs use 32. They are left as they were.

## Licence
Our own work in this archive (paper, programs, outputs, proofs) is offered under CC BY 4.0, as on the Zenodo record. That does not cover the star data, which are not in here.
