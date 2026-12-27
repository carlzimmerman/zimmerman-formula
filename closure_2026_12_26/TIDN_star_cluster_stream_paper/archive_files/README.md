# Open star clusters in the Galaxy's tide: files

What stands behind the paper `star_cluster_stream_2026`, version 1.0 (its PDF lies beside this archive): rules, programs, outputs, the second writers' work, the readers' reports, the proofs. **AI-assisted; not peer reviewed.** Information only.

| folder in `closure_2026_12_26/` | what it is |
|---|---|
| `TID1_does_the_tide_move_small_star_clusters` | the drift along the line to the Galaxy's centre (paper, section 2) and the speeds (section 6) |
| `TID2_the_shape_of_star_clusters` | the shapes (section 3) |
| `TID3_does_the_outside_pull_stretch_star_clusters` | the hearts: MOND's outside pull (section 5) |
| `TID4_the_right_sign_in_the_squeeze` | a wrong sign in our first programs, and a small part that the second drift program had left out: mended, and everything that hangs on them read again (section 9, "Slips") |
| `TIDN_star_cluster_stream_paper` | the paper's source and figures, the looks made for it, `tidn_check.py`, the readers' reports, and `lean/` (the proofs) |

In each test read `FROZEN_CRITERIA.md` first (the rules), then `RESULT.md`. `BLIND/` is the second program with its writer's `REPORT.md`; `AFTER/` and `READER/` came later and have no vote. The result pages give the numbers as first read; those with the right sign are in TID4, and the paper says which it prints. "LCDM", "form B", "canonical / alt", "gate word" and the like belong to the project; the paper needs none of them. canonical and alt are the two values of a0, 9.36 and 11.3 x 10^-11 m/s^2.

## Three ways to check
1. **No data, a few seconds:** `python3 check.py`. Every file against its checksum, most numbers of the paper against the stored outputs (of 792 numbers changed one at a time, 722 changes are caught; the rest are formulas, settings, dates and other people's numbers, compared by eye), and the words with the right sign against those first read.
2. **The proofs, two to five minutes:** `python3 -I closure_2026_12_26/TIDN_star_cluster_stream_paper/lean/build.py FOLDER`, FOLDER being any Lake project with Mathlib built at Lean v4.34.0-rc2 and Mathlib of the same tag. The pins used are in `fable_independent_2026/lean_2026/` (use them for the versions only; the lakefile names other modules of the project that are not here).
3. **From the star lists, about four minutes a run:** fetch the lists as below; put the second archive into this folder (from beside it: `unzip TIDN_asked_2026.zip -d TIDN_archive_2026`); then, in this folder:
```
python3 -I check_data.py            the lists and the asked numbers: there, and the same as ours?
python3 readings.py                 the main readings of both programs, as first read
python3 readings.py right_sign      the same with the right squeeze
```
`readings.py` works in a copy, changes nothing stored, and compares each output with the stored one, byte for byte. Used here: Python 3.13, numpy 1.26, scipy 1.14, pandas 2.2, pyarrow 23, and clang (a C compiler) on a Mac with an Apple chip; for the figures and the looks also matplotlib 3.10, astropy 7.2 and scikit-learn 1.5. It needs a system that knows symbolic links (macOS, Linux).

**Tried on 27 December 2026** from an unpacked copy given only the star lists and the asked numbers: all 11 outputs of `readings.py` and all 9 of `readings.py right_sign` came out the same as stored, byte for byte; the proofs were built anew and accepted, with the same output as stored; `check.py` says ALL IN ORDER, before and after. (This sentence was added after the trial; nothing else has changed since.)

## The star lists are not in here
They belong to others and are free to fetch.
- **Cluster table and member stars, Gaia DR3:** Hunt and Reffert 2024, Astron. Astrophys. 686, A42; VizieR J/A+A/686/A42. Table: save the answer to the request below as `real_research/data/oc_hunt2024_clusters.tsv`. Members: `python3 real_research/data/opencluster_hr24/fetch_members.py`.
- **Cluster catalogue with Gaia DR4:** Hunt and others, CCATS 26.1, doi 10.5281/zenodo.25562149, CC BY 4.0: `clusters.parquet` and `members.parquet` into `_external_data/ocl3/`. Gaia data are under CC BY-NC 3.0 IGO.

Request for the cluster table:
```
https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/686/A42/clusters&-out.max=unlimited&-out=Name,Type,CST,N,Nt,GLON,GLAT,r50pc,rcpc,rtpc,s_pmRA,e_pmRA,s_pmDE,e_pmDE,Plx,s_Plx,e_Plx,dist16,dist50,dist84,X,Y,Z,RV,s_RV,e_RV,n_RV,logAge50,AV50,r50Jpc,rJpc,probJ,NJ,MassJ,e_MassJ,MassTot,e_MassTot,CMDCl50
```

## The made-up clusters
What they ask of each real cluster is in `TIDN_asked_2026.zip`: numbers per cluster, no star. The clusters themselves are about 3 GB and not in here. To make them anew: `tid1_nbody.py` and `tid1_law.py` (TID1), `BLIND/nb.py` (second program of the drift), all on the processor, with a C compiler; `tid2_gpu.py`, `tid2_law.py`, `tid3_gpu.py`, and `nbg.py` and `next_nb.py` in the two other `BLIND` folders, on the graphics chip of a Mac with the package `mlx` (0.31 here). The head of each file says how to start it. Hours in all. The made-up births come from fixed seeds: two clusters of the first program and one of the second came back the same to the last digit. The graphics programs were not run again.

The looks without a vote (`tid2_after.py`, `tid2_common.py`, `tid3_after.py`, `tid3_reader.py` and others) need those clusters or made-up skies as well, so they do not run from the archives alone; their outputs are here.

## Order of the work
`HISTORY.txt` lists the public repository's commits for the four tests. The times are when each was committed on our machine. The rules were committed before the readings, but went public only together with the results, the same day. Commit names inside some pages are those of our local copy and differ from the public ones. The paper's own folder is not in that list.

Known slips are listed in the paper (section 9) and on the result pages.

## Licence
Our own work in these archives (paper, programs, outputs, asked numbers, proofs) is offered under CC BY 4.0, as on the Zenodo record. That does not cover the star lists, which are not in here.
