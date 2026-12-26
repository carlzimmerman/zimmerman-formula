# The claim that satellites circle lone galaxies is not repeated in new DESI redshifts: files

What stands behind the paper `satellite_pairs_2026`, version 1.0 (its PDF lies beside this archive): rules, programs, outputs, the second program, tables of galaxies, the proofs. **AI-assisted; not peer reviewed.** Information only.

| folder in `closure_2026_12_26/` | what it is |
|---|---|
| `CIR1_do_companions_circle` | the test itself. `FROZEN_CRITERIA.md`: the rules. `RESULT.md`: what came out, with its corrections at the end. `BLIND/`: the second program and its writer's `REPORT.md`. `READER/`: programs of the first independent reader (the second left none) |
| `CIRN_satellite_pairs_paper` | the paper's source and figures, the looks made after the reading (`cirn_*.py`), the three tables of galaxies, `cirn_recount.py`, `cirn_check.py`, and `lean/` |

Read `FROZEN_CRITERIA.md` first, then `RESULT.md`. Claim A there is the claim of 2014, claim B that of 2024. The folder names are those of the project's repository, so every program finds its files as it stands. "Form B", "canonical and alt", "footings", "gate word" and the line about kappa, 5.41 and L* at the end of many files belong to that project's books; no number of the paper uses them. Some links on the pages lead to other pages of the project that are not in here.

## The three tables
In `CIRN_satellite_pairs_paper`. The first lines of each say what the columns are.
- `cirn_companions.csv`: 12,186 lone galaxies and their companions by the wider rules of the paper's Table 1, with a mark for the rules of 2014. The first claim and D.
- `cirn_pairs_2014.csv`: the 85 pairs within 8 degrees of exactly opposite by the rules of 2014, 66 of them new, one pair a line, to read by eye.
- `cirn_pairs_2024.csv`: 5,430 heavier galaxies with their two heaviest companions. The second claim.

`python3 cirn_recount.py` counts the three main numbers from them again, by its own formulas. It cannot check that we chose the right galaxies; that takes the whole lists (below).

## Three ways to check
1. **No data, a few seconds:** `python3 check.py`. Every file against its checksum, the paper's numbers against the stored outputs, and the count from the tables. When the numbers in the paper's text are changed one at a time, the second of these notices 388 of 477; the rest are citation marks, names, dates and repeats of fixed limits such as "150 kpc".
2. **The proofs, about three minutes:** `python3 -I closure_2026_12_26/CIRN_satellite_pairs_paper/lean/build.py FOLDER`, FOLDER being any Lake project with Mathlib built at Lean v4.34.0-rc2 and Mathlib of the same tag. The pins used are in `fable_independent_2026/lean_2026/` (use them for the versions only; the lakefile names other modules of the project that are not here).
3. **With the data:** fetch them as below, keep a copy of the stored outputs, run the programs, compare. Python 3 with numpy, scipy, pandas and astropy.

## Where to fetch the data
They belong to others and are free to fetch. `python3 -I check_data.py` tells which files are there and the same as ours. All go into `_external_data/` at the top of this archive.
- **DESI DR1 group catalogue:** `bgs-groups-dr1-v1.0.fits` (290 MB, CC BY 4.0) from https://data.desi.lbl.gov/public/dr1/vac/dr1/bgs-groups/v1.0/ into `desi_dr1_bgs_groups_v1.0/`.
- **UniverseMachine:** `sfr_catalog_0.842842.bin` (1.8 GB) from https://halos.as.arizona.edu/UniverseMachine/DR1/SFR/ into `universemachine_dr1_bolshoip/`.
- **IllustrisTNG:** `python3 closure_2026_12_22/TNG1_second_gas_simulation/tng1_fetch.py` (FlatHub of the Flatiron Institute, no login, about 110 MB).
- **SDSS redshifts:** SkyServer, table SpecObj, `class = 'GALAXY'` and `zWarning = 0` and z below 0.2, columns specobjid, ra, dec, z, as csv files into `lam1_sdss_specobj_2026_11_03/`.
- **The merged list of the first claim** (`cgs1/near.npz`), **SDSS star masses** (`sup2/sdss.npz`) and **the Siena atlas** (`dtf1_desi_tf/sga.csv`) come from a chain of earlier programs of the project: `cgs1_lib.py` joins the lists, `lsp1_lib.py` and `cnl1_fresh.py` bring DESI, the atlas and 2MRS, `sup2_sdss.py` the star masses, `dtf1_fetch.py` the atlas. They are in here to be read. They lean on further programs in the public repository and do not run from this archive alone. This is why the tables above are in here.

So from this archive and public downloads alone you can rebuild both simulated skies and all forecasts, and count the real pairs from our tables. To choose the real galaxies anew you need the repository as well.

The 2014 paper's own table of its 22 pairs belongs to its authors and is not in here (it is in arXiv 1407.8178). `cir1.py known old22`, `cirn_second_look.py old` and `bright`, `cirn_limit_2014.py` and two of the second program's files read a copy of it, `CIR1_do_companions_circle/ibata2014_table1.csv`, with the columns `row,z_h,RA_h,Dec_h,Mr_h,RA_S1,Dec_S1,Mr_S1,v_S1,RA_S2,Dec_S2,Mr_S2,v_S2,A_L`. Their outputs are in here.

## The main runs
In `closure_2026_12_26/CIR1_do_companions_circle`:
```
python3 -B cir1_list.py                    the lists (needs all the data above)
python3 -B cir1_sky.py um 0                one simulated sky from one side: um, tng, tng2, tng100; sides 0, 1, 2
python3 -B cir1_forecast.py                the forecast
python3 -B cir1.py count                   numbers of pairs
python3 -B cir1.py read A                  the reading; also read B
python3 -B cir1.py rows A 0 4              the other choices, in four parts for A, three for B
python3 -B cir1.py words                   the verdicts by the frozen rule
```
The second program runs from the top of the archive: `BLIND/blind_list.py`, then `blind_a.py main` and `blind_b.py main`. The looks for the paper are `cirn_*.py`; each says at its top how to run it.

## Order of the work
`HISTORY.txt` lists the public commits of these two folders. The times are when each was committed on our machine. The rules were committed before any direction of motion was formed, but went public only together with the result, the same day. Commit names inside some pages are those of our local copy and differ from the public ones.

Known slips are listed in the paper (section 8) and at the end of `RESULT.md`. For pairs without all three redshifts from DESI that page gives the second program's 0.554; the paper gives the first program's 0.556. Two files are kept though they are superseded: `cir1_own_motion.*` moved the big galaxies in the wrong frame (use `cirn_own_motion.out`), and the limits for "motions only" in `cirn_second_limits.*` turn false companions too (use `cirn_members.*`).

## Licence
Our own work in this archive (paper, programs, outputs, proofs) is offered under CC BY 4.0, as on the Zenodo record. The positions, redshifts and star masses in the three tables were measured by DESI (Data Release 1, CC BY 4.0), SDSS, the Siena Galaxy Atlas 2020 and the 2MASS Redshift Survey: credit them, as the paper does.
