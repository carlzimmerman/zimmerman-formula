# The claim that satellites circle lone galaxies is not repeated in new DESI redshifts: files

What stands behind the paper `satellite_pairs_2026`, version 1.0 (its PDF lies beside this archive): rules, programs, outputs, the second program, tables of galaxies, the proofs. **AI-assisted; not peer reviewed.** Information only.

| folder in `closure_2026_12_26/` | what it is |
|---|---|
| `CIR1_do_companions_circle` | the test itself. `FROZEN_CRITERIA.md`: the rules. `RESULT.md`: what came out, with its corrections at the end. `BLIND/`: the second program and its writer's `REPORT.md`. `READER/`: programs of the first independent reader (the second and the third left none) |
| `CIRN_satellite_pairs_paper` | the paper's source and figures, the looks made after the reading (`cirn_*.py`), the three tables of galaxies, `cirn_recount.py`, `cirn_check.py`, and `lean/` |

Read `FROZEN_CRITERIA.md` first, then `RESULT.md`. Claim A there is the claim of 2014, claim B that of 2024. The folder names are those of the project's repository, so every program finds its files as it stands. "Form B", "canonical and alt", "footings", "gate word" and the line about kappa, 5.41 and L* at the end of many files belong to that project's books; no number of the paper uses them. Some links on the pages lead to other pages of the project that are not in here.

## The three tables
In `CIRN_satellite_pairs_paper`. The first lines of each say what the columns are.
- `cirn_companions.csv`: 12,186 lone galaxies and their companions by the wider rules of the paper's Table 1, with a mark for the rules of 2014. The first claim and D.
- `cirn_pairs_2014.csv`: the 85 pairs within 8 degrees of exactly opposite by the rules of 2014, 66 of them new, one pair a line, to read by eye.
- `cirn_pairs_2024.csv`: 5,430 heavier galaxies with their two heaviest companions. The second claim.

`python3 cirn_recount.py` counts the three main numbers from them again, by its own formulas. It cannot check that we chose the right galaxies; that takes the whole lists (below).

## Three ways to check
1. **No data, a few seconds:** `python3 check.py`. Every file against its checksum, the paper's numbers against the stored outputs, and the count from the tables. When the numbers in the paper's text are changed one at a time, the second of these notices 400 of 489; the rest are citation marks, names, dates and repeats of fixed limits such as "150 kpc". Numbers taken from other papers are only compared with what we typed after reading those papers.
2. **The proofs, about three minutes:** `python3 -I closure_2026_12_26/CIRN_satellite_pairs_paper/lean/build.py FOLDER`, FOLDER being any Lake project with Mathlib built at Lean v4.34.0-rc2 and Mathlib of the same tag. The pins used are in `fable_independent_2026/lean_2026/` (use them for the versions only; the lakefile names other modules of the project that are not here).
3. **With the data:** fetch them as below, keep a copy of the stored outputs, run the programs, compare. Ours were made with Python 3.13.9, numpy 1.26.4, scipy 1.14.1, pandas 2.2.3, astropy 7.2.0 and matplotlib 3.10.8; other versions may draw other random numbers, which changes the last digits of errors.

## Where to fetch the data
They belong to others and are free to fetch. All go into `_external_data/` at the top of this archive. Make that folder first, and `_external_data/cir1/` in it: our lists and simulated skies are written there. `python3 -I check_data.py` tells which files are there and the same as ours; the first four items below are plain downloads, the fifth is not.
- **DESI DR1 group catalogue:** `bgs-groups-dr1-v1.0.fits` (290 MB, CC BY 4.0) from https://data.desi.lbl.gov/public/dr1/vac/dr1/bgs-groups/v1.0/ into `desi_dr1_bgs_groups_v1.0/`.
- **UniverseMachine:** `sfr_catalog_0.842842.bin` (1.8 GB) from https://halos.as.arizona.edu/UniverseMachine/DR1/SFR/ into `universemachine_dr1_bolshoip/`.
- **IllustrisTNG:** `python3 closure_2026_12_22/TNG1_second_gas_simulation/tng1_fetch.py` (FlatHub of the Flatiron Institute, no login, about 93 MB). It also fetches a small table of the EAGLE simulation, which is not used here.
- **SDSS redshifts:** 37 answers of SkyServer to `SELECT specobjid, ra, dec, z FROM SpecObj WHERE class = 'GALAXY' AND zWarning = 0 AND z < 0.2`, saved as csv, one for each 10 degrees of right ascension, into `lam1_sdss_specobj_2026_11_03/`: `dyn_ra0.csv` holds ra 0 to 10, `dyn_ra10.csv` 10 to 20, and so on to `dyn_ra350.csv`; `dyn_ra190.csv` stops at 195, and `dyn_ra195.csv` holds 195 to 200. Together 787,839 lines. Our folder has one more file, `kidsn.csv` (z 0.05 to 0.6 along the equator). Its galaxies below redshift 0.2 are all in the others, so nothing in the paper needs it: without it both readings come out byte for byte the same, and only a mark on 1,228 galaxies beyond redshift 0.199 in `cir1/bgs.npz` changes.
- **The merged list of the first claim** (`cgs1/near.npz`), **SDSS star masses** (`sup2/sdss.npz`) and **the Siena atlas** (`dtf1_desi_tf/sga.csv`) come from a chain of earlier programs of the project: `cgs1_lib.py` joins the lists, `lsp1_lib.py` and `cnl1_fresh.py` bring DESI, the atlas and 2MRS, `sup2_sdss.py` the star masses, `dtf1_fetch.py` the atlas. They are in here to be read. They lean on further programs in the public repository and do not run from this archive alone. This is why the tables above are in here.

So from this archive and public downloads alone you can rebuild both simulated skies and all forecasts, and count the real pairs from our tables. To choose the real galaxies anew you need the repository as well.

The 2014 paper's own table of its 22 pairs belongs to its authors and is not in here (it is in arXiv 1407.8178); only the speeds of its 44 satellites stand beside ours in `cir1_known.out`. `cir1.py known old22`, `cirn_second_look.py old` and `bright`, `cirn_limit_2014.py` and two of the second program's files read a copy of it, `CIR1_do_companions_circle/ibata2014_table1.csv`, with the columns `row,z_h,RA_h,Dec_h,Mr_h,RA_S1,Dec_S1,Mr_S1,v_S1,RA_S2,Dec_S2,Mr_S2,v_S2,A_L`. Their outputs are in here.

## The main runs
In `closure_2026_12_26/CIR1_do_companions_circle`:
```
python3 -B cir1_list.py                    the lists (needs all the data above)
python3 -B cir1_sky.py um 0                one simulated sky from one side: um, tng, tng2, tng100; sides 0, 1, 2
python3 -B cir1_forecast.py                the forecast
python3 -B cir1.py count                   numbers of pairs
python3 -B cir1.py known random            the known answers; also discs, old22, oldgroups, sphere um, sphere tng
python3 -B cir1.py read A                  the reading; also read B
python3 -B cir1.py rows A 0 4              the other choices, in four parts for A, three for B
python3 -B cir1.py words                   the verdicts by the frozen rule
python3 -B cir1_core_way.py 0              TNG300 with central galaxies moving as their cores do, from one side: 0, 1, 2, then all
```
The second program runs from the top of the archive: `python3 -B closure_2026_12_26/CIR1_do_companions_circle/BLIND/blind_list.py`, then in the same way `blind_a.py main` and `blind_b.py main`, and with `fair 0`, `fair 1` and `fair` its other choices. The looks for the paper are `cirn_*.py`; each says at its top how to run it. Table 2 of the paper (`cirn_own_motion.out`) has no program of its own. It comes from three runs, one after the other, of the first reader's program, in `CIR1_do_companions_circle`: `python3 -B READER/core_draws.py 20 "z 0.18" 0,.1,.15,.22,.27,.3`, the same with `"z 0.27"`, and with `um`.

## What was tried
On 26 December 2026 we unpacked this archive, as it stood before its last corrections, in an empty folder, linked in the plain downloads and the three files of earlier programs (`cgs1/`, `sup2/`, `dtf1_desi_tf/`), and ran everything the paper leans on: our lists, the twelve simulated skies, the forecast, both readings, all other choices, the verdicts, the known answers, the second program with its other choices, the tables, the looks, the figures and the proofs, with a copy of the 2014 table where a program needs it. Every stored output came out again: files of numbers byte for byte, printed text the same but for run times. Two small things. The stored prints of the second program also hold a line of its list program. And in two of the twelve skies a few speeds differ by less than 10^-11 km/s, the last digit a computer holds here, which changes no number made from them. The last corrections touched words, one comment line in the three tables, one more line in the count from them, the general form of one proof, and brought `cirn_disc_view.py`. So `check.py`, `check_data.py`, the proofs, `cirn_pairs.py`, `cirn_recount.py` and `cirn_disc_view.py` were run once more from the finished archive, and gave what is stored. Not run again: `cir1_own_motion`, the `cir1_recoil` programs, `cir1_light_motion` and the rest of `READER/`, which no number of the paper uses.

## Order of the work
`HISTORY.txt` lists the public commits of these two folders. The times are when each was committed on our machine. The simulated skies came first, and their numbers stand in the rules (section 5 of `FROZEN_CRITERIA.md`). The rules were committed before any direction of motion was formed from the real lists, but went public only together with the result, the same day. Commit names inside some pages are those of our local copy and differ from the public ones.

Known slips are listed in the paper (section 8) and at the end of `RESULT.md`. For pairs without all three redshifts from DESI that page gives the second program's 0.554, and for new pairs with and without all three redshifts in SDSS its 0.572 (535 pairs) and 0.598 (1,593). The paper gives the first program's 0.556, 0.572 (530) and 0.598 (1,600). Two files are kept though they are superseded: `cir1_own_motion.*` moved the big galaxies in the wrong frame (use `cirn_own_motion.out`), and the limits for "motions only" in `cirn_second_limits.*` turn false companions too (use `cirn_members.*`).

## Licence
Our own work in this archive (paper, programs, outputs, proofs) is offered under CC BY 4.0, as on the Zenodo record. The positions, redshifts and star masses in the three tables were measured by DESI (Data Release 1, CC BY 4.0), SDSS, the Siena Galaxy Atlas 2020 and the 2MASS Redshift Survey: credit them, as the paper does.
