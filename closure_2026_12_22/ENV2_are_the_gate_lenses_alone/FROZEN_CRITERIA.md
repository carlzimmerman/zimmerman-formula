# ENV2 FROZEN CRITERIA: are the lens galaxies of gate G11a really alone, and does the row that every theory misses change if they are?

2026-12-22. Committed alone, before any program of this lane exists, before any neighbour of a gate lens was looked up by real redshift, and before any shear was read for a split of this kind. Information only: adopts nothing, moves no gate word, does not touch the gate, its data or its lens masses. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## 1. Why
G11a compares theories with the light bending round about 181,000 "isolated" KiDS galaxies (Brouwer et al. 2021; KRR). Nobody passes it: form B 199 / 196, the law alone 187 / 138 (masses put right), counted lumps 176 to 430, the best rule by hand about 72 to 74, line 73.68. The isolation rests on PHOTOMETRIC redshifts, good to about 70 Mpc along the line of sight, for a rule that asks for 3 Mpc. NWT30: "Moving the redshifts by only 0.005(1+z) replaces half the list, so isolation is fragile" and "whether the lists are truly isolated was not tested".
DESI has since measured about 27,600 of these lenses (counted while writing this file: 6,332, 6,154, 7,129 and 7,970 in the gate's four mass bins).

If many lenses have neighbours, their light bending holds the neighbours' matter as well: mostly beyond 0.5 Mpc. That could also explain an old conflict: far lenses want extra pull at 1 Mpc, the Local Group does not.

## 2. Not blind to
NWT30, NWT32, NWT32R (levels of the stack, masses), BRC4 (the model is above the data inside 0.4 Mpc for the heavier lenses, and below it beyond 1 Mpc for the lightest), FSK1, LVM1, SUP1 (shear round other DESI galaxies in the same field), LAM1 and SLS4 (DESI redshifts in KiDS north; read what they did and say how this differs). ENV1's criteria. Not read by the author: any split of the gate's lenses by real company.

## 3. Data, all on disk
- **Lens list:** NWT30's rebuild V8 of the published list (main); `real_research/data/lensing_rar/lr_lenses.npz` (row).
- **Redshifts:** DESI DR1 in KiDS north (`_external_data/sls4_desi_dr1_kidsn_2026_11_20/`, all tracers) and the DESI DR1 BGS group catalogue v1.0. Good redshifts only. Star masses of neighbours: KiDS bright sample, on the same scale as the lenses.
- **Shear:** the gate's own shapes (KiDS-1000) for sections 5 and 6; KiDS-Legacy as a row.
- **Simulation:** UniverseMachine as in NWT31R's `mock_env.py`, star masses by number per volume with the catalogue's true area, 2,680 square degrees (not 3,833).

## 4. How many are alone
For each lens with a real redshift: a **forbidden neighbour** is a galaxy with a real redshift, more than a tenth of the lens's star mass, within 3 Mpc across and 500 km/s. Reported per mass bin and per redshift:
- share with at least one forbidden neighbour SEEN; this is a lower bound, because faint neighbours and those without a redshift are missed;
- the same share for galaxies that the photometric rule threw out, and for random galaxies of like mass and redshift;
- the same for the simulation with photometric errors put in, thinned like the sky, and what share is truly alone there when nothing is missed.
- how often the photometric redshift of a lens is wrong by more than 0.05(1+z), and what that does to its mass and distance.
No word; numbers with errors.

## 5. Light bending of the lonely and the others
Lenses with a real redshift, split in **SEEN COMPANY** (at least one forbidden neighbour) and **NONE SEEN**. Stack both with the gate's method (own code; distances from the real redshifts), four mass bins, weighted to the same distribution in star mass and redshift. **R = signal of NONE SEEN over signal of all lenses with a real redshift**, in three ranges: 0.05 to 0.4, 0.4 to 1.1 and 1.1 to 2.6 Mpc, bins joined with inverse-variance weights. Errors: at least 40 sky patches, redrawn 300 times, with the overlap of the two samples in it.
Words for each range:
- **SAME:** within 2 errors of 1, and the error at most 0.10.
- **LOWER** / **HIGHER:** at least 2 errors below / above 1.
- otherwise **CANNOT TELL**.
FRAGILE if a row changes the word: 1000 km/s; 300 km/s; neighbours above a third of the lens; only lenses whose tenth-mass neighbours are above the survey's limit; the other lens list; KiDS-Legacy shapes; photometric distances kept; heavier and lighter halves apart.

## 6. Does the row that nobody meets change?
Grade on NONE SEEN and on ALL (with a real redshift), with the same error method, 48 numbers, p at least 0.01 to pass:
- form B's lens term as the gate has it; the law on ordinary matter alone; counted lumps with surroundings and no law; the larger of law and lump (NWT31). Models from the gate's harness and from NWT31R / BRC4, unedited, imported read only, at the lenses' real mass distribution, with the gate's masses (main) and with NWT32R's (row). For NONE SEEN the neighbour term is that of the simulation's lenses with none seen.
Word per theory and footing:
- **NO POWER:** it already passes on ALL with these errors.
- **THE LIST WAS THE TROUBLE:** fails on ALL, passes on NONE SEEN, and the fall in chi-square is more than the change in the errors alone would give (checked by 200 random splits of the same sizes: the fall must beat 95 per cent of them).
- **STILL FAILS:** fails on both.
- otherwise **CANNOT TELL**.

## 7. Controls, before any real split is read
1. The own stack of the whole V8 list returns NWT30's levels within 2 errors, all bins.
2. Random points: zero within 2 errors in the three ranges.
3. Random splits of the same sizes: R = 1 within 2 errors in at least 90 of 100.
4. Planted: a neighbour term of the simulation's size added to the lenses with company is found back within 20 per cent.
5. Cross shear zero.
6. MUTATE (split by shuffled labels, neighbour term planted) must fail control 4, exit 1.
Power is printed before the real split: the error of R in each range, and which theories fail on ALL with these errors using simulated data. If no theory can fail on ALL, section 6 is NOT EVALUABLE and is not run.

## 8. Second program
Written blind from sections 3 to 7, without reading the first. Words count only if both agree. Changes go to `DEPARTURES.md`.

## 9. What the outcome would mean
- THE LIST WAS THE TROUBLE for some theory: the gate's data would need a lens list with real redshifts. Changing a gate is Carl's decision; this lane only reports.
- LOWER beyond 1 Mpc: part of the far pull that lenses ask for is neighbours. The far laws (BRC's T2 and the like) lose their reason.
- SAME everywhere: the isolation is good enough, and the miss is real for every theory.
A complete theory is not on offer here.

## 10. Odds, written first
At least one forbidden neighbour seen in more than 15 per cent of the lenses: 0.6. R beyond 1.1 Mpc LOWER 0.45, CANNOT TELL 0.35, SAME 0.2. R inside 0.4 Mpc SAME 0.6, CANNOT TELL 0.3. THE LIST WAS THE TROUBLE for any theory: 0.1. NO POWER or NOT EVALUABLE in section 6: 0.5.
