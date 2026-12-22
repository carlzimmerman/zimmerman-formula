# ENV1 FROZEN CRITERIA: how much company does a real lone galaxy keep, against the simulation the lens lanes borrowed it from?

2026-12-22. Committed alone, before any program of this lane exists and before any count of galaxies round the real lone lenses was made or read for this question. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## 1. Why
Several lens verdicts turn on what stands round a lone galaxy:
- NWT31 and its review: with bare lumps the law looks needed; with simulated surroundings and scatter it does not.
- BRC4: a far law passes Li et al. with nothing round the lens and fails by far with simulated surroundings.
- All of them took the surroundings from ONE simulation (UniverseMachine on Bolshoi-Planck, z 0.19; `NWT31R_blind_review/mock_env.py`). BRC4: "Real isolated lenses may have less, and I did not measure theirs."

This lane measures it. It tests no gravity law by itself.

## 2. Not blind to
The lens scores above, for every share of surroundings from 0 to 1 (`brc4_surround.out`). WFI1 to WFI3 (company within 500 kpc by colour; the simulation puts too many companions close to red galaxies). LIP3 and LIP4 (lensing of simulated isolated galaxies). Counts of lenses kept by the rule (LIP1). No count of galaxies beyond 500 kpc round Li's lenses has been read.

## 3. Data, all on disk
- **Sky:** DESI DR1 BGS group catalogue v1.0; its groups and halo masses are not used. Star masses all on DESI's scale (flag -1 rows shifted as in MSS1).
- **Simulation:** `NWT31R_blind_review/cache/um_gal.npz` and its hosts, three lines of sight. Its star masses are put on DESI's scale by number per volume, sample by sample (WFI2's way, own code).
- Flat 0.3 / 0.7, H0 70 for the sky; the simulation's own cosmology for the box. All distances physical Mpc.

## 4. The lone galaxies
Li et al.'s rule on both sides: no other galaxy above half the lens's star mass within 1 Mpc across and 1000 km/s; on the sky also LIP1's completeness clause. Lenses: measured redshift, 0.05 < z < 0.30, log star mass 10.0 to 11.5, three bins of 0.5 dex. Simulation: its galaxies thinned to the sky's share of measured redshifts, as a function of separation, before the rule is applied. Satellites are NOT removed by hand on either side; the share of simulated lenses that are satellites is reported.

## 5. The number
Round each lens, count galaxies above a star-mass floor within 1000 km/s, ring by ring from 0.3 to 5 Mpc, and take off what random places in the same survey (or box) give.
- **Floor:** the sample must be complete for red galaxies at the lens's redshift. Lenses are used only out to the redshift where the floor of their sample is complete; at least two floors (about 10.0 and 10.4).
- **Weights:** each neighbour counts with the mean halo mass that the simulation gives to galaxies of its star mass (the same table on both sides). So the count stands for matter in halos. Plain numbers are reported beside it.
- **A = sky over simulation**, same lens bin, same floor, joined over bins with inverse-variance weights:
  - **A_in:** 0.3 to 1 Mpc. **A_out:** 1 to 3 Mpc.
- Errors: the sky cut in at least 60 patches, the box in 27 cells, redrawn 300 times.

## 6. Words, for A_in and A_out each
- **STANDS:** 0.80 to 1.25 with an error of 0.10 or less.
- **LESS COMPANY:** below 0.80 and at least 2 errors below 1.
- **MORE COMPANY:** above 1.25 and at least 2 errors above 1.
- otherwise **CANNOT TELL**.

FRAGILE if any of these rows gives another word: window 2000 km/s; the other floor; plain counts; masses of the simulation moved by +-0.05 dex; no thinning but weights on the sky; only lenses with redshifts from DESI; sky north and south apart; each line of sight alone; the box's velocities left out.

## 7. Controls, before any real count is read
1. The simulation cut to the survey's shape and completeness, run through the sky's code: A within 0.05 of 1.
2. The same with half of the neighbours' excess removed: A within 0.05 of 0.5.
3. Random places instead of lenses: excess zero within 2 errors in both ranges.
4. The projected counts of ALL galaxies (no loneliness rule): sky over simulation, reported. If it is outside 0.8 to 1.25 the simulation's clustering itself is off, and A is also given divided by it.
5. MUTATE (Mpc/h read as Mpc) must fail control 1, exit 1.

## 8. What follows for the lens rows (information, only after the word of section 6 is written down)
BRC4's and NWT31R's programs, unedited, imported read only, with the surroundings multiplied by the measured A (ring by ring, A_in inside 1 Mpc and A_out beyond; +- one error). Rows: no law; the larger of law and lump (NWT31's rule); BRC4's far law at sigma 0.02, 0.03 and 0.05; each with and without scatter in lump mass. Report Li et al. (line 30.58) and KRR (73.68), and whether NWT31's second word, law needed or not, changes. The surroundings of the KRR lenses follow another rule (photometric, 3 Mpc), so KRR rows carry A only as an assumption.
Said beforehand: LESS COMPANY helps every far law and the "law needed" reading; STANDS or MORE hurts them. A galaxy count is not a mass: matter outside halos is not seen, and the step from A to matter assumes the simulation's link between galaxies and halos.

## 9. Second program
A second program is written blind from sections 3 to 7 alone, without reading the first. The word counts only if both agree. Changes go to `DEPARTURES.md`. No word for the framework is earned here: a complete theory is not on offer.

## 10. Odds, written first
A_out STANDS 0.6, LESS 0.2, MORE 0.1, CANNOT TELL 0.1. A_in STANDS 0.45, LESS 0.35 (the simulation is known to put too many companions near red galaxies), MORE 0.1, CANNOT TELL 0.1.
