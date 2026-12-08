# P4R1 FROZEN CRITERIA: is Pal 4's rejection of the unscreened law robust?

Committed alone, before any code, output or number of this lane. Owner: "yes open the Pal 4 robustness lane" (2026-12-08,
relayed by the coordinating session). kappa = 1/2 and 5.41 are FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10)
are never pooled. **Adopts nothing; changes no gate word.**

## 0. Pinned inputs (read only, never edited)

PAL1 (`closure_2026_12_07/PAL1_outer_halo_globulars/`), origin commit 3dfe052207:

| file | sha256 |
|---|---|
| pal1.py | 933b13fb949522941bdda24d58eeb3e1df144fe3b2f253228e37a9ba1a481068 |
| pal1.json | 286f88f1b14902ea6d5c71a01d7dc3fdebeb613231f209571b686e8bc2191779 |
| RESULT.md | ffb3d6b08e5dd665dd016eed597f9b7e67a156202ac2980a1757f1d1e46024d4 |

The code checks these hashes at start and stops if one differs. pal1.py is reused by `exec` of source slices (setup + law +
Milky Way field + Jeans; binaries + likelihoods), never edited and never run as a whole. D10's solver is imported unmodified
through pal1.py's own import. CFG332's MF-slope M/L function is reused by `exec` of its source slice (read only).

**Not blind.** Before writing this file the author had read: PAL1's RESULT (central L*=0 Delta +15.09 / +17.08; L*=25 +1.78 /
+1.82; at L*=25 the P2 / P3 cells read -0.18 / -0.07), D10's README (P2/P3 floors 2.9-10.6 pc, on Pal 4 + Pal 14 together),
and CFG332's Pal 4 MF-slope Ups (K 0.60, S 0.67). No number at L*=0 off PAL1's central cell had been seen.

## 1. Question and words (one per footing)

Pal 4 is graded with PAL1's likelihood (CFG334 binaries, Monte Carlo sigma-hat, Ups prior integrated). Delta = chi2(law at L*)
- chi2(Newton). PAL1's word rule applies per cell (Pal 4's equilibrium flag from pal1.json, E1-E3 hold on both footings):
NEWTON PREFERRED if Delta >= 3.84 (d100 >= 384); FORM B PREFERRED if Delta <= -3.84; else FORM B CONSISTENT if p_R >= 0.05;
else NOT EVALUABLE (NEITHER DESCRIBES THE DATA).

Lane word per footing, on the **unscreened law (L* = 0, the bare law with the external field; AQUAL in D10's solver)**:
- **ROBUST**: every JUSTIFIED cell (section 2), including the justified corner, reads NEWTON PREFERRED.
- **NOT ROBUST**: at least one JUSTIFIED cell reads anything else. RESULT names each such cell and why it is justified.
- **NOT EVALUABLE**: any of K0, K1, K2, K3 (section 4) fails.

The same tally is printed for L* in {0.09, 2.93, 10, 21.7} pc as information ("Pal 4 rejects L* = x in all justified cells:
yes / no"). It forms no lane word.

## 2. Cells (one factor at a time around PAL1's central cell, plus one corner)

Central cell = PAL1's: dataset D-B (Baumgardt 0.88 +- 0.185, N 23), prior P1 (SPS Ups 1.6, 0.15 dex), f_b 0.3, E_mid, s 1.0,
h 0, binary periods DM91 (the record's CFG334: log P normal 4.8, 2.3 dex). The central cell is JUSTIFIED.

| factor | levels | JUSTIFIED? | reason |
|---|---|---|---|
| M/L prior | P0 Frank star counts (29,800 +- 9,700) | yes | direct count of Pal 4's stars + remnants |
| | P1 SPS 1.6 | yes | record's central |
| | P2 / P3 CFG332 MF-slope (Baumgardt slope -0.34 +- 0.27; K / S low-mass branch) | yes | Pal 4's own measured MF slope, extrapolated by the record's route 2 |
| | P4K / P4S: Frank's measured slope (dN/dm ~ m^-1.4 +- 0.25, 0.55-0.85 Msun) through the same CFG332 function | yes | the other published measurement of Pal 4's MF |
| binary fraction | f_b 0 | **no** (stress) | no measured old cluster has zero binaries; reported only |
| | f_b 0.3 / 0.5 | yes | low-density, metal-poor clusters: Milone+2012 fractions up to ~0.5; Moe+2019 metal-poor close-binary excess |
| binary periods | DM91 (record) / R10: Raghavan+2010 log P normal 5.03, 2.28 dex (arXiv:1007.0414), same q, e and cuts | yes | the two standard field period distributions |
| MW field | E_lo / E_mid / E_hi (PAL1's) | yes | Milky Way baryon mass is uncertain |
| segregation | s 1.3 | yes | Frank 2012 measures segregation |
| tidal heating | h 0.2 | **no** (stress) | Pal 4's law-field pericentre is 61-65 kpc and E1-E3 hold; reported only |
| dataset | D-B (0.88 +- 0.185, N 23) / D-P (Frank 0.87 +- 0.18, N 23) | yes | published values |
| | D-24 (Frank, Star 12 kept: 1.15 +- 0.20, N 24) | yes | the likelihood forward-models binaries in an UNCLIPPED single-epoch sample; removing the one detected binary while also modelling f_b double-counts binaries. D-24 is the like-for-like data choice for that model |

**Corner (JUSTIFIED):** per footing, each factor set to the justified level whose one-at-a-time Delta at L*=0 is lowest
(prior, f_b, binary periods, MW field, segregation, dataset), all at once. Graded at L*=0 and at each information L*.

## 3. Information only: Pal 4 + NGC 2419 L* floor per cell

D10's rule (`d10_native_lstar.py` L95): chi2 summed over Pal 4 and NGC 2419 on the grid L* in {0, 0.09, 1, 2.93, 5, 10, 15,
21.7, 25, 30, 50} pc plus Newton; floor = smallest L* where chi2 - chi2_min <= 3.84 (log-linear interpolation; 0 if AQUAL is
allowed). NGC 2419 takes Pal 4's cell for the shared factors (footing, MW field, s, f_b, binary periods) and its own central for
Pal-4-specific ones (dataset; P0 and P4 -> P1; P2 / P3 -> its own P2 / P3). Printed per cell and for the corner. Forms no word.

## 4. Checks

- **K0 (known answer):** central-cell Delta at L*=0 reproduces PAL1's +15.09 / +17.08 and at L*=25 its +1.78 / +1.82, each
  to |diff| <= 0.05; and nu equals UDP1's nu (PAL1's K0, < 1e-12).
- **K1 (plant, law):** Pal 4 planted at the unscreened law's own predicted sigma-hat (median simulated at Ups 1.6, central
  cell) must NOT read NEWTON PREFERRED vs Newton (Delta < 3.84) and must have p_R >= 0.05.
- **K2 (power):** Pal 4 planted at Newton's predicted sigma-hat must read NEWTON PREFERRED against the unscreened law (central
  cell). If K2 fails the data cannot reject L*=0 even at Newton's answer: NOT EVALUABLE.
- **K3 (route):** the exec'd CFG332 function at Baumgardt's slope returns CFG332's stored P2 / P3 Ups to 1e-9.
- **K4 (resources):** peak RSS < 1 GB; single thread; preemptible (tables cached per block, resumable).

## 5. MUTATE

Run with `--mutate`: the "unscreened" column uses the L* = 25 pc table. The central cell's word must change from the main run's
and the lane word must read NOT ROBUST; otherwise MUTATE does not bite and the lane fails its check.

## 6. Lean

`P4R1.lean`: every justified cell's word at L*=0 re-derived by `decide` from integer d100 / p1000, and the lane word as the
conjunction over justified cells (exit 0). `P4R1_MUTATE.lean`: one cell's word flipped (exit 1).

## 7. Run rules

`OMP_NUM_THREADS=1 nice -n 15`, one job at a time, check load and free disk first, no large files (sigma tables cached as a
small JSON in the lane folder). Departures, if any, go in DEPARTURES.md before any word line of the affected run is read.
