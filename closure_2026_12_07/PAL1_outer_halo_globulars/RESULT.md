# PAL1 RESULT: Pal 4 and Pal 14 under form B, with law-field orbits, tides and motion (NGC 2419 control)

- **Criteria:** `PAL1_CRITERIA.md` and the inputs `PAL1_INPUTS.md` / `pal1_inputs.json`, committed alone first
  (local 4e2a5248bd / origin 5b68531231).
- **Departures:** D1 (K7's plant) and D2 (peak-RSS chunking), in `DEPARTURES.md`. Both were written after a check of
  run 1 failed and before any word line of run 1 was read.
- **Run of record:** run 2 (`pal1.out`, `pal1.json`). Run 1 is kept in `run1/`.
- **MUTATE:** `pal1_MUTATE.out` / `.json`.
- **Lean:** `PAL1.lean` (128 theorems, exit 0) and `PAL1_MUTATE.lean` (exit 1).
- Standing qualifiers: kappa = 1/2 and 5.41 are FITTED; footings are never pooled; form B, rule 6 and P9 stay ADOPTED.
  **Adopts nothing.**

## Words (central cell: catalogue dispersion, SPS Ups prior, f_b 0.3, E_mid, mass = light, no heating)

| cluster | reading | canonical | alt |
|---|---|---|---|
| **Pal 4** | R-S (static, L* 25 pc) | **FORM B CONSISTENT**; FRAGILE (f_b 0.5, h 0.2) | **FORM B CONSISTENT**; FRAGILE (f_b 0.5, h 0.2) |
| **Pal 4** | R-M (moving, MVS1) | **FORM B CONSISTENT**; NO POWER | **FORM B CONSISTENT**; NO POWER |
| **Pal 14** | R-S | **NOT EVALUABLE (TIDES)** | **NOT EVALUABLE (TIDES)** |
| **Pal 14** | R-M | **NOT EVALUABLE (TIDES)**; NO POWER | **NOT EVALUABLE (TIDES)**; NO POWER |
| NGC 2419 (CONTROL) | R-S | FORM B CONSISTENT | FORM B CONSISTENT |
| NGC 2419 (CONTROL) | R-M | FORM B CONSISTENT; NO POWER | FORM B CONSISTENT; NO POWER |

**Check status: 8 of 9 pass; K7 FAILS on the run of record, so the main run exits 1.**
- K7 asks whether a Pal 4 measurement planted at each reading's predicted value reads back on that reading's side.
  Planted at Newton, it reads Delta -0.21; planted at form B (static), -0.65.
- Under the record's binary model (CFG334, single epoch), Pal 4's 23 velocities cannot separate a planted Newton
  answer from a planted form B answer.
- So Pal 4's FORM B CONSISTENT is a statement of fit, not a discrimination. It should be read with the same weight as
  NO POWER, even though the frozen NO POWER rule (a sigma_int difference of 0.28 km/s against an error of 0.185) did
  not print that qualifier.

## Deciding numbers

### Pal 4, R-S (canonical / alt)
- Delta chi2 (form B − Newton) = **+1.78 / +1.82**, against the 3.84 line.
- p_R = **0.072 / 0.071**, against the 0.05 line; p_N = 0.267.
- Predicted sigma at Ups 1.6: form B 1.233 / 1.239 km/s, Newton 0.951. Observed 0.88 ± 0.185.
- What makes it FRAGILE: f_b 0.5 (p_R 0.03) and h 0.2 (p_R 0.03) push the word to NOT EVALUABLE (NEITHER DESCRIBES
  THE DATA), because p_R falls below 0.05 while |Delta| stays under 3.84. No control reaches NEWTON PREFERRED.
- Other controls:
  - P0, Frank's star-count mass: Delta +1.88.
  - P2 / P3, MF-slope M/L: −0.18 / −0.07, where form B fits as well as Newton.
  - Mass segregation s 1.3: +1.10.
- D-P (Frank 0.87 ± 0.18): Delta +1.85, the same word.

### Pal 14: tides decide
- The orbit integrated in the law field of the Milky Way's baryons (Gaia EDR3 proper motions) has its last pericentre
  at R_p = 0.64 kpc on the central values, with V_p 529 km/s, 257 Myr ago.
  - Across the draws, the 16/50/84 % R_p is 1.0 / 2.2 / 4.0 kpc. The catalogue's Newtonian-halo value is 3.75 kpc.
- The Jacobi radius there is 12 pc, against 2 R_bin = 55 pc. **E1 fails in 100 % of the 400 draws on both footings.**
- E2 (257 Myr ≥ 5 t_cross = 189 Myr) and E3 (r_J now 188 pc ≥ 83 pc) hold.
- This agrees with the published degree-long tidal tails (Sollima et al. 2011, abstract read).
- Information only (no word):
  - On the catalogue dispersion, Delta is +0.66 / +0.72 (form B 0.867 against 0.71 observed, Newton 0.548).
  - On Jordi's 0.38 ± 0.12, Delta is +5.34 / +5.52 with p_R 0.003. That would have read NEWTON PREFERRED had the
    cluster been in equilibrium.
  - Which dispersion is right is itself a membership and binary question. Re-reduced velocities give 0.50 even for
    Jordi's own 16 stars (`PAL1_INPUTS.md` section A).

### NGC 2419 (control)
- Delta +0.49 / +0.66. Form B 5.43 / 5.51 against 4.77 ± 0.48 observed, Newton 4.27. Every control is FORM B CONSISTENT.
- Isotropic Jeans at one radius does not test the radial anisotropy that Ibata et al. (2011) find decisive. The control
  says only that the solver behaves.

### Information: the screen does the work (central cell, no word)
- With the screen removed (L* = 0, AQUAL, i.e. the bare law with the external field), Pal 4 reads Delta **+15.09 /
  +17.08** with p 0.000.
- At L* = 20 pc: Delta +2.57, p 0.042, below the 0.05 line. At L* = 30 pc: +1.29, p 0.10.
- So Pal 4's fit depends on L* being at or above roughly 21-25 pc, as D10's floor already said.

### Equilibrium lines and external field
- Pal 4: law orbit R_p 65 / 61 kpc (central), E1-E3 hold. E2 fails in 9 % of the draws.
- NGC 2419: R_p 16 kpc; every line holds.
- External field x_e (E_mid): Pal 4 0.092 / 0.084; Pal 14 0.141 / 0.128.
- Internal g_N at the RV radius: Pal 4 0.066 a0, Pal 14 0.013 a0.

## What this changes and what it does not
- **G6's "PASSES by construction"** can now be read row by row:
  - **Pal 4 is consistent with form B on both readings, but without discriminating power** (K7).
  - **Pal 14 is not an equilibrium test in the law field.** It plunges to 1-4 kpc, and its RV radius lies far outside
    its pericentric Jacobi radius. Its row in D10's L* floor rests on an equilibrium assumption that this lane's E1
    line rejects. Whether the floor (21.68 / 22.85 pc) should be recomputed from Pal 4 (+ NGC 2419) alone is the owner's
    call; it is NOT recomputed here.
- **The moving reading (MVS1)** makes form B indistinguishable from Newton on these clusters (NO POWER everywhere).
- No gate word moves. Adopts nothing.

## Checks (run 2)
- K0: the law equals the UDP1 grader.
- K1: D10's printed 24 pc sigma reproduced to 0.0004 km/s.
- K2: Newton limit, 1.7e-8.
- K3: tracer Jeans, 2.8e-5.
- K4: astropy R_GC to 0.1 %; Kepler pericentre 2e-8.
- K5: CFG334 reproduced.
- K6: p uniformity, KS p 0.016.
- **K7: FAIL** (the planted answers above).
- K8: RSS 0.875 GB.

## MUTATE (screen off in the form B column)
`pal1_MUTATE.out`, exit 1: **K1 FAILS** (0.966 km/s off D10's 24 pc values) and **Pal 4 R-S flips FORM B CONSISTENT -> NEWTON PREFERRED on both footings** (Delta +15 / +17, the AQUAL row). Pal 14 stays NOT EVALUABLE (TIDES) (the tides line does not depend on the screen); the NGC 2419 control stays FORM B CONSISTENT but turns FRAGILE (h 0.2) and DEPENDS ON THE DISPERSION ADOPTED. `PAL1_MUTATE.lean` (a wrong claimed word) exits 1.

## Limits
- The Milky Way is a Hernquist sphere of baryons (a_H 3 kpc). Inside a few kpc that is crude, but at the catalogue's
  own 3.75 kpc the Jacobi radius is still about 25 pc, under 55 pc.
- The cluster mass used for tides is Newtonian at Ups 1.6. The static reading's phantom mass would raise r_J by at most
  about (sigma_B / sigma_N)^(2/3), roughly 1.3, which is not enough to rescue E1 for Pal 14.
- Isotropic Jeans; the moments are taken on the monopole.
- The literature was read through HTML renderings (PROVISIONAL), and Vasiliev & Baumgardt 2021 was not read in full.
