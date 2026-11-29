kappa = 1/2 FITTED; not theory closed. Adopts nothing.

# AMW1 RESULT: is the amount wall W2 shared with LCDM? (2026-11-20)

Criteria sealed before any script (SEAL.md). A1 was written before any output was read. A2 is post hoc: reported brackets
only, never the label. Untracked; nothing committed. Footings come from a0kit and are never pooled. Cold dark energy is a
gravitating field component, never a particle. Census numbers from the web are PROVISIONAL.

## Verdict

**NO VERDICT / NO VERDICT** (frozen rule 4). At the deciding aperture (60 r_M, all 40,667 host-free KiDS lenses) the census
allows form B's AMT1 count (Q = 0.820) but not LCDM's fitted halo (Q = 1.023 / 0.968; line 0.9085). That case is outside the
frozen label set. **Missing input:** the cosmic stars + cold-gas fraction f_gal on the KiDS mass anchor, to better than its
present +-0.017. LCDM drops below the line at f_gal - 1 sigma; form B goes above it at + 1 sigma. A second missing input is
LCDM's own-halo boundary beyond R200c: at R200c, Q_L = 0.59.

What holds in every reading:
1. **W2 is never form-B-specific as arithmetic.** In no pairing does the census allow LCDM's need and refuse form B's. At
   the matched aperture, LCDM's fitted need is the larger one: F_out 0.927 +- 0.007 / 0.923 +- 0.007 against form B's
   0.9091 (z -2.6 / -2.0). The data sit 1.65 / 1.49 times above the law, and LCDM takes all of it as its own halo.
2. **Wherever the census treats the sides alike, the frozen rule reads W2 SPLITS.** This covers brackets (a), (b), (c),
   (e) and (f) on both footings. What remains form-B-specific is the delivery (section C).

## A. Same arithmetic, same lenses (`amw1_arith.out`)

Y = M_dark / M_b,obs (lensing-weighted). F_out = 1 - 5.41 / Y. Primary window: bins 6-14, own halo only on both sides.

| class | form B AMT1 count Y(60 r_M) | form B data-normalized (A_B) | LCDM NFW fit Y(60 r_M) | LCDM F_out | LCDM Y(R200c) |
|---|---|---|---|---|---|
| all | 59.49 / 59.50 (F_out 0.9091) | 98.9 / 89.4 (1.652 / 1.494 +- 0.08) | 74.2 +- 7.0 / 70.2 +- 6.5 | 0.927 / 0.923 | 43.0 (273 kpc; 25.6 / 28.2 r_M) |
| late | same | 76.4 / 69.2 (1.28 / 1.16 +- 0.21) | 70.7 +- 25.5 / 66.3 +- 23.0 | 0.924 / 0.918 | 35.3 |
| early | same | 103.7 / 93.7 (1.73 / 1.57 +- 0.08) | 79.7 +- 7.3 / 75.4 +- 6.7 | 0.932 / 0.928 | 46.8 |

- At 10 / 30 r_M: form B 9.51 / 29.50; LCDM (all) 17.7 / 47.7 (canonical). Planck 2018's R = 5.3643 adds 0.0006 to LCDM's F_out.
- **The LCDM fit:** M200 -0.086 +- 0.038 dex from Moster13; c = 10^(-0.179 +- 0.062) x DM14 (<c> 4.4); chi^2 1.35 / 7.
- **The brackets agree:** NFW with M200 = mu M_b gives 74.0. Bins 1-14 with the 2-halo term give 90.7 / 85.4. Unfitted
  Moster13 / Behroozi13 halos give 81.2 / 72.2, and the data sit at 0.785 / 0.851 of those halos.
- **Form B's own R200c:** 20.8 / 24.0 r_M, Y 20.3 / 23.5. **Raw data (isothermal, Y + 1 = D / g_bar):** Y 71 +- 14 at
  48 / 53 r_M; 140 +- 16 at 64 / 71 r_M.

## B. Same census, both sides (`amw1_census.out`)

**Sources** (arXiv ids; PROVISIONAL). Connor+2025 (2409.16952v2): f_IGM 0.76 (+0.10/-0.11), ICM 0.0375, groups 0.054,
CGM 0.08, stars 2.5-6.5 % (Chabrier), cold gas 0.011. FLIMFLAM (2402.00505): f_igm 0.59. Macquart+2020 (2005.13161):
Omega_b only. eRASS, Zhang+2024 (2401.17308): MW-mass f_b,hot+star(<R_vir) 0.12 +- 0.06 (record X77). Bregman+2022
(2107.14281): 9.8e10 +- 2.8e10 Msun of hot gas inside 250 kpc of L* (record L45). f_gal = 0.045 x 10^0.15 + 0.011 =
0.0746 +- 0.017. That f_gal assumes LePhare MASS_MED is Chabrier, which is FROM MEMORY.

**B1 (inside the aperture): CLOSED for both sides.**
- G3: LCDM's need (L3) is 4.06 M_b at 196 kpc and 5.19 M_b at 250 kpc. The measured gas is 1.67 +- 0.83 and 1.63 +- 0.47,
  so the need is +2.9 and +7.6 sigma above it.
- Form B's own need (L1, because the law responds to the gas) is 9.1 and 15.5 M_b, +9 and +29 sigma. G4 (form B only):
  0.198 / 0.178 against the 0.891 line.
- G1 fires on both (1e2-1e3); G2 never for LCDM (0.10-0.14), for form B's L1 at 60 r_M (1.57 / 1.65). The one asymmetry
  is G4 (the law's response): form-B-specific, but measured gas already closes this route for LCDM.

**B2 (outside the aperture, Q = f_gal Y / R, ALLOWED if <= 0.9085):**

| f_gal | Q form B count | Q LCDM fit | Q form B data-normalized |
|---|---|---|---|
| 0.0746 (central) | 0.820 | 1.023 / 0.968 | 1.364 / 1.232 |
| 0.0576 (-1 sigma) | 0.633 | 0.790 / 0.748 | 1.054 / 0.952 |
| 0.0560 (Chabrier) | 0.616 | 0.768 / 0.727 | 1.024 / 0.925 |
| 0.0915 (+1 sigma) | 1.006 | 1.255 / 1.188 | 1.674 / 1.512 |

Baryons lost from the galaxies' regions (Q - f_gal) are 0.745 (form B) and 0.948 / 0.893 (LCDM), against FRB f_IGM 0.76
(Connor) or 0.59 (FLIMFLAM). Reported only.

**Brackets** (A2, reported only): (a) both data-normalized SPLITS (both NOT ALLOWED); (b) both own halo (form B to 60 r_M,
LCDM to R200c; Q 0.820 / 0.592) SPLITS; (c) Chabrier anchor SPLITS; (d) both theory counts (Moster13 unfitted) NO VERDICT
type; (e) f_gal - 1 sigma SPLITS; (f) + 1 sigma SPLITS (both NOT ALLOWED). Same on both footings.

## C. Delivery: the part of W2 that is form B's own (a theory gap, not a data wall)

- **Form B's delivery.** Action (A)'s clock falls like test particles (COL1; SLR2a K1). It delivers at most q_A = 1.727
  cold per baryon present (SLR2a A1).
- **Against the census.** I assume the most generous case, which is mine: all of the region's baryons are present
  during infall. Even then, at the census's smallest F_b (0.0821), the delivered amount is Y <= 21.0 against 59.5,
  short x2.8. For (A)'s delivery to suffice, Q would have to be 2.57 (line 0.91). COL1's 1.06 gives 4.18.
- **The CDM-like route.** F_c = 1, the collisionless collapse of the whole region that LCDM assumes (FROM MEMORY, N-body),
  needs q = R = 5.41. That is x3.13 the record's best, and gives Q = 0.82, inside the census.
- **The self-gravitating clock** would reach that ceiling. The record blocks it at W1.
- **Answer to (i) vs (ii):** once baryon loss is allowed on both sides, the arithmetic and the census are shared: in no
  reading does the census allow LCDM's need and refuse form B's. **The remaining W2 is (ii): action (A)'s delivery dynamics, short x2.8-3.1.**

## LCDM's own grade

1. **What the raw data require:** Y ~ 70-140 near 50-70 r_M. If all of that is the galaxy's own mass and F_c = 1, any model
   needs F_out 0.92-0.96, which is census-tight.
2. **Whether LCDM's distinctive claim is tested here.** The amount is not distinctive. The halo shape is: the concentration
   comes out 2.9 sigma below DM14 (miscentring and environment are not modelled). The SHMR normalization is a fit,
   -0.09 dex here. The ejection LCDM needs (F_out 0.874 at R200c) is a feedback fit.
3. **The framework's native account:** its own halo stays at the law's level (59.5 to 60 r_M). It assigns the excess
   over the law (A_B 1.65) to environment (ONE1, SLS1). That is not computed here.

## Checks, MUTATE, compute

- **Checks:** 8 of 8 in task A (KA3-KA8, KA10; KA4 reproduces ILC1's 1.636 / 1.493 to 3e-4; KA8 recovers the planted NFW
  exactly). 3 of 3 record known answers in the census (KA1 59.5, KA2 6.1627 / 7.4477, KA9 5.3643).
- **Warnings:** the matmul RuntimeWarnings in the run logs are spurious, from the BLAS. The covariances are finite and
  equal einsum's to 2e-16.
- **MUTATE:** M2 (shear x 0.25, f_gal 0.12) reads W2 FORM-B-SPECIFIC [ARITHMETIC] on both footings: it **bites**.
- **M1 (q_A := 5.41)** cannot move a NO VERDICT, which never reaches the delivery branch (A2).
  - On brackets (b), (c) and (e) it flips SPLITS to SHARED: it bites.
  - On (a) and (f) it does not: there the census refuses form B's need even with CDM-like delivery (and LCDM's too).
- **Compute (all stage logs):** arith 403.6 s, arith MUTATE 46.7 s, census and its MUTATE each under 1 s. About 7.5 min
  in all. Peak memory 0.50 GB. One thread, nice 15. Nothing downloaded; five web pages and one search read.

Files: `FROZEN_CRITERIA.md`, `SEAL.md`, `AMENDMENT_A1.md`, `AMENDMENT_A2.md`; `amw1_arith.py` -> `.out/.json` (+`_MUTATE`);
`amw1_census.py` -> `.out/.json` (+`_MUTATE`); `run_*.txt` (stage logs with timings).

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
