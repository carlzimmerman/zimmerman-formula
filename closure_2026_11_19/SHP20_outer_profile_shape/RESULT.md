# SHP20 outer profile shape: NO SHAPE CHANGE CONSISTENT WITH MID (AND HSC) EXISTS AMONG THE RECORD'S PRINCIPLES TRIED HERE (C1-C4)

Criteria `CANDIDATES_FROZEN.md` (frozen after the diagnosis, before any candidate was graded; hashes and times in `FROZEN_SHA256.txt`), with amendment A1 (the lead's HSC key, appended while the KiDS jobs ran and before any candidate number was read). Driver `shp20_grade.py` is OTA1's driver: ZN4's grader text with M3A1's patches, ZN4's ng 80 shapes, gas +0.005. The wrapper is `shp20_rules.py`, the HSC key is `shp20_hsc.py` (OCS1's chain, imported read only), and the read-out is `shp20_read.py`. Numbers are in `shp20_diag.out`, `shp20_grade.out`, `shp20.out`, `shp20_hsc.out`, `*_results.json` and `cache_jobs/`. The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Every candidate here is a candidate, NOT ADOPTED. Nothing here says the data favour the framework over LCDM. The scorecard is not edited.

## Diagnosis: why form B's outer DeltaSigma is steep
All figures are for M3 at f* 0.034 (`shp20_diag.out`).

**The cold amount is tied to the baryons only at the fair-share R2.** R2 has a median of 1.25 Mpc, which falls inside MID bin 5.

**Bins 6 and 7 are a point-mass fall-off.** In bins 6 and 7, the cold mass inside R2 supplies 0.81 and 0.66 of the prediction. The cold mass beyond R2 supplies only +0.03 and +0.17.

**Beyond R2, the zoom profile is underweight:**
- At R2 the cold density is 0.178 of the mean density inside R2; an NFW profile with c = 4-5 has 0.24-0.26 there.
- The density falls as about r^-2.5. The total dlnM/dlnr is 0.62 and 0.52 at 1.4-2 and 2-3 Mpc; LCDM's NFW on the catalogue M500 gives 0.82 and 0.71.
- The 1.4-3 Mpc shell holds 0.41 of LCDM's one-halo shell. Inside 1.4 Mpc the ratio is 0.63.

**Truncation and the two-halo term are not the cause.** The zoom tail reaches 0.61 of X M_b(< r_ta) at 6 Mpc. The two-halo term is at most 0.045 dex (DR6 / RT20).

**Why outer mass costs MID.** Add a shell of mass M at radius r_s. It raises DeltaSigma by M / (pi R^2) for R > r_s. For R much smaller than r_s it lowers DeltaSigma by about M R^2 / (8 pi r_s^4), and that loss grows without bound as R approaches r_s. So mass placed just outside R2 lowers bin 5. That is OTA1-TW2's MID break.

## Candidates (all keys, both f*, both footings: canonical and alt agree to 0.01)
| id | rule (no free constant) | G-OUT-M3 (4 cells) | reach | KiDS keys broken | HSC (D1) | checks | word |
|---|---|---|---|---|---|---|---|
| C1 TRACE | cold beyond R2 = X x local baryons (total = Mfair) | +3.84 / +3.51 / +3.58 / +3.27 | 0.24-0.30 | none (Mall +2.40 / +2.64) | no break | K1 FAILS: M(r_ta) / Mfair off by up to 6.4e-4, against the 1e-6 line | NO VERDICT (reads STILL FAILS) |
| C2 SPZ | OTA1's counted-once total placed inside the splashback 0.364 r_ta | +1.05 / +0.74 / +0.86 / +0.55 | 1.4-1.8 | **G-OUT-all (OVER, -2.06 to -2.23)**; MID-T3 rises to +2.37 / +2.72 | **SHAPE BREAKS** D1 z 0.32 and z 0.57 (Z_anch -2.5 to -2.75), and D2 | pass, bites | **REACHES, BREAKS G-OUT-all and HSC** |
| C3 INF | infall slope -9/4, continuous at R2, to the splashback | +4.24 / +3.90 / +3.97 / +3.64 | 0.07-0.09 | none | no break | pass, bites | STILL FAILS |
| C4 INFT | the C3 shape, counted once to r_ta | +4.46 / +4.12 / +4.20 / +3.87 | -0.02 | none | no break | MUTATE does not bite | NO VERDICT (reads STILL FAILS) |

Every candidate leaves X-COP, groups and SPARC unchanged. KA1 (base reproduced) and KA-H (OCS1's stored numbers, |d| 0) both pass. G-MID-T3 fails in the base and fails in every candidate. No MID key moves in.

## Reading
The only principled placement that reaches row 20 is C2. It concentrates about five times the record's beyond-R2 shell inside the splashback (lambda has a median of 4.9). That flattens form B's outer profile, the shape the KiDS stack wants. The price:
- it overshoots the all-cluster outer band;
- it worsens MID-T3;
- it gives HSC-Y3 profiles a slope of -0.4 to -0.7, where those data fall at -1.05 to -1.41.

So the flat outer profile is a KiDS-stack feature (OCS1), and fixing it on the theory side breaks independent data. The best candidate, C2 (NOT ADOPTED), is forced in its constants: GC3's 0.364 and OTA1's total. It is not a closure. Closure statement: no shape change consistent with MID and with HSC exists among C1-C4. Row 20's remaining miss is better read as a data-side feature of the graded stack than as the profile beyond R200c.
