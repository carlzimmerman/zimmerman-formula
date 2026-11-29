# SHP20_outer_profile_shape: candidates, FROZEN before any candidate was graded

Written 2026-11-19 after the diagnosis read-out (`shp20_diag.out`, record chain, no candidate) and before any candidate job was run. Every candidate here is a **candidate, NOT ADOPTED**; adoption is the owner's. Not blind: RT20's, M3A1's, OTA1's (incl. its post-hoc TW2: doubled beyond-R2 share -> G-OUT-M3 +1.96, MID-T2/T3 over) and ZN4's numbers are known to me, and so is this lane's diagnosis. kappa = 1/2 and X = 5.41 FITTED (the chain uses the record's NAT_RRAT). Cold dark energy, a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM.

## Diagnosis that the candidates answer (from `shp20_diag.out`, f* 0.034, canonical, h 0.672; h 0.686 agrees)
- In form B's chain the cold amount is tied to the baryons only at the fair-share R2 (M3 median 1.25 Mpc, inside MID bin 5, 0.98-1.42 Mpc). In bins 6 / 7 the cold mass **inside R2** gives 0.81 / 0.66 of the predicted DeltaSigma (point-mass-like R^-2 fall-off); the cold beyond R2 gives only +0.03 / +0.17, the baryons 0.16 / 0.18.
- Beyond R2 the record's zoom profile is underweight: the cold density just inside R2 is 0.178 of the mean density inside R2 (an NFW with c 4-5 has 0.24-0.26) and falls as about r^-2.5 (dlnM/dlnr of the total 0.62 / 0.52 at 1.42-2.06 / 2.06-3 Mpc, against 0.82 / 0.71 for LCDM's NFW on the catalogue M500). The shell 1.42-3 Mpc holds 0.41 of LCDM's one-halo shell mass while the mass inside 1.42 Mpc is 0.63 of LCDM's: form B / LCDM falls 0.76 -> 0.54 from 0.3 to 3 Mpc. The zoom tail reaches only 0.61 of X M_b(< r_ta) at 6 Mpc.
- Why adding outer mass hurts MID: a shell of mass M at 3D radius r_s adds +M / (pi R^2) to DeltaSigma at R > r_s but about -M R^2 / (8 pi r_s^4) at R << r_s, diverging negative as R -> r_s. Mass placed just outside R2 (1.25 Mpc, inside bin 5) lowers bin 5; that is OTA1-TW2's MID break. A shape change that raises bins 6-7 must put its mass mostly at 1.4-2.5 Mpc.
- Both MID-T3 (+2.17 / +2.54) and the outer keys are under-predicted already: form B is low everywhere beyond ~0.5 Mpc on measured gas (+0.005), most so outermost.

## Candidates (no per-bin tuning; every constant is the record's)
All act in `zn1_fn`'s "fs" mode only, on every KiDS cluster and on X-COP through the record's own call; r <= R2 unchanged (checked, K1); clusters with no fair-share R200 or r_ta <= R2 unchanged (counted). Groups and SPARC do not use `zn1_fn`.

| id | name | rule | free constants |
|---|---|---|---|
| C1 | TRACE: fair share of the local baryons | beyond R2, M_c(r) = M_c(R2) + X [M_b(r) - M_b(R2)] to r_ta, flat beyond. Because M_c(R2) = X M_b(R2) in "fs" mode, M_c(r_ta) = X M_b(< r_ta) = Mfair exactly: OTA1's counted-once total, with the baryons' (GC2) layout in place of the zoom's. The same fair-share rule that defines R2, applied as a local density ratio outside it. | none |
| C2 | SPZ: counted once inside the splashback | OTA1's rescaling of the record's own beyond-R2 layout, with the endpoint at the splashback r_sp = 0.364 r_ta (GC3's edge) in place of r_ta: M_c(r_sp) = Mfair, flat beyond r_sp. | none (0.364 is GC3's) |
| C3 | INF: self-similar infall slope, continuous at R2, to the splashback | rho_c(r) = rho_c(R2-) (r / R2)^(-9/4) from R2 to r_sp = 0.364 r_ta, nothing beyond; amount not renormalised (density continuity + GC3's GAM + GC3's edge). | none |
| C4 | INFT: infall slope, counted once to r_ta | the C3 shape (slope -9/4 from R2) out to r_ta, rescaled so that M_c(r_ta) = Mfair (OTA1's total, infall shape instead of the zoom's). | none |

Cited, not graded (arithmetic closure): **C0, the exterior reference layout / neighbours' share (two-halo)**. The XJ1-type exterior (reference layout outside the settled radius) adds only overdensity to DeltaSigma; its cluster analogue is the two-halo / neighbour term, sized by DR6 and RT20 at -0.006 to -0.045 dex at 2.06-3 Mpc against the +0.24 needed. It cannot change the row alone and is not re-run.

## Grading (the record's lines, unchanged)
Driver `shp20_grade.py` = OTA1's driver (ZN4's grader text with M3A1's patches, ZN4's ng 80 shapes, gas +0.005 GS4) with this lane's wrapper `shp20_rules.py`. Jobs: BASE, C1-C4 at f* 0.034 and 0.0615; MUTATE of C1-C4 at f* 0.034. All 15 keys, cells h 0.672 / 0.686; canonical and alt footings side by side, never pooled. A key passes when |Z| <= 2 in both h cells at that f* (ZN4's line); Z with the grader's stat-only s. X-COP passes when |mean| <= 0.05 and rms <= 0.10.

Words per candidate per footing:
- **ROW 20 SHAPE FIX (candidate, NOT ADOPTED)**: G-OUT-M3 |Z| <= 2 in all four cells AND no key breaks (a key, X-COP included, that passes at an f* in BASE and fails at that f* under the candidate) at either f*.
- **REACHES, BREAKS [keys]**: G-OUT-M3 |Z| <= 2 in all four cells, but some key breaks.
- **STILL FAILS** (reach = (Z_base - Z) / (Z_base - 2) reported per cell); [CELL-DEPENDENT] if some cells pass.
- **NO VERDICT** if a check below fails.
Lane closure word: if no candidate earns ROW 20 SHAPE FIX on both footings: **NO SHAPE CHANGE CONSISTENT WITH MID EXISTS AMONG THE RECORD'S PRINCIPLES TRIED HERE** (scope: C1-C4).

## Checks (failure = NO VERDICT for that candidate)
- KA1: BASE reproduces G-OUT-M3 +4.408 / +4.074 (f* 0.034) and +4.130 / +3.809 (f* 0.0615), canonical, to 0.01; X-COP +0.013, 0.075 / +0.005, 0.074 to 0.001. (BASE at 0.034 already run with the diagnosis: reproduced.)
- K1: under every candidate, M_c at r <= R2 equals the record's to 1e-12 relative (k_in), and for C1, C2, C4 M_c(endpoint) / Mfair = 1 to 1e-6.
- K2: groups Z and SPARC unchanged, |d| <= 1e-12.
- MUTATE (bite): the candidate's excess over the record beyond R2 applied with the opposite sign (mass kept monotone and >= M_c(R2)); G-OUT-M3 must move the opposite way from the candidate in every cell at f* 0.034, canonical, by at least half the candidate's |dZ| or 0.10, whichever is smaller. Otherwise NO VERDICT for that candidate.

## Expectation on record (before any candidate number)
C1 moves G-OUT-M3 most (shell mass near doubles, like OTA1-TW2) but raises MID-T3 / T2 through the near-shell term at bin 5: REACHES, BREAKS or STILL FAILS near the line. C2 overshoots the 1.4-2.9 Mpc shell and breaks MID. C3 changes little (the zoom's slope near R2 is already about -2.5). C4 lands between OTA1 and C1. Most likely lane word: no shape change consistent with MID.

## AMENDMENT A1 (lead's instruction, written while the KiDS jobs were running and BEFORE any candidate number was read)
New key, **HSC (OCS1's independent profiles)**: every candidate is also graded on OCS1's HSC-Y3 stacks (D1 ACT x HSC z 0.32 / 0.57 / 0.88; D2 Planck x HSC), with OCS1's frozen chain (`ocs1_formb.py` imported read-only, its cold-mass function wrapped by this lane's `shp20_rules.py`; OCS1's band statistics, data conversion, masses and samples copied verbatim into `shp20_hsc.py`; f_gas 0.120 central, bracket 0.100 / 0.145 reported; f* 0.034 and 0.0615). OCS1's own numbers for the record (ZN4) are known to me: anchored residual (outer 1.9-3.3 Mpc minus 0.5-1.4 Mpc) +0.05 / -0.01 / -0.12 (D1), -0.05 (D2); the HSC profiles fall as form B does.
- Per dataset with power (OCS1's line: sigma_L of the outer band <= 0.12 dex): Z_anch = anchored / sigma_L(outer). **HSC SHAPE BREAKS** if |Z_anch| > 2 at either f* (f_gas 0.120) on any dataset where the record has |Z_anch| <= 2. Also reported: OCS1's level word (L_out) per dataset and D1 combined; a level word that goes from PASSES to not-PASSES is listed as an HSC level break.
- D2 is NO VERDICT in OCS1 (its K3 fails); it is graded and reported, but an HSC break on D2 alone is tagged [D2, K3-fails] and does not by itself block the label.
- Updated label: **ROW 20 SHAPE FIX (candidate, NOT ADOPTED)** now also requires no HSC SHAPE BREAK (D1). A candidate that fixes KiDS and breaks HSC is **KIDS ONLY, BREAKS HSC**: not a closure.
- HSC MUTATE: OCS1's own predictor unwrapped must reproduce OCS1's stored ZN4 numbers (KA-H: L_out and anchored for each dataset, f* 0.034, f_gas 0.120, to 0.002 dex).
