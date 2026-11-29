# LTH1 RESULT: dwarf inner overprediction, general or specific?

2026-11-19. TEST lane. Criteria frozen first (FROZEN_CRITERIA.md, sha256 4e90a89f…, not committed by this lane).
Adopts nothing. Relabels no row. kappa = 1/2 FITTED; not theory closed. Script `lth1.py` (sha256 a6bbe09c…),
output `lth1.out`, `lth1_results.json`; mutation twin `lth1_mut.out` (kernel = 1: every model collapses onto Newton).
Known answers KA1 to KA6 pass.

## Words

| sample / footing | median Delta_in [95%] (dex) | median (in - out) [95%] | frac Delta_in < -0.1 | word |
|---|---|---|---|---|
| SPARC (48 dwarfs, 43 with inner points) canonical | -0.045 [-0.107, -0.010] | -0.037 [-0.065, +0.002] | 0.37 | **NO VERDICT, FRAGILE** (Y_d 0.7 -> GENERAL) |
| SPARC alt | -0.063 [-0.124, -0.029] | -0.037 [-0.065, +0.003] | 0.37 | **NO VERDICT, FRAGILE** (Y_d 0.7 -> GENERAL) |
| LITTLE THINGS (20; authors' M/L) canonical | -0.007 [-0.090, +0.039] | -0.010 | 0.26 | **NO VERDICT, FRAGILE** (D -10% -> SPECIFIC) |
| LITTLE THINGS alt | -0.025 [-0.109, +0.019] | -0.010 | 0.37 | **NO VERDICT** (robust) |
| constant-a0 MOND twin (1.2e-10), SPARC | -0.069 [-0.130, -0.035] | -0.037 | 0.40 | NO VERDICT |
| Newton twin, SPARC | +0.255 [+0.195, +0.288] | | 0.02 | (law misses the other way by 0.25 dex) |

Radial shape, SPARC canonical (median of galaxy medians): -0.10 (R < 0.5 R_d), -0.07, -0.04, -0.03, -0.03, +0.01
(R > 5 R_d). A mild inner deficit of about 0.1 dex (25 per cent in V) at the very centre, falling to zero outside;
the MOND twin and the published RAR function show the same gradient 0.02 dex lower. In g_bar/a0 bins there is no trend
(-0.03 to +0.03). The UGCA 320 / FRD1 size of miss (0.3 dex inside 2 R_d) is a tail: in SPARC 4 of 43 galaxies
(CamB -0.50, UGC 7577 -0.33, NGC 4068 -0.28, D631-7 -0.26); in LITTLE THINGS 2 of 19 (IC 1613 -0.39, CVn I dwA -0.37).

## Resolution

- SPARC split by radial sampling / R_d: high-res -0.035, low-res -0.055; difference +0.021 [-0.096, +0.079]:
  **NO RESOLVED DIFFERENCE**; rank correlation -0.05.
- Same galaxy, LITTLE THINGS (VLA B+C+D, higher resolution) minus SPARC: Delta_in median +0.10 dex over 6 pairs, i.e.
  LESS overprediction at higher resolution (confounded: LT baryons use the authors' stellar M/L, not 0.5).
- Within LITTLE THINGS, curves spanning few beams: -0.075; many beams: +0.001 (the reverse of a resolution origin).
- One object the other way: UGCA 320 MeerKAT Delta_in -0.33 against SPARC DDO 161 -0.19 (different baryon models).

## Reading

A modest inner deficit (~0.05 dex in the median, ~0.1 dex at R < 0.5 R_d) is present in SPARC dwarfs and is shared by
constant-a0 MOND and the RAR function, so it is not specific to form B's a0; it is within the stellar M/L and distance
systematics (FRAGILE), and it does not grow with resolution. The factor-of-two inner misses (UGCA 320, IC 1613,
CVn I dwA, CamB) are a 10 per cent tail, not the population.
