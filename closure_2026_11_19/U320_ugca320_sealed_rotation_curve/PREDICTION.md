# U320: sealed baryons-only rotation curve of UGCA 320 (= DDO 161), then grade

2026-11-19. TEST lane. Adopts nothing. Relabels no row. kappa = 1/2 FITTED; not theory closed.

Target: Yuan et al., arXiv 2611.15528 (MeerKAT MHONGOOSE HI + MUSE H-alpha; curve to about 11.4 kpc).

## What was read before sealing (disclosed)

- LIT3's NOTE line on this paper, which already quotes the cored fit (r_c = 7.62 kpc, V_inf 117 km/s) and that
  "the ISO fit implies about 65-70 km/s at 9-11 kpc". So this seal is **not blind**: the rough outer level was seen.
- From the paper's LaTeX source (`_external_data/u320/src/main.tex`), ONLY: Table 1 (distance, log M*, log M_HI,
  inclination 74 +- 4 deg), Sect. 2.1 / 2.3 (cubes, IRAC), Sect. 3.1.2 asymmetric-drift method (3DBarolo applies it to
  the HI; the authors apply it to H-alpha), Sect. 3.1.3 / 3.1.4 (gas and stellar mass models), the gas surface density
  figure (`combined_gas_massdens.pdf`), the distance reference's title, and grep hits for environment words.
- NOT read: the rotation-curve figure (Fig. 9, `fiducial_all_fit_residual_na_less_Ha.pdf`), Table 5 (halo fits), the
  results section, the SPARC DDO 161 rotmod file (it exists in the repo and is already in the record's SPARC sample).

## Baryon inputs (frozen)

| input | value | source |
|---|---|---|
| distance | 6.03 (-0.21 / +0.29) Mpc | TRGB, Karachentsev+2017 (paper Table 1) |
| gas | the paper's composite Sigma_gas(R), 44 points 0.12 to 11.70 kpc (HI x 1.36, deprojected), x 1.33 / 1.36 | read from the figure's VECTOR paths (`extract_gas_profile.py`; tick calibration residual 0.000 pt; no pixel reading) |
| gas past 11.70 kpc | zero (central); exponential tail of the last 8 points (variant) | frozen |
| stars | Sersic n = 0.62, R_e = 2.02 kpc, log M* = 8.31 at Upsilon_3.6 = 0.5 | paper Sect. 3.1.4 |
| Upsilon_3.6 bracket | 0.2 / 0.5 / 0.8 | independent prior: SPARC's 0.5 (Lelli+2016; McGaugh & Schombert 2014) +- ~0.2 dex; the low end allows for a very blue young population (V-I ~ 0.1, 2509.20359) |
| disc thickness | exponential h = 0.3 kpc (FRD1); 0.1 / 0.5 reported | FRD1 |
| helium | 1.33 (record); 1.36 (paper) reported | FRD1 |
| inclination | 74 +- 4 deg | paper Table 1 |

Known-answer check KA5: the profile integrates to 1.41e9 Msun at the paper's 1.36, which is 1.138 x (1.36 x 10^8.96).
The 14 per cent excess (inner edge-on deprojection or the extended low-column gas in the low-resolution cubes) is
carried as the FRAGILE variant "gas scaled to M_HI" (moves V by about -3 per cent).

## Law and external field (frozen)

- Law: FRD1's code copied (PD1's glaw, nu(y) = 1/2 + sqrt(1/4 + 1/y)), a0 canonical 9.3603e-11, alt 1.1312e-10 m/s^2;
  disc force by FRD1's ring-potential code (KA1 vs Freeman 0.6 per cent).
- RCF1's kernel (nu = 1 / (1 - exp(-sqrt(y))), external-field form nu((g_N + e_N a0)/a0) g_N) is a reported variant
  and a FRAGILE item; it moves V by 0.1 km/s.
- External field: FRD1's frozen bracket e_act = 0 / 0.01 / 0.05 a0 in the owner's actual-field reading
  (nu(e_N) e_N = e_act), EFC1's angle average. Environment: NOT the Antennae / NGC 4038 group (that is at about 22 Mpc,
  RA 12h). UGCA 320 is the main galaxy of an isolated dwarf group with UGCA 319 (TRGB 5.75 Mpc; tidal interaction
  reported in 2509.20359 and 2603.25386), nearest larger neighbour NGC 5068 (5.16 Mpc). SI estimates (masses and
  separations PROVISIONAL): UGCA 319 (<= 2e8 Msun at ~30 kpc projected) gives e_N <= 3.3e-4 a0, actual about 0.018 a0;
  NGC 5068 (~1e10 Msun at ~1 Mpc) gives actual about 0.004 a0. Both lie inside the bracket. With the internal field at
  0.02-0.06 a0 (Newtonian), the field moves V by < 0.1 per cent in the actual reading (0.3 to 1.4 per cent at
  e = 0.01 read as a Newtonian source).

## Sealed prediction (central; `prediction_table.csv`, full bracket there)

| R kpc | g_N / a0 | law canonical [bracket] | law alt [bracket] | Newton |
|---|---|---|---|---|
| 1 | 0.067 | 29.2 [26.7, 32.4] | 30.5 [27.8, 33.7] | 14.0 |
| 2 | 0.104 | 46.7 [42.2, 51.1] | 48.6 [44.0, 53.2] | 24.5 |
| 4 | 0.076 | 60.4 [55.9, 65.1] | 62.9 [58.3, 67.8] | 29.5 |
| 6 | 0.054 | 67.3 [64.1, 71.0] | 70.2 [66.9, 74.1] | 30.6 |
| 8 | 0.044 | 73.5 [70.8, 76.7] | 76.7 [73.8, 80.0] | 32.0 |
| 10 | 0.027 | 71.6 [68.8, 74.7] | 74.8 [71.9, 78.0] | 27.8 |
| 11 | 0.026 | 74.3 [71.7, 77.3] | 77.7 [74.9, 80.8] | 28.6 |

Outer mean (5-12 kpc grid): canonical 71.4, alt 74.5, Newton 30.0 km/s; law / Newton 2.38 / 2.49. Deep point-mass
(G M_b a0)^(1/4) with M_b = 1.58e9: 66.6 / 69.8 km/s. Power against Newton: ln(2.4) = 0.87 against a grading sigma of
about 0.07, so about 12 sigma.

## Grading rule (frozen; implemented in `u320_grade.py`, hash in SEAL.md)

1. **Data.** The paper's circular speed (asymmetric-drift corrected: 3DBarolo for HI, the authors' correction for
   H-alpha) as plotted in Fig. 9, all observed points, at the paper's fiducial geometry. A published table replaces
   the figure if one exists. If read from the figure: from its vector paths if it is a vector figure, else pixel reads
   with the read error stated. Each point's error is the plotted bar, with a 0.5 km/s read floor in quadrature.
2. **Per point.** r_i = ln(V_obs / V_pred,central); sigma_i^2 = (err_i / V_obs)^2 + (cot i x sigma_i)^2 + sigma_pred,i^2,
   sigma_pred = half the ln-span of the frozen bracket (Upsilon x e_act x D +- 1 sigma) at that radius; floor 0.05.
   Reported, with the slope of r_i against R in the window (shape).
3. **Outer statistic (the word).** Window R >= 5 kpc to the last point (needs >= 3 points). Q = mean V_obs / mean
   V_pred; sigma_lnQ^2 = (cot i x sigma_i)^2 + (mean error / mean V_obs)^2 (no 1/sqrt(n): beam-correlated points) +
   sigma_pred^2 (half ln-span of the window-mean bracket); floor 0.05; z = ln Q / sigma_lnQ.
4. **Words, per footing.** PASSES if |z| <= 2; STILL FAILS LOW if z < -3; STILL FAILS HIGH if z > +3; NO VERDICT
   otherwise. PASSES is downgraded to NO VERDICT if more than a third of the window points lie beyond 3 sigma on the
   same side (shape), or if the Newton twin (same rule, bracket Upsilon x D) also PASSES (no power).
5. **FRAGILE.** The word is recomputed with: i -4 deg and +4 deg (V_obs x sin 74 / sin i'), Upsilon 0.2 and 0.8,
   e_act 0 and 0.05, helium 1.36, D -1 sigma and +1 sigma, h 0.1 and 0.5, gas tail extrapolated, gas scaled to
   1.36 x M_HI, RCF1 kernel. Any change of the word's head appends "FRAGILE (list)".
6. **Reported only.** SPARC DDO 161 (VLA), radii rescaled to 6.03 Mpc, graded by the same rule; it is already in the
   record's SPARC sample, so it is not new evidence and does not set the word.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
