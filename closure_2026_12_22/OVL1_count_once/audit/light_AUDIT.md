# Independent audit: OVL1, light in the cosmic web

2026-12-22. Own code: `light_solver.py`, `light_shear.py`, `light_kind.py`, `light_round.py`, `light_misc.py`, `light_least.py` (outputs beside them). Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED.
The word EXCLUDED for the first equation stands, on both footings. Nothing found reverses a word. The runs L1 to L3 are sound as an estimate but are described too strongly.

| claim | audit | lane | verdict |
|---|---|---|---|
| source 4 pi G rho_m a^2 delta / a, per unit contrast, z 0.3, canonical | 1.25594e-3 per Mpc (SI, from scratch) | 1.25594e-3 | CONFIRMED |
| R, first, canonical, web 11, z 0.3, both 64^3, k 0.08-0.12 / 0.16-0.25 / 0.4-0.6 / 0.85-1.2 | 1.419 / 2.507 / 3.788 / 2.939 (quasi-Newton, corner width to 0.003 rms; still falling slightly) | 1.419 / 2.505 / 3.781 / 2.936 | CONFIRMED, 0.3 per cent; audit's energy is lower by 2e-4 of itself |
| grid-limit planes cured | they hold 0.36 per cent of the variance; zero in every source, left out of `shells`, `true_power`, `web`; `T()` weighs with the source, so they drop out | same | CONFIRMED (read in all three files, and the audit's solver drops them entirely) |
| m^2 at the background's K in the web | local K changes the range term's force by less than 0.1 per cent (n 8 at z 0.3 and 0; n 4 at z 0.3) | not stated | CONFIRMED harmless |
| long waves as one fixed uniform pull | without it the response at k 0.1 to 1 rises 1 to 5 per cent | - | harmless |
| xi+-, R = 1 and R first; bins 2-5, 4-6, 1-1 (own CAMB, distances, Limber, transform) | within 0.3 per cent (xi- first bin 0.9) in 8 of 9 angular bins; alignment sign and size the same | - | CONFIRMED |
| the same, xi+ at 172 to 300 arcmin | 4 per cent lower (R = 1), 10 to 12 lower (R first) | - | WRONG, harmless: d +169.9 instead of +169.7 |
| fit: d canonical, amplitude tied / free | +169.7 / +42.2, lane's code rerun | +169.7 / +42.2 | CONFIRMED |
| why chi^2 rises | both: of 169.7 the amplitude prior itself is 110.1, the data 59.7; with the amplitude free the shape in k and z still costs 42 (sigma8 then 0.56) | - | see note 1 |
| Planck, first | +6.10 / +7.42 per cent | +6.07 / +7.39 | CONFIRMED, far better than a third of the line |
| Planck, L1 canonical / alt | +22.6 / +34.7; only +8.6 / +12.9 with R = 1 below k 0.055 | +22.7 / +34.7 | number CONFIRMED; two thirds of it is extrapolation (error 2) |
| third version, canonical n 4 xi 1.3e6, z 0.2: 1e11 Msun at 0.5 Mpc; 1e10 at 0.2, 0.5 | 0.901; 0.915, 0.438 (boundary-value Newton solver) | 0.901; 0.92, 0.44 | CONFIRMED |
| alt n 4 xi 7e5, 1e11 at 0.5 Mpc | 0.904 | 0.904 | CONFIRMED |
| M = c/(1 - f), and b < c/5.41 required | consistent; Newton's pull of the mix at the same cold pull | same | CONFIRMED |
| L0 as a floor for the solved run without range term | L0 / solved power 0.73 to 0.96, always below 1 | "check" | CONFIRMED in this one case |
| shear of r4, r6, s4, t4, x runs; alt web solved by own solver | - | - | NOT CHECKED |

## Can the first equation escape? (d against Newton's web with the same freedom; tied / free amplitude)

| variation | canonical | alt |
|---|---|---|
| R = 1 above k 0.5 | +277 / +181 | +366 / +220 |
| R = 1 above k 0.3 | +166 / +134 | +218 / +171 |
| R = 1 below k 0.5 | +189 / +102 | +260 / +134 |
| R only below z 0.3 | +147 / +62 | +191 / +77 |
| R only below z 0.2 | +115 / +65 | +152 / +84 |
| feedback of any strength (up to 90 per cent of power removed beyond a free k of 0.3 to 10; the tied fit sits at 0.3) | +125 / +49 | +153 / +56 |
| the same with a free tilt of the spectrum (free amplitude only) | +43 | +51 |
| a quarter of the extra (R - 1) | +20 / +4.0 | +31 / +6.7 |
| a tenth of the extra | +1.9 / -1.1 | +3.4 / -0.8 |

No honest variation saves it. The held value above k 2, the 1 Mpc mesh and feedback do not make the word. To be content the shear needs R - 1 cut to roughly an eighth (interpolated). Not varied: Omega_m and h.

## The general runs L1 to L3 and Lean

- `same_cold`, `light_in_mix`, `fork_total` say: if both places minimise the same local energy H(y, u, w) with sources N, P, and share N - P, then the total pull, projected on the added ordinary pull, is at least as large where there is more ordinary matter. H is arbitrary, also not convex. The hypotheses are not vacuous: the lane's own U has a minimiser at every source.
- They do not cover: a range term, any time dependence, further sources, the size of the pull across that direction, or the power spectrum. In a real web N and P are fluxes, equal to Newton's pulls only up to a curl. So R of L1 to L3 is an estimate, not a theorem.
- With R = 1 outside the box (k < 0.055) and above z 1.1, L1 still gives +106 / +79 (canonical), +177 / +125 (alt); L3 canonical +173 / +123. With half the extra on top, L1 canonical +35 / +26. EXCLUDED stands within the estimate.

## Errors and overstatements

1. **Reading of d.** Two thirds of the first equation's d (110 of 170) is the price of the amplitude prior. The word does not hang on it (free: +42 / +51), but "raw shear excludes it by 170" would be wrong; quote the free value beside it.
2. **`ovl1_light.py`, `Rtab`, line 72:** for L and K runs R below the box is held flat at its value at k 0.06. For L1 that supplies about 14 of the 22.7 per cent in Planck and 44 of 151 in d. No word changes. Say so, or quote both.
3. **`ovl1_web.py`, `demand`, lines 48 to 54:** c is the pull of the galaxy's own halo alone. L1 demands the law at M 0.005 to 0.037 a0 and L3 down to 0.0002, but the web's own rms pull is 0.012 to 0.020 a0. The strongest demands therefore hold only for a galaxy more isolated than the typical place. "The least any local theory must do" is true only if the bare rule is demanded round truly isolated galaxies. K100 (M from 0.016, near the typical pull) is the fairer low bar, and there the case is weak: canonical +24 tied, +10 free as the lane has it, +18 and +6.5 with R = 1 below k 0.055. Below the 9 line, so EXCLUDED does not hold there. K75 is allowed on canonical (+2.2 / -1.3).
4. **`ovl1_light.py`, `grade`, lines 108 to 109, robust test `cov`:** the scale is max(median ratio, 1)^2 taken at the best fit, where the amplitude has been dragged down (median 0.76 / 0.71). So it is 1, and `cov` repeats d for the first equation. One of its six robust values is empty. Word unchanged.
5. **`ovl1_light.py`, `hank`, line 38:** 9000 logarithmic steps to l = 1e5 are too coarse for the last angular bin (a step reaches a full turn of the Bessel function). Aliasing: xi+ 3.7 per cent too high (R = 1), 11 per cent (R first), at most 0.25 errors on a point. d moves by 0.2.
6. **`ovl1_light.py`, `model`, line 48, GI times sqrt(R)** takes light and matter as fully correlated. The solved web gives a cross response about 4 per cent (k 0.5) to 10 per cent (k 1) smaller. The table's own `T` should be used. Small, because the alignment amplitude is free and without alignment d is +191.
7. **K2** (`ovl1_light.py`, line 97) passes at its edge: 0.85 at k 0.2 and k 2 against a line of 0.85. R is a ratio, so little hangs on it.
8. **FROZEN_CRITERIA_LIGHT.md section 1, line 16**, "No choice of the energy avoids it": true along the added pull for one local, time-independent energy; not proved for the power of the pull in the web.
