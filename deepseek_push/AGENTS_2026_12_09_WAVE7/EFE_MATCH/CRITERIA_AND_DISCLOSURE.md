# EFE_MATCH: criteria, and what was seen before they were written

Written 2026-12-09 in `deepseek_push/AGENTS_2026_12_09_WAVE7/EFE_MATCH/`. TEST lane: it adopts
nothing, fits nothing, changes no gate word. kappa = 1/2 and 5.41 remain FITTED. Footings
canonical a0 = 9.360324825027975e-11 / alt 1.1312035414413022e-10 m s^-2 are computed separately
and never pooled. No network; every input is a committed file read read-only.

## The definitions (fixed before the final run)

| symbol | definition |
|---|---|
| `y` | log10(g_bar/a0) at each chain's committed measurement radius: 105 at R_out = 3 R_HI; SPARC at the outer 3 tabulated radii; dwarfs at r_1/2 = (4/3) R_h; WB at the 20 kAU separation |
| `Delta` | log10(g_obs) - log10(g_bar nu(g_bar/a0)), nu(y) = 0.5 + sqrt(0.25 + 1/y). 0 = the law, -log10(nu) = Newton, > 0 = more than the law |
| `x_e` | g_ext/a0. Per object where on record (X1's host-field column for the dwarfs; the 2M++/MCXC e_N for SPARC); the committed EFR1 field assignment 0.01-0.02 a0 where not |
| `depth` | log10(g_bar r_meas) [m^2 s^-2] |
| `q` | g_bar/g_ext (the wave-6/7 self-gravity ratio) |
| `S_need` | (10^Delta nu - 1)/(nu - 1): the boost fraction the row demands (0 Newton, 1 the law, > 1 more than the law) |

Environment is taken from the committed classification (`host` = mw / m31 / field in the LVD and
X1's classes), never from a density field.

## The kill conditions (declared)

* **K1.** The screening explanation dies unless a class separation **survives the matched bins**:
  some bin in `y` with >= 3 field and >= 3 pressure-supported satellite rows, a median difference
  >= **0.30 dex** (less than half the MW ultra-faint class's own IQR of 0.65 dex), and a bootstrap
  95 % interval excluding 0.
* **K2.** The separation tracks g_ext if r(Delta, log x_e | y) >= **+0.30** with a 95 % interval
  excluding 0, on both footings.
* **K3.** It tracks depth if r(Delta, depth | y) <= **-0.30** with a 95 % interval excluding 0.
* The word is K1 (dies) / K2 (EFE) / K3 (structural) / otherwise observational.
* Two further contrasts are reported but are not the K1 test: the 105-vs-SPARC contrast (same
  environment, different object class) and the WB-vs-SPARC contrast (matched `y`, x_e 2.1 vs 0.003).
  Both are reported in §8 of the run.

## Disclosure: this lane is NOT blind

The following were on record and read before this file: G10C_BIAS's 105 = -0.647 / -0.686 and its
SPARC subsample medians; G10C_KEY's S_need = 0.092 for the 105 and its nu-quartile table; X1's
per-system CSV with `Delta[iso AQUAL L*0]`, `y_plummer` and `x_e_mid`; DWF1's class medians
(MW ultra-faint +0.632, bright M31 +0.267, LG field +0.053) and its disclosure of the x_e medians
(UF 0.1514, bright M31 0.0787, LG field 0.0107); G232's 2M++ residual correlation (-0.194, p 0.26,
N 35) and its amplitude caveat; EXTFIELD's "field galaxies are assigned 0.01-0.02 a0"; ALT1's
"SPARC g_ext: no per-galaxy field is on record"; G2_FIRST's committed S_need at the binary
(0.48-0.96 against the full-law template).

In addition, a scratch probe run before this file was written had already printed: the class
medians on my own chains; the overlap ranges in `y`; the matched-bin cells at 0.5 dex; and the
partial correlations of Delta with x_e and with depth. **The 0.30 dex size bar and the +0.30 /
-0.30 partial-correlation bars were therefore set after those numbers were seen.** They are
declared here rather than presented as a pre-registration.

What was NOT seen before the criteria: the WB's Delta under the record's own DR4 normalisation
(the projection-diluted comparison against the full-law template, giving -0.013 [-0.068,-0.006]
and S_need 0.89); the q-overlap table between the 105 and the isolated dwarfs; the
WB-vs-SPARC matched contrast (±0.02, footing-dependent); the `fixed g_obs` partials; the
alt-footing contrasts; any MUTATE number.

## What the criteria do not test

* No new fit of any screen. The band-pass in §7 is evaluated at the wave-7 brief's own
  (q1, q2, n) = (0.16, 4, 8); it is not fitted here.
* The satellite `Delta` uses the algebraic law's `nu`, not X1's exact AQUAL solve. The two agree
  to 0.053 dex maximum and 0.006 dex median over 152 rows (KA3), so the class medians are the
  record's own numbers to that accuracy.
* The 105 rows carry a W50-derived speed at 3 R_HI, the dwarfs a Wolf-estimator dispersion at
  r_1/2, and SPARC a rotation-curve decomposition at its outer three radii. The comparison is
  therefore between classes that are not the same dynamical laboratory; that is the third branch
  of the addendum and not something this lane can repair.
