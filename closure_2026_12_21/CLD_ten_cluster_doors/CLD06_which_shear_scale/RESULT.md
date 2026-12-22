# CLD06 result: which shear scale

**Word: UNDECIDED** (the same under all 13 variants). HSC reads above KiDS by +0.029 +- 0.017 dex once every piece is counted once. Against the mean of the three surveys: KiDS -0.012 +- 0.010, HSC +0.017 +- 0.012, DES -0.004 +- 0.015
(line: 0.03 dex at 2 sigma). The data do not say which survey is right. They do say that the gap is smaller than the joint test feared.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only, adopts nothing. Signs: s = lg(shear of a survey / true), dex of lensing signal.

## Why the two published comparisons pair the surveys in opposite ways
They do not, once both are read as shear. In both, KiDS is lowest.
1. **Shared clusters.** The printed DES result (0.117 below KiDS) is not returned by the paper's own plotted points. They give -0.071 as a plain mean and +0.051 +- 0.066 weighted by their errors. Averaging ratios lets one noisy point (-1.6 +- 0.6) pull the
   mean down. As a ratio of sums: **DES - KiDS +0.022 +- 0.036 dex, HSC - KiDS +0.117 +- 0.050 dex** (HSC's printed +0.212 +- 0.082 is returned).
2. **Fitted relations.** The large gap in mass is mostly not shear. The KiDS fit has little scatter (0.40), the DES and HSC fits a lot (0.61, 0.72), and scatter times a steep mass function lowers the mean mass at a given count rate.

Mass in 1e14 M_sun at the same count rate and redshift:

| count rate, z | plain inverse KiDS / DES / HSC | with scatter and mass function | as raw shear |
|---|---|---|---|
| 0.25, 0.20 | 0.98 / 1.85 / 1.86 | 0.87 / 1.47 / 1.25 | 0.91 / 1.42 / 1.31 |
| 0.50, 0.25 | 2.21 / 3.64 / 3.98 | 1.92 / 2.69 / 2.46 | 2.05 / 2.64 / 2.63 |
| 1.00, 0.30 | 4.43 / 7.00 / 7.71 | 3.72 / 4.64 / 4.30 | 4.06 / 4.63 / 4.66 |

In lensing signal, on the sample our own stacks use: DES - KiDS goes +0.133, +0.087, **+0.059 +- 0.052**; HSC - KiDS goes +0.158, +0.068, **+0.058 +- 0.077**.

## What the gap in our own stacks looks like (+0.067 +- 0.036)
- Radius: +0.15 inside 1 Mpc, +0.05 outside, as members or hidden sources would do, but only 1.3 sigma. The KiDS team injected galaxies and found that cluster galaxies hide 5 to 12 % of the sources at 1 Mpc. Our stacks leave this out. It raises
  the KiDS rows by 0.073 (inner), 0.025 to 0.030 (middle) and 0.006 (outer), each +- half, and cuts the gap to +0.050.
- Redshift: +0.158 +- 0.061 at z 0.1 to 0.2, -0.032 +- 0.045 at 0.2 to 0.4. A source-redshift error would grow with redshift; this does not.
- Sky: KiDS north minus KiDS south is +0.077 +- 0.050, as large as the gap between surveys. Against the northern half, which HSC overlaps, HSC is only +0.025 +- 0.048 above.
- HSC's cosmic-shear redshift shifts add +0.004 (lens z 0.15), +0.008 (0.25), +0.018 (0.4), +0.042 (0.6): too little to matter.
- Same lens galaxies: HSC - KiDS +0.016 +- 0.023 at lens z 0.2 to 0.4. Its error is mostly scatter between source bins, and it cannot see errors that only clusters make.

## For the joint test (`shifts.json`): cen [+0.012, -0.016], tau [0.034, 0.035] in place of 0 and 0.059, plus the KiDS row changes above
These use only pieces that do not reuse the joint test's own stacks. The two errors are 0.85 correlated.

| chi-square for 17 rows (p), h 0.672 / 0.686 | form B | standard cosmology |
|---|---|---|
| before | 22.30 (0.173) / 20.42 (0.253) | 28.15 (0.043) / 26.10 (0.073) |
| new centres and sizes only | 22.97 (0.150) / 21.09 (0.222) | 29.01 (0.034) / 27.04 (0.057) |
| hidden sources only | 18.99 (0.329) / 17.88 (0.396) | 23.12 (0.145) / 22.15 (0.179) |
| both (`shifts.json`) | 19.92 (0.279) / 18.89 (0.335) | 24.39 (0.109) / 23.39 (0.137) |

The scales alone make both models slightly worse. The hidden sources make both better, because the KiDS rows lie below the others. Standard cosmology gains a little more (3.8 / 2.7) than form B (2.4 / 1.5).
The alt footing gives the same to 0.01. With the hidden-source error common to all seven KiDS rows form B has 19.52 / 18.34, standard cosmology 24.09 / 23.24.

## DES row (120 catalogue clusters, 0.71 to 3.05 Mpc; data over prediction, dex, h 0.672 / 0.686; not in shifts.json)
| | light, M500 1.6e14 | heavy, 3.8e14 | errors correlate |
|---|---|---|---|
| form B, DES relation | +0.182 / +0.193 +- 0.033 | +0.048 / +0.060 +- 0.035 | 0.79 |
| form B, KiDS relation | +0.057 / +0.069 +- 0.055 | -0.016 / -0.004 +- 0.042 | 0.69 |
| form B, HSC relation | +0.162 / +0.173 +- 0.078 | +0.047 / +0.059 +- 0.070 | 0.81 |
| standard cosmology, DES relation | +0.125 / +0.135 +- 0.032 | +0.013 / +0.022 +- 0.034 | 0.84 |

With every error form B's light row is over the line (+0.198 +- 0.071, STILL FAILS; +0.210 +- 0.071 at 0.686) and its heavy row PASSES. Standard cosmology gets the same two words. **Adding both rows hurts both models a lot:** p 0.30 to 0.001 for
form B, 0.12 to below 0.001 for standard cosmology. That comes from the step between light and heavy, not from the level. With 0.05 dex of method error (the second route failed by that much) p is 0.24 / 0.30 and 0.12 / 0.14; form B's light row stays over
at 2.3 sigma, standard cosmology's drops to 1.7. So this is a warning about light clusters, not a verdict.

## Checks
Pass: tool unchanged; LSC1's relay returned (+0.0727 +- 0.0367); HSC's printed mean returned; DES paper's 25 printed masses returned (median +0.001, scatter 0.05); relations against direct stacks; scales by grid integral; both mutations bite (reversed
sign turns HSC round; DES amplitude x 2 moves its rows by -0.12, -0.11). **Fail:** DES's printed mean; the recalled three-survey relation (-0.19 dex, not used); HSC source density (bracketed); DES row from a single cell. See DEPARTURES.md.

## What could make this wrong, and what would change it
The same-lens piece carries most of the weight on the gap; without it the gap is +0.055 +- 0.031, still undecided. The correction for hidden sources is large where it is least tested (inside 0.5 Mpc) and drives the better p. Source counts of both
surveys and the relation posteriors are recalled or read off figures. Shared clusters are partly the joint test's own. Needed: the DESI lens-source file (Zenodo 22914838, `lwb_DESI_dr1.tar.gz`, 46.2 MB) and the published KiDS paper's numbers.
