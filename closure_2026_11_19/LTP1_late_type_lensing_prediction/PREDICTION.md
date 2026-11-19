# LTP1: a sealed prediction for the weak-lensing level of isolated late-type galaxies (2026-11-19)

**Frozen on 2026-11-19, before any lensing data other than KiDS DR4 bright have been stacked with this pipeline.** The
prediction is the law's own number. It has no free constant: kappa = 1/2 is FITTED (to rotation curves, long before this
file), and nothing here is fitted to lensing. Adopts nothing, relabels nothing. Footings are graded separately and never
pooled. Not theory closed. Nothing here says the data favour the framework.

## 1. The prediction

For isolated, host-free, late-type galaxies, the stacked lensing signal g_obs = 4 G DeltaSigma, binned in the baryonic
acceleration g_bar and divided by the law's projected prediction for the same lenses, has amplitude

> **A = 1.00 on each footing** (canonical a0 = 9.3603e-11 m/s^2; alt a0 = 1.1312e-10 m/s^2),

where the law is g^2 / (a0 + g) = G M_b / r^2 around a point baryonic mass M_b, its enclosed dynamical mass g r^2 / G is
projected to DeltaSigma exactly (as in `evidence/ilc1.py`, `law_profile`), and A is the one-parameter amplitude of the
stack against that model with the full jackknife covariance.

**Calibration window.** A is read against the window [10^-0.05, 10^+0.05] = [0.891, 1.122] (the record's KiDS line,
0.05 dex both ways), which covers the stellar-mass calibration: in the deep regime the law's signal scales as sqrt(M_b),
so 0.1 dex in mass is 0.05 dex in A.

## 2. Exactly what is computed (frozen)

- **Lenses.** r < 20, 0.1 < z < 0.5, log M* < 11.0, the record's isolation (no galaxy with larger M* within 3 Mpc projected
  and |Delta chi| < 10 Mpc), and host-free (no galaxy at least 0.3 dex more massive within the lens's own outermost
  measured radius R_h = min(3 Mpc, sqrt(G M_b / 1e-15 m/s^2)) and |Delta chi| < 230 Mpc), as in KO1 / ILC1.
- **Late type.** Rest-frame u - r <= 2.0 (the record's KiDS split; early type is u - r > 2.0).
- **Masses.** M* is anchored to KiDS DR4 bright LePhare MASS_MED + 0.15 dex. M_b = M* (1 + 10^(-0.69 log M* + 6.63)).
  A survey with other stellar masses is put on this anchor by the median offset to KiDS-bright (or GAMA) in the overlap,
  measured before any shear is read and stated with the result.
- **Bins.** The 15 g_bar bins with edges from 1e-15 to 5e-12 m/s^2 of `cfg110_perlens.npz`; each lens's radii from its
  own M_b, pairs within 3 Mpc physical; sources behind the lens by at least 0.2 in redshift.
- **Primary statistic: bins 1-14.** Bin 0 (the lowest g_bar bin) is excluded by rule, now: an isolation veto carves a
  tapered hole that biases the outermost bin low (record lesson from KO1, `feedback_kids_stack_pitfalls`), and on KiDS DR4
  that bin sits far below every model (section 4). All-bin and bins 4-14 values are reported beside, without weight.
- **Edge check (required).** Repeat with the host veto radius widened to 1.3 and 1.6 R_h; a primary A that moves by
  more than its error between these is reported as EDGE-LIMITED and gets no verdict.
- **Errors.** Delete-one-patch jackknife (at least 50 sky patches), Hartlap-corrected inverse covariance.

## 3. Verdicts (per footing)

| condition | verdict |
|---|---|
| A - 2 sigma > 1.122 or A + 2 sigma < 0.891 (any sigma) | **LAW FAILS** |
| sigma > 0.06 and not failing | NO POWER (reported, no verdict) |
| sigma <= 0.06 and [A - 2 sigma, A + 2 sigma] meets [0.891, 1.122] | **LAW HOLDS** |
| LAW HOLDS and the LCDM reference amplitude A_LCDM (below) has A_LCDM - 2 sigma > 1.122 or A_LCDM + 2 sigma < 0.891 | **DISTINCTIVE HIT** |

**LCDM reference** (same lenses, same cells, same statistic): baryons as a point mass plus an NFW halo with M200c from
Moster et al. 2013 at the lens redshift, concentration Dutton & Maccio 2014, plus the linear two-halo term with Tinker 2010
bias (`evidence/ilc1.py`, variant "Moster13, shift 0, two-halo on"). A_LCDM is the data's amplitude against that model.

## 4. What KiDS DR4 already shows (a post-diction, not a test of this prediction)

Host-free late types, 10,282 lenses (`evidence/ltp1_bins.out`, `evidence/ilc1_extra.out`):

| statistic | canonical law A | alt law A | LCDM reference A (Moster13, two-halo on) |
|---|---|---|---|
| bins 1-14 (primary) | 1.270 +- 0.207 (+1.3 sigma from 1) | 1.161 +- 0.189 (+0.9 sigma) | 0.67 |
| all 15 bins | 1.019 +- 0.197 | 0.931 +- 0.180 | 0.58 |
| bins 4-14 | 1.344 +- 0.206 | 1.229 +- 0.188 | 0.67 |

- The late-type level is consistent with the law on both footings, with no power (sigma about 0.2 against the 0.06 line).
- The all-bin value near 1.0 is carried by bin 0, the edge-biased bin (law chi2 24.4 with it, 12.5 without, 14 / 13 dof).
  An earlier reading in this session's chat ("the law hits the late types with no free factor, A = 1.02") leaned on that
  bin and overstated the result.
- Early types are not predicted here: on every bin range the law needs 1.6-1.8 times the signal (10-12 sigma; ILC1), and
  hot gas within eROSITA's limits cannot supply it without spoiling the shape (HGE1, `evidence/HGE1_RESULT.md`).

## 5. Power, and which data can test it

sigma = 0.06 needs about (0.207 / 0.06)^2 = 12 times KiDS DR4's late-type host-free weight. Candidates: KiDS-Legacy
(DR5) bright galaxies with the full shear catalogue, DES Y6, HSC-SSP, Euclid DR1 and later, Rubin. KiDS DR4 bright is
excluded (used). Any dataset counts only if this pipeline has not been run on it before this file's commit.

## 6. What this prediction does not claim

- It is not evidence yet: KiDS DR4 gives no power.
- An LCDM model with a colour-dependent stellar-to-halo relation (blue galaxies in lighter halos) may also predict a level
  near the law's; a DISTINCTIVE HIT is graded against the stated reference only.
- The law here is the unscaled law around the lens's own baryons, out to 3 Mpc; neighbours of equal or lower mass are not
  removed (KO1's stated loophole).

## 7. Provenance

The evidence folder holds the ILC1 head-to-head (law against LCDM, all lenses and by type; criteria sha256
7206862250b47e4e..., amendments A1 and A2) and the HGE1 hot-gas check (criteria sha256 9638aaf28465f42c...), both run on
2026-11-19 in a scratch folder and copied here the same day. Re-run from this folder they reproduce `ilc1.out`,
`ilc1_extra.out` and `hge1.out` byte for byte (the scratch copies are in `evidence/scratch_outputs/`). `hostfree.npz` is
regenerated by `hostscan.py` (seconds; the staged KiDS files are git-ignored). The Lean certificate `LTP1.lean` checks
the algebra the prediction uses (law root, enclosed-mass ratio, isothermal DeltaSigma, the sqrt(M) scaling, the
amplitude estimator's minimum and the verdict logic), not any number or physics.

kappa = 1/2 FITTED; not theory closed.
