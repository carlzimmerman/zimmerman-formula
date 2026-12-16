# LSI1 frozen criteria: form B's lensing profile around spectroscopically isolated DESI lenses on the KiDS-Legacy shear

Committed alone, before any lens file, script, stack or graded number in this folder. Never edited after the commit; every
change goes in DEPARTURES.md, committed alone before the number it touches.

## 1. Why this lane

G11a's frozen word for form B is FAILS. On the KiDS-Legacy shear around the record's host-free lenses (KLG1, word FAILS,
FRAGILE) every radius group passes except 0.5-1.1 Mpc, where data / model = 1.217 +- 0.090 canonical and 1.209 +- 0.090
alt. Those lenses come from the KiDS DR4 bright sample, isolated with photometric redshifts.

Li, Dawson, Kilbinger, Lin, Luo and Zheng (arXiv:2612.18036, December 2026) report that photometric-redshift isolation
lets neighbours into "isolated" samples and raises the lensing signal at R > 0.3 Mpc; with DESI DR1 spectroscopic
isolation the profile declines from 0.3 to 1 Mpc. Brouwer et al. (2021) found in mocks that photo-z errors raise the
isolated signal by about 30 % at R > 0.3 Mpc. The record's own spectroscopic attempt (KSI1) matched KiDS bright lenses to
DESI and had no power (4,417 lenses < 5,000).

**Question:** around lenses selected from DESI DR1 spectroscopy directly (not from the KiDS bright sample), isolated with
spectroscopic redshifts, does form B's predicted lensing profile match the KiDS-Legacy measurement, in particular at
0.5-1.1 Mpc?

**Scout count, taken before this file from the catalogues alone (no shear read, no model evaluated):** 89,744 DESI DR1
BGS central candidates inside the KiDS DR4 footprint (0.5-degree cells occupied by the KiDS bright sample), of which
50,091 pass the 1-Mpc veto and 25,159 the 2-Mpc veto below (with neighbours restricted to reliable redshifts; the frozen
veto in section 2 also counts assigned-redshift neighbours, so the frozen counts will be lower). The scout script is
archived as `scout_precriteria.py` with its output, unchanged.

## 2. Lenses (frozen)

Catalogue: DESI DR1 BGS group catalogue v1.0 (`_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits`,
sha256 fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b, verified first).

- **Footprint:** 0.5-degree RA/Dec cells occupied by at least one KiDS DR4 bright-sample galaxy.
- **Lens candidates:** IS_SAT false, Z_ASSIGNED_FLAG == 0, 0.05 <= Z <= 0.50, APP_MAG_R <= 18.75 (0.75 mag brighter than
  the BGS Bright limit, so a neighbour of half the lens's stellar mass is inside the survey's depth), LOGMSTAR finite.
- **Neighbours:** every catalogue row whatever its Z_ASSIGNED_FLAG (an assigned redshift counts against isolation; this is
  the conservative side), with LOGMSTAR > LOGMSTAR_lens + log10(0.5) and |c (z_n - z_l) / (1 + z_l)| < 1000 km/s.
- **ISO1 (PRIMARY):** no neighbour within 1 Mpc projected (physical, at the lens's angular-diameter distance; flat
  Omega_m 0.3, H0 70). **ISO2 (secondary, information):** none within 2 Mpc.
- **Completeness guard:** a lens is dropped if fewer than 80 % of catalogue rows within 1 Mpc projected and |dv| < 1000 km/s
  of it (any mass) carry Z_ASSIGNED_FLAG == 0. The number dropped is printed.
- **PHOTO twin (control, section 6):** the same candidates and veto, with every redshift (lens and neighbour) replaced by
  z + 0.018 (1 + z) N(0,1), seed 20261216, before the veto. This is Li et al.'s reverse experiment.

Stellar masses are the catalogue's LOGMSTAR. Gas is added exactly as the form B lensing harness already adds it for the
KiDS lenses (no new gas rule).

## 3. Measurement (the record's estimator, unchanged)

KSY1's staging loop as KLG1 ran it (`closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/klg1_stage.py`) on
`real_research/data/lensing_rar/klg1_kids_legacy/KiDS_Legacy_NS_unblind_final.fits` (sha256 954aaad3...ab40, verified
first): sources within 3 Mpc physical, behind the lens by Z_B > z_l + 0.2, at least 5 sources; e_t, e_x; Sigma_crit from
point Z_B; w_ls = w Sigma_crit^-2; 15 log bins 0.03-3 Mpc; no multiplicative or boost correction; one random per lens
(seed 20261216); 50 RA-quantile patches of the lenses. The only allowed changes are the lens input (this lane's lens file,
with its spectroscopic z) and the output name.

Radius groups, as KLG1's: 0.08-0.13, 0.15-0.25, 0.28-0.45, 0.5-1.1, 1.3-2.7 Mpc. Stellar-mass bins: B21's edges
(8.5, 10.3, 10.6, 10.8, 11.0); lenses outside them are dropped and counted.

**Data forms.**
- **D-ABS (primary):** the measured ESD with the random-point profile subtracted. No rescaling.
- **D-SHAPE (primary, read jointly):** each mass bin's ESD divided by a single amplitude fitted to form B over the two
  inner groups (0.08-0.25 Mpc); the outer three groups are then graded. This reads the profile's shape only, the way Li
  et al. fit inside 0.3 Mpc and predict outside.

**Covariance:** 50-patch leave-one-out jackknife, (n-1)/n factor, Hartlap factor (50 - p - 2) / 49 on the precision.

## 4. Model

Form B's ESD (rule 6, variant c CENTRAL; m and p as fragility) from the ISO1 `build(nb_path, mask)` harness
(`closure_2026_12_03/ISO1_g11a_isolation_selection/iso1_g11a.py`), fed this lane's lens file and a neighbour recount for
these lenses made with the same counting code used for `sls1_nb.npz`. If the harness cannot take a lens file other than
`lr_lenses.npz` through its input hooks, the smallest code change that lets it do so is a departure committed alone
before any shear value is read, and it must reproduce KLG1's HF230 CENTRAL model to 1e-10 when given HF230's inputs.
Both footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2), never pooled.

**Information rows (not graded):** an NFW fit to the inner two groups predicting the outer three (Li et al.'s test), and
LFX1's LCDM G11a chain on these lenses if it takes them without a physics change.

## 5. Grade and words (per footing, per data form)

A group passes if |A - 1| <= 2 sigma, A the GLS amplitude of model against data on that group's sub-covariance
(HFG1's `grade()`). chi^2 over all graded points passes at p >= 0.01.

- **PASSES WITH SPECTROSCOPIC ISOLATION:** every graded group passes and chi^2 passes, on D-ABS and on D-SHAPE.
- **FAILS WITH SPECTROSCOPIC ISOLATION:** any graded group fails on both data forms, or chi^2 fails on both. The failing
  groups and the sign of A - 1 are named.
- **SPLIT:** one data form passes and the other fails. Both are printed; no word is promoted.
- **NO POWER:** at 0.5-1.1 Mpc, 2 sigma of the data exceeds the difference between form B's CENTRAL prediction and the
  PHOTO twin's measured profile.
- **NOT EVALUABLE:** any control in section 6 fails (would-be words printed beside).

**The headline number, printed whatever the word:** data / model at 0.5-1.1 Mpc on ISO1, next to KLG1's 1.217 / 1.209.

This lane does not change G11a's frozen word: the registered PASS cell (PRX1 section 6) needs a profile produced by the
survey teams. It is information for Carl's decision on G11a.

## 6. Controls

| control | line |
|---|---|
| K0 estimator reproduction | The staging path, given KLG1's HF230 lens input, reproduces `klg1_stage_LEGACY.json`'s summed WGt, WGx, WW per bin to relative 1e-9. |
| K1 lens count | ISO1 has at least 5,000 lenses inside B21's mass bins with nonzero weight. |
| K2 cross shear | e_x on ISO1, D-ABS form, chi^2 against zero over the graded points: p >= 0.01. |
| K3 PHOTO twin bites | The PHOTO twin's ESD at 0.5-1.1 Mpc exceeds ISO1's (paired jackknife over shared patches) by >= 2 sigma, positive sign. If it does not, the word is NOT EVALUABLE: the lane cannot see the effect it is built to remove. |
| K4 model reproduction | The model harness reproduces KLG1's HF230 CENTRAL model to 1e-10 (section 4). |
| MUTATE | ISO1's measured ESD multiplied by 10^0.185 at 0.5-1.1 Mpc must grade FAILS on both footings; written to separate outputs. |
| Lean | LSI1.lean encodes each group's A and sigma, chi^2 and p per footing and data form, and the word rule; exit 0. LSI1_MUTATE.lean (every theorem negated) must fail. |

## 7. Order of work

1. This file committed alone.
2. Lens build script and lens files (ISO1, ISO2, PHOTO) with counts, committed before any shear is read.
3. Staging and grading scripts committed before any run. K0 and K4 first.
4. One staging run per lens set on KiDS-Legacy (preemptible, nice 17, one heavy job at a time). One grade, no re-run.
5. RESULT.md, Lean, push.

Information only. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field
component, never a particle. Adopts nothing; changes no gate word.
