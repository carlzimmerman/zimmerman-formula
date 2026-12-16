# PRX1 addendum A3: a second deciding-data cell for G11a (spectroscopically isolated lenses)

Written 2026-12-16 on Carl's decision (closure_2026_12_16/CARLS_DECISION_2026-12-16_G11A_REREGISTRATION.md).
Adds to section 6 of PREREG_OPEN_ROWS.md; removes nothing. G11a's word today is unchanged: **FAILS** (each footing).

## Why

KLG1 (KiDS-Legacy, photo-z host-free lenses) fails G11a at exactly one group, 0.5-1.1 Mpc, data / model 1.217 / 1.209.
Li et al. (arXiv:2612.18036) show that photometric-redshift isolation admits neighbours and raises the lensing signal
beyond 0.3 Mpc. Section 6's deciding data (a) asks for photometric KiDS-Legacy or Euclid lenses binned as KRR1's, so
it cannot see that effect. This addendum adds a cell for profiles around lenses isolated with spectroscopic redshifts.

## (a') Deciding data, D11a-S

A stacked excess-surface-density profile with a full covariance (jackknife or simulation, at least 50 realisations),
covering 0.08-2.7 Mpc, around central galaxies isolated with spectroscopic redshifts (no neighbour above half the lens
stellar mass within at least 1 Mpc projected and 1000 km/s), measured on a weak-lensing survey's shear (KiDS, DES,
DECADE, HSC, UNIONS, Euclid or a successor), published with its data by a team including members of that lensing or
spectroscopic survey. The lens stellar-mass distribution must be published, or reproducible from a public catalogue with
the team's stated cuts (as LIP1 did).

**Excluded as a first grade:** Li et al. 2612.18036 v1 (Zenodo 25262072). It was graded in LIP1 before this cell was
written, so its reading cannot set the cell's word. Its LIP1 reading is recorded below as information.

## (b') Line and statistic

Form B: `closure_2026_12_16/LIP1_li_isolated_profile_test/lip1.py` (frozen at 41ab703cf1), unchanged except the data
paths and the lens-population cuts, which are set to the qualifying team's own cuts before any profile value is read.
LCDM, like for like: the same code path with KRR1's LCDM lens term (`M3_lcdm`, Moster 2013 + Duffy 2008, NFW cut at
R200c), the same CENTRAL stellar-mass shifts, no neighbour or two-halo term. Both forms (D-ABS and D-SHAPE) graded per
footing. Node variants c, m, p.

- **PASSES** if LIP1's word is PASSES in every variant on both data forms;
- **FAILS** if FAILS in every variant;
- **CANNOT BE DECIDED** otherwise, SPLIT included.

Controls as LIP1: data integrity, cross shear p >= 0.01, model reproduction, MUTATE. Any failed control: NOT EVALUABLE.

## (c') Words, and how D11a and D11a-S combine

Form B and LCDM map to the like-for-like words as in section 6 (c). If only one of D11a and D11a-S exists, it sets G11a's
word. If both exist and disagree, G11a reads CANNOT BE DECIDED with both printed. A later qualifying dataset of the same
cell replaces an earlier one only if it is larger in lens count and published by a team with no overlap in authors; else
both are printed and the more recent one sets the word.

## Information: LIP1's reading of the excluded dataset (not a grade under this cell)

Form B on Li et al. v1, 1-Mpc veto: SPLIT on both footings. D-ABS at 0.5-1.1 Mpc 1.004 +- 0.089 canonical, 0.994 +- 0.088
alt; 0.15-0.25 Mpc high (+2.9 / +2.1 sigma); D-SHAPE outer 15-20 % below. LCDM was not run. Under (b') this would read
CANNOT BE DECIDED.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing beyond this cell.
