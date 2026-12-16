# LIP1 RESULT: form B against Li et al.'s spectroscopically isolated lensing profile

Criteria: FROZEN_CRITERIA.md (882da7098a, committed alone first); script lip1.py (41ab703cf1, committed before its run).
Data: Li, Dawson, Kilbinger, Lin, Luo, Zheng, arXiv:2612.18036, Zenodo 25262072 (CC BY 4.0): the 1-Mpc-veto Delta
Sigma around 66,218 DESI DR1 BGS centrals on DECADE + DES Y3 shear, 64-realisation jackknife covariance. One grade.

## The word (frozen rule, per footing)

| footing | word |
|---|---|
| canonical | **SPLIT** |
| alt | **SPLIT** |

The script printed NOT EVALUABLE because of an extra host-term check outside the criteria that divided 0 by 0;
the frozen K4 line passed and the two host terms are identical (DEPARTURES D1, diag_k4_host.out).
G11a's frozen word is unchanged (FAILS).

## The numbers (A = data / model; * outside 2 sigma)

| canonical | 0.08-0.13 Mpc | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 | chi^2 (Hartlap) | p |
|---|---|---|---|---|---|---|---|
| D-ABS | 1.118 +- 0.091 | 1.208 +- 0.071 * | 0.946 +- 0.067 | **1.004 +- 0.089** | 0.939 +- 0.112 | 27.0 / 15 | 0.029 |
| D-SHAPE (anchor 1.180) | | | 0.802 +- 0.056 * | 0.851 +- 0.076 | 0.796 +- 0.095 * | 19.1 / 9 | 0.024 |

| alt | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 | chi^2 | p |
|---|---|---|---|---|---|---|---|
| D-ABS | 1.022 +- 0.083 | 1.144 +- 0.068 * | 0.922 +- 0.065 | **0.994 +- 0.088** | 0.938 +- 0.112 | 19.7 / 15 | 0.18 |
| D-SHAPE (anchor 1.102) | | | 0.836 +- 0.059 * | 0.902 +- 0.080 | 0.851 +- 0.101 | 11.6 / 9 | 0.24 |

**Headline:** at 0.5-1.1 Mpc, Li's spectroscopically isolated data / form B = **1.004 +- 0.089** (canonical) and
**0.994 +- 0.088** (alt), against 1.217 / 1.209 for KLG1's photo-z host-free lenses on KiDS-Legacy. The 22 % excess that
fails G11a is absent on this sample. From 0.28 to 2.7 Mpc every D-ABS group is within 1.3 sigma of form B with no free
parameter; the one failing group is 0.15-0.25 Mpc, where the data sit 21 % (canonical) / 14 % (alt) above.

**Why SPLIT and not PASSES:** normalised to the inner 0.08-0.25 Mpc, the outer profile is 15-20 % below form B
(0.28-0.45 Mpc at -3.5 sigma canonical). The data fall a little more steeply than form B from 0.2 to 2.7 Mpc; whether the
inner excess or the outer deficit is the real feature is what the two data forms disagree on.

## Fragility and limits

- **Li's lens masses are not published.** The model's population is rebuilt from DESI DR1 BGS groups with LSI1's 1-Mpc
  veto over the whole catalogue: 265,669 lenses (Li: 66,218 after their z-band 17.75 limit, footprint and coverage cuts),
  median log M* 10.80, median z 0.190 (Li's effective z for clean1: 0.194). The amplitude test depends on this.
- Variants m and p: SPLIT. **Weights proportional to D_l^2 (favouring low-z, lower-mass lenses): FAILS** on both footings.
  The amplitude is sensitive to the assumed mass mix at the 10-20 % level.
- No neighbour term (lighter neighbours inside 1 Mpc are not modelled; that would raise the model at large R) and no
  two-halo term, as frozen.
- Information row clean2 (2-Mpc veto) graded against the clean1 population model: data 1.3-1.7 above. Not meaningful as a
  test: the 2-Mpc veto selects more massive lenses, and the model's population was not rebuilt for it.

## Controls

| control | result |
|---|---|
| K1 data integrity | PASS: 0 SHA256 mismatches; covariances symmetric positive definite |
| K2 cross shear | PASS: chi^2 28.1 / 15, p 0.021 |
| K3 Li's effect visible | PASS: noisy-minus-spec Delta Sigma at 0.5-1.1 Mpc +0.725 +- 0.200 Msun/pc^2 (+3.6 sigma) |
| K4 model reproduction | PASS (frozen line): base stack 1.9e-15; host term identical (absolute 0.0; D1) |
| MUTATE | PASS: model x 10^-0.185 at 0.5-1.1 Mpc fails that group on both forms, both footings |
| Lean | LIP1.lean 22 theorems exit 0; LIP1_MUTATE.lean exit 1, 22 errors |

## What it means

On an independent shear (DECADE + DES Y3) around spectroscopically isolated galaxies, form B with no fitted parameter
predicts the 0.5-1.1 Mpc lensing amplitude to within 1 % (+- 9 %), where KiDS photo-z isolation gave a 22 % excess.
This supports reading KLG1's failing group as photo-z contamination, as Li et al. argue for the flat MOND curve. It is
not a pass: the profile's shape, anchored on the inner region, is 15-20 % steeper than form B's, and the amplitude
depends on a rebuilt mass mix (one weighting variant fails). Li et al. report NFW preferred over a flat (SIS) curve; form
B is neither flat nor NFW, and this lane did not compare it with their NFW fit.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing; changes no gate word.
