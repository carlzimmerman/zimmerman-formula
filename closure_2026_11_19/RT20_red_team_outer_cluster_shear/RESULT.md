# RT20 red team of row 20 (outer cluster shear): FAIL STANDS (not FRAGILE)

Criteria: `FROZEN_CRITERIA.md`, written before any model number. Script `rt20_lcdm_chain.py`; numbers in `rt20.out`, `rt20_results.json`, MUTATE in `rt20_MUTATE.out`. Not blind. kappa = 1/2 and X = 5.41 FITTED (not used here). Cold dark energy, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. Data-side only: form B's prediction is untouched, and no rule is proposed.

## What the outer-bin data are
The record's own stack (F1 / X2 / X7, replayed in M3A1): 326 eRASS1 primary clusters (v3.2, X-ray centres, 0.05 <= z <= 0.5) in the KiDS-1000 footprint, KiDS-1000 shear with point Z_B > z_l + 0.2, inverse-Sigma_crit^2 weights, m = -0.01, 8 log bins from 0.15 to 3 Mpc (physical), random subtraction with 5-6 randoms per cluster, boost B = den/den_r (0.95 in the outer bins, below 1), PSF leakage subtracted, terciles cut on catalogue MGAS500. G-OUT-M3 is the top tercile (109 clusters, median z 0.30, median M200c 5.3e14 M_sun from the catalogue M500) in bins 6-7 (1.42-3 Mpc). This is the record's own measurement, not a published profile. Its 2.06-3 Mpc bin is 39.2 +- 3.8 M_sun/pc^2 (h 0.672). Form B gives 22.6 there, which is the +0.239 dex need.

## The decisive check: LCDM on the identical chain
LCDM was put on the same chain: per cluster, the catalogue M500 -> NFW (Duffy08), plus a linear two-halo term (Tinker10 bias, Planck18 P(k)), stacked with the same W B weights. LCDM matches the 2.06-3 Mpc bin: log(data/LCDM) +0.031 / +0.014 (h 0.672 / 0.686), Z_L +0.71 / +0.31. Across the brackets (Diemer19; c x 0.7 / 1.3; max(1h, 2h); no 2h; M500 x 10^{+-0.1}) it runs from -0.060 to +0.106 dex, so it never reaches half of form B's gap (0.12 dex). The data do not have an outer excess. Form B falls too steeply between bins 6 and 7: data/form B is +0.08 dex in bin 6 and +0.24 dex in bin 7, while data/LCDM is -0.08 dex and +0.03 dex.

## Data-side effects, in dex at the 2.06-3 Mpc bin (need +0.24; a minus sign helps form B)
| effect | size | source |
|---|---|---|
| two-halo / neighbours' baryons + cold share, if left out of the prediction | -0.006 (grader C2, double counts) to -0.045 (no exclusion, ceiling) | DR6; LCDM's own 2h here 0.023 |
| miscentring | 0.00 | M3A1 |
| boost: a true member-contamination boost is >= 1; KiDS reports a 5-12 % obscuration deficit | 0 to +0.02, wrong way | M3A1 C4a / B = 1; Kleinebreil et al. |
| SOM n(z) in Sigma_crit | +0.045, wrong way | M3A1 C4c |
| randoms (extended) | -0.015 | M3A1 C4d |
| PSF leakage | -0.022 | M3A1 C4e |
| shear m (2 % ceiling) | -0.009 | M3A1 |
| Eddington on MGAS500 | wrong way | M3A1 C1a |
| reduced shear | < 0.01 | kappa < 0.02 |
| selection / projection boost | X-ray selected, central about 0; a redMaPPer-level 20-30 % (not supported for X-ray) is -0.08 to -0.11 | E2 |

The supported lowering effects sum to about 0.05 dex, against the 0.24 needed. Even the unsupported 30 % projection boost leaves bin 7 at Z +2.3 to +2.6. It would also push LCDM to Z_L -2.2 / -2.6, so form B would be bought a closure by spoiling the model that fits.

## Other keys
E2 is applied at half strength to MID. It lowers G-MID-T3 (+2.17 -> about +1.25 at b = 0.3) and breaks no key. This is moot, since E2 has no support.

## Checks
- K2: closed-form NFW ΔΣ against numerical, difference 0.0000. PASS.
- K3: two-halo term 1.26 / 1.40 / 1.54 M_sun/pc^2 against DR6's 1.29 / 1.44 / 1.60. PASS.
- MUTATE: with M500 shuffled, the LCDM bin-7 value goes 36.5 -> 23.2. BITES.
- K1 as frozen (A-ratio) could not be computed: M3A1's reference vector vC is not cached. The data stack is the grader's n formula verbatim, and form B per bin is read from M3A1's split.

## Aside (not row 20)
On these catalogue masses LCDM overpredicts the MID band (-0.09 dex) and the lower terciles (Mall OUTER Z_L -3.3). The catalogue M500 look high for the low-mass clusters. This is LCDM's problem, not one that rescues form B.

## What would close row 20 honestly
- A change on the theory side that keeps form B's ΔΣ near flat from 1.4 to 3 Mpc. OTA1 shows doubling the beyond-R200 share does this, but it breaks MID.
- Or an independent outer-profile dataset that disagrees with this stack (sibling lane OCS1).

No systematic in the data rescues the row.

Literature pointers only (newer datasets are handed to OCS1): Kleinebreil et al. 2025 (eRASS1 x KiDS-1000, arXiv 2402.08456, fit 0.5-2.5 Mpc, reference density 3.0-3.5 Mpc); Grandis et al. 2024 (eRASS1 x DES Y3, arXiv 2402.08455); the eRASS1 x HSC-Y3 paper (A&A 2025, aa49599-24); Sunayama et al. 2020 (redMaPPer lensing selection bias 20-60 % at large scales, optical only).
