# QW21_FINDER_CONFOUNDER — REPORT

**Word: CONFOUNDER-CLEARED / CONFOUNDER-CLEARED** (canonical / alt). Criteria cf0a1c3489, committed alone
first. Controls: K1 permutation 0/200 (z >= 3 also 0/200); K2 injection PASS; T1 twin caught;
`qw21_check.py` CHECK OK.

QW20's lead is that quiescent-rich groups move faster than form B predicts from their baryons. It does not
come from the DESI group finder:
- it survives when the finder is taken out of the measurement;
- it survives at fixed assigned halo mass.

**It remains a pointer. It adopts nothing and changes no gate word.**

## Part A — finder-independent measurement (primary)

Every spectroscopic galaxy within 500 kpc and +-1000 km/s of each group centre counts as a tracer,
whatever group the finder put it in. The window is re-centred and clipped, with a truncated-Gaussian mock
bias.

| item | value |
|---|---|
| groups kept | 9,855 (9,854 after the regime cut) |
| K3: median sigma_fw / sigma_finder | 1.045 |
| K3: overlap with finder members | median 1.000, mean 0.930 |
| K3: median mock bias | -0.028 dex |
| **F4 coefficient (aperture mass, aperture quiescent fraction)** | **+0.0655 dex per SD, SE 0.0023, z +28.4** |
| word | **SURVIVES-WINDOW** |

The effect is *larger* without the finder's membership (QW20's all-group value was +0.050).

## Part B — at fixed assigned halo mass (M_HALO used only as a control covariate)

| model | F4 coefficient | z |
|---|---|---|
| QW19 residual, nuisance set only | +0.0496 | +28.9 |
| **+ log M_HALO + (log M_HALO)^2** | **+0.0473** | **+27.8** |
| word | **HALO-CONTROL-SURVIVES** | |

The finder's own halo-mass assignment does not carry the effect.

## Where the lead stands after QW18 -> QW21

At fixed baryonic mass, a group's velocity dispersion rises with the quiescent fraction of its galaxies:
about +0.05 to +0.07 dex per SD (SD 0.20).

The effect survives each of these:
- the estimator's N-bias;
- richness;
- assigned-redshift systematics;
- measured hot gas (eRASS1);
- any old-population M/L below 10x;
- the group finder's membership;
- its halo-mass assignment.

Under form B, that is about 10x in deep-regime mass across the range of F4, at the same catalogued baryons.

## Red team — still untested

1. **Orbit anisotropy.** Quiescent-rich, older groups may be more radially anisotropic, which changes
   sigma_los at fixed mass. A Jeans or projected-phase-space test is needed.
2. **The known ΛCDM reading.** At fixed stellar mass, red centrals sit in heavier haloes (galaxy-galaxy
   lensing). This lane re-detects that colour split with dynamics, finder-free.
   - Under ΛCDM, dark matter assembly history carries it.
   - Under form B, nothing in the law does.
   Operationally this is the same statement either way: form B, unchanged, misses quiescent-rich groups
   by a factor that grows with quiescence. It is either the place a second argument enters, or a failure
   of the law on groups.
3. **Hot gas of non-detected groups** stays unmeasured. QW20's Part 1 covers only 235 X-ray-detected
   systems.
4. **Aperture.** A fixed 500 kpc samples compact and extended groups differently.

## Next

The lead is now specific enough to try to derive. A law extension in which the coupling depends on a
quantity that tracks a group's stellar quiescence or dynamical age must:
- reproduce about +0.05 to +0.07 dex per SD in sigma at fixed baryons;
- leave every passing row (G1, G3-G9, G12, G14) unmoved.

The anisotropy test can run alongside the derivation.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
