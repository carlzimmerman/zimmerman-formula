# QW20_GAS_ML_DECIDER — REPORT

**Word: SECOND-ARGUMENT-LEAD / SECOND-ARGUMENT-LEAD** (canonical / alt). Criteria 8dd3c6205b, committed
alone first. Controls: K1 gas shuffle 0/200, K2 root sanity PASS, T1 twin caught, `qw20_check.py` CHECK OK.
One crash (D1, the MGAS500 = -1 sentinel) was fixed before any word was graded.

QW19 found that quiescent-rich groups move faster than form B predicts from their stars. Here:
- adding each group's measured hot gas does not remove the effect;
- no plausible old-population mass-to-light factor removes it.

By the frozen rule, this is a lead for the environment-carried second argument. **It is still a pointer. It
adopts nothing and changes no gate word.**

## Part 1 — hot gas (eRASS1, Bulbul+24, MGAS500)

| | canonical | alt |
|---|---|---|
| matched groups with a gas mass, after the regime cut | 235 | 236 |
| median M_gas / M_* | 5.85 | 5.85 |
| F4 coefficient, stars only (s_*) | +0.0612 +- 0.0132 (z +4.65) | +0.0611 +- 0.0131 (z +4.65) |
| F4 coefficient, stars + gas (s_g) | **+0.0645 +- 0.0154 (z +4.19)** | **+0.0646 +- 0.0154 (z +4.20)** |
| s_* - s_g | -0.0033 +- 0.0104 (z -0.32) | -0.0034 +- 0.0104 (z -0.33) |
| word | **GAS-DOES-NOT-ABSORB** | **GAS-DOES-NOT-ABSORB** |

Gas outweighs stars about 6 to 1 in these systems. Even so, adding it leaves the quiescent-fraction term
unchanged; if anything, the term grows slightly.

## Part 2 — old-population M/L (all 13,226 groups)

| f (heavier M/L of the quiescent share) | 1 | 2 | 3 | root f* |
|---|---|---|---|---|
| F4 coefficient | +0.0496 | +0.0392 | +0.0346 | **> 10** |
| word | | | | **ML-CANNOT** |

The scale: F4's SD is 0.198. So +0.050 dex in sigma per SD is about 0.25 dex per unit F4, which is about
**1 dex (10x) in deep-regime mass** between an all-quiescent and an all-star-forming group at fixed
catalogued stellar mass. For comparison, a Chabrier-to-Salpeter IMF change is about 1.8x, and the
record's SNL1 asks 2.1x on SLACS.

## Red team — what this lane did NOT test

1. **This is a known effect, seen through a no-dark-matter lens.** Galaxy-galaxy lensing already finds that
   red central galaxies sit in heavier haloes than blue ones at the same stellar mass (the colour split of
   the galaxy-halo connection). In ΛCDM, dark matter carries that. Here it becomes a requirement on the law.
2. **The group finder is an untested confounder.** The DESI BGS groups come from a halo-based finder, whose
   membership windows scale with an assigned halo mass. If that assignment depends on colour, sigma_obs
   would inherit a colour-dependent window. The decider for this is a σ that does not depend on the
   finder's window: members inside a fixed 1,000 km/s cut, or a re-run at fixed assigned M_HALO used only
   as a control.
3. **Part 1 covers X-ray-detected systems only** (235 groups). The gas of the other ~13,000 groups is not
   measured. The gas aperture is R500 from a calibrated scaling (declared).
4. **Orbit anisotropy** is not modelled. Quiescent-rich groups could have different velocity anisotropy
   from star-forming ones.

## Next (its own frozen criteria)

Re-measure sigma with a finder-independent fixed velocity window. Then re-grade F4 at fixed assigned
M_HALO, used as a control only, never as a feature. If the effect survives both, the form a law extension
would need is fixed: a mass-coupling that grows with the stellar population's quiescence, about 10x in
mass across the full range.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
