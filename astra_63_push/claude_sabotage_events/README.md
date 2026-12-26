# Gravity after Gaia DR4

**Independent audit · 26 December 2026**

I found **no evidence of deliberate sabotage** in the changes examined. I did find an overstated claim that ordinary gravity won, an asymmetric Milky Way test, a change of control that benefited the calm-charge model and a mismatch between the local and public wide-binary summaries. The [event log](EVENTS.md) gives the commits, direction of each change and what can be verified.

**My pick among the project's models is canonical Form B with a spherical halo, as a working hypothesis.** Its strongest part is the acceleration relation in rotating discs. The evidence for its proposed physical origin is much weaker. No version examined establishes the fundamental nature of gravity.

## What the data support

For the disc relation, $g_N$ is the acceleration inferred from ordinary matter and $g$ is the centripetal acceleration. The canonical version uses dark-energy mass density. The alternative uses critical density.

$$
g_N=\frac{g^2}{a_0+g},\qquad
g=\frac{g_N+\sqrt{g_N^2+4a_0g_N}}{2},\qquad
a_0=\kappa c\sqrt{G\rho_\Lambda}.
$$

The function is the simple MOND interpolation of [Famaey and Binney, equation 3](https://arxiv.org/pdf/astro-ph/0506723#page=4). The empirical correlation has independent support from [McGaugh, Lelli and Schombert](https://arxiv.org/abs/1609.05917), who used a different fitting function on a quality-selected SPARC sample. What this project adds is the proposed normalization and a set of rules connecting discs, screened stellar systems and cold halos. The [Form B specification](../../closure_2026_12_23/FTC1_final_theory_card/FINAL_THEORY.md) reports fitted $\kappa=1/2$, a fitted cold share of 5.41, a fitted 24 pc screening length and a third caustic chosen after examining results. The equation that generates the required halo distribution remains open.

### A fresh check on the same galaxies

I recomputed the algebraic relation from 175 SPARC rotation tables. Then I fit the stellar mass-to-light ratio on inner radii only and predicted acceleration at the outer radii. Each model got the same grid and the same outer points. **The canonical law beat the bare halo recipe in 97 of 165 galaxies**, and the alternative beat it in 93. This is an exploratory check on previously studied galaxies. It cannot substitute for predictions on new galaxies.

All entries are root mean square errors in log base 10 acceleration, in dex. Lower is better.

| Model | Full fit, pooled | Fixed stellar ratio, pooled | Outer prediction, pooled | Outer prediction, galaxies weighted equally |
|---|---:|---:|---:|---:|
| Newtonian baryons alone | 0.25282 | 0.45440 | 0.36173 | 0.43804 |
| Canonical law, $a_0=9.3603\times10^{-11}$ m/s² | 0.05409 | 0.11243 | 0.07923 | **0.15085** |
| Alternative, $a_0=1.1312\times10^{-10}$ m/s² | **0.05372** | **0.10288** | **0.07403** | 0.15905 |
| HEQ1 bare halo prescription | 0.06835 | 0.13570 | 0.09928 | 0.15950 |

Five galaxies supply 40.5% of the full-fit weight and 47.6% of the outer-test weight. Changing the weighting reverses the ordering of the two normalizations. The 0.054 figure also depends on estimating a stellar ratio separately in every galaxy. The grid boundary is selected 62 times for canonical and 66 times for the alternative. These results test the algebraic approximation. The [separate QX8 field calculation](../../closure_2026_11_06/QX8_sparc_exact_field/README.md) reports 0.0560 and 0.0558 dex for the fitted static field.

**Scope of the comparison.** HEQ1 used a specified relation between baryonic and halo mass, with a Navarro–Frenk–White profile. This check compares against that particular bare recipe. Other halo prescriptions can do better. HEQ1 itself reports 0.0589 dex for its tightened variant on the full sample in [section 4](../../closure_2026_12_22/HEQ1_wave_halo_equation/RESULT.md). No field evolution, galaxy formation simulation or global cosmological fit is implied.

### Why I would keep canonical Form B

1. **The scale.** Recombining the five representative estimates in [LCK3](../../closure_2026_12_21/LCK_coupling_lock/LCK3_kappa_consistency/RESULT.md) gives $\kappa=0.456\pm0.053$ for dark-energy density and $0.377\pm0.044$ for critical density. A fixed half is closer on the canonical reading, about 0.8 versus 2.8 quoted standard errors away. These are rescalings of the same measurements with substantial systematics. If $\rho_\Lambda$ is constant, any fixed $a_0$ can be written this way by fitting $\kappa$. [The project's redshift check](../../closure_2026_12_08/A0ZB5_a0_tracks_dark_energy/RESULT.md) found too little power to resolve tracking in the evolving case.
2. **The shape.** In the [same Milky Way fit](../../closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/RESULT.md), including priors, the canonical spherical version scores 43.8 in $\chi^2$ against 67.4 for the flattened calm-charge model. The alternative gives 41.4 against 65.5. An ordinary halo gets 39.4 with two additional halo parameters. Spherical Form B is competitive here. The canonical 20 kpc speed remains in tension. These numbers do not select one fundamental theory.
3. **The mechanism.** The [satellite calculation](../../closure_2026_12_24/HPS1_host_push_on_satellites/RESULT.md) loses the simulated calm halos in 21 of 21 canonical cases and 20 of 20 alternative cases. The [cluster comparison](../../closure_2026_12_24/DHC1_denser_halos_in_clusters/RESULT.md) finds much less central mass enhancement than the collision rule predicts. These tests directly challenge that mechanism. Transferring the failures to every implementation of the disc law would be unjustified.
4. **The remaining obstacles.** Form B still has problems with gas-rich diffuse discs, the full lensing profile and the dynamical origin of its halos. Its [official counts](../../closure_2026_12_23/FTC1_final_theory_card/RESULT.md) are 9 pass, 4 fail, 4 undecided for canonical and 9, 5, 3 for the alternative. The 13-pass reading uses changed uncertainty and range choices, with four fragile passes. The gates mix observations, theoretical requirements and fitted inputs. They cannot be converted into odds.

### What Gaia did and did not decide

The [registered wide-binary measurement](../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md) is **undecided**. A pre-release [screening prediction](../../cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md) makes Form B effectively Newtonian in these pairs. A result near unity is compatible with both screened Form B and ordinary gravity. Subsequent processing moved the estimates toward unity. The [event log](EVENTS.md) separates those changes from the original result.

Across physical scales, general relativity remains my best-supported gravitational framework. [Double-pulsar timing](https://arxiv.org/abs/2112.06795) tests strong gravitational fields, and [Planck's cosmological analysis](https://arxiv.org/abs/1807.06209) finds broad consistency with a cosmology containing cold dark matter. Neither result identifies the microscopic dark component or selects HEQ1's wave field.

**The next comparison worth doing** is a joint prediction for a new, independently selected sample of isolated galaxies. Fix the stellar mass calibration, halo prescription, distance treatment and radial cuts first. Predict both the rotation curve and weak lensing for the same population. Score both models with the same covariance and report uncertainties by galaxy or independent lens field. This tests whether the halo that fits the disc also bends the right amount of light. A separate, independent prediction for $\kappa$ is needed to establish the proposed cosmological link.

## Reproduce the checks

From the repository root with Python 3.9 or later and the standard library, run

```bash
python3 -B astra_63_push/claude_sabotage_events/check_discs.py
python3 -B astra_63_push/claude_sabotage_events/check_scores.py
python3 -B astra_63_push/claude_sabotage_events/check_gaia.py --public-only
```

Use `--require-raw` in place of `--public-only` for a checkout holding all 12 original G3 FITS files. They remain outside Git. The default checks them when available. No command downloads data.

The [disc program](check_discs.py) uses the [QX8 conventions](../../closure_2026_11_06/QX8_sparc_exact_field/qx8.py#L38-L69) and [NWT33 mass mapping](../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT33_wanted_share/nwt33_lib.py#L14-L43). Stellar ratios span 0.30 to 1.20 in steps of 0.01, bulge ratio 1.4 times the disc ratio. The fixed case uses 0.50 and 0.70. Radial weights are squared velocity divided by squared velocity error, each floored at 1 km/s before division. Equal-galaxy RMS averages the within-galaxy weighted mean squares before taking the square root. Of 3,391 input rows the positive-acceleration mask retains 3,388 or 3,389 in the full fits. The split uses rows valid at every stellar ratio, at least six per galaxy, with the first half rounded down for fitting and 1,713 remaining points for evaluation. The halo mass mapping still uses total luminosity and gas. Radii within a galaxy share errors.

[Disc results](disc_run/results.json) · [Run record with hashes](disc_run/manifest.json) · [Score recount](scores.txt) · [Gaia checks including local FITS](gaia.txt) · [Seed estimates](seed_fits.csv)

This audit changes no theory, gate, preregistration or deposit.
