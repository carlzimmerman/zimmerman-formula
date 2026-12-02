# Self-gravitating wave charge inside the third planar fold

At ten times the scale factor of first collapse, the cold sheet holds **44.84%** of one wavelength's total charge inside its third fold. A self-gravitating complex wave evolved from the same growing perturbation holds **44.30%** there at the smallest tested dispersion. With the same Gaussian smoothing of width 0.01 applied to both densities, the enclosed fractions are **42.595%** and **42.592%**. The rank for this comparison comes entirely from the independent cold sheet. The wave-only diagnostic is reported separately below.

## Dynamics and initial state

The calculation is periodic in the comoving collapse direction and homogeneous along the other two directions. The stock is per fixed comoving transverse area. Gravity is the Newtonian potential of the evolving charge on an Einstein–de Sitter background, with its homogeneous source removed from the peculiar Poisson equation. All matter in this experiment is the cold component. We normalize the fundamental wavenumber, first-collapse scale factor and Hubble rate at that collapse to unity. Thus $x\in[-\pi,\pi)$ and $dt=\sqrt a\,da$. For $\nu=\hbar/m$, a physical length $L$ equal to the inverse physical wavenumber at first collapse gives the dimensionless dispersion $\epsilon=\nu/(H_{\rm cross}L^2)$. Physical box length there is $2\pi L$. The calculation does not assign $L$, $m$ or a galaxy mass.

Write $\delta=\rho/\bar\rho-1$ using comoving mass densities and choose the zero-mean potential $U_{xx}=\delta$. For the material sheet the canonical momentum is $p=a^2\dot x$ and $\dot p=-3U_x/(2a)$. For the wave,

$$
i\epsilon\,\partial_t\psi=-\frac{\epsilon^2}{2a^2}\partial_x^2\psi+
        \frac{3}{2a}U\psi,\qquad U_{xx}=|\psi|^2-1.
$$

The wave carries a nonnegative conserved density $|\psi|^2$ and sources its own potential at every step. A complex wave and its gradient energy are an additional physical prescription. The original single scalar clock and polarization equations have not been shown to give this completion. Earlier WV1 tested spherical wave collapse, polarization charge accounting and the standing-galaxy requirement. It found no settled law halo in its tested runs. Earlier L374 compared plane wave and particle densities in other tests. The present calculation measures charge and an independently resolved rank in an expanding sinusoidal collapse. [WV1](../../../../closure_2026_11_10/WV1_wave_dust_split_charge/RESULT.md) · [L374](../../../../real_research/condensate_dust_2026/L374_condensate_dust_shell_crossing.py) · [Cosmological Schrödinger method](https://doi.org/10.1103/PhysRevD.90.023517) · [Sine-wave comparison with a Vlasov solver](https://doi.org/10.1103/PhysRevD.96.123532)

At $a_i=0.05$ the uniform mass label $q$ gives $x=q-a_i\sin q$ and $p=-a_i^{3/2}\sin q$. The exact growing planar dust solution has this form with $a_i$ replaced by $a$ until $a=1$. Inverting the initial map gives $\psi=\exp(iS/\epsilon)/\sqrt{1-a_i\cos q}$ with $S=a_i^{3/2}(\cos q-\tfrac12a_i\cos^2q)$ and $S_x=p$. Finite-$\epsilon$ waves begin with this dust density and phase. The finite-$\epsilon$ linear dispersion adds a term whose size relative to gravity on the fundamental mode at launch is $\epsilon^2/(6a_i)$. No external mass, growing central sink or post-crossing population is assigned. [Pre-crossing planar solution and post-collapse sheet evolution](https://doi.org/10.1093/mnras/stu2308)

## Material rank and delivered mass

The main sheet pushes forward uniform label mass through piecewise linear segments. It evaluates the mass left of each vertex by adding each segment's constant density between its endpoints, even after the segment reverses. This gives the exact field of the interpolated sheet. A separate equal-mass particle run uses the sorted particle rank force. Neither algorithm absorbs particles or merges branches. The sheet and wave use kick–drift–kick integration with exact EdS time factors on each substep. The wave drifts spectrally, and the kicks solve periodic Poisson from the current wave density.

All positive-radius material extrema were sorted by decreasing radius. We checked the actual number of preimages between adjacent extrema. We report the third successive maximum with the sequence $1\to3\to5\to7$. No threshold on fold strength was used. The three radii are distinct, the material label of the third maximum evolves, and the check reproduces on independent force and resolution choices. The immediate birth of a fold at the center is harder to resolve. We report only later snapshots. Finite-$\epsilon$ wave density fringes do not enter this rank measurement.

| $a/a_{\rm cross}$ | Sheet $R_1$ | Sheet $R_2$ | Sheet $R_3$ | Sheet mass in $\pm R_3$ | Wave, $\epsilon=0.003$ | Wave, $0.001$ | Wave, $0.0005$ | No peculiar gravity, $0.003$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.68492 | 0.16655 | 0.01459 | 17.024% | 16.147% | 16.552% | 15.924% | 0.540% |
| 6 | 0.72505 | 0.21330 | 0.03373 | 25.269% | 23.521% | 24.153% | 24.654% | 1.250% |
| 8 | 0.77728 | 0.28361 | 0.07028 | 36.761% | 35.275% | 35.953% | 36.194% | 2.607% |
| 10 | 0.81092 | 0.33307 | 0.10199 | 44.840% | 43.844% | 44.140% | 44.303% | 3.786% |

Here $R$ is a comoving half-width in $k_0^{-1}$, and percentages use the full box stock. At $a=10$ the homogeneous fraction in that aperture would be $R_3/\pi=3.25\%$. The four percentages measure instantaneous occupancy of a moving aperture, not accumulated crossing flux. At $a=5$ the unsmoothed wave fractions vary nonmonotonically with dispersion. At common smoothing width 0.01, the finest wave differs from the cold sheet by less than 0.00009 of the total box stock at all four epochs. Both unsmoothed and smoothed comparisons are archived for widths 0, 0.003, 0.01 and 0.03. These results give a finite-resolution example of mass delivery. A positive wave density defines ordered mass quantiles; their ordering precludes a five-to-seven material crossing of those wave quantiles.

At $a=10$, the sheet's positive-side seven-stream probe $x=0.06308$ has four negative and three positive momenta. From most negative to most positive they are $-7.98,-4.85,-2.32,-0.60,1.68,4.51,7.73$. At the same point the finest wave has 62.4% negative and 37.6% positive Husimi momentum power for a Gaussian with spatial standard deviation 0.006. The net periodic wave phase winding is consistent with zero by reflection symmetry. The sum of absolute nearest-neighbor phase increments corresponds to about 6,694 turns on the finest grid. Phase winding, interference peaks and material rank measure different properties.

## Numerical controls

* Before shell crossing the main sheet agrees with the analytic positions and canonical momenta at $a=0.9$ to $5.3\times10^{-9}$ and $2.1\times10^{-9}$. The finest wave at that epoch agrees with the analytic sheet's mass in $|x|<0.5$ to $1.9\times10^{-7}$ of the box.
* The three sheet meshes contain 1,024, 2,048 and 4,096 labels, with maximum $\Delta\log a$ of 0.0006, 0.0003 and 0.00015. The independent particle-rank force uses 2,048 labels at 0.00015. Across the four mass comparisons, the largest difference in $R_3$ from the reference is $8.4\times10^{-6}$.
* At $\epsilon=0.001$ the independent spatial check halves the mesh from 65,536 to 32,768 cells. The time check doubles the maximum $\Delta\log a$ from 0.0008 to 0.0016. At $a=10$, the unsmoothed mass fraction is 0.4414010, 0.4414010 and 0.4414060 for the main, half-mesh and double-step runs. The largest sampled wave norm change in any run is $2.9\times10^{-12}$. The finest dispersion uses 98,304 cells at 0.0008. Its wave-function power above two thirds of Nyquist at $a=10$ is below $9\times10^{-16}$.
* With peculiar gravity turned off and the same EdS expansion, the exact material solution is $x=q-[3a_i-2a_i^{3/2}/\sqrt a]\sin q$ and never folds. The numerical free wave agrees with a single exact spectral drift to $2.3\times10^{-12}$ at the last epoch. The enclosed mass in this control uses the gravitating sheet's aperture for comparison.

## Can the wave find the third fold on its own?

The wave field contains persistent regions with seven distinct local momentum peaks. Their boundaries depend on how the spectrum is measured. The following test takes only $\psi$ as input. At each of 2,049 positions across the full positive half-period, it measures the nonnegative Husimi momentum power using a Gaussian with spatial standard deviation $\sigma_x=(0.5,1,2)\sqrt\epsilon$. It counts local maxima with prominence above 0.5%, 2%, 5%, 10% or 20% of the local maximum. The Gaussian momentum width is $\epsilon/(2\sigma_x)$. The procedure records every exact adjacent $5\to7$ count on an inward traverse. A second rule records the first location with at least seven peaks after encountering one, three and five in that order. It allows sixfold intermediate counts and overshoots above seven. Both rules and all 15 settings were recorded before the first wave-only census. The material map enters only in the subsequent comparison. [Diagnostic contract](HUSIMI_CONTRACT.md) · [Peak counter and boundary finder](husimi.py)

| At $\epsilon=0.0005$ | Cold $R_3$ | Settings with a direct $5\to7$ / 15 | Settings with the relaxed entry / 15 | Relaxed entry range | Box charge inside wave's own entry |
|---:|---:|---:|---:|---:|---:|
| $a=6$ | 0.03373 | 0 | 9 | 0.02378–0.09434 | 16.19–33.67% |
| $a=8$ | 0.07028 | 2 | 13 | 0.02071–0.26615 | 17.30–61.05% |
| $a=10$ | 0.10199 | 0 | 15 | 0.03298–0.32750 | 23.82–70.51% |

At $a=10$, one setting approaches the material radius to **1.5%**. At $\sigma_x=0.5\sqrt\epsilon$ and 0.5% prominence the wave gives $R=0.10048$, 42.87% enclosed charge and a seven-peak region covering $0.06596\le x\le0.09971$. On moving inward the count visits six between five and seven. With the same window, 2% and 5% prominence give radii 0.09894 and 0.09587. Widening the window to $2\sqrt\epsilon$ at the original 0.5% raises the radius to 0.32750. At the reference $a=10$ location of the third sheet fold, zero of the 15 settings reports exactly seven at the nearest wave grid point. The threshold and window therefore affect the boundary far more than the numerical uncertainty in the independently resolved sheet radius. Halving the spatial sampling density leaves the detected-versus-absent classification of the relaxed rule unchanged for all 45 finest-wave tests at the three epochs. That check does not certify each estimated radius.

The gravity-free run returns one wave peak throughout the half-period for every setting at $a=0.9$ and 10. At $a=0.9$ both finer gravitating waves also have one peak throughout. At finite $\epsilon$ away from first crossing, the cold mean density can be accurately reproduced while the much more demanding rank estimator remains sensitive to spectrum resolution. At $a=10$ with $\epsilon=0.001$, 12 of 15 settings give a relaxed entry, spanning 0.06519–0.41801. At $\epsilon=0.003$, nine do, spanning 0.10354–0.37813. This calculation does not exclude a semiclassical limit for a suitably specified estimator. [All widths, cutoffs, radii and controls](comparison.json) · [Fine wave counts at every spatial grid point, run-length encoded](husimi_e0005.json)

![Enclosed planar mass and dependence of the inferred fold radius on momentum-peak prominence](delivery.png)

The left panel uses the independent material fold as its aperture. The smoothed curve has Gaussian width 0.01. The right panel uses the relaxed wave-only entry estimator at $a=10$ and $\epsilon=0.0005$.

### Duration of the seven-peak region

At the finest dispersion a fixed interval $0.04909\le x\le0.05062$ has exactly seven wave peaks at **12 consecutive snapshots** from $a=7.25$ to 10, under $\sigma_x=0.5\sqrt\epsilon$ and 5% prominence. Two nearby sample sites establish the width of this longest common interval. Keeping the same window and reducing the cutoff to 2% gives an 11-snapshot interval from $a=7.5$ to 10. At 0.5% a fixed interval lasts nine samples from $a=8$ to 10. None of the 15 settings keeps a position at exactly seven peaks for all 17 sampled epochs from $a=6$ to 10 in the inner half-unit examined. Thus there is sustained local seven-peak structure at specified resolution. A unique outer boundary and a material stream count require additional dynamics or an independently specified measurement rule. [Seventeen-snapshot scan](persistence.json)

A follow-up halves both the evolution time step and the radial scan spacing for this narrow window. At 5% prominence the same 12 snapshots have a fixed seven-peak band from 0.04832 to 0.05062. Over all nine snapshots from $a=8$ to 10, the common band is substantially wider, **0.04832–0.06366**, spanning 20 refined spatial intervals. At 2% prominence the corresponding nine-snapshot band is 0.05446–0.06596. The test sampled these times only. The density is dynamically evolving throughout. [Finer space and time check](persistence_refined.json)

## Reproduction

Run the following commands from this directory using Python 3, NumPy, SciPy and Matplotlib. All gravitational and comparison runs are deterministic. The input is the analytic growing sinusoid. The cold-sheet output provides apertures for the mass tests only. The wave-only scans do not read that output. The comparison file records source and data hashes and software versions.

```bash
python3 -B experiment.py sheet
for case in e030 e010 e003 e001 e001_spatial e001_temporal e0005 free
do
  python3 -B experiment.py "$case"
done
for case in e003 e001 e0005 free
do
  python3 -B husimi.py "$case"
done
python3 -B persistence.py
python3 -B persistence.py --refine
python3 -B figure.py
python3 -B compare.py
```

[Sheet and wave integrators](solver.py) · [Initial conditions, controls and mass diagnostics](experiment.py) · [Independent comparison](compare.py) · [Planar sheet reference](sheet.json) · [Finest wave](e0005.json)


