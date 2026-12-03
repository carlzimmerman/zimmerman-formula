# Galaxy lensing and the fixed host mass

Checkpoint joint-1, base b53f9e57cfe7e4ca6d2c9b61e909580d5bab6969. Exploratory calculation after seeing ISO1. Both calibrations are evaluated separately. The empirical comparison uses the project's existing Figure 3 test.

**Changing the shape of the host alone fails under either adopted environment prescription.** A positive mass distribution fails even when the entire inner rotation-curve constraint is released. A smooth extra component common to the four mass bins does fit the central case. Its required amplitude and width are measured here. Its origin remains open.

## Profile-independent bound

Let \(E_i\) be the entire ISO1 environment and offset-host correction in cell \(i\), held fixed. Let \(H_i\) be the excess surface density from the centered lens. In the project's ordinary weak-lensing projection,

\[
H(R)=\frac{M_{\rm cyl}(<R)}{\pi R^2}-\Sigma(R)
\le \frac{M_{\rm tot}}{\pi R^2}.
\]

The inequality uses nonnegative projected surface density and finite total mass. Azimuthal averaging suffices. If the host is entirely inside the circle the inequality is an equality. It applies even if the distribution extends beyond turnaround, changes the profile inside the third caustic or is nonspherical. With positive fixed stack weights it gives a ceiling \(u_i=\langle M_b(1+X)\rangle_i/(\pi R_i^2)\). Here \(X\) is RGK1's **total** cold-host share at the corresponding mass node, including the material outside the third caustic. The stack uses the same occupied histogram cells, type corrections and nearest-grid rule as ISO1. The central canonical mean masses are 1.105, 3.327, 5.690 and 8.823 trillion solar masses. Units follow KRR1 at \(h_{70}=1\), with R converted from Mpc to pc.

For \(s=d-E-u\), covariance \(C\), and any \(w\ge0\) normalized to \(w^TCw=1\), Cauchy–Schwarz gives

\[
\chi^2=(d-E-H)^TC^{-1}(d-E-H)\ge [\max(0,w^Ts)]^2.
\]

The stored witness can be checked using just multiplication, its entries and the data. Optimization only improves the bound. Independently minimizing over all 48 nonnegative slacks \(u-H\) reproduces the dual bound to relative tolerance \(10^{-8}\). This enlarged class permits mutually incompatible radial profiles. KRR1 requires \(\chi^2\le73.683\) and five amplitude tests. Failure of the first condition suffices.

| Calibration and correction | ISO1 χ² | Lower bound | Necessary common mass factor | Best free gain on host | Best free gain on total |
|---|---:|---:|---:|---:|---:|
| Canonical central | 199.11 | 123.87 | 1.32125 | 82.95 | 94.44 |
| Alternative central | 195.83 | 123.79 | 1.32077 | 84.72 | 96.32 |
| Canonical favourable | 186.21 | 112.97 | 1.23352 | 95.82 | 101.56 |
| Alternative favourable | 189.37 | 112.95 | 1.23340 | 97.94 | 103.62 |

The common factor numerically solves for the first crossing of the χ² threshold after multiplying every ceiling by that factor and recomputing the dual. The feasible set expands monotonically. These are necessary conditions in the independent-cell relaxation. A single fixed witness already requires factors 1.275 or 1.220. With unchanged masses, an extra signal \(A\) must satisfy \(w^TA\ge w^Ts-\sqrt{73.683}\), at least 2.54 or 2.04 respectively in witness units. This is a constraint on the missing environment or photon response. Its magnitude is a sensitivity calculation for the existing test.

The last two columns are a **separate** least-squares calculation on the original ISO1 profiles. Allow an arbitrary independent real multiplier at each of the 12 projected radii, identical across all four stellar-mass bins, on the centered host or the entire ESD. The minimized χ² already exceeds the original threshold even before accounting for fitted parameters. A spatially varying three-dimensional metric slip can project differently across mass bins and lies outside this argument.

## Sensitivity of the bound

The published multiplicative bias is divided out of both data and covariance, as in the [release notes](../../../real_research/data/lensing_rar/brouwer2021_rar_README.txt). Independent reconstruction by covariance row labels and scaling by per-cell errors gives correlation eigenvalues 0.930–1.363. Dropping correlations would raise the bounds to 132–157. Uniform amplification of the errors by factors of at least 1.296 (central) or 1.238 (favourable) is required to dissolve the respective bounds. ISO1's original χ² scores are reproduced within \(10^{-6}\). The numerical host projection beyond the largest occupied turnaround radius agrees with the exact point-mass ceiling to 0.031%.

The radii agree to \(5\times10^{-5}\) relative with the arithmetic midpoints of 15 logarithmic annuli from 0.03 to 3 Mpc. Holding the environment vector fixed, replace \(R^{-2}\) in the ceiling by the area average \(2\ln(b/a)/(b^2-a^2)\) in each annulus \([a,b]\). The smallest lower bound across the four cases is 111.41. For **any** within-annulus weights with mean radius equal to the tabulated radius in each host mass class, convexity gives the upper envelope \(((b-R)/a^2+(R-a)/b^2)/(b-a)\). The smallest bound is then 99.31. Allowing even the mean to vary arbitrarily gives the weaker inner-edge ceiling \(a^{-2}\) and floors 54.77–65.70, insufficient to exclude the relaxation. Actual source-pair weighting and radial variation of the environment are outside these sensitivity calculations.

**Interpretation.** This result is conditional on the adopted stack, its calibrated masses, the fixed environment vectors and the supplied analytical covariance. ISO1 reconstructs 181,477 isolated lenses whereas B21 reports 259,383, and uses approximate photometric isolation. Every nonzero witness entry is beyond 0.3 Mpc, where the authors flag possible contamination. The analytical covariance accounts for shared source contributions. It does not propagate uncertainty in the reconstructed sample or environment. A new universal formation law would generally change the neighbors as well, requiring recomputation of \(E\). [Brouwer et al., §2.1 and Fig. 3](https://arxiv.org/pdf/2106.11677) · [ISO1 selection audit](../../ISO1_g11a_isolation_selection/RESULT.md)

## How much extended signal fits?

An additive Plummer density \(3Ma^2/[4\pi(r^2+a^2)^{5/2}]\) gives \(\Delta\Sigma=MR^2/[\pi(R^2+a^2)^2]\). Its suppression at small R preserves the inner ESD to leading order. Fit one positive M and one core scale a to the **same** 48 values across all four bins. The amplitude is profiled analytically, with a 151-node scale scan on [0.05, 5] Mpc and local refinement. Independent line-of-sight integration checks the analytic projection at all 12 radii for a 0.6 Mpc core.

| Correction and calibration | Mass (trillion solar masses) | Core (Mpc) | Fitted χ² | Largest absolute group residual (σ) |
|---|---:|---:|---:|---:|
| Central canonical | 7.825 | 0.708 | 59.46 | 1.24 |
| Central alternative | 8.028 | 0.729 | 58.87 | 0.49 |
| Favourable canonical | 4.930 | 0.590 | 99.22 | 1.75 |
| Favourable alternative | 5.015 | 0.608 | 105.73 | 1.95 |

For comparison, scaling the extra mass in proportion to the original host budget gives χ² ≥95.24 in the tested fits. The central equal-amplitude fit identifies a possible **shape of a conditional environment excess**. Assigning this whole mass as an independent new halo around every galaxy violates the fixed host budget. Correlated matter could contribute to multiple lens stacks and would require explicit accounting in a volume. The fit used data already inspected, and carries no independent validation or change to the registered decision.

There is a further dynamical obstruction for this particular profile. For bound particles in a Newtonian isotropic stationary distribution with nonnegative distribution function \(f(\epsilon)\), relative gravitational potential \(\Psi\) and binding energy \(\epsilon=\Psi-v^2/2\), integrating over velocities gives

\[
\rho=4\pi\sqrt{2}\int_0^\Psi f(\epsilon)\sqrt{\Psi-\epsilon}\,d\epsilon .
\]

Take any finite energy interval with positive integrated weight, ending at \(B\). For \(\Psi>B\), its contribution bounds the density below by a positive constant times \(\sqrt{\Psi-B}\). The ISO1 point-baryon idealization makes \(\Psi\) diverge as \(r^{-1}\) at the origin. Therefore an exact finite Plummer core continued to zero cannot be this particular isotropic equilibrium. A resolved baryon profile, central cusp, anisotropy or a conditional environmental signal changes the problem. This argument concerns only the Newtonian continuation to a point core and proves no instability of extended galaxies.

## Reproduction

From repository root, run the following separately. Both print results unless given a new output filename. The second reads the first run's recorded vectors.

```sh
python3 -B closure_2026_12_03/CODEX_joint/galaxy/bound.py
python3 -B closure_2026_12_03/CODEX_joint/galaxy/extensions.py
```

The [bound manifest](run/manifest.json) and [sensitivity manifest](sensitivity/manifest.json) record the input hashes, runtime, commands and results. Both validated. All numerical values are floating-point calculations. The profile inequality and witness argument are analytic.
