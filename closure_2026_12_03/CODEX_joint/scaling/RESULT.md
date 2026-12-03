# A shared finite lensing profile for galaxies and clusters

Exploratory checkpoint joint-1, base b53f9e57cfe7e4ca6d2c9b61e909580d5bab6969. Both calibrations enter the search as separate constraints. All shape choices follow inspection of the outcomes.

## Best common candidate and its limitations

Let \(M\) be the baryon mass, \(V^2=\sqrt{GM a_0}\), \(b=0.25\,(M/(5\times10^{10}M_\odot))^{1/6}\) Mpc and \(c=b+1.43\) Mpc. The two lengths and the mass exponent are selected empirically. Here \(c\) denotes a radius. For a compact source add the following effective density to the existing Weyl potential source

\[
\rho_D=\frac{V^2}{4\pi G}\left(\frac1{r^2+b^2}-\frac1{r^2+c^2}\right).
\]

This is the difference of two cored isothermal distributions, with positive density and finite mass. The proposed extension to a resolved spherical galaxy or cluster inserts the **enclosed** baryon mass \(M_b(<r)\) into the cumulative law

\[
M_D(<r)=\frac{V^2}{G}\left[c\arctan\frac r c-b\arctan\frac r b\right].
\]

For extended sources differentiate the entire expression, including the mass dependence. For a compact source line-of-sight integration gives

\[
\Delta\Sigma_D=\frac{V^2}{4G}\left[K(R,b)-K(R,c)\right],
\qquad K(R,b)=\frac{R^2}{\sqrt{R^2+b^2}(b+\sqrt{R^2+b^2})^2}.
\]

ISO1 treats central baryon sources as points. The implementation averages the nonlinear kernel over its full occupied mass histogram by type, including the calibrated mass shifts. The projection uses \(A=V^2/(4G)\) in units \(M_\odot\,\mathrm{Mpc}/\mathrm{pc}^2\), with pivot values 1.44864 and 1.59252. The fitted \(a_0\) normalization enters these numbers.

| ISO1 galaxy case | Canonical χ² | Alternative χ² |
|---|---:|---:|
| Central with new centered response only | 62.989 | 62.705 |
| Central with new exterior neighbor and offset-host responses | 73.614 | 73.635 |
| Same with new terms averaged uniformly in annular area | 73.416 | 73.375 |
| Also include neighbors inside turnaround | 87.794 | 99.899 |
| Favourable mass and two-halo corrections, centered addition only | 119.718 | 135.031 |

The first three rows meet both the original 73.683 cutoff and all five amplitude checks. The corresponding resolved cluster calculation, including miscentering and reduced shear, gives maximum \(|Z|=1.902\) rounded up, across the 15 keys, two values of \(h\), two stellar fractions, and both calibrations. These are related evaluations of the same cluster data. [Full cluster replay](../cluster/width/result.json)

**The second row clears the numerical threshold by only 0.048 on the alternative calibration.** For perspective, using 45 degrees of freedom instead of 48 for the two lengths and one exponent would lower the threshold to 69.957. This illustration omits model selection and the joint use of both datasets. An independent sample would be needed to calibrate the result. The central stack is also approximate, and the largest residuals are sensitive to isolation and environmental modeling. [Galaxy selection and covariance analysis](../galaxy/RESULT.md)

The asymptotic effective mass is \(\pi V^2(c-b)/(2G)\), or 13.02/14.31 trillion solar masses at the pivot, in addition to the original mass budget. A literal extra mass would violate the host allocation. An effective change to the gravitational potentials would require equations for its source, its effect on massive bodies and how multiple sources combine. The sums in the table use a **linear** environmental approximation on top of a nonlinear single-source response. In particular, grouping two equal baryonic sources at one position gives a different asymptotic mass (by a factor \(\sqrt2\)) from adding their individual profiles. A dynamical prescription for resolving this ambiguity is essential.

## Positivity for a resolved source

For this fixed width \(D=c-b\), write the square bracket in the cumulative law as

\[
\int_0^D F\!\left(\frac r {b+t}\right)dt,
\qquad F(z)=\arctan z-\frac z {1+z^2}.
\]

Here \(F'(z)=2z^2/(1+z^2)^2\ge0\) and \(zF'(z)\le3F(z)\), obtained by bounding the denominator of the integral defining \(F\) by its endpoint value. At fixed radius the derivative of \(\sqrt M F(z)\) with respect to \(\ln M\) is \(\sqrt M[F(z)/2-bzF'(z)/(6(b+t))]\ge0\). At fixed mass the derivative with respect to radius is also nonnegative. Thus every nondecreasing enclosed baryon profile yields a nondecreasing additional enclosed mass. The value extends continuously to zero mass. This is a static positivity condition. It leaves kinetic stability and nonlinear collapse open.

## Search and checks

The initial search added the single cored isothermal kernel to the centered galaxy and cluster profiles, using the cluster baryon mass inside \(R_{500}\). Computing the response for each cluster retained its measured gas mass, geometry, catalog weights and stellar fraction. Constrained minimization used the largest of \(\sqrt{\chi^2/73.683}\) and \(|Z|/2\) over all required scores. Bounded local SLSQP in the ranges recorded in the script gave 1.080 with fixed amplitude, 0.950 with a free factor (about 0.791), and 0.949 also freeing the mass power. These describe local search outcomes. An untruncated distribution has infinite total mass.

Two preliminary finite profiles used the original amplitude. Taking \(c=6.5b\) with the same \(b\) as above gave central galaxy scores 64.54/64.74 and maximum linear cluster \(|Z|=1.753\) with \(M_{b,500}\), rising to 3.386 with integrated cluster baryon mass. The enclosed-mass nonlinear cluster replay reached 2.251 and the exterior-neighbor galaxy scores reached 75.63/76.29. Taking \(b=0.23\,(M/(5\times10^{10}M_\odot))^{1/5}\) Mpc and \(c=b+1.20\) Mpc gave central scores 62.34/62.26 and maximum linear cluster \(|Z|=1.868\) with integrated mass, rising to 2.644 with \(M_{b,500}\). This sensitivity motivated the resolved test and fixed-width search above. Nearby parameter adjustments had little effect on the marginal galaxy result. [Initial search](run/result.json) · [Environment checks](neighbor/result.json)

The displaced-shear calculation integrates the source tangential shear with the spin-two angular projection factor. A second angular integral uses the deflection flux across the circle minus the local surface density. The two agree to absolute tolerance \(2\times10^{-6}\) for every unit-amplitude component. Raising the angular quadrature from 64 to 128 nodes changes the fixed-width χ² by less than \(10^{-6}\). Baseline ISO1 vectors remain fixed in the annular test. The linear cluster test checks slope coefficients independently by solving the temperature regression. The direct density projection check compares quadrature with the analytic kernel at all twelve galaxy radii. Numerical tests use double precision.

Run from repository root with Python, NumPy, SciPy and Astropy. Each script prints its results or accepts a fresh output filename as its first argument.

```sh
python3 -B closure_2026_12_03/CODEX_joint/scaling/joint.py
python3 -B closure_2026_12_03/CODEX_joint/scaling/neighbors.py
```

The input hashes and commands are in the [search manifest](run/manifest.json) and [neighbor manifest](neighbor/manifest.json). The full cluster replay has its own [manifest](../cluster/width/manifest.json).
