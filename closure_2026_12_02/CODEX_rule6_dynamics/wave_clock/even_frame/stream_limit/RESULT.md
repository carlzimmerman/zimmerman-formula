# What survives the short-wavelength limit of two crossing streams?

Large wave mass alone does not give a closed collisionless law for the orientation-even action. Two smooth sequences of Cauchy data with the same limiting quadratic phase-space density have different limits for the **physical Noether charge**. The missing information is the local distribution of the interference phase and intensities. An exact family of nonlinear wave trains confirms that a charge correction persists in solutions through true nodes. At \(10^5Y_{\rm cos}\) and 144 km/s per stream it is \(1.154\times10^{-8}\) of the canonical charge at every mass.

For prescribed equal-speed counterstreams, the net flux through a fixed surface is always within **5.009%** of the canonical flux, pointwise. Across 108 tested combinations of the two calibrations, its beat-averaged correction is at most \(4.91\times10^{-6}\) of the unsigned streaming flux. On smooth intensity envelopes the largest measured spatial stress-gradient correction is **3.27%** of the characteristic streaming stress divided by the envelope scale. These results exclude an orders-of-magnitude *instantaneous flux conversion at fixed carriers*. A change in orbital populations, caustic radius or accumulated delivery requires evolving the field and gravity. [Calculation](check.py) · [Numerical results](results.json)

## Exact principal average for prescribed carriers

Use a prescribed local Minkowski metric and smooth frame at rest. Remove the common normalization \(1/(2K)\). Let \(q(Y)^2=2V'(Y)\), \(q_s=1+\lambda_D^{-1/2}\), \(F(t)=\sqrt{1+t^2}-1\), \(g(z)=[1-4(z-1)^2]_+^4\), \(l(s)=s/(1+s)\), \(R=F(z-1)-\epsilon g(z)l(s)\), \(\epsilon=10^{-4}\) and \(\alpha=.05e^{-Y_s/Y}\). Work on the native D0 law. With \(k=q_s\gamma\beta\), \(\omega=q_s\gamma\), the positive-frequency prescribed jets are

\[
 \Psi_m=e^{-im\omega t}(a e^{imkx}+b e^{-imkx}),\quad
 \bar Y=a^2+b^2,\quad Y=\bar Y+2ab\cos(2mkx),\quad
 P=k(a^2-b^2)/Y,\quad z=(\omega^2-P^2)/q^2,\quad s=P^2/q^2 .
\]

The canonical Cartesian kinetic term includes the amplitude gradients: \(\langle|\Psi_x/m|^2\rangle=k^2\bar Y\) even when \(a=b\), for which \(P=0\) almost everywhere. Angle brackets denote a full spatial fringe average. On any smooth test window at fixed nonzero \(k\) a periodic continuous function of the fringe converges weakly to this mean by integrating its bounded periodic zero-mean primitive. For smooth slow envelopes the same averaging holds locally away from stationary beat phase, by partitioning into cells with many fringes and small envelope variation. At fixed physical \(Y_s>0\), the actual Cartesian jet functions are continuous through \(Y=0\). For an interval of width \(L\) at constant amplitudes the error of a period average is bounded by its oscillation times \(\pi/(m kL)\), by separating complete periods and the end remainder. At \(10^{-20}\) eV and 144 km/s the spatial fringe is about 4.18 pc, so a 1 kpc cell has this deterministic bound below 0.0042 times the observable’s full oscillation. The averaging result concerns the displayed jets; nonlinear evolution of trial jets is a separate hypothesis. [Action](../RESULT.md) · [Node extension](../AUDIT.md)

Set
\[
 U=\frac{q_s^2Y}{2}-V(Y)+\frac{Yq^2\alpha}{2}R.
\]
The average quadratic on-shell action is zero, so \(\langle U\rangle\) is the full principal-action correction. Differentiation **before** averaging gives the corrections below relative to the quadratic saturated-mass dust streams. The total canonical energy and momentum baselines are \(\bar Y\omega^2\) and \(\omega k(a^2-b^2)\), and the longitudinal baseline stress is \(\bar Y k^2\).

| Prescribed-frame observable | Additive correction |
|---|---|
| Charge density | \(\langle Y\alpha R_z\omega\rangle\) |
| Spatial charge flux | \(\langle Y\alpha(R_z-R_s)P\rangle\) |
| Energy density | \(\langle Y\alpha R_z\omega^2-U\rangle\) |
| Translation momentum density | \(\langle Y\alpha R_z\omega P\rangle\) |
| Longitudinal stress | \(\langle Y\alpha(R_z-R_s)P^2+U\rangle\) |
| Each transverse stress | \(\langle U\rangle\) |
| Source for a uniform frame rapidity variation | \(-\langle Y\alpha R_s\omega P\rangle\) |

These follow from the wave time-translation and spatial-translation identities. In particular the energy flux is \(\omega j^x\). The energy flux and momentum can differ on an externally held frame by the displayed tilt source with its corresponding sign convention. The full metric source would include the constrained frame and its equation. The connected interaction can separately be read as the two-stream value minus the sum of independent single-stream values at the same respective intensities and momenta. In particular the nearly constant D0 saturated pressure is counted once in the actual overlap and twice by such an independent-stream sum.

For all fringes, \(|g'|\le16\), \(|R_z|\le1.0016\), \(|R_s|\le10^{-4}\). Since \(YP=k(a^2-b^2)\), the **pointwise** flux is its canonical value times \(1+\alpha(R_z-R_s)\in[0.949915,1.050085]\). At equal amplitudes the two fluxes vanish identically, including at Cartesian nodes. The same bounds keep the charge sign positive. A second exact identity is \(\langle YP^2\rangle=k^2|a^2-b^2|\), by the integral of \(1/Y\) for unequal amplitudes and by direct evaluation at equal amplitudes.

## Why the quadratic phase-space density loses information

Take \(a=b\) and compare the coherent data above with a sequence of alternating small strips, one occupied only by a right-moving carrier and the next only by a left-moving carrier, each at intensity \(\bar Y\). Smooth each interface on a scale \(w_m\) with \(m^{-1}\ll w_m\ll\ell_m\ll1\), where \(\ell_m\to0\) is the strip spacing. For instance use \(w_m=m^{-1/2}\) and \(\ell_m=m^{-1/4}\) in fixed macroscopic units. Set \(\partial_t\Psi_m=-im\omega\Psi_m\) on the comparison slice. The interface volume fraction and the scaled derivative of the cutoffs vanish. For smooth phase-space tests the carrier interference averages out and each sign occupies half the volume, yielding the same ordinary semiclassical Wigner measure \(\bar Y[\delta_{+k}+\delta_{-k}]/2\) for both data sequences. Equivalently one can localize each envelope to a momentum band of vanishing width around its carrier: its scaled gradient norm tends to zero, and the bands are separated by \(2k\). These are smooth admissible wave initial data on the prescribed frame.

In the coherent sequence \(P=0\) between nodes; on the constructive half-fringe \(Y\ge\bar Y\), \(z-1\ge k^2/q_s^2\), and \(R_z=(z-1)/\sqrt{1+(z-1)^2}>0\). This half alone gives a charge excess over \(0.0249\beta^2\) at the two tested densities and speeds. Each segregated carrier instead has \(z-1=(q_s^2-q(\bar Y)^2)/q(\bar Y)^2\). At \(\bar Y=10^5Y_{\rm cos}\) its magnitude is below \(3\times10^{-18}\) on both fits; \(g'\) is proportional to \(z-1\). The limiting charge difference at 144 km/s is \(1.1536\times10^{-8}\bar Y\omega\). It remains when the strip size and fringe spacing vanish. No functional of just this quadratic measure can reproduce the weak physical charge of all such initial data; an oscillation measure retaining the jet distribution does recover it. This is a local obstruction to a universal phase-space closure. The analogous geometric-optics literature proves propagation results for specific weakly nonlinear Schrödinger equations with their own scalings. [Carles, Dumas and Sparber](https://arxiv.org/abs/0902.2468)

## Stresses, forces and their size

Use \(Y_{\rm cos}=I_0/q_D(I_0)\) separately on each calibration. The grid spans mean intensities \(10^3,10^5\) times this value, speeds of 30, 144 and 500 km/s **per stream**, and field-amplitude ratios 0.1, 0.5, 0.9, 0.99, 0.997, 0.999, 0.9997, 0.9999 and 1. The resulting 108 combinations include the finite-density troughs where \(P\) is large at almost equal amplitudes, as well as exact nodes. The microscopic beat force has zero average for constant carriers. For variable envelopes, let \(Y_1=a^2,Y_2=b^2\) independently satisfy \(|\partial_x\ln Y_i|\le1/L\) with local momenta fixed. The coefficient
\[
 B_P=\sum_i |\partial_{\ln Y_i}\delta T^{xx}|/(\bar Yk^2)
\]
bounds the magnitude of the excess spatial momentum force \(-\partial_x\delta T^{xx}\) in units of \(\bar Yk^2/L\). No lower bound on the actual dust stress gradient is assumed. The two-mode averaged-action projection also yields the first perturbative detunings \(\delta\omega_i=-\partial_{Y_i}\langle U\rangle/\omega\) on fixed carriers. Their spatial gradients would enter a modulated carrier's momentum equation. Neither diagnostic supplies a uniform error bound on a time-dependent modulation or a caustic.

| Canonical mean / \(Y_{\rm cos}\) | km/s | \(b/a\) | Excess charge / dust charge | Excess parallel stress / streaming stress | \(B_P\) |
|---:|---:|---:|---:|---:|---:|
| \(10^3\) | 30 | .997 | \(5.00\times10^{-10}\) | .15239 | .03263 |
| \(10^3\) | 144 | .5 | \(4.61\times10^{-9}\) | .006624 | .00000260 |
| \(10^3\) | 144 | .999 | \(1.15\times10^{-8}\) | .006612 | .000752 |
| \(10^5\) | 144 | .1 | \(2.28\times10^{-10}\) | .00006867 | .00000250 |
| \(10^5\) | 144 | .9997 | \(1.15\times10^{-8}\) | .00006432 | .01639 |
| \(10^5\) | 144 | 1 | \(1.15\times10^{-8}\) | .00006621 | \(8.32\times10^{-9}\) |
| \(10^5\) | 500 | .9997 | \(1.39\times10^{-7}\) | .000002852 | .02059 |

The largest absolute charge and energy corrections are respectively \(1.391\times10^{-7}\) and \(1.391\times10^{-7}\) of their dust baselines. Subtracting both single-stream pressures can leave a sizeable connected stress, up to 0.15283 of streaming stress, partly because the saturated D0 offset \(2\mu^2/\lambda_D\) is almost constant wherever either stream is dense. A spatially constant pressure produces no net force. Near equal but unequal amplitudes, variations of the narrow trough give much larger envelope derivatives than at an exact node: at \(10^5Y_{\rm cos}\), 144 km/s and ratio .9997 the two projected shifts are respectively \(-.00947\beta^2\) and \(+.00947\beta^2\). The outputs report the signed action, canonical momentum, transverse pressure, tilt, and independent-stream subtraction for each row. [Grid and force coefficients](results.json)

## Exact finite-m train through nodes

For a check on actual matter evolution choose \(\Psi=f(\xi)e^{-im\omega t}\), \(\xi=mx\), with real signed \(f\). Spatial Noether flux and tilt source vanish. The phase equation is satisfied. Between the nodes put \(L(Y)=Y\omega^2/2-V(Y)+Yq^2\alpha F(\omega^2/q^2-1)/2\). The amplitude equation and its first integral continue smoothly across zero,
\[
 f_{\xi\xi}+2L_Y(f^2)f=0,\qquad f_\xi^2/2+L(f^2)=L(A^2).
\]
Since \(\omega>q_s\), the standing-wave force factorization gives \(2L_Y>0\). The regular orbit swings between \(\pm A\), crossing nodes with nonzero derivative. Its period in \(\xi\) is \(4\int_0^A df/\sqrt{2[L(A^2)-L(f^2)]}\). Set \(A^2=2\bar Y\) and denote its fundamental wavenumber by \(\kappa\). Averaging with this dwell time directly gives the physical mean charge, \(T^{xx}=L(A^2)\), and changes in phase-space populations. The anti-periodic half-cycle contains only odd spatial harmonics. Parseval bounds the total intensity fraction of \(|n|\ge3\) by \((\langle f_\xi^2\rangle/[\kappa^2\langle f^2\rangle]-1)/8\). The scaled ODE and the averages contain **no wave mass**. [Positive force factorization](../standing_wave/RESULT.md)

| Canonical \(\bar Y/Y_{\rm cos}\) | km/s | \(\kappa/k-1\) | Charge correction / quadratic charge | \((T^{xx}-\langle f_\xi^2\rangle)/\langle f_\xi^2\rangle\) | Upper bound on higher-harmonic intensity |
|---:|---:|---:|---:|---:|---:|
| \(10^3\) | 30 | .0001181 | \(5.01\times10^{-10}\) | .15215 | \(1.17\times10^{-6}\) |
| \(10^3\) | 144 | \(5.42\times10^{-6}\) | \(1.15\times10^{-8}\) | .006606 | \(2.45\times10^{-9}\) |
| \(10^5\) | 144 | \(8.32\times10^{-9}\) | \(1.15\times10^{-8}\) | .00006620 | \(<3\times10^{-14}\), approximate numerical bound |

The train is an exact scalar solution on a prescribed local geometry; it has no net transport and models no isolated halo. With unequal amplitudes, the free two-carrier expression gives actual initial observables; treating that expression as an exact nonlinear trajectory would omit generated harmonics and secular phase shifts. A controlled delivery prediction would require a transported oscillation distribution or a converged field evolution through the folds, with varying velocity, gravity and the aperture motion. The exact fixed-carrier bound cannot control the later carrier distribution. [Earlier collisionless comparison](../../cold_fold/RESULT.md)

Run `python3 -B check.py` here. Composite Gauss–Legendre quadrature resolves the node trough on geometric subintervals. The equal-rate train has an independent first-integral quadrature. The replay checks the exact \(\langle YP^2\rangle\) identity, quadrature refinement, and a fourfold reduction of the intensity finite-difference step.
