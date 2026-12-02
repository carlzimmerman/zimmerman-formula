# Cold charge at a gravitating third fold

The earlier isolated Gaussian cloud can supply the compact-galaxy charge required **at the moving third fold's own radius**. At the first arrival of the archived charge inside 74.55 kpc, the finest collisionless calculation places that fold at 36.78–37.67 kpc. Its cold mass is 1.51 times the compact-galaxy demand at that radius. Its gravitational acceleration is 3.55–3.62 times the law evaluated with the baryons actually there. The 74.55-kpc aperture is still single-stream. The third fold reaches that aperture later, when it contains about 1.40 times the archived target. [Numerical results](results.json)

## Initial data and interpretation

The original sphere supplies the initial data and units. Its cold stock is \(M=1.1248008\times10^{12}M_\odot\), its Gaussian scale is \(L=234\) kpc, its velocity unit is \(V=\sqrt{GM/L}=143.784\) km/s and its time unit is \(L/V=1.59130\) Gyr. Initially the cold radial velocity is zero. The cumulative mass fraction inside the material label \(q=r/L\) is
\[
 F(q)=\operatorname{erf}(q/\sqrt2)-\sqrt{2/\pi}\,q\,e^{-q^2/2}.
\]
The baryons share its shape, have mass \(M/5.41\), and start on circular orbits in the common initial Newtonian field, with isotropic orbital planes. Both species gravitate and move. Each parcel's assigned conserved mass comes from this fixed Gaussian stock. The evolution has no mass injection, absorption or condition on fold number. The Hubble expansion, an initial perturbation spectrum, the clock's polarization sector, and the formation history of the isolated cloud are outside these equations. [Archived initial data](../sphere/sphere.py) · [Original experiment](../sphere/RESULT.md)

The comparison galaxy with \(\log_{10}(M_b/M_\odot)=10.45\) supplies its archived \(R_*=74.5510654\) kpc and \(C_*=3.1054909\times10^{11}M_\odot=0.27609252M\). Both enter only in diagnostics. This cloud's total baryon mass is 7.38 times the comparison galaxy's compact baryon mass. The observation supplies no launch time or dynamical crossing time. All reported crossings are searches through the trajectory initialized at \(t=0\). Insufficient or excess enclosed stock, the acceleration at a boundary, persistent capture and a galaxy rotation curve are distinct observables. [Archived radius and target](../../curvature_clock/patch/fold_stock.json) · [Seed mass](../../mixed_dbi_angular/result.json)

The cold system is the radial Vlasov–Poisson comparator to the older Schrödinger–Poisson sphere. At \(mc^2=10^{-20}\) eV, \(\hbar/(mLV)=5.6981\times10^{-6}\), giving a de Broglie wavelength of 8.378 pc at the velocity unit. The cold equations contain no wave mass. Focusing through the centre can invalidate a simple small-dispersion expansion. The calculation gives no error bound for that finite-mass wave or for the orientation-even completion, and the numerical central length is not a physical wave regulator.

## Three independent comparisons

Write \(C\) and \(B\) for enclosed cold and baryon masses in units of \(M\), \(r\) in units of \(L\), and \(A=a_0L^2/(GM)=32.69154\). For a specified baryon mass \(b\), the instantaneous local-law cold mass is
\[
 C_{\rm law}(b,r)=\sqrt{b^2/4+A b r^2}-b/2.
\]
The compact comparison fixes \(b=10^{10.45}M_\odot/M\), equivalently \(C_{\rm law}=b[\operatorname{hypot}(1/2,r/r_M)-1/2]\) with physical \(r_M=6.47829\) kpc. At the native radius this agrees with the archived target to one part per million using the original sphere's rounded \(a_0\). The cloud comparison instead evaluates \(g/g_{\rm law}=(B+C)/(B+C_{\rm law}(B,r))\) using its evolving measured \(B\). This is the unsoftened Newtonian force inferred from enclosed mass. The finite-shell force carries the extra factor \((1+h^2/r^2)^{-3/2}\), within 0.0024% of unity at the finest run’s two early third radii. The third column below compares to the **fixed archived mass**. The fourth and fifth evaluate the two local laws at the **measured fold radius**.

| Finest Hamiltonian run | Third radius, kpc | \(C(R_3)/C_*\) | \(C(R_3)/C_{\rm law}(b,R_3)\), compact | \(g/g_{\rm law}\) at \(R_3\), cloud | \(C(R_*)/C_*\) |
|---|---:|---:|---:|---:|---:|
| \(t=2.270\) | 36.780 | 0.7146 | 1.5143 | 3.6201 | 0.99737 |
| \(t=2.275\) | 37.671 | 0.7326 | 1.5126 | 3.5453 | 1.00774 |
| \(t=2.350\) | 49.454 | 0.9894 | 1.5248 | 2.8051 | 1.16418 |
| \(t=2.355\) | 50.317 | 1.0067 | 1.5230 | 2.7621 | 1.17462 |
| \(t=2.460\) | 73.421 | 1.3834 | 1.4056 | 1.9355 | 1.39067 |
| \(t=2.465\) | 74.568 | 1.4007 | 1.4004 | 1.9069 | 1.40061 |

The first two rows bracket the fixed-aperture mass crossing. All eight calculations put it in \([2.270,2.275]\), or 3.612–3.620 Gyr after launch. A linear time interpolant gives 2.271270 in the finest run. At the ends of this bracket the fixed aperture holds \(8.61\)–\(8.72\times10^9M_\odot\) of baryons. Matching the local force there at exactly \(C=C_*\) requires \(B=C_*^2/(A R_*^2-C_*)=2.81839\times10^{10}M_\odot\) after unit conversion. The measured fixed-aperture force ratio is 1.734–1.740. The two middle rows bracket the first sampled time that the **moving** fold encloses the archived target. The last two bracket the first sampled entry of that fold into the native aperture. The final row directly tests the nearly coincident radii (difference 0.0173 kpc). Aperture growth can sweep existing cold mass. These measurements use enclosed charge and supply no residence-time or net-capture criterion.

## Resolution and central-force dependence

Each Hamiltonian case represents signed cold radii and baryon orbital motion with positive shell masses. For distinct radii the pair potential is \(-Gm_im_j/\sqrt{\max(r_i,r_j)^2+h^2}\); a coincident shell uses the mean force and its own half self-energy. Enclosed mass is obtained by sorting the live radii for every force evaluation. Kick–drift–kick is second order away from force discontinuities at shell crossings. The base step in the five main cases is respectively 0.00025, 0.000125, 0.0000625, 0.00003125 and 0.000025, with steps four times larger before \(t=1.8\). Initial label extent is \(10L\). The independent grid method deposits the moving piecewise-affine material elements continuously, uses a linearly interpolated enclosed-mass force, and interpolates the force to zero at the centre. [Rank solver](rank.cpp) · [Continuous-element force solver](sheet.cpp)

The third fold is the outermost change from five to seven physical streams when scanning inward. Each count solves both signed material equations \(x(q)=\pm r\). Direct preimage counts on either side of every reported positive Hamiltonian edge verify exactly five and seven. The outermost fold used below is the largest positive local maximum of \(|x(q)|\). For the enclosed-charge diagnostic each element uses its initial analytic Gaussian mass and its evolved affine signed map. The direct sum over gravitating point masses gives \(0.73273 C_*\), compared with the element result \(0.73257 C_*\), at \(t=2.275\) in the finest run.

| Labels per species | Central length \(h/L\) | Interpolated time of fixed mass crossing | \(R_3\) at \(t=2.275\), kpc | First sampled \(R_3\ge R_*\) | \(C(R_*)/C_*\) then | \(g/g_{\rm law}\) at \(R_*\) then | Max. fractional energy error |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4,000 | .01 | 2.271485 | 6.90 | 2.585 | 1.599 | 1.922 | .000703 |
| 8,000 | .005 | 2.271325 | 27.13 | 2.585 | 1.588 | 1.910 | .000527 |
| 16,000 | .0025 | 2.271284 | 30.95 | 2.535 | 1.518 | 1.918 | .000540 |
| 32,000, same step | .0025 | 2.271282 | 30.96 | 2.535 | 1.519 | 1.918 | .000183 |
| 16,000, half step | .0025 | 2.271284 | 30.78 | 2.535 | 1.519 | 1.919 | .000177 |
| 32,000 | .00125 | 2.271273 | 33.54 | 2.460 | 1.383 | 1.895 | .000129 |
| 64,000 | .000625 | 2.271270 | 37.67 | 2.465 | 1.401 | 1.907 | .000574 |
| 16,000, continuous grid | .0025 mesh | 2.271269 | 36.75 | 2.505 | 1.473 | 1.920 | .1544 |

The continuous grid's energy drifts by 2.22% through the fixed-aperture event and by 15.44% over its full run. Its agreement on first arrival supplies an independent discretization check there. The Hamiltonian runs have at most 0.026% energy error through first arrival. The finest pair agrees to \(2.8\times10^{-6}\) time units on its fixed-mass time interpolant. At fixed central length .0025, separately doubling label counts and halving time steps preserves the bracket of the later edge crossing. Changing the central force length shifts that later time and its radius, and halving the number of retained material labels twice changes the finest run's third radius at 2.465 from 74.57 to 70.31 kpc. The appearance of a five-to-seven crossing near the native radius, excess cold stock and excess force recur in all cases. Its zero-softening time, exact rank radius and continuum central continuation remain unresolved. No age, model switch or final radius was supplied to the integrators. [Full endpoint and convergence data](results.json)

## Interval bound on the finite material sheets

The diagnostic with its widest spatial margin needs no third-rank decision. On the sampled \(\pm5\%\) fixed-target mass window \(2.250\le t\le2.295\), the largest fold in the finest run stays below \(0.6891R_*\) and its enclosed cold mass below \(0.8785C_*\). The other seven methods give smaller maxima. Positivity implies the identical upper bounds for any interior fold on these samples.

A separate check covers **every integration drift** on two Hamiltonian sheets. For \(0\le t\le2.300\), the minimum element slope \(\partial_q x\) for \(q\ge1.05\) exceeds 0.8805. In \(2.245\le t\le2.300\), every signed position with \(q\le1.05\) has magnitude less than \(0.24403L=57.11\) kpc. The signed position at \(q=1.125\) is strictly farther out than all these inner labels, with a minimum margin of \(0.07767L\) at \(h=.0025L\) and \(0.03158L\) at \(h=.000625L\). The solver tests every kick position, including the interval endpoints (881 and 2,201 respectively). Each label position and each difference of label positions is affine during a drift. Thus ordering and the two signed inequalities bounding every inner position hold throughout each intervening drift. Spatial linearity extends those node bounds across each element.

Every fold in the interval is consequently confined to the inner band and lies strictly inside the native aperture. All material with \(q\ge1.125\) is outside every such fold, giving \(C(R_{\rm fold})/C_*\le F(1.125)M/C_*=0.9514511\) throughout the interval. The outer sheet intersects the native aperture exactly once. Additionally the label carrying the target cumulative mass (continuum \(q_*=1.14979769\), finite-element inversion used in code) stays outside the native aperture through \(t=2.270\), by at least \(0.0014594L\). All larger labels are exterior, so the target had never previously accumulated there. Combined with the above-target sample at 2.275, this brackets the **first** fixed-aperture arrival. These are strict inequalities on the computed piecewise-linear trajectories, with ordinary floating-point margin checks. They provide neither endpoint enclosures for the exact Hamiltonian differential equations nor bounds uniform in wave mass. [Step-by-step guard implementation](rank.cpp) · [Measured margins](results.json)

An independent Newtonian continuum time check follows from the shell theorem. A cold shell initially at rest at \(q\) cannot fall to \(r<q\) faster than it would in the point field of the entire mass \(1+1/X\). Integrating \(v^2\le2M_{\rm tot}(1/r-1/q)\) gives the lower bound
\[
 t(q,r;M_{\rm tot})=\sqrt{q^3/(2M_{\rm tot})}
 [\arccos\sqrt{r/q}+\sqrt{(r/q)(1-r/q)}].
\]
At least the mass out to \(q_*\) or some more distant material must reach the aperture to supply the target. This yields \(t\ge1.17255\). If the \(q_*\) shell remains in its original cold mass order until arrival, its enclosed cold mass is fixed at \(C_*/M\), with baryons between zero and \(1/X\). The same comparison then gives \(1.87992\le t\le2.42903\). The computed arrival lies within both checks. These broad inequalities concern classical radial first arrival and make no prediction of a fold rank.

## Reproduction

Run `python3 -B run.py` here with Python, NumPy, SciPy and a C++17 compiler. The driver compiles the two solvers in a temporary directory, integrates eight cases and writes `results.json`. It checks target nesting, sample cadence, direct stream counts and the two continuous-in-drift guards. The JSON contains source fingerprints and selected physical snapshots. Binaries and full time traces stay in scratch. [Reproduction driver](run.py)

Lean checked affine shell ordering, the absolute-radius envelope through a center passage, and two enclosed-mass inequalities for a positive measure. The numerical guard supplies the exterior ordering and available-stock hypotheses. Three reversed or insufficient hypotheses were rejected. [Formal statements](../../ColdFold.lean) · [Compiler output](../../cold-lean-verification.txt)
