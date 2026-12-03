# Spherical wave charge at the third ray fold

A self-gravitating spherical wave initialized in a smooth cloud can supply the archived galaxy's cold mass. In the best-tested example, the mass inside the moving third **classical ray fold** first exceeds the fixed target at sampled time $t=2.50$, when the fold lies at 48.92 kpc. The same mass already occupies the **fixed 74.55-kpc aperture** at $t=2.30$. Near equality of the force at the moving edge occurs later, and the force still differs substantially from the galaxy law at other radii. At the much smaller dispersion compatible with the archive's wave Jeans criterion, the moving edge fails numerical convergence through the strongest focus. [Simulation cases](sweep.py) · [Primary run](run/higher.json) · [Cross-checks](comparison.json)

## What evolves

The isolated initial Gaussian has cold mass $M=1.12480\times10^{12}\,M_\odot$ and scale $L=234$ kpc. The mass comes from the earlier two-comoving-Mpc seed stock; the spatial scale comes from the archive's separate reference turnaround. These inputs define a new, nonexpanding cloud. Its baryons have the same initial density shape and total mass $M/5.41=2.07911\times10^{11}\,M_\odot$. This is 7.38 times the compact baryon mass of the comparison galaxy. The latter has $\log_{10}(M_b/M_\odot)=10.45$, native third radius 74.5511 kpc and compact-law cold demand $C_*=3.10549\times10^{11}\,M_\odot$, or 27.6093% of the cloud's stock. Initially only $0.03022\,C_*$ occupies that fixed radius. [Seed stock](../../mixed_dbi_angular/result.json) · [Native mass target and radius](../../curvature_clock/patch/fold_stock.json)

The radial standing-amplitude initial data are $u=r\psi\propto r\exp(-r^2/4)$ with zero phase gradient. In units $M,L,V=\sqrt{GM/L}=143.784$ km/s, the time unit is $L/V=1.59130$ Gyr. The equation is $i\epsilon u_t=-\epsilon^2u_{rr}/2+\Phi u$, with $u=0$ at the origin and the outer wall. The wave mass is $\int|u|^2dr$. Its Newtonian potential includes both the wave and live baryons. Baryonic shells start with zero radial speed and circular tangential speed, distributed over random orbital planes. Two live-gravity controls halve the tangential speed or set it to zero. Cloud-in-cell deposition and force interpolation regularize the central gravitational force at the mesh scale. A gravity-free control also sets the initial tangential speed to zero. No central sink, deposition rule or existing galactic halo is imposed. The SP completion introduces a complex field with dispersion $\nu=\hbar/m=\epsilon LV$. Its recovery from the original clock action and the formation of this initial cloud from growing cosmological data remain open. [Radial solver](sphere.py) · [Prior spherical wave test and cosmological dispersion criterion](../../../../closure_2026_11_10/WV1_wave_dust_split_charge/RESULT.md)

Massless diagnostic rays start from rest and evolve in the computed potential. For a positive physical radius $R$, the code counts intersections of their signed radial map with **both** $+R$ and $-R$. This handles rays passing through the origin between two material labels. The code tests for a five-to-seven increase immediately across a local maximum, including off-centre minima when choosing the test interval. An independent audit of the stored signed maps at three dispersions found the outer sequence $1\to3\to5\to7$ whenever those three extrema were present. The rays carry no gravitational mass. The smooth wave's enclosed-charge quantiles remain ordered. A rank inferred from the wave alone is tested below.

## Mass, force and current in the primary run

$C$ denotes the actual enclosed wave mass; $B$ is the actual enclosed baryon mass. The diagnostic uses $C_{\rm law}(C_{\rm law}+B)=(a_0/G)Br^2$ and $g/g_{\rm law}=(B+C)/(B+C_{\rm law})$. Thus $C/C_*$ compares against one fixed archived cold mass, while the force ratio uses the simulated, radially extended baryons at the radius and time listed. The compact target and the actual-baryon force test answer different questions.

| Time $t$ | Ray $R_3$, kpc | $C(<R_3)/C_*$ | $C(<R_3)/C_{\rm law}$ | $g/g_{\rm law}$ at $R_3$ |
|---:|---:|---:|---:|---:|
| 2.325 | 6.22 | 0.00435 | 0.560 | 0.601 |
| 2.450 | 23.52 | 0.6978 | 5.500 | 5.023 |
| 2.500 | 48.92 | 1.0616 | 2.692 | 2.563 |
| 2.550 | 73.67 | 1.4536 | 1.954 | 1.893 |
| 2.750 | 131.69 | 2.0945 | 1.050 | 1.048 |
| 2.900 | 206.94 | 2.5921 | 0.621 | 0.638 |
| 3.500 | 471.08 | 3.4057 | 0.219 | 0.245 |

The first sampled crossing at $t=2.275$ has radius just 0.264 grid intervals. The first at least eight mesh intervals from the centre is the $t=2.325$ row. Eight cells are a reporting convention. The solver uses cubic enclosed mass inside the first cell, consistent with a regular central force. The subcell mass, current and exact birth time are unresolved. At fixed 74.55 kpc the first above-target sample is $1.0484\,C_*$ at $t=2.30$. The sample cadence of 0.025 time units limits both time statements.

| Radius, kpc | $B$, $10^{10}M_\odot$, at $t=2.55$ | $C$, $10^{10}M_\odot$, at $t=2.55$ | $g/g_{\rm law}$ at $t=2.55$ | $g/g_{\rm law}$ at $t=2.75$ |
|---:|---:|---:|---:|---:|
| 10 | 0.0494 | 3.166 | 5.349 | 7.631 |
| 30 | 0.6009 | 24.66 | 3.988 | 4.745 |
| 74.55 | 1.581 | 45.18 | 1.864 | 1.540 |
| 150 | 3.317 | 62.12 | 0.903 | 0.892 |

Growth of the moving aperture can exceed the actual inward redistribution. For $C(t,R)=\int_0^R|u|^2dr$, $\dot C(t,R(t))=|u(R)|^2\dot R-j(R)$, with outward current $j=\epsilon\,{\rm Im}(u^*u_r)$. The saved fields permit a finite-difference check independent of a noisy instantaneous derivative. For each time interval, average the mass gain from changing radius on its initial and final density profiles. Add the mean fixed-radius mass gain at the initial and final radii. These terms sum exactly to the change in aperture mass. Their split is symmetric in the two endpoint profiles and does not assign unique particle histories.

| Time interval | Moving mass gain, $C_*$ | Swept by changing radius, $C_*$ | Mean net gain at fixed radii, $C_*$ |
|---|---:|---:|---:|
| 2.45–2.50 | 0.36380 | 0.42583 | −0.06203 |
| 2.45–2.55 | 0.75579 | 0.67542 | +0.08037 |
| 2.50–2.55 | 0.39199 | 0.44548 | −0.05348 |
| 2.55–2.75 | 0.64090 | 0.59566 | +0.04524 |

Between $t=2.45$ and 2.55, expanding the aperture accounts for 89.37% of the measured increase by this decomposition. The wave genuinely supplies charge to fixed radii over its evolution, but the instant the moving boundary reaches a target does not demonstrate capture, settling or inward flux at that boundary. [Endpoint calculation](compare.py)

## Seventeen numerical cases

The next table gives moving and fixed aperture mass at each run's final time. Fractional energy drift is the largest sampled $|E-E_0|/|E_0|$. A sine-transform drift and real-potential kicks conserve wave norm to $1.4\times10^{-11}$ or better across all runs. This invariant can survive serious integration errors at focus.

| Run | Radial nodes | $\epsilon$ | Final $t$ | $C(<R_3)/C_*$ | $C(<74.55\,{\rm kpc})/C_*$ | Max. fractional energy drift |
|---|---:|---:|---:|---:|---:|---:|
| Base | 1,023 | .05 | 3.5 | 3.4073 | 1.7290 | .00143 |
| High | 2,047 | .05 | 3.5 | 3.4060 | 1.7306 | .000377 |
| Higher, primary | 4,095 | .05 | 3.5 | 3.4057 | 1.7308 | .0000931 |
| Larger wall radius | 3,071 | .05 | 3.5 | 3.4060 | 1.7306 | .000377 |
| Half circular baryon speed | 2,047 | .05 | 3.5 | 3.4080 | 1.6660 | .000732 |
| Radial baryons, live gravity | 2,047 | .05 | 3.5 | 3.4272 | 1.3836 | .00162 |
| No peculiar gravity | 511 | .05 | 3.5 | No fold | 0.0300 | $5.6\times10^{-15}$ |
| Larger dispersion | 2,047 | .1 | 3.5 | 2.9696 | 1.5691 | .000112 |
| Dispersion .025 | 4,095 | .025 | 3.5 | 3.4916 | 1.5102 | .000707 |
| Dispersion .025, refined | 8,191 | .025 | 3.5 | 3.4909 | 1.5041 | .000175 |
| Dispersion .0125 | 8,191 | .0125 | 3.5 | 3.5878 | 1.1878 | **1.786** |
| Dispersion .0125, refined | 16,383 | .0125 | 3.5 | 3.5784 | 1.1624 | .00172 |
| Jeans-scale, coarse | 8,191 | .00075 | 2.15 | 0.2995 | 0.7558 | .00000276 |
| Jeans-scale, fine | 16,383 | .00075 | 2.15 | 0.3890 | 0.7558 | .000175 |
| Jeans-scale, extended | 16,383 | .00075 | 2.40 | 1.5279 | 1.2662 | .0000473 |
| Jeans-scale, doubled | 32,767 | .00075 | 2.40 | 2.3285 | 1.1688 | .00474 |
| Jeans-scale, focus | 65,535 | .00075 | 2.15 | 0.6741 | 0.7532 | **.4514** |

For $\epsilon=.05$, raising the radial resolution from 2,047 to 4,095 and doubling both temporal and material sampling changes $C(<R_3)$ by less than 1% and the radius by less than 1.5% at $t=2.45,2.55,2.75,2.90$. Moving the wall from $10L$ to $15L$ at fixed spatial resolution reproduces the result. The primary run has at most $3.1\times10^{-10}$ of the wave in the outermost 7% of the box and ray or baryon speeds below $0.00237c$. The refined $.025$ pair also agrees closely on moving-aperture mass. At $\epsilon=.0125$ the coarser solution's **179% energy drift** invalidates it as a convergence control even though its final mass fraction is similar.

With live gravity and zero baryonic angular momentum the first eight-cell ray edge is already present at $t=2.15$. Its moving aperture first exceeds the fixed benchmark at $t=2.425$, giving $1.1030\,C_*$ and $g/g_{\rm law}=1.0207$ there. By $t=3.5$ the edge reaches $2.0802L$ and its force ratio falls to 0.2208; the fixed 74.55-kpc aperture contains $1.3836\,C_*$. Baryonic orbital support affects the timing and the spatial distribution. [Radial baryon control](run/radial_baryons.json)

The primary $\epsilon=.05$ corresponds to $\nu=1,682.27$ kpc km/s and $mc^2=1.14\times10^{-24}$ eV. It exceeds the archive's cosmological upper bound $\nu=25.4$ kpc km/s by a factor of 66. Only the $\epsilon=.00075$ group is within that criterion here, at $\nu=25.234$ kpc km/s and $mc^2=7.60\times10^{-23}$ eV. At $t=2.15$ the 8,191- and 16,383-node runs have ray radii $0.0720L$ and $0.1260L$, yet both give $0.75577\,C_*$ at the fixed aperture. The 32,767-node run gives approximately $0.1837L$ at that time by interpolation. At $t=2.40$ the 16,383- and 32,767-node extended runs give $0.4810L$ and $1.0126L$. Both show enough raw charge, but give local force ratios 1.190 and 0.516 at their respective boundaries. At 65,535 nodes the focus run reaches $0.2789L$ by $t=2.15$ while its total energy drifts **45.14%**. The top fifth of its spectrum contains at most $1.34\times10^{-5}$ of the norm at sampled times. Spectral occupancy and norm conservation alone fail to validate that focus. The converged result at the historical Jeans criterion is limited to the early fixed-aperture mass comparison within the stated meshes. There is no converged demonstration there of the third radius, local force or sufficient charge inside the third fold. The smallest-dispersion outputs contain no native 10/30-kpc profile snapshots. [Extended case](run/cmb_extended.json) · [Doubled mesh](run/cmb_double.json) · [Focus run](run/cmb_focus.json)

## Do the native radius and native mass occur together?

The compact archive galaxy specifies both 74.551 kpc and $3.10549\times10^{11}$ solar masses of cold charge. A separate search brackets each upward crossing using the actual sampled third-fold states. It uses no time or radius interpolation. In the primary run, the mass crosses its target at $t=2.475$–2.500 as the fold goes from 47.45% to 65.62% of the target radius. The radius crosses its target later, at $t=2.550$–2.575. At those two samples the fold encloses **1.4536 and 1.4659 times** the target cold mass. The gravitational force is respectively 1.8934 and 1.7673 times the local law for the simulated baryons. The base grid, two refinements and enlarged box all preserve this ordering and have both radius-crossing samples above 1.45 times the target mass. These sampled brackets give no error bound on the instantaneous mass between snapshots. [Crossing search](radius_charge.py) · [All brackets](radius_charge.json)

At the smaller dispersion previously used for the cosmological test, the 16,383-node mesh reaches the mass before the target radius. The 32,767-node mesh reaches the radius first. At the latter mesh's radius-crossing samples the cold mass is 0.7674 and 0.8883 of the target. This change of ordering on refinement directly limits any claim that the small-wave run delivered the right mass at the native radius. These earlier wave calculations use different dispersion and field equations from the new heavy cosmological trajectory. For its $10^{-20}$ eV mass, even a free wave at the cloud's 143.8 km/s speed unit has a de Broglie wavelength of only 8.38 pc. A 2,340 kpc box requires at least 558,625 radial intervals at the Nyquist limit for that speed. With 65,536 intervals the maximum representable momentum per unit mass is 16.9 km/s. Higher momenta and converged force calculations need finer sampling.

## Can the wave determine the radius?

A separate diagnostic uses the wave alone, extending the reduced radial wave oddly through the centre. It counts local momentum peaks in Gaussian windows with spatial widths $0.5,1,2$ times $\sqrt\epsilon$ and cuts at 1%, 5% and 10% of the local maximum prominence scale. It scans $0\le r/L\le3$ at spacing 0.005. The reflection can affect windows whose width reaches the origin. Only after identifying candidate edges does the analysis read the ray radius. [Diagnostic contract](HUSIMI_CONTRACT.md) · [Wave-only counter](husimi.py) · [All settings](run/husimi.json)

| Dispersion | Time | Ray $R_3/L$ | Settings with direct five-to-seven / 9 | Settings with outermost entry into at least seven / 9 | Range of wave-only entry radii, $L$ |
|---:|---:|---:|---:|---:|---:|
| .050 | 2.55 | .31484 | 0 | 5 | .4075–1.2225 |
| .050 | 2.75 | .56278 | 0 | 5 | .4875–1.2425 |
| .025 | 2.55 | .57128 | 0 | 8 | .0925–1.0375 |
| .025 | 2.75 | .92475 | 2 | 8 | .1825–1.1875 |

Seven local wave peaks can occur, and two conventions identify a direct transition in one snapshot. The assigned radii depend on spectral window and prominence. These measurements supply no wave-defined third material boundary or mechanism that switches on a standing galactic force there. The plane comparison separately tests sustained seven-peak structure against a genuinely self-gravitating material sheet. [Planar test](../plane/RESULT.md)

## Regular-core constraint and reproduction

For a bounded core with $C/r^3\le K$ and $B/r^3\ge b>0$, occupying at least the local-law mass requires $r\ge (a_0/G)/(K+K^2/b)$. Indeed the law gives $(a_0/G)r^2=C_{\rm law}+C_{\rm law}^2/B\le C+C^2/B\le(K+K^2/b)r^3$. This excludes immediate law occupancy for a radius born continuously at zero while the same bounds hold uniformly. The experiment does not establish uniform bounds through its strongest focus. [Radius and birth proof](../EDGE_AND_FRAME.md)

From this directory, run the following with a writable scratch location. The scratch path holds state arrays for the endpoint flux comparison and wave-only diagnostics. The full sweep includes the computationally expensive 65,535-node control.

```bash
python3 -B sweep.py --scratch /tmp/formb-wave-sphere
python3 -B husimi.py /tmp/formb-wave-sphere/higher /tmp/formb-wave-sphere/eps025 --out run/husimi.json
python3 -B compare.py /tmp/formb-wave-sphere/higher
```

The linked comparison records individual outputs, source hashes and software versions. The numerical windows, support choices and archive benchmark are explicit inputs to this isolated test. [Case definitions](sweep.py) · [Comparison and checks](comparison.json)
