# First cold focus with collisionless radial baryons

Allowing ordinary matter to pass through the centre takes both strong D0 seeds past the previous baryon volume guard. The 768-cell model reaches its **first central cold focus** near $z=0.62834$ for a 200-comoving-kpc seed and $z=0.63369$ for a 2-comoving-Mpc seed. Both evolutions end there. These are results for the spherical, spatially discretized weak-field equations with shrinking baryonic softening. Their continuum and fully relativistic limits remain open. [All 34 runs](result.json)

## Mass and force after baryon passage

The measurements below use the last fine-grid sample with every physical speed below $0.01c$ and a conservative bound on the magnitude of the finite spherical source's central Newtonian potential below $10^{-3}c^2$. The actual bounds were $7.40\times10^{-5}c^2$ and $7.41\times10^{-5}c^2$, respectively. The cold volume Jacobians remained positive, with minima $3.42\times10^{-33}$ and $3.50\times10^{-27}$. Eight and two distinct sampled baryon knots, respectively, had passed through the centre. Each of the four reported radii had one baryon velocity stream. Each baryon phase sheet had one turning point, well inside the regularized core. A count of sampled baryon knots depends on their spacing.

| Seed, comoving Mpc | Physical radius, kpc | Baryon excess, $M_\odot$ | Cold excess, $M_\odot$ | Polarization in cold excess, $M_\odot$ | Required cold excess, $M_\odot$ | Supplied / required cold | $g_{\rm pec}/g_{\rm law}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.2 | 10 | $1.7655\times10^7$ | $1.7864\times10^7$ | $1.6996\times10^7$ | $1.0801\times10^9$ | 1.654% | 3.236% |
| 0.2 | 30 | $6.5080\times10^7$ | $8.0341\times10^7$ | $7.3864\times10^7$ | $6.2393\times10^9$ | 1.288% | 2.307% |
| 2 | 10 | $9.0498\times10^8$ | $9.9221\times10^8$ | $4.93\times10^2$ | $7.3565\times10^9$ | 13.488% | 22.964% |
| 2 | 30 | $3.7572\times10^9$ | $4.2110\times10^9$ | $5.6216\times10^4$ | $4.5812\times10^{10}$ | 9.192% | 16.075% |

Here $g_b=G\Delta M_b/r^2$, $g_{\rm pec}=G(\Delta M_b+\Delta M_c)/r^2$, $g_{\rm law}=(g_b+\sqrt{g_b^2+4a_0g_b})/2$ and $\Delta M_{c,\rm req}=(g_{\rm law}-g_b)r^2/G$. The 2-Mpc seed's initial cold stock is $1.125\times10^{12}\,M_\odot$. Its 10- and 30-kpc apertures contain 73 and 119 cold faces. At its 661-kpc nonlinear edge, $8.13\times10^9\,M_\odot$ of polarization contributes to $1.771\times10^{11}\,M_\odot$ of cold excess. The enclosed baryon excess is $1.189\times10^{11}\,M_\odot$ and the acceleration is 4.96% of the galaxy law there. The distributions are infalling and extended. These snapshots test supply and acceleration before the first cold caustic. [Launch, original baryon guard and galaxy-law definitions](../mixed_dbi_evolution/RESULT.md)

## Baryon continuation and clock endpoint

We retain the previous compensated $A_b=4$ launch at $z=10$, KR1 D0 inverse, F1A background inputs, two live matter sources and nonlinear clock field solve. Baryons occupy a zero-dispersion radial phase sheet. Each knot follows the common metric gravitational force at its signed radius. We interpolate signed position linearly in the launch radius and conserve each initial parcel's mass. To compute the ordinary mass inside $r$ we integrate over every monotone interval for which the current signed position lies between $-r$ and $r$. Baryons can cross the origin and one another. Most runs have a live homogeneous buffer out to two seed radii.

After baryon passage, material with nonzero launch radius can arrive at the centre. With a regular preimage and nonzero mass per launch radius this gives $M_b(r)\propto r$ locally and an unregularized $1/r$ acceleration. We therefore smooth the baryon source explicitly. For a comoving core radius $\epsilon$ we distribute its instantaneous enclosed baryon mass uniformly inside the core, preserving the whole exterior field and the sign of the density. All matter sees this same potential. The origin has zero acceleration for the regularized source, so signed baryon motion there has a well-defined continuation until the clock focuses. We also test an equally weighted mixture of half- and one-and-a-half-radius cores. The clock mass and its self-gravity remain unsoftened. Our main sequence uses $\epsilon=R/(8N)$, where $N$ is the cold-cell count per seed. The 768-cell physical cores near focus are 0.020 and 0.199 kpc. The 10- and 30-kpc measurements both lie outside these cores. [Signed phase-sheet mass and coupled forces](infall.py)

The central clock face encloses fixed cold mass $m_1>0$. Let $r_1,r_2$ be the first two positive physical cold radii and $h_s=c^2/\sqrt{\lambda_D}$. Before any cold rank loss the finite-volume enthalpy force satisfies $|A_1|\le 4h_s/r_1$, since the enthalpy jump is bounded by $2h_s$ and its face spacing is $r_2/2\ge r_1/2$. The nonnegative baryon source and the physical radial equation give

$$
\ddot r_1\le -\frac{Gm_1}{r_1^2}+H_\Lambda^2r_1+\frac{4h_s}{r_1}.
$$

When $\dot r_1<0$ and $4h_s r_1+H_\Lambda^2r_1^3<Gm_1/2$, the radius must decrease with negative acceleration. It reaches zero within $T=r_1/|\dot r_1|$ provided the other faces stay ordered. To check this, give each other cold face a motion margin of one quarter of their minimum initial gap, including the gap to face one. On these neighborhoods the total finite mass bounds gravity, the enthalpy jump bounds each clock acceleration, and $\Lambda$ gives a bounded outward force. The code checks $v_{\max}T+A_{\max}T^2/2$ against the margin. Its largest allowed fraction was $5.2\times10^{-12}$ and $5.1\times10^{-9}$ for the two fine runs. Thus the first rank loss from each sampled trapped state is central. This implication concerns the discrete radial equations at that state and uses no prescription beyond singularity.

At that check, the fine-grid inner cells contained 2.483 and 2,483 solar masses. Their volume Jacobians were $1.37\times10^{-37}$ and $1.40\times10^{-31}$. The conditional remaining time bounds were $5.00\times10^{-9}$ and $5.04\times10^{-6}$ years. Their redshift widths are below $8.1\times10^{-19}$ and $8.2\times10^{-16}$. These widths exclude accumulated integration and discretization error. The cold compactness $2Gm_1/(r_1c^2)$ was about 0.0029, the inward speed about $0.054c$. Further contraction of a finite point mass would eventually exceed Newtonian validity. The trapped mass vanishes as $N^{-3}$, so the endpoint argument alone cannot establish a continuum or covariant caustic. The force measurements use the earlier weak snapshots. Small speed and potential control these two expansion parameters. A uniform bound on all omitted coupled relativistic terms near the central density singularity would require further analysis.

## Resolution and independent checks

| Cold cells per seed | Focus $z$, 0.2 Mpc | Focus $z$, 2 Mpc | 2-Mpc $g_{\rm pec}/g_{\rm law}$ at 10 kpc |
|---:|---:|---:|---:|
| 48 | 0.625215 | 0.631281 | 0.23247 |
| 96 | 0.626919 | 0.632626 | 0.23180 |
| 192 | 0.627706 | 0.633232 | 0.23073 |
| 384 | 0.628115 | 0.633531 | 0.23014 |
| 768 | 0.628342 | 0.633686 | 0.22964 |

Halving the global step and local adaptive fraction at 192 cells shifts the two endpoint redshifts by $2.2\times10^{-5}$ and $2.1\times10^{-5}$. Doubling the baryon sampling changes them by $1.5\times10^{-6}$ or less. For the faster core sequence $\epsilon=R/N^{3/2}$, the 384-cell values are 0.628376 and 0.633708. Changing the core kernel, doubling the live buffer, and using the alternative footing each retains the central event. Baryon-centre crossing times nearly coincide with the first cold focus in the 2-Mpc run. Quoting a continuum delay between them would exceed the resolved timing accuracy.

Turning off the clock acceleration gives a pressureless benchmark with an independent analytic central spherical-collapse integral. Its exact canonical focus is $z=0.6339146454$. The observed absolute redshift errors fall from 0.00258 at 48 cells to 0.000337 at 384. A manufactured signed sheet $x=X-2X^2$ checks the multistream deposition against exact quadratic preimages. Its maximum absolute enclosed-mass error falls from 0.00209 at 32 intervals to 0.0000217 at 256. A separate folded sheet with reversed and flat intervals agrees with a direct parcel integral to floating precision. The largest relative nonlinear field residual among the full simulations is $2.05\times10^{-9}$. [Controls, grids and input hashes](result.json)

Run **python3 -B run.py** in this directory to regenerate the results. The two-fluid evolution includes baryons with zero angular momentum, no velocity dispersion and no dissipative gas physics. The calculation establishes one first cold focus in each tested finite-volume evolution. Later caustics, stationary host formation and today's halo force require additional dynamics.
