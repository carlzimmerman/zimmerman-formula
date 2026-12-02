# A two-aperture galaxy-law match during group-scale infall

An angularly supported baryon seed can give the D0 clock enough cold excess to match the galaxy law at 10 and 30 physical kpc **at the same time**. We fitted two initial conditions to those two accelerations at $z=0$, using 192 cold cells per seed. The fitted comoving radius was 7.16385 Mpc and the angular amplitude was $\eta=0.820688$. Keeping both fixed at 1,536 cells gives $g_{\rm pec}/g_{\rm law}=1.000251$ and $1.000117$. At 81 log-spaced radii from 10 to 30 kpc the ratio ranges from 1.0001 to 1.0667, with an rms log residual of 0.0203 dex. This is an instantaneous match in an infalling system. [Fit history and frozen-grid tests](group.json)

## Enclosed mass, velocities and radial shape

The force uses the simulated enclosed baryon and cold excesses. The native law is $g_{\rm law}=(g_b+\sqrt{g_b^2+4a_0g_b})/2$ with $g_b=G\Delta M_b/r^2$. The target cold excess is $(g_{\rm law}-g_b)r^2/G$. The polarization mass is $M_P=4\pi r^2P_r$ and the kinetic excess is $\Delta M_D=\Delta M_c-M_P$. All masses in the table are in solar units. $D$ is the kinetic charge in the cold cell intersecting the aperture. Velocities are physical, with positive radial velocity directed outward. Each tabulated aperture has one ordinary velocity branch today.

| $r$, kpc | $\Delta M_b$ | $\Delta M_D$ | $M_P$ | $D/\bar D_0$ | Baryon radial / tangential, km/s | Cold radial, km/s | $g_{\rm pec}/g_{\rm law}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | $3.438\times10^6$ | $1.889\times10^8$ | 2.26 | 10,375 | −11.1 / 1.67 | −16.9 | 0.795 |
| **10** | $2.610\times10^7$ | $1.3113\times10^9$ | 20.8 | 8,247 | −20.9 / 3.22 | −31.3 | **1.0003** |
| 15 | $8.192\times10^7$ | $3.699\times10^9$ | 83.9 | 6,370 | −29.2 / 4.60 | −42.8 | 1.062 |
| 20 | $1.789\times10^8$ | $7.275\times10^9$ | 238 | 4,907 | −35.9 / 5.80 | −51.7 | 1.062 |
| **30** | $5.094\times10^8$ | $1.7295\times10^{10}$ | 1,120 | 3,071 | −46.0 / 7.77 | −64.3 | **1.0001** |
| 50 | $1.732\times10^9$ | $4.534\times10^{10}$ | 8,723 | 1,512 | −58.2 / 10.5 | −78.8 | 0.859 |
| 100 | $7.892\times10^9$ | $1.426\times10^{11}$ | $1.591\times10^5$ | 527 | −71.2 / 14.5 | −93.6 | 0.642 |
| 200 | $3.215\times10^{10}$ | $4.003\times10^{11}$ | $3.125\times10^6$ | 171 | −77.3 / 18.4 | −100.7 | 0.457 |
| 500 | $1.909\times10^{11}$ | $1.421\times10^{12}$ | $1.731\times10^8$ | 36.9 | −67.3 / 23.9 | −91.0 | 0.280 |
| 1,000 | $7.376\times10^{11}$ | $3.470\times10^{12}$ | $3.991\times10^9$ | 11.1 | −34.6 / 28.6 | −56.9 | 0.186 |

At 10 and 30 kpc the required cold excesses are $1.3110\times10^9$ and $1.7293\times10^{10}\,M_\odot$. The absolute baryon masses there, including background, are about $2.613\times10^7$ and $5.101\times10^8\,M_\odot$. The 5–100 kpc rms log residual is 0.0728 dex and the 30–1,000 kpc value is 0.392 dex. The minimum kinetic density over all cells and accepted times through today is $0.7921\bar D_0$ at 6.045–6.053 physical Mpc. The outermost cell gives $0.99997\bar D_0$. This falls well short of the chemical depletion to 6.5–17.4% of today's background required by the isolated static-host boundary test. The nonlinear overdensity radius is 4.364 Mpc, where the peculiar acceleration is 0.0637 of the galaxy law. [Host boundary test](../mixed_clock/RESULT.md)

## Which component turns around?

We tracked the first change of each cold material face's **physical** radial velocity from outward to inward. The faces immediately inside today's 10- and 30-kpc apertures contain conserved cold masses of $1.2998\times10^9$ and $1.6989\times10^{10}\,M_\odot$. Their first turnarounds give the following independent diagnostic.

| Today's face, kpc | Turnaround $z$ | Turnaround radius, kpc | Integrated $M_P$, $M_\odot$ | Integrated kinetic mass, $M_\odot$ | Local $D/\bar D(z)$ | Local $D/\bar D_0$ | Enclosed mean $D/\bar D_0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9.966 | 0.81294 | 64.07 | $1.295\times10^5$ | $1.2997\times10^9$ | 5.889 | 35.09 | 35.15 |
| 29.732 | 0.80412 | 151.54 | $1.761\times10^6$ | $1.6987\times10^{10}$ | 5.856 | 34.38 | 34.72 |

Polarization accounts for about $10^{-4}$ of the conserved mass at each first turnaround. The kinetic component is already dominant then and becomes still more dominant at these apertures today. The pure-kinetic $149.85\bar D_0$ benchmark at $z=2$ refers to a different assumed state. These trajectories give late turnaround with their own measured local and enclosed densities. [Material-face trajectories](group.json)

## Lifetime, initial conditions and controls

The entire cold sheet remains ordered today with minimum material-volume Jacobian $8.79\times10^{-5}$. The fitted ordinary phase sheet has completed zero pericentres by today. Continuing the same regular initial-value problem, the two acceleration ratios first enter their joint ±10% window 18.89–21.04 Myr before today and leave it 17.17–19.31 Myr after today. The accepted-step brackets imply an approximately **36–40 Myr** matching episode. A first central cold focus follows 182.19 Myr after today, at $z=-0.0124453$. The calculation ends at that finite-volume event. The 384-, 768- and 1,536-cell continuations put the focus within 0.008 Myr of one another. Timing brackets for the force window assume continuous evolution between the sampled points. [Continuation and event certificate](group.json)

The fitted patch starts at redshift 10 with $9.556\times10^{12}\,M_\odot$ of ordinary mass and $5.169\times10^{13}\,M_\odot$ of cold charge. Its imposed baryonic tangential speed peaks at 215.13 km/s and has baryon-mass-weighted rms 176.28 km/s. The patch's initial kinetic-to-rest energy ratio is $2.70\times10^{-8}$, its central peculiar potential depth is $5.08\times10^{-7}c^2$, and $a_iH_iR/c=0.00300$. Although the kinetic stress is a small background-energy correction, this launch requires substantial angular energy. Free redshifting at fixed comoving positions would associate 215 km/s at $z=10$ with roughly $2\times10^4$ km/s at recombination. The model supplies the dispersion as initial data, with no proposed primordial generation mechanism or abundance calculation for these patches. [Velocity convention and primordial comparison](RESULT.md)

An independently chosen 8-Mpc seed with $\eta=0.82$ also reaches today and gives ratios of 1.1008 and 1.1146 on the finest grid. At the fitted point, removing or doubling the baryonic core regularization preserves the 384-cell ratios to displayed precision. Doubling the live buffer or increasing baryon sampling also preserves the match. Shorter steps give 0.9996 and 0.9995. Applying the original fitted inputs on the alternate footing gives 0.859 and 0.886, while switching to the circular-speed launch prescription gives 0.952 and 0.885. The two fit inputs therefore affect the result physically. The computation demonstrates a temporary inner acceleration law that a mostly kinetic cold overdensity can produce during infall. A stationary extended halo, an emergent chemical boundary and its cosmological formation probability require further evidence. [Fit and reproduction code](group_run.py)
