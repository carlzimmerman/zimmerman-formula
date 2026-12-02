# How much cold charge can reach the adopted third caustic?

**In the coupled, gravity-only test, 24.59–24.72% of the required cold charge reaches the absorbing region on the canonical calibration and 22.29–22.41% on the alternate calibration.** For compact mass 10^10.45 solar masses we evolved finite cold and baryonic stocks together, keeping the fully polarized force active. When canonical diffuse baryons follow an independently imposed early contraction, enough distinct cold matter crosses the adopted radius to supply the compact-law mass. The imposed early gas accelerations exceed the gravity of the same initial data by factors of 22–32 on three tested shells. Neither calculation produces the standing inner halo.

With only the compact galaxy supplying peculiar baryonic gravity, the matter available by today falls well short of the adopted cold mass in the four tests below. The comparison grants the entire compact source as a point from redshift ten, counts all initial cold charge that could ever enter the largest comoving aperture, and lets it stay. The third radius and final cold demand come from the adopted isolated-seed XJ1 halo at the same mass. All four adopted galaxies pass its slow gate today. This is an exploratory calculation at repository revision `c5c38532f1`.

| Log compact mass | Footing | Maximum comoving third radius, kpc | Reachable fraction, homogeneous seed | Reachable fraction, CSD1 growing seed | Permanent point baryons required, in compact galaxy masses |
|---|---|---:|---:|---:|---:|
| 10 | Canonical | 56.635 | 0.0989 | 0.1771 | 5.767 |
| 10 | Alternate | 56.616 | 0.0897 | 0.1606 | 6.363 |
| 10.45 | Canonical | 80.115 | 0.1183 | 0.2117 | 4.816 |
| 10.45 | Alternate | 80.078 | 0.1072 | 0.1919 | 5.317 |

The fractions are upper bounds when the enclosed excess on arriving trajectories is nonnegative. The required point masses are necessary for the seeded comparison. They count any total excess baryonic attraction bounded by that point mass throughout the history. The native available turnaround baryons today are 11.089 / 11.092 compact-galaxy masses. Their position and time of assembly matter.

## Comparison across shell crossings

Write the actual radial force as the acceleration of the homogeneous FLD1 matter-plus-Λ background, plus baryonic peculiar gravity and a cold residual. At zero clock mass parameter and zero gradient stiffness the cold residual is

    F_c = U(y) − y = y |y| / (a₀ − |y|),
    y = G [C(<r) − (4π/3)ρc,0 (r/a)³] / r².

The following result assumes this local gravitational and polarization prescription on each incoming branch throughout its motion until first contact. A reordering of the interior cold cumulative is allowed. The action alone leaves the continuation behind a fold unspecified. If the actual inward baryonic peculiar acceleration has magnitude at most GB/r², and y≥0, the two dimensional variables u=r/(aX) and p=a²du/dt for an initial homogeneous comoving rank X obey

    du/da = p/(a³H),
    dp/da ≥ −GB/(X³ a² H u²).

The right-hand side of the second equation increases with u. The equality solution with the same initial state consequently bounds u from below until first contact, by standard comparison for cooperative ODEs (or by the first crossing of the two ordered components). For initial enclosed rank q in compact-mass units, X³=3qMb/(4πρc,0), d=min(11.3/q,0.3)/3, u_i=1−d, p_i=−d(1−d)a_i²H_i, a_i=1/11. Larger q has larger or equal initial u,p and a less negative force at fixed u. Thus its comparison comoving radius Xu is increasing in q. Along the comparison p≤0, so the final comoving radius is its minimum prior to collapse. If it finishes beyond the historic maximum comoving aperture, the rank could never have entered the native moving aperture. Summing all smaller initial ranks grants perfect retention, including when entries happen at different times. This counts total cold mass with its background, which further favors supply of an excess-mass target.

The native physical radius is piecewise linear in redshift. Multiplication by 1+z gives a quadratic on each segment, so the maximum includes every interior extremum and every knot. The calculation retains the uncapped tabulated radius, including earlier epochs outside the adopted slow gate. A turnaround cap or delayed start of the gate can only decrease the allowed aperture. We solve the equality independently in physical (r,v) using RK45 and comoving (u,p) using DOP853, and test the free case by a separate single quadrature. The earlier FLD1 time interpolation approximates the same continuous Friedmann background. The native XJ1 compact mass at the present radius agrees with the direct, uncapped point-source law to 0.00038% with COL1's rounded kpc conversion.

## Allowing an underdense radial trajectory

For any nonnegative ordinary enclosed cold mass, a trajectory that stays within comoving radius ℓ obeys y≥−b(a), with b(a)=(4πG/3)ρc,0 ℓ/a². When b<a₀, monotonicity of U(y)−y gives F_c≥−b²/(a₀−b). Applying that maximum inward acceleration throughout the comparison relaxes the sign assumption. It grants each trajectory the force of an entirely empty sphere of the maximum size at every time. In the equation for dp/da subtract b²/[(a₀−b)XH]. This term is independent of u and less negative at larger X, so both order comparisons still hold.

| Log compact mass | Footing | Reachable fraction, paths within initial stock radius | Reachable fraction, paths within entire initial grid radius | Comoving excursion necessary to escape this bound, Mpc |
|---|---|---:|---:|---:|
| 10 | Canonical | 0.1878 | 0.4393 | 8.635 |
| 10 | Alternate | 0.1686 | 0.3381 | 9.839 |
| 10.45 | Canonical | 0.2303 | 0.7848 | 9.570 |
| 10.45 | Alternate | 0.2057 | 0.5603 | 10.941 |

Here the growing seed is CSD1's. The stock radius encloses the present native turnaround stock at the homogeneous mean, approximately 1.617 or 2.285 comoving Mpc. FLD1's original outer label is at 6.215 or 8.779 Mpc respectively. These are conditions on the entire path. An initial radius alone does not bound all its later excursions. If enough mass arrives under the compact-only assumptions, some of the contributing paths must exceed, or attain in the limiting continuum case, the last column or violate a different force/initial-data assumption. For the signed tests the independent physical and comoving ODE inversions differ by less than 2.7×10⁻¹⁰ relative.

## Scope of the earlier delivery percentages

CSD1 counted instantaneous Eulerian shell masses inside its *own* third-reflection radius and divided by the softened point-source law at that radius. In its A=11.3 series, the brightest 12% number and the smallest approximate 2% number span distinct masses, calibrations and epochs. CSD1 keeps the Lagrangian enclosed charge in each shell's force after crossing, ramps the compact baryons, and reflects shells at an inner wall. Its cosmological seed was tuned for the turnaround budget with polarization disabled. The wide growing-patch pressureless control at 10¹⁰ solar masses supplies the adopted endpoint for 1.318–1.701 consecutive Gyr across both calibrations and resolutions. Its companion early polarization experiments give at most 13.0–14.6% with a kinetic common-force prescription, and its late admissible switches retained sufficient mass for 0.53–2.95 Myr before the central regularity guard. Those runs supply evidence about different dynamics and initial conditions. The point-source bounds here use the exact adopted demand and fixed adopted aperture; changing the halo field or applying the bound to relativistic, partially polarized, or multiple interacting fields requires a separate analysis.

## Can extended baryons bring the cold charge in?

Three experiments distinguish an externally supplied gravitational field, a conserved baryon trajectory, and an actual solution for the baryon motion. In every experiment the native cold polarization is active from launch. The source mass and the external aperture remain inputs.

In the first control we prescribe the native extended diffuse galaxy baryons of a halo with fixed compact mass, on each redshift slice from 4.4 to 0. As in CSD1 the Friedmann background is present. This preliminary control grants the full native diffuse cumulative as *additional* peculiar gravitational mass. It also grants the full compact point from redshift ten. For earlier times either the compact baryons alone gravitate or the entire native present baryonic stock contributes as a point. The favorable monotone comparison remains valid for this NFW-shaped baryon field: the enclosed mass divided by radius squared decreases outward, and at fixed normalized radius u the right-hand side becomes less negative with initial rank. Alongside this upper bound we integrate the actual spherical, fully polarized shell equation for the label initially enclosing the final target mass, using its retained enclosed rank until its first contact.

| Log mass | Footing | Upper fraction with only the early compact point | Actual target-rank first contact, same history | Target-rank first contact with all early baryons concentrated |
|---|---|---:|---|---:|
| 10 | Canonical | 0.9148 | Still at 163.4 kpc today | z=0.955 |
| 10 | Alternate | 0.8298 | Still at 247.2 kpc today | z=0.786 |
| 10.45 | Canonical | 1.0895 | z=0.09124, 69.82 kpc | z=1.266 |
| 10.45 | Alternate | 0.9878 | Still at 114.6 kpc today | z=1.092 |

At the positive canonical mass the adopted R₃ first becomes positive in the output at z=7.521, after the last zero entry at z=7.690. The slow gate opens at z=2.31008. The 256-bin growing-seed sweep counts 245 distinct first contacts with the moving R₃ by today. They represent 1.071875 times the final target, of which 0.95375 first arrives during the slow regime. Ten bins remain outside and one inner bin reaches the force guard before contact. The 128-bin values are 1.0675 and 0.95375. Among adjacent exterior labels on 721 common scale factors, no reversal of ordering was observed. The calculation ends each cold path at its first entry. Already arrived labels are assumed to remain inside every incoming rank. Crossings and outflows from the interior were not evolved.

### A conserved, compensated baryonic source

For the same canonical galaxy do the mass accounting explicitly. Take S_b=10.38637 M_b, the smaller of the two native baryonic stocks. Remove the same stock's original homogeneous field, with comoving sourcing radius X_s=2.2415 Mpc; this includes the baryons that make the central galaxy. The initial diffuse comoving radius at gas mass fraction s is X_s s^(1/3). Its final comoving radius x_N(s,a) is the inverse of the normalized native NFW cumulative at that epoch. During assembly move every label along (1−w)X_s s^(1/3)+w x_N(s,a), where w is the cubic smoothstep between the stated endpoint scale factors. The combination preserves label order and baryon mass. The gas shape uses the z=4.4 comoving profile at earlier times and smooths the native halo-share geometry across a=0.5. The interpolation through discretized times and masses approximates this continuous prescription. The z=0 total stock is 6.34% below the native stock, with 6.97% less diffuse mass. At any comoving x the peculiar enclosed baryon mass is

    ΔB = Mb + (S_b−Mb) F_cloud(<x) − S_b min[(x/X_s)³,1].

It vanishes outside X_s. Both the cold dynamics and the source accounting include the cosmological mean exactly once. Each run integrates the original rank-dependent cold force to first contact or the conservative guard |y|/a₀=0.82. The independent native aperture fixes the stopping surface. The final adopted compact demand is 3.10549×10¹¹ solar masses. The separately defined native all-baryon demand is 5.27598×10¹¹ solar masses, or 1.69892 times the compact demand.

| Assembly of diffuse gas | Cold bins | All first contacts / compact target | First contacts during slow regime / compact target | Final-demand rank |
|---|---:|---:|---:|---|
| z=10 to 4.4 | 128 | 1.25781 | 1.08281 | Enters at z=0.34088 |
| z=10 to 4.4 | 256 | 1.26875 | 1.08828 | Enters at z=0.34072 |
| z=4.4 to 3 | 128 | 0.80938 | 0.73281 | Still at 342.85 kpc today |
| z=4.4 to 3 | 256 | 0.80938 | 0.73281 | Still at 342.87 kpc today |

In the early 256-bin run, 232 bins reach R₃, 23 remain outside and the innermost bin reaches the guard and contributes zero. The first positive archived R₃ predates all counted arrivals (z=6.140 to 0.00133). After the speed gate opens the distinct incoming charge totals 3.380×10¹¹ solar masses. The early fine run provides 0.747 of the larger all-baryon target across all times, and 0.641 after the speed gate opens. No exterior adjacent order reverses on the 721 time samples in either resolution or assembly. The two resolutions also vary the baryon time slices from 128 to 256 and gas mass bins from 512 to 1024. These are finite first-contact sums. They attach the retained-rank force to the approaching labels, without evolving the interior's motion or stress. The incoming final-demand rank crosses the fixed boundary at 58.883 kpc with y/a₀=0.13334 and physical radial velocity −106.70 km/s. That is an inward-moving shell.

The early gas map is itself a physical input. Its peak inward peculiar velocity is 301 km/s. At launch its smoothstep has zero first derivative. For initial comoving radius x_i and target x_N, its prescribed peculiar acceleration is a_i³ H_i² × 6(x_N−x_i)/(a_f−a_i)². The actual gravitational acceleration on the same initially Hubble-flowing gas includes the compact-point enhancement, its homogeneous debit and the cold excess at the same radius (the latter found by inverting the initial cold rank). At the 9.96%, 50% and 89.94% gas quantiles the required initial inward accelerations are 909, 1290 and 1086 in (km/s)²/kpc. The gravitational values are 40.5, 49.7 and 33.6. Thus the given early assembly requires 22.4–32.3 times the supplied initial inward gravity at those three radii. The gas would require other forces or other initial data to follow that exact trajectory.

### Evolving both stocks together under gravity

Use the same compact galaxy, CSD1 initial cold overdensity and finite baryon stock. Give both species radial elements with masses based on squared fractional-rank grid edges. The two conserved tracked totals are 55.71588 compact masses in cold material and 10.38637 in baryons, including the fixed compact mass. Initially the remaining diffuse baryon elements move in Hubble flow and have a uniform comoving density depleted by the compact component's share. At each force evaluation interpolate each enclosed mass in volume across its currently ordered elements. Subtract both homogeneous original stocks once. Homogeneous matter exterior to the source radius makes no contribution to the peculiar monopole interior to it.

In physical units the peculiar acceleration on baryons is −G(ΔB+ΔC)/r². The cold acceleration is −GΔB/r²+U(y)−y with y=GΔC/r². Both species feel the same FLD1 Friedmann background. No gas radius, velocity or late density is imposed. Advance the comoving positions x and p=a²dx/dt by kick–drift–kick steps in a. When an element enters the absorbing sphere, leave its mass in the interior and count that entry once. The resulting monopole is the same for any placement interior to all active exterior elements. Cold passing back out or exchanging energy with the exterior requires a new interior evolution. Absorption also applies to baryons; it favors concentration of the baryonic attraction. Captured cold may increase outward polarization, so this run is a conditional exterior calculation rather than a universal upper bound for other interiors.

At 512 elements per species and 6,000 scale-factor steps, and at 1,024 elements with 12,000 steps, the boundary max(R₃,3 physical kpc) admits 7.64885×10¹⁰ solar masses by today. This is **24.6301% of the final compact demand**, of which 17.9156% first enters after the speed gate opens. Of the total, 1.0204% of the final demand is credited to early entries when the 3-kpc floor exceeds the native R₃; including all of it favors delivery. Only 9.766% of the diffuse baryon stock is admitted. Neither species ever inverts exterior radial rank at the sampled force steps. The largest sampled |y|/a₀ is 0.5241. Tracked mass accounts close within 2.1×10⁻¹⁶ of the stocks. Homogeneous, initially unperturbed matter with the compact point removed stays at its original comoving radii in the tested middle 2%–90% of both initial mass ranks.

Non-nested mass grids test the numerical coincidence of the first two fractions. With 701 labels and either 9,000 or 18,000 steps, admissions are 24.7216% of the target; at 1,501 labels with 18,000 steps they are 24.5891%. The after-gate range over all four mass grids is 17.8721%–17.9703%. Every one of these exterior evolutions remains ordered at each force evaluation. Fractions quantize with the mass carried by the last admitted element.

The paired alternate experiment uses its own expansion, acceleration scale, cold and baryon stocks, tabulated third radius, gate and target. With the same four spatial grids and 3-kpc physical floor, 22.2923%–22.4124% of its 3.42640×10¹¹ solar mass demand enters by today. During the slow regime (z<2.68579), 17.2770%–17.4411% of that target first enters. The 512- and 1,024-label results admit 7.65096×10¹⁰ solar masses in total. The baryon fraction admitted is 9.76%–9.77%, and every run reaches z=0 with both exterior species ordered at all force steps. Maximum sampled |y|/a₀ ranges from 0.4283 to 0.4346.

Using the historically largest *comoving* R₃ as the absorber throughout gives 24.6301% at both nested resolutions. Those entries use an enlarged collecting surface. Reducing the physical core floor from 3 to 1 kpc makes the sampled |y|/a₀ exceed a deliberately conservative 0.90 guard at z=7.81–7.86, before the native third radius appears and before any exterior inversion. One sampled step at the coarser resolution overshoots unity; no force beyond the guard is applied. The guard terminates those calculations and cannot establish a final fraction for the 1-kpc boundary. Solving the missing regular interior would be needed to remove the boundary model. The retained-exterior calculation supplies no third-caustic selection, no late static profile, and no exclusion of different merger histories or initial velocities.

## Reproduction

From the repository root, run each script with Python 3, NumPy and SciPy, passing a new JSON destination. The commands, input hashes, software versions and results are preserved in the adjacent bounded-run manifests. The signed and gas scripts read the completed primary result from `run/result.json`. The gas tracer provides the exterior field for `sweep.py`. The conserved gas runs and initial acceleration audit are in `compensated_run` and `forcing_run`. The first exploratory extended-gas invocation encountered an out-of-domain NFW evaluation in an integrator trial stage beyond its terminal radius. Extending the trial force below the stopping surface allowed the subsequent successful integrations; the reported first contacts lie above the extension. This check introduces no new scorecard grade.
