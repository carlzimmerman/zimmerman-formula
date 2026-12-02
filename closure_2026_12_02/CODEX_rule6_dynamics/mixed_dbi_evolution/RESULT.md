# DBI clock polarization in a cosmologically initialized baryon perturbation

KR1 D0 generates a polarized cold overdensity during infall. Its size depends strongly on the size of the compensated baryon seed. At the last single-stream guard, the canonical 200-comoving-kpc seed has $1.45\times10^8\,M_\odot$ of polarization inside 64.8 physical kpc. The 2-comoving-Mpc seed has $7.71\times10^9\,M_\odot$ inside 655 physical kpc. These are 85.8% and 4.39% of the respective enclosed **excess** cold masses. The larger seed contains $1.125\times10^{12}\,M_\odot$ of conserved cold charge initially. Its measured gravitational acceleration at the diagnosed radius is only 4.98% of the native galaxy law evaluated on its actual excess baryons. Both strong trajectories reach the central volume guard near redshift 0.64. [Numerical output](result.json)

## Strong seeds

Each seed starts at redshift 10 inside homogeneous live exterior shells extending to four seed radii. The table gives results at the first time a fractional material cell volume reaches $10^{-4}$, using 192 cells per seed radius. In every case, the central baryon cell reaches the guard. The diagnostic radius is determined from the solution by $\Delta M_c(<r)=4\pi\bar N(a)r^3/3$, using the outermost such radius resolved by at least eight cold shells. $M_P=4\pi r^2P_r$ is the integrated polarization divergence. The enclosed cold excess already includes $M_P$.

| Footing | Seed radius, comoving Mpc | $z$ | $r$, physical kpc | $\Delta M_b/M_\odot$ | $\Delta M_c/M_\odot$ | $M_P/M_\odot$ | $M_P/\Delta M_c$ | $g_{\rm pec}/g_{\rm law}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| canonical | 0.2 | 0.6401 | 64.79 | $1.1824\times10^8$ | $1.6870\times10^8$ | $1.4482\times10^8$ | 0.8585 | 0.01567 |
| canonical | 2 | 0.6446 | 654.94 | $1.1854\times10^{11}$ | $1.7571\times10^{11}$ | $7.7057\times10^9$ | 0.04385 | 0.04985 |
| alt | 0.2 | 0.6394 | 64.81 | $1.1813\times10^8$ | $1.6862\times10^8$ | $1.4484\times10^8$ | 0.8590 | 0.01425 |
| alt | 2 | 0.6440 | 655.20 | $1.1844\times10^{11}$ | $1.7564\times10^{11}$ | $7.7233\times10^9$ | 0.04397 | 0.04536 |

Here $g_{\rm pec}=G(\Delta M_b+\Delta M_c)/r^2$ is the baryonic test particle's inward peculiar metric acceleration. We use $g_b=G\Delta M_b/r^2$ and $g_{\rm law}=(g_b+\sqrt{g_b^2+4a_0g_b})/2$. For the canonical 2-Mpc seed the three accelerations $g_b,g_{\rm pec},g_{\rm law}$ in units of $a_0$ are 0.000412, 0.001022 and 0.02049. The baryons and cold matter here are extended infalling distributions. The ratio measures the instantaneous force at one radius. A static galaxy requires an additional dynamical solution. [Native comparison law](../../../closure_2026_11_07/EW2_aest_nonlinear/ew2_lib.py)

## Chemical depletion and the outer boundary

The homogeneous kinetic charge $\bar D(a)=\bar D_0/a^3$ sets the local reference. In both strong canonical buffered runs the minimum of $D/\bar D(a)$ over all cells and accepted times falls within material labels $[0.75R,R]$ of the seed. The table also gives the minimum relative to today's charge, independently minimized over the entire run.

| Seed, comoving Mpc | Minimum $D/\bar D(a)$ | Redshift there | Physical cell bounds, kpc | $D/\bar D_0$ there | Minimum $D/\bar D_0$ in run | Minimum $D/\bar D(a)$ at guard |
|---|---:|---:|---:|---:|---:|---:|
| 0.2 | 0.90978 | 2.1903 | 55.86–56.24 | 29.54 | 4.383 | 0.99349 |
| 2 | 0.80526 | 0.8429 | 954.94–962.73 | 5.040 | 3.607 | 0.81074 |

At the final guard the outer-quarter volume averages are 1.00036 and 0.83982 of the contemporaneous mean. The last cells just inside the initial seed boundary give 0.99360 and 0.87403. At the remote boundary they give 0.999932 and 1.000000. Moving the boundary from four to two seed radii changes the edge polarization fraction by 0.0010 in the small seed and below $10^{-12}$ in the large seed. Closing the original box directly at the seed radius gives stronger transient depletion. Its all-cell minima are 0.8721 and 0.7554 of their contemporaneous means.

The isolated D0 host calculation required outer kinetic charges at most 0.065–0.174 of **today's** homogeneous charge, depending on the adopted host potential drop. None of these strong trajectories reaches those absolute densities during the simulated interval. The measured minima occur at the radii and earlier cosmic epochs above. The host boundary radii and today’s stationary clock are different conditions. The result leaves later evolution and different initial perturbations open. [Four host boundaries](../mixed_clock/RESULT.md)

The 20% canonical seeds reach today in the original closed boxes. For the 200-kpc and 2-Mpc seeds the minimum outer-quarter $D/\bar D_0$ today is 0.99993 and 0.99351. The integrated polarization fractions at the material midpoint are 0.9970 and 0.7666 of $9.11\times10^6$ and $1.036\times10^{10}\,M_\odot$ enclosed cold excess, respectively. Neither reaches the nonlinear cold-edge criterion.

## Equations and initialization

Use $K_g=4\pi G, h=c^2(Q-1), D=c^2{\cal K}'/(2K_g)$. For the KR1 action with $\mu=10^{-3}\,\mathrm{Mpc}^{-1}$, introduce $q_m=1/\sqrt{\lambda_D}, D_*=c^2\mu^2q_m/K_g, s=D/D_*, L=\sqrt{1+s^2}$. Its exact inverse and spatial susceptibility are

$$
h(D)=c^2q_m\frac{s}{L},\qquad h'(D)=\frac{c^2q_m}{D_* L^3}.
$$

The solver accepts both signs of $D$ on the open inverse branch $-q_m<Q-1<q_m$, including $Q<1$. All evolved cells have positive $D$. Under the leading weak-field, quasistatic polarization reduction the conserved gravitating density is $N=D+\Pi$, with $\Pi=r^{-2}\partial_r(r^2P_r)$. Set $y=K_gP_r, U=y/(1-|y|/a_0)$, and $\Gamma=K_gL_\star^2/2$. The outward clock acceleration is

$$
A=-\partial_r h(D)=U-\Gamma\partial_r F'(\Pi).
$$

Here $F$ is the previous AC21 convex blend, including its inactive negative branch. The stiffness lengths are the adopted lower bounds of 21.7 and 22.9 pc. The two parameter footings retain their respective F1A background charge, baryon abundance, and original KR1 growth-calibrated $\lambda_D$. The matter-plus-Λ expansion uses rest charge. For these D0 parameters the homogeneous energy correction divided by rest energy is bounded by $q_m<1.76\times10^{-4}$. Radiation is omitted on the simulated $0\le z\le10$ interval as in the baseline. [Inputs](../../../closure_2026_11_08/KR1_running_k_mass/RESULT.md) · [Adopted stiffness](../../../closure_2026_11_05/CLOSURE.md) · [Baseline evolution and field equations](../mixed_evolution/RESULT.md)

Both species start on the Hubble flow. Cold charge starts homogeneous. Within $R$, baryons start with $\delta_b=A_bj_0(kX)$, with $kR=4.493409\ldots$ the first positive root of $j_1$. The excess enclosed baryon mass vanishes at $R$. In the buffered runs the initial baryons outside $R$ are homogeneous, and both species there can move. The baryon volume density has a finite jump at the edge of the initial perturbation. Both species' total masses are conserved in their own moving shells. Peculiar gravity uses both enclosed excess masses, interpolating in volume across species. The radial pressure force applies to the clock. The remote face remains comoving with zero integrated polarization. The integration stops before either species crosses.

We keep the full spatial dependence of $h(D)$ in the clock constraint. The omitted relativistic terms include the lapse factors in acceleration and current and the pressure, gravitational metric and energy corrections in the Poisson source. The pointwise value of $|\Pi|/D$ can exceed 100 in the strongest small closed-box runs near the central guard. The solver residual below measures the retained equations. Relativistic accuracy requires a separate error estimate, especially where densities cancel. Both species evolve as single streams, with pressureless baryons and reversible clock dynamics. [Equations implemented](evolution.py)

## Numerical controls

For each interior face the field residual is $h(D_R)-h(D_L)-\Gamma[F'(\Pi_R)-F'(\Pi_L)]+\Delta r\,U$. The Newton matrix is symmetric positive definite on $|y|<a_0$, with positive $U'$ and $h'+\Gamma F''$. A line search enforces residual descent inside this domain. For same-sign densities the enthalpy difference uses the exact rationalization

$$
\frac{h_R-h_L}{c^2q_m}=
\frac{(s_R-s_L)(s_R+s_L)}{L_R L_L(s_R L_L+s_L L_R)}.
$$

We compute $s_R-s_L$ from the adjacent excesses after subtracting the common homogeneous background. Opposite-sign values use direct subtraction. For $s=10^5$ and an increment of $10^{-6}$, direct double-precision subtraction gives zero for the canonical reference pair. The resolved value is $1.57844\times10^{-14}\, (\mathrm{km/s})^2$, agreeing with the 85-digit calculation to $1.5\times10^{-16}$ relative. The negative pole passes the same check.

Differentiating the original action at 85 decimal digits independently gives $M^2=Q^2{\cal K}''/2$. The weak equations use $M_w^2=M^2/Q^2=\mu^2L^3$ on homogeneous backgrounds. At redshifts 10, 2 and 0, the canonical $M_w$ is 59,830, 172.86 and 1.2322 inverse Mpc. The corresponding linear integrated flux fractions on the 200-kpc seed are $1.7062\times10^{-5}$, 0.13197 and 0.99700. Perturbing the actual nonlinear finite-volume solver with an independent small shell displacement reproduces all three within $1.6\times10^{-5}$ relative at 384 cells. An independently integrated linear two-species time evolution agrees with the infinitesimal full runs at redshift zero within $2.2\times10^{-5}$ relative at 192 cells. The exactly homogeneous launch remains homogeneous. [Independent differentiation and checks](run.py)

At fixed seed-wall boundary the two strong canonical polarization fractions change by $2.0\times10^{-5}$ and $3.6\times10^{-6}$ between the 192-cell/768-step and 384-cell/1536-step values. At fixed 192 cells a doubled step count changes these fractions by $1.3\times10^{-5}$ and $3.9\times10^{-6}$. For the buffered 4R runs the 96-to-192-cell change is $8.3\times10^{-5}$ and $1.5\times10^{-5}$. Across the 46 trajectories, the largest scale-normalized field residual was $2.01\times10^{-9}$, the mass/flux closure error was below $7\times10^{-16}$ of total cold mass, and $|y|/a_0<6.46\times10^{-4}$. These are grid and root-solve checks for this experiment. [All raw trajectories, checks and source hashes](result.json)

Run `python3 -B run.py` in this directory to regenerate the JSON. It contains each footing separately, each saved epoch and all three finite guard levels $10^{-2},10^{-3},10^{-4}$.
