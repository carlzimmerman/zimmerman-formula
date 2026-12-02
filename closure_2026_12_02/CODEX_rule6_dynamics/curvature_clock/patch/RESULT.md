# Curvature-dependent clock on growing spherical patches

The multiplicative curvature gate loses charge convexity **before** turnaround. The repaired gate retains positive fixed-curvature charge susceptibility and leaves the bulk turnaround time almost unchanged. For a growing patch that turns at $z=1.99953$, it changes the conditional chemical length from **2.61 kpc to 897 kpc**, while delaying turnaround by only 90 years relative to D0. The corresponding fixed-curvature chemical speed rises from 0.221 to 76.04 km/s. The calculation tests homogeneous dynamics and a local thermodynamic response. A physical Jeans length or capture probability requires the coupled spatial perturbation equations. [Numerical results and checks](result.json)

## Exact homogeneous reduction

Use $c=1$, $K_g=4\pi G$, $E=8\pi G e$ and $\mathcal L=(I Q-E)/(2K_g)$. On an FLRW interior with scale factor $x$, lapse $N$ and curvature $\kappa$, take $Q=\dot\tau/N$ and $\mathcal R={}^{(3)}R=6\kappa/x^2$. Write $I_b$ and $E_r$ for ordinary dust and radiation in the same energy units. The clock, dust and radiation obey $x^3I=I_0$, $x^3I_b=I_{b0}$, and $x^4E_r=E_{r0}$. Charge conservation follows by varying the cyclic clock, and the auxiliary charge equation gives $Q=E_I|_{\mathcal R}$. The curvature is independent of the homogeneous lapse. Varying $N$ and the spatial scale gives, in proper time,

$$
3H_p^2=\Lambda+E+I_b+E_r-\frac{\mathcal R}{2},
\qquad P=8\pi Gp=I E_I-E+\frac23\mathcal R E_{\mathcal R},
\qquad
\frac{\ddot x}{x}=\frac{2\Lambda-E-3P-I_b-2E_r}{6}.
$$

The same pressure follows from $\dot E=-3H_p(E+P)$. The first integral is $\dot x^2=x^2(\Lambda+E+I_b+E_r)/3-\kappa$. At a simple turning root the contracting solution retraces the same charge–curvature curve, giving a formal crunch at twice the proper age at turnaround. These equations describe the homogeneous interior. No finite boundary layer or exterior junction was imposed.

Both actions retain the KR1 D0 energy $E_0=I+2\mu^2[\sqrt{1+\lambda_D(I/2\mu^2)^2}-1]/\lambda_D$. Set $B=2\Lambda+b'I$, $b'=2(1+1/X)$, $X=5.41$, and $u=\mathcal R/B$. The original adds $I^2 S(u)/(4m_T^2)$ with $S=u^4/(1+u^4)$, $m_T=20\,{\rm Mpc}^{-1}$. With $b=b'I/B$ and $s=S(u)$, its contribution to $4m_T^2E_{II}$ is

$$
2s+4s(1-s)(-4b+5b^2-8b^2s).
$$

Around a matter-era turnaround, $b\simeq1$, $u\simeq1$ and this expression is close to $-2$. On the $z\simeq2$ trajectory, $E_{II}$ passes through zero at $z=5.218$ during expansion and returns through zero at $z=1.107$ during contraction. Its value at turnaround is $-0.001239\,{\rm Mpc}^2$. The charge-first homogeneous equations can still be integrated, but eliminating $I$ in favor of a single locally invertible, convex clock Lagrangian fails on this branch.

The repaired term is $C B F(u)$, where $C=1/\lambda_D$ and $F=(1+u^4)^{1/4}-1$. Its charge shift is $Cb'[(1+u^4)^{-3/4}-1]$. Its Hessian in $(I,\mathcal R)$ is $(C F''/B)(-b'u,1)^{\mathsf T}(-b'u,1)$, with $F''=3u^2/(1+u^4)^{7/4}$. Consequently $E_{II}=E_{0,II}+Cb'^2u^2F''/B>0$, $|E_{\mathcal R}|<C$, and $1-Cb'\le Q\le1+1/\sqrt{\lambda_D}$ for positive charge. The repaired energy increment lies between zero and $C|\mathcal R|$. At fixed $x$, the increment in $\dot x^2$ relative to D0 is therefore at most $2C|\kappa|$. For positive curvature the recollapse threshold can move only within the corresponding narrow interval around the D0 threshold. Flat backgrounds have exactly the D0 equations.

Positive fixed-curvature compressibility does not by itself establish wave stability. Along a material patch $\mathcal R\propto I^{2/3}$, define $h=dE/dI=Q+(2\mathcal R/3I)E_{\mathcal R}$. Then $dP/dE=Ih'/h$, with

$$
h'=E_{0,II}+\frac{CF''}{B}\!\left(\frac{2\mathcal R}{3I}-b'u\right)^2
-\frac{2\mathcal R}{9I^2}\,C F'.
$$

At the representative turnaround this derivative is $-3.07\times10^{-9}$ while $I E_{II}/Q=+6.43\times10^{-8}$. These two derivatives follow different variations. The homogeneous result does not determine the speed or energy of an inhomogeneous physical scalar mode.

## Growing initial conditions, turnaround and size

The backgrounds use each footing's F1A $h,\omega_b,\omega_c$, KR1 $\mu,\lambda_D$, and a homogeneous radiation component with $\omega_r=2.47\times10^{-5}(1+0.2271\times3.046)$. $\Lambda$ enforces today's flat D0 Hubble normalization. The patches share a bang time and comoving species abundances with that background. Their growing overdensity and initial expansion rate both follow from curvature. The radiation component is a homogeneous separate-universe idealization. Finite-radius radiation transport is outside the calculation. [KR1 inputs and original capture statistic](../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md)

For epoch comparisons we choose only the curvature that gives a specified turnaround in GR with the same rest matter, radiation and $\Lambda$, then evolve the different actions at that same curvature. In the representative case $\kappa/H_0^2=1.7257955$. At $z=10$ the repaired patch already has $\delta=0.38748$ and $H_p/H_{\rm bg}=0.87839$. It expands to a simple root at age 3.2675384 Gyr, then recollapses with formal crunch at $z=0.84215$. A shell whose areal radius is 0.234 Mpc at turnaround has speed 110.485 km/s at half that radius on either branch. Its turnaround velocity is zero. Independent initial-curvature cases chosen from GR growing contrasts $-0.10,0.05,0.25,0.50$ at $z=10$ give two forever-expanding patches and two that turn at $z=0.9811$ and $2.6745$. These cases use no target turnaround epoch.

Define the conditional diagnostic $M_*^2=Q^2/(2E_{II}|_{\mathcal R})$, $\ell_*=2\pi/M_*$ and $v_*=c\sqrt{IE_{II}/Q}$. It reduces to the kinetic-clock diagnostic on a flat, unmixed background. The table uses canonical growing histories.

| Actual turnaround $z$ | $I/I_0$ | $M_*$, inverse Mpc | $\ell_*$, Mpc | $v_*$, km/s |
|---:|---:|---:|---:|---:|
| −0.00041 | 11.74 | 2.0735 | 3.030 | 70.39 |
| 0.80966 | 39.62 | 3.5967 | 1.747 | 74.55 |
| 1.99953 | 156.44 | 7.0061 | 0.8968 | 76.04 |
| 4.30921 | 834.82 | 16.0897 | 0.3905 | 76.49 |
| 5.99896 | 1,901.4 | 24.2597 | 0.2590 | 76.56 |
| 7.99867 | 4,028.1 | 35.2908 | 0.1780 | 76.61 |
| 19.99693 | 50,698 | 124.999 | 0.0503 | 76.73 |

On this family $\ell_*\ge0.234$ Mpc through actual turnaround redshift **6.49224** on the canonical footing or **6.49114** on the alternative. A 129-point check finds $M_*$ increasing across the sampled family through nominal $z=100$. Along the individual $z\simeq2$ patch, the 0.234-Mpc length threshold is satisfied from $z=6.854$ on expansion to $z=1.020$ on contraction. The algebraically frozen $I=149.85I_0$ turning state instead gives $M_*=6.859$ and occurs at cosmic $z=1.955$. The growing $z\simeq2$ patch has $I=156.44 I_0$ or 5.797 times its contemporaneous background. Dropping homogeneous radiation gives $M_*=7.016$ there.

The same $I=156.44 I_0$ is encountered by the flat universe at $z=4.388$ with $M_*=2411.28\,{\rm Mpc}^{-1}$. A weakly closed, non-turning patch with $\kappa/H_0^2=0.35$ reaches that charge at $z=4.153$ with $M_*=92.67$. An open patch with the opposite of the representative curvature reaches it at $z=5.264$ with exactly the closed-patch $M_*=7.006$. The even function $F$ responds to curvature magnitude in an expanding void as well as in a turning overdensity. Using $F_+=F$ for positive curvature and zero otherwise would leave all closed trajectories intact and return open patches to D0. This one-sided function is $C^3$ at zero.

At given charge and curvature the homogeneous result has no dependence on the chosen outer comoving shell label. At $z\simeq2$, $\ell_*/r_{\rm ta}$ is 17.94, 3.83 or 0.598 if the same homogeneous solution is cut at 0.05, 0.234 or 1.5 physical Mpc. Turnaround responds to curvature, while an inferred capture verdict still depends on the object's radius. No physical halo boundary is selected by this calculation.

## Can a finite patch supply the third fold?

The exact homogeneous solution has **zero radial folds throughout its regular lifetime**. Its material map preserves all comoving labels. The proper-volume Jacobian from one regular slice to another is $[x(t)/x(t_i)]^3>0$ in any finite sub-ball. At turnaround $\dot x=0$ while this Jacobian remains positive. At the formal crunch all three spatial directions degenerate together at divergent density. This simultaneous singularity supplies no ordinary fold, third crossing or preferred shell. On a globally closed slice the areal radius has an extremum at the equator even on regular static-time slices. Its coordinate derivative there is distinct from the proper-volume Jacobian.

A finite-width growing seed can develop material ranks moving at different rates. Testing it in this curvature-dependent action requires the inhomogeneous clock, polarization and gravitational constraints, including the curvature-gradient terms. Assigning a separate homogeneous curvature to each radial bin does not establish a solution of those equations. The earlier radial D0 tests use a different action and end at the first cold event. [Earlier finite-width diagnostic](../../mixed_dbi_vlasov/RESULT.md)

Charge conservation supplies a separate necessary scale. In mass units the canonical homogeneous comoving charge density is $\bar\rho_{I0}=I_0c^2/(8\pi G)=3.35658\times10^{10}\,M_\odot/{\rm Mpc}^3$. Perfect retention of distinct incoming positive charge requires volume $V_{\rm com}\ge C_{\rm req}/\bar\rho_{I0}$. Repeated folds of the same material cannot increase the simultaneously available stock. The underlying Lagrangian-rank budget already appears in FINAL18 and the delivery comparison. The numbers below apply it to the exact repaired curved patch, using its proper comoving volume $4\pi\int_0^\chi s^2(1-\kappa s^2)^{-1/2}\,ds$. They contain no fitted shell fraction. [Earlier matching condition](../../../../closure_2026_11_11/FINAL18_kappa_fold/RESULT.md) · [Earlier distinct-charge accounting](../../delivery/RESULT.md)

| Canonical $\log_{10}(M_b/M_\odot)=10.45$ demand | Required charge, $M_\odot$ | Minimum volume-equivalent comoving radius, Mpc | Minimum physical enclosing radius at the example's turnaround, Mpc | Available at 0.234 Mpc |
|---|---:|---:|---:|---:|
| Compact baryon law | $3.10549\times10^{11}$ | 1.30231 | 0.24169 | 90.75% |
| Enclosed all-baryon law | $5.27598\times10^{11}$ | 1.55396 | 0.28840 | 53.42% |

Both demands are computed from the archived canonical source at its present third radius, 74.551 kpc. The separate 0.234-Mpc benchmark is the KR1 reference turnaround radius. If that radius bounds all available material at the example's $z=1.99953$ turnaround, its total conserved cold stock is $2.81824\times10^{11}\,M_\odot$. The curvature correction to Euclidean volume is $4.16\times10^{-8}$. Later external inflow or greater initial loading changes this comparison. It is an illustration combining two stated archive conventions, without identifying their reference radii.

More generally, if a single homogeneous turning ball must supply the whole charge and also obey the conditional chemical-length cut $r_{\rm ta}\le\ell_*$, a necessary condition is $C_{\rm req}\le\bar\rho_{I0}V_\kappa(\ell_*/x_{\rm ta})$. At the example's $z\simeq2$ this ceiling is $1.587\times10^{13}\,M_\odot$, comfortably above both demands if the catchment can extend beyond 0.234 Mpc. Along the tested growing family, equality for the two demands occurs at actual turnaround redshifts 42.23 and 29.21, respectively. The calculation establishes neither delivery nor shell selection. [Archived target inputs](../../../../reviews/claude_closure_review_2026_11_29/streams/trajectories/matched_run/result.json) · [Exact volume computation](fold_stock.py) · [Numerical values](fold_stock.json)

## Checks

The full first integral and the independent acceleration IVP agree at turnaround and on return to the initial radius to $1.7\times10^{-11}$ relative. The maximum Friedmann residual in the independent integration is below $1.8\times10^{-11}H_0^2$. Sixty 65-digit finite-derivative checks of the original energies agree with their implemented gradient and Hessian to $2.4\times10^{-14}$ scaled error. The zero-$\Lambda$, radiation-free dust limit recovers $9\pi^2/16=5.5516525$ for the turnaround overdensity ratio. Each trajectory archives finite-density extrema and all resolved charge-convexity and same-patch length crossings. A shear compensation that vanishes on FLRW has no effect on these tests. [Reproduction script](patch.py) · [Inputs, histories and checks](result.json)
