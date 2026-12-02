# Can any kinetic parameter choice pass the gates?

**Every member of the normalized Dirac–Born–Infeld clock family fails at least one of the project's frozen KR1 gates.** The contradiction uses the redshift-three growth threshold, the recombination abundance and the turnaround capture requirement. It applies to the continuous family including the quadratic limit. The first two are the project's criteria for retaining its cold cosmological fit. The third is a length criterion for preventing unpolarized dust capture in a stipulated halo. This is a consistency check on those requirements. It assigns no new observational confidence level. [KR1 definitions and prior density-ordering argument](../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md) · [Original four members](../../../closure_2026_11_08/KR1_running_k_mass/RESULT.md) · [Formal implications](../ClockFamily.lean)

## Where the gates contradict each other

Write $I=\mathcal K'(Q)>0$, $Z=I/(2\mu^2)$ and $R=\sqrt{1+\lambda Z^2}$. For $\mu>0,\lambda\ge0$, the exact response mass is $M=\mu(1+Z/R)R^{3/2}$. The normalized total kinetic energy per unit rest charge is $E/I=1+Z/(1+R)$, including the rest energy. Both functions increase with $I$ on the expanding pure-charge branch. Recombination abundance limits $E/I$ there to 1.001 in these units. It follows that

$$E(64 I_0)\le 64.064\,E(I_0)<149.85\,E(I_0)=E_{\rm ta}.$$

The first density is the cosmological state at $z=3$. The last is the **energy density** stipulated by the existing $z_c=2$ turnaround test. Since $M$ increases with energy density, $M_{\rm ta}\ge M(z=3)\ge630.957\,\mathrm{Mpc}^{-1}$. Its Jeans length obeys

$$2\pi/M_{\rm ta}\le9.9582\ \mathrm{kpc},\qquad \text{while the capture gate requires at least }234\ \mathrm{kpc}.$$

Even dropping the recombination abundance does not make the two remaining gates compatible. Since $E(Z)/Z^2$ decreases, the exact turnaround assignment implies $Z_{\rm ta}/Z_0\ge\sqrt{149.85}$. Also $M^2/Z^3=\mu^2(A^3+2A^2+A)$ with $A=\sqrt{\lambda+Z^{-2}}$, so this ratio decreases. Combining this fact with monotonicity of $M$ gives $M_{\rm ta}\ge630.957(\sqrt{149.85}/64)^{3/2}\simeq52.7804\,\mathrm{Mpc}^{-1}$ even without the abundance premise. The corresponding upper length is about **119.044 kpc**. Lean certifies the outward-rounded strict limit **119.045 kpc**, below the required 234 kpc. D0 itself gives 2.78 kpc. [End-to-end Lean proof](../DBITwoGates.lean) · [Compiler transcript and controls](../dbi-two-gates-lean-verification.txt)

This proof uses the included redshift-three endpoint of the growth test, with no interpolation of its 200 samples. It also uses the actual DBI energy instead of treating it as exactly proportional to rest charge. For a general nonmonotone single-density response the same contradiction follows if the floor holds on the entire intervening density interval and includes the turnaround density. A finite list of sampled redshifts alone cannot establish that general statement. [Kinetic action, equations 87–90](https://arxiv.org/html/2404.06584v2#S4.SS3.SSS3)

The contradiction quantifies what a physical alternative needs to change. At the same stipulated total density, letting only part of it be pure kinetic dust changes the evaluation of $M$. For every DBI member satisfying those cosmological gates, the participating kinetic energy would have to be below 64.064 times today's kinetic density, hence below **42.75% of the stipulated turnaround energy**. For D0, solving $M=2\pi/(0.234\,\mathrm{Mpc})$ gives $I/I_0=7.8011$ on either calibration, or at most **5.21%** of the turnaround energy as kinetic dust. This is a conditional accounting requirement for such an interpretation. The frozen capture calculation itself assigns the whole stipulated density to the kinetic sector. The measured gravitational force, the polarization contribution and the dust Jeans length are distinct quantities.

## Charge available for a standing halo

There is a second bound that dispenses with the turnaround test. Keep the same recombination abundance and growth threshold *only at redshift three*. For a static aligned clock require both the native circular-speed potential and the native enclosed **proper conserved charge**. Take the kinetic density at $u=0.90R_3$ to be at least the homogeneous value at the same epoch. Require nonnegative kinetic charge in the ball, regular inner flux, outward or zero weighted polarization flux at $l=0.65R_3$, and proper volume at least Euclidean on the tested shell. The exact current then implies $\int_{r<l}n_{\rm kin}\,dV\le C(l)$. These hypotheses distinguish this calculation from assigning the native mass as metric energy alone. [Charge identity and halo convention](../ENTHALPY.md)

Let $J=64 I_0$, $m=630.957\,\mathrm{Mpc}^{-1}$ and $s^2=\lambda/(4\mu^4)$. The exact inverse response and the one-point mass gate imply

$$
\frac{dQ}{dI}\le \frac{Q(J)^2}{2m^2}
\left(\frac{1+s^2J^2}{1+s^2 I^2}\right)^{3/2}.
$$

Set $t=s^2J^2/(1+s^2J^2)\in[0,1)$ and $d=(I/J)^2$. The kernel is $[1-t+t d]^{-3/2}$. The second derivative of $x^{-3/2}$ on the positive axis is $(15/4)x^{-7/2}>0$. At *every density* the kernel lies below the straight line between its $t=0$ and $t=1$ endpoints. The same $t$ applies throughout the integral. Hence

$$
\int_{I_l}^{I_h}\!\left(\frac{1+s^2J^2}{1+s^2 I^2}\right)^{3/2}dI
\le \max\!\left[I_h-I_l,\ \frac{J^3}{2}(I_l^{-2}-I_h^{-2})\right].
$$

This includes all parameter values, including intermediate shapes that change their ordering across the growth anchor. The prior normalized-convex-energy bound gives $Q(J)\le Q_*=1+10^{-3}/[1-64/1101^3]$. Because $Q\ge1$, the required specific lapse work $c^2\log(Q_h/Q_l)$ is at most $c^2(Q_h-Q_l)$. These inequalities give an upper work bound and, by inversion, a lower kinetic charge at each smaller radius. For the volume calculation we integrate from $0.05R_3$ to $0.65R_3$, retaining only the compact-law gravity inward of $0.65R_3$ and the full native work from $0.65R_3$ to $0.90R_3$. The true target also includes nonnegative diffuse-baryon work on the inner portion. Each right-endpoint volume sum is a lower bound on the required charge.

| Epoch | Model cases, canonical / alternate | Single-shell work excludes | Integrated charge excludes |
|---|---:|---:|---:|
| 0 | 191 / 196 | 118 / 125 | 147 / 154 |
| 2.2 | 151 / 161 | 51 / 60 | 80 / 89 |
| 3 | 129 / 139 | 16 / 24 | 44 / 53 |
| 4.4 | 98 / 108 | 0 / 0 | 0 / 2 |

Thus **569 of 1,173 model cases** are incompatible with every DBI parameter pair under this direct match. At $z=0$ nearest $10^{10}M_\odot$ in baryons, the required work is 4,415 / 4,776 $(\mathrm{km/s})^2$, and the single-shell ceiling is only 598.47 / 598.23. Over the larger interior shell, gravity would require at least **125.17 / 122.98 times the entire assigned charge** inside $0.65R_3$ to be kinetic charge. In the same two cases, allowing the boundary to deplete requires its kinetic density to be at most **13.77% / 13.27% of the contemporaneous mean** to evade this lower bound. That is a necessary boundary value. It gives neither a sufficient halo solution nor a dynamical mechanism for removing the charge.

Checks include 33 intermediate shape tests including the endpoints per galaxy case, direct quadrature of 15 response integrals, the exact D0 kinetic potential for all 1,173 cases, and nested 128- and 1,024-shell sums. No fine-grid lower/upper bracket for the calculated minimum straddled a classification threshold at unit mass. The count is a conditional test of paired theoretical profiles and calibrations, not a count of observed galaxies. [Source](family.py) · [Per-case numbers](family_run/rows.json) · [Bounded-run manifest](family_run/manifest.json)

An independent calculation using ordered positive force and charge sums reproduced all 1,173 classifications. At 45-decimal precision its 8,192-shell bracket for the near-$10^{10}M_\odot$ canonical case at $z=0$ is 125.2674–125.3122 times the assigned charge. [Independent reconstruction](replay.py)
