# Static spherical gravity with the literal halo mass

Under the mass interpretation and energy assumptions below, the static Einstein and polarization equations exclude the exact adopted halo in all 1,173 tested uncapped galaxy cells. The bound includes spatial curvature, gravitating radial pressure of the dark sector and a cosmological constant. At zero redshift the most conservative residual in the entire grid is 5.09% of the Newtonian gravitational work across the annulus. This is a necessary-condition calculation using analytic bounds and numerical input profiles. [Results](relativistic_run/stdout.txt) · [Calculation](relativistic_annulus.py)

## Which mass is fixed

Use a regular static spherical annulus in areal radius, a clock aligned with the static Killing vector throughout the integration domain, the physical sub-saturation Legendre law, and the adopted convex stiffness at the tested lengths. Take the positive baryonic and cold cumulative functions of XJ1 as contributions to the non-vacuum Misner–Sharp mass, so their coordinate radial derivatives equal $4\pi r^2 e_i/c^2$. In particular the cold mass is $C=M_b(\sqrt{1/4+(r/r_M)^2}-1/2)$ from $r_0=0.05r_M$ through $0.90R_3$, and the diffuse ordinary baryons gravitate alongside the compact ones. The calculation allows any sub-saturation polarization at $r_0$. Assume nonnegative ordinary radial pressure on the test annulus and a nonnegative quadratic-clock contribution to energy density on the integration domain. This holds for $Q\ge1$ with positive $\mu_K^2$, or for $\mu_K=0$. We allow $0\le H_\Lambda=\sqrt{\Lambda c^2/3}\le100$ km/s/Mpc.

Prescribing conserved charge per proper volume alone leaves the metric mass undetermined. Reading the XJ1 template solely as a charge profile would require computing its metric, enclosed dynamical mass and lensing separately. A halo supported by coherent motion or by additional orbital stresses has different equations. Positive **total** cold density alone does not imply the stated condition on the quadratic-clock energy.

## Exact radial equations

Write $f=1-2GM/(rc^2)-H_\Lambda^2r^2/c^2$, so radial proper distance is $dr/\sqrt f$. Let $g_N=GM/r^2$, $g_\Lambda=H_\Lambda^2r$, $K=4\pi G$, $\Gamma=KL_\star^2/2$, $H=F'(\Pi)$, $b=1+\Gamma H/c^2$, and $t=KP_s/a_0$ for signed orthonormal radial polarization. Define $U=a_0t/(1-|t|)$. Einstein's radial equation gives proper supporting acceleration $(g_N-g_\Lambda+Kr p_r/c^2)/\sqrt f$. Substitution into the leaf equation $b g_{\rm proper}+\Gamma\sqrt f H'=U$ yields

$$
 -\Gamma H'=\frac{b}{f}\big(g_N-g_\Lambda+Kr p_r/c^2\big)-\frac{U}{\sqrt f}.
$$

In the energy density, all terms in addition to $c^2\Pi$ are nonnegative on the assumed branch. Hence $\Pi\le C'/(4\pi r^2)=\rho_c$. The on-shell total radial pressure is $p_r=p_{b,r}+p_d-W+\Gamma(\Pi H-F)\ge-W$. The last inequality uses convexity and $F(0)=0$. The physical Legendre energy is $K W=a_0^2[-|t|-\log(1-|t|)]\le a_0|U|/2$, since the series starts at degree two with coefficients at most one half. [Action and field equations](../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md) · [Areal-gauge Einstein reduction](../../closure_2026_11_06/QX17B_adm_lean_solutions/RESULT.md) · [General stiffness correction](../../closure_2026_11_07/QX17D_blend_field_equations/RESULT.md)

## Bounds independent of the interior shooting data

Use $l=0.65R_3, u=0.90R_3$. Define $f_x=1-[2GM(R_3)/x+H_{\Lambda,\max}^2u^2]/c^2$, a lower bound on $f$ from $x$ to $u$. Proper divergence gives $(r^2P_s)'=r^2\Pi/\sqrt f$. Its upper bound follows even with signed $\Pi$, since $\rho_c\ge0$. Integrating from $r_0$ and using $KP_s(r_0)<a_0$ yields

$$
 t(r)\le A\,t_c(r),\qquad
 t_c(r)=\frac{G C(r)}{a_0r^2},\qquad
 A=f_{r_0}^{-1/2}+\frac{(r_0/r_M)^2}{C(l)/M_b}.
$$

$C$ increases and $t_c$ decreases. On the annulus $A t_c(l)<1$. For positive $t$ this gives $U\le Rg_c$ with $R=A[1-t_c(l)]/[1-A t_c(l)]$, $g_c=G(M_b+C)/r^2$. Since $H$ is nonnegative and nondecreasing, and $\rho_c$ decreases, $1\le b\le1+\Gamma H(\rho_c(l))/c^2=b_{\max}$. Put $\epsilon=b_{\max}u a_0/(2c^2)$. For negative $t$, $\sqrt f U+bKrW/c^2\le(-\sqrt f+\epsilon)|U|\le0$. For positive $t$, the same combination is at most $(1+\epsilon)R g_c$. Each cell satisfies $\epsilon<\sqrt{f_l}$ and $g_N>g_\Lambda$, as tested without knowing $P_s$.

With $I_c=\int_l^u g_c\,dr, I_d=\int_l^u G B_d(r)/r^2\,dr, I_\Lambda=H_{\Lambda,\max}^2(u^2-l^2)/2$, the necessary condition is

$$
 I_d-I_\Lambda-\left[\frac{(1+\epsilon)R}{f_l}-1\right] I_c
 \ \le\ \Gamma[H(l)-H(u)]\ \le\ \Gamma H(\rho_c(l)).
$$

The last quantity and $I_d$ come from TFD1's native rows. Numerical quadrature supplies $I_c$; a separate 50-digit calculation using its analytic primitive reproduced the minimum residual in each group. The smallest $f_{r_0}$ was 0.9996865, the largest $A t_c(l)$ was 0.608505 and the largest $\epsilon$ was $2.77\times10^{-6}$. In the near-$10^{10}M_\odot$ cells at $z=0$, subtracting every allowance still leaves 13.09% canonical and 12.10% alternate of $I_c+I_d$ uncompensated. Positive residuals are incompatibilities of this static interpretation. The high-redshift cells test static snapshots of each template, without modeling an expanding exterior or an assembly history. [Input integrals](../../closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/RESULT.md) · [Run manifest](relativistic_run/manifest.json)
