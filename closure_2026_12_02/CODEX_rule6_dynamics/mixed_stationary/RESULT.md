# A stationary tilted clock cannot hold the adopted galaxy profile

In a regular, spherical, stationary system with no central sink, every open radial interval where the clock is tilted and carries positive energy satisfies

$$
-\frac{d\log e}{d\log r}\ \ge\ 4 .
$$

Here $r$ is areal radius and $e$ is physical clock-sector energy density. On this branch it is the same in the clock and static Killing frames. The uncapped point-mass law interior has slope between one and two. The reference NFW exterior has slope between one and three. Thus on those intervals the *literal gravitating target* forces alignment. This covers partially polarized stationary exteriors, permits radial velocity and finite radial gradients, and applies at every fixed $\mu_K$. It assumes no single direction for individual trajectories and makes no statement about the observational frequency of density slopes.

## Flux and stress in an arbitrary stationary annulus

Use $c=1$, $K=4\pi G$, $ds^2=-N(r)^2dt^2+B(r)^2dr^2+r^2d\Omega^2$ in a horizon-free static spherical region. Allow $\tau=qt+\psi(r)$, $q>0$, stationary polarization, and static minimally coupled ordinary sources. $U=N^{-1}\partial_t$ and $m=B^{-1}\partial_r$ are the unit static time and outward radial vectors. The unit normal is $n=\Gamma(U+v m)$, $Q\Gamma=q/N$, and the outward clock-slice vector is $s=\Gamma(m+vU)$. Write $P_s$ for its signed polarization component, $p=|P_s|$, $\Pi=D_iP^i$, $b=1+\gamma F'(\Pi)$, $S=b/Q$, and $d=KpW'(Kp)$. The signs and current convention are those of QX17 (A), (E2)–(E4), with QX17D's general-stiffness correction.

The shift current and Killing energy current obey independent conservation laws. Their radial fluxes through any static sphere are constant:

$$
\mathcal J=4\pi NBr^2 J^r,\qquad
\mathcal E=-4\pi NBr^2 T^r{}_t.
$$

Regular, bounded physical currents and a regular center give $\mathcal J=\mathcal E=0$. Equivalently, for these stationary radial fields $\mathcal E=q\mathcal J$, even with nonzero tilt and multiplier. To check this, use $f=-T(m,U)$, $j=J\cdot m$ and the [general mixed flux identity](../junction/RESULT.md), $f-Q\Gamma j=Q\Gamma P_s U(S)$. Stationarity gives $U(S)=0$, and the geometric prefactors return $\mathcal E=q\mathcal J$. A horizon, singular central accretor or explicit source or sink can support a different constant. A time-dependent accumulation changes the stationary conservation equation.

QX17 gives zero energy flux in the clock frame. Its radial stress and tangential principal stress are

$$
p_r=p_d-W+\gamma(\Pi F'-F),\qquad p_t=p_r+d .
$$

Thus $f=(e+p_r)\Gamma^2 v$. At every $v\ne0$, zero flux forces $e+p_r=0$. The stress in the radial spacetime plane then equals $-e$ times its metric, so either frame measures energy $e$ and pressure $-e$. Minimal coupling makes the clock stress separately conserved. Direct evaluation in the diagonal coordinates gives

$$
0=\nabla_\mu T^\mu{}_r=p_r'+(e+p_r)N'/N+2(p_r-p_t)/r,
\qquad e'=-2d/r .
$$

Angular and radial stress belong to the same field. Neither baryonic gravity nor radial curvature has been dropped. Their lapse term vanishes because the radial enthalpy is zero on this branch. The conserved comoving charge is instead $\rho=d/Q$ by QX17's identity $e+p_r-Q\rho=-d$. The derivative bound on $e$ cannot be applied directly to $\rho$.

## Slope of the gravitating mass

On the tilted branch $e=W-p_d-\gamma(\Pi F'-F)\le W$, since the unchanged quadratic clock has $p_d\ge0$, the adopted $F$ is convex with $F(0)=0$, and $\gamma\ge0$. This uses neither local $Q\ge1$ nor the sign of $\Pi$.

Set $x=Kp/a_0$ with $0\le x<1$. The action has $W=(a_0^2/K)[-x-\ln(1-x)]$ and $d=(a_0^2/K)x^2/(1-x)$. The dimensionless difference $(d-2W)K/a_0^2$ is zero at $x=0$ and has derivative $x^2/(1-x)^2\ge0$. Thus $d\ge2W\ge2e$. In particular $(r^4 e)'\le0$. A positive-energy tilted interval obeys $e(r_2)\le e(r_1)(r_1/r_2)^4$ for every $r_2>r_1$ in that interval.

If the tilted interval extends down to a regular center with bounded $e$, then $\lim_{r\to0}r^4 e(r)=0$. Monotonicity forces $e\le0$ throughout that connected interval. A positive tilted envelope must have an inner boundary or change branch before reaching a regular center. For a general differentiable convex $W$ with $W(0)=0$, its supporting tangent at $Kp$ gives $d\ge W$. If a replacement clock pressure function $p_d(Q)$ is nonnegative along the stationary solution, the same stress and conservation argument gives $(r^2e)'\le0$. This broader bound already excludes the exact positive-energy simple-law interior. The fourth-power bound uses the adopted potential.

In the uncapped galaxy target $C(r)=M_b[\sqrt{1/4+(r/r_M)^2}-1/2]$. Its energy density is proportional to $C'/r^2$, hence to $[r\sqrt{r^2+r_M^2/4}]^{-1}$. The exact logarithmic slope magnitude is $1+r^2/(r^2+r_M^2/4)<2$. Where the positive XJ1 exterior traces the reference NFW differential mass, the density is proportional to $[x(1+x)^2]^{-1}$ for $x=r/r_s$, with slope magnitude $1+2x/(1+x)<3$. The constant multiplier $t$ cancels. These statements apply to those specific profile pieces, away from caps or joins. For a smooth clock, $v\ne0$ is open. It follows that $v=0$ throughout each interval where one of these energy profiles is prescribed. The separate [relativistic aligned test](../RELATIVISTIC.md) retains its own assumptions on diffuse sourcing, dust energy and mass interpretation.

## Equations and a positive sourced example

With $\Gamma=q/(NQ)$, put $U_P=K W'(Kp)\operatorname{sgn}P_s$ and $\mu=\mu_K^2/K$. On a smooth tilted interval the coupled material equations reduce to

$$
b\Pi=-\mu Q(Q-1),\qquad
(r^2P_s)'=\frac{B}{\Gamma}r^2\Pi,\qquad
(b/Q)'=\frac{NB}{q}U_P,\qquad
\psi'=-\frac{q B}{N}\,v .
$$

The second relation uses the proper radial distance $d\ell=(B/\Gamma)dr$ on a clock leaf. The Einstein equations for static baryons of energy $e_b$ and radial pressure $p_{b,r}$ can be written as

$$
B^{-2}=f=1-2Gm/r-\Lambda r^2/3,\quad m'=4\pi r^2(e_b+e),\quad
\frac{N'}N=\frac{Gm+4\pi G r^3(p_{b,r}-e)-\Lambda r^3/3}{r^2 f}.
$$

For the adopted $F$, $y\mapsto y(1+\gamma F'(y))$ increases strictly. The algebraic relation therefore fixes $\Pi$ uniquely at given $Q$. On the branch $Q>1$, $\mu_K>0$, one has $\Pi<0$, $b=1$ and $e=W-p_d$. Nonvacuum local stationary solutions exist on annuli. Choose sub-saturation $P_s\ne0$, $Q>1$ close enough to one for $e>0$, $f>0$ and $q>NQ$. With vacuum ordinary matter the displayed system is a smooth first-order system for $P_s,Q,N,m$ around those data. Its solution retains those strict inequalities on a sufficiently small interval and obeys $e'=-2d/r$. Such local data supply neither regular-center matching nor an exterior that follows XJ1.

The unchanged $\mu_K=0$ member admits an explicit positive-energy solution on a vacuum annulus. For $C\ne0$ let

$$
P_s=C/r^2,\quad r_*^2=K|C|/a_0,\quad r>r_*,\quad
e=W(K|C|/r^2),\quad p_r=-W,\quad p_t=d-W.
$$

Here $\Pi=F=0$; this branch carries comoving charge $d/Q>0$. Integrate $m'=4\pi r^2 W$ with any admissible mass constant, which can include the mass of a central source interior to this annulus. Set $N^2=B^{-2}=f>0$. These functions solve both radial Einstein equations. The radial polarization equation has the first integral

$$
\frac1Q=C_0+\frac{KC}{2q r_*}\log\!\left(\frac{r-r_*}{r+r_*}\right).
$$

Choose $C_0$ to make $q/(NQ)>1$ on a local annulus, choose either sign of $v$ and integrate $\psi'$. Equation (E2) fixes $\lambda=vU_P$. The comoving current has radial conduction canceling its advected flux, so $J^r=0$ and (E3) is satisfied. Differentiating $W$ gives $e'=-2d/r$, and the angular Einstein equation follows from radial conservation and the two radial Einstein equations. In an asymptotically flat exterior $W\sim KC^2/(2r^4)$ and its integrated outer mass is finite. Continuing this same formula to the center would reach the saturation limit at $r_*$. The amplitude $C$ and the inner matching data are free. The example supplies no source for $C$ from cosmological initial data, continuous capture, or distinguished caustic.

## Finite-width mass and energy budget

There is a bound without a zero-width limit if a layer begins on an outward law face, ends on a pure $P_s=0$ exterior, and carries nonnegative net *charge* $H$. Define $Y_i=A_iP_{s,i}>0$ with $A_i=4\pi r_i^2$, $D_m=H+S_iY_i$, $L_{\rm eff}=V/A_i$, and the available dimensionless energy above the signed linear terms

$$
\eta=\frac{E_{\rm SI}-c^2(D_m-Y_i)}{c^2Y_i}.
$$

For $\mu_K>0$, [the exact energy inequality](../junction/THIN_LAYER.md) yields

$$
\frac{\eta L_{\rm eff}}{S_i^2}\ \ge\
\frac{2\pi G P_{s,i}}{\mu_K^2c^2}
=\frac{g_{\rm pol}}{2\mu_K^2c^2}.
$$

The last equality uses $g_{\rm pol}=4\pi G P_{s,i}$, the nominal spherical weak-field polarization acceleration. $L_{\rm eff}$ equals proper thickness in the thin-layer limit. The next table gives the right hand side in kpc at four previously checked native zero-redshift XJ1 law faces. The columns are *different fixed parameter choices*. The first uses the capped KiDS limits in MK1. The second is the record's sound-speed line at redshift two. The last is the unchanged-FRW early-radiation criterion as recorded in FLH1. These are mutually distinct applications and supply no jointly viable $\mu_K$. The older isolated-fluid CMB lensing threshold was subsequently qualified in MK1 and is not used here.

| Calibration | $\log_{10}(M_b/M_\odot)$ | Capped KiDS, $\mu_K=1.00/0.77$ per Mpc | Forest, $17.0$ per Mpc | Early FRW, $8.89\times10^6$ per Mpc |
|---|---:|---:|---:|---:|
| Canonical | 9.396821 | $9.0751\times10^{-4}$ | $3.1402\times10^{-6}$ | $1.1483\times10^{-17}$ |
| Canonical | 10.462329 | $1.3431\times10^{-3}$ | $4.6476\times10^{-6}$ | $1.6995\times10^{-17}$ |
| Alternate | 9.396699 | $1.6873\times10^{-3}$ | $3.4616\times10^{-6}$ | $1.2658\times10^{-17}$ |
| Alternate | 10.462206 | $2.5007\times10^{-3}$ | $5.1304\times10^{-6}$ | $1.8761\times10^{-17}$ |

For a partially polarized outer face, put $\chi=1-S_oY_o/(S_iY_i)$. For $\chi>0$ and $H\ge0$, $D_m=H+\chi S_iY_i\ge\chi S_iY_i$. Define $\eta_\chi=[E_{\rm SI}/c^2-D_m-(Y_o-Y_i)]/Y_i$. The same inequality requires $\eta_\chi L_{\rm eff}/S_i^2\ge\chi^2 g_{\rm pol}/(2\mu_K^2 c^2)$. A layer with half of the weighted polarization surviving has one quarter of the tabulated necessary coefficient. A matched weighted trace has $\chi=0$ and avoids the fixed-dust-charge requirement. The stationary gravitating-slope test still applies to tilted states there.

No positive proper width in kpc follows numerically until the surplus $\eta_\chi$, the traces and the weighted flux change are bounded on the actual solution. The coefficient decreases as $\mu_K^{-2}$. At exactly $\mu_K=0$ the missing dust compensation is an identity at every width.

The calculation is exploratory. Run the adjacent check script with Python and SymPy. It contracts the radial covariant divergence, differentiates the action inequality, tests both independent radial equations of the explicit annulus, and checks both profile slopes. The width coefficients use the published precision of this audit's [native edge outputs](../junction/verification/stdout.txt).

Sources are [QX17](../../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md), [QX17B](../../../closure_2026_11_06/QX17B_adm_lean_solutions/RESULT.md), [QX17D](../../../closure_2026_11_07/QX17D_blend_field_equations/RESULT.md), [the capped galaxy test and its correction](../../../fable52_push/MK1_one_dust_constant/RESULT.md), and [the distinct cosmological criteria](../../../closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/RESULT.md).
