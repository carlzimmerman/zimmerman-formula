# Cosmological response with an independent polarization frame

On the orientation-even action's growing, nearly circular dust branch, the independent tilt changes the gravitational dispersion law. At every finite wavelength in the reduced, frozen cold-only system there is one growing gravitational mode and one oscillatory mode. A second growing mode does not appear. At the native C1 maximum wavenumber $k=0.25\,{\rm Mpc}^{-1}$, the unscreened pressure is already small. At the canonical $10^{-20}$ eV mass it is below $6.74\times10^{-11}$ of cold self-gravity throughout $100\le z\le3400$. A matched subhorizon cold transfer with the other species' forcing held fixed changes by $-1.25\times10^{-11}$ at recombination. The small change comes from the wave's own cold response; the frame does not lock rapidly on this background.

This is a test of the new action on a specified perturbation branch. KR1's C1(b) used $aM\ge10k_{\max}$ for a different action and then replayed its cold CMB fit. That implication and the native Einstein momentum/anisotropy constraints have not been established for this action. The numbers below do not grade the primary microwave spectrum. [KR1 frozen criterion](../../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md) · [Action and local stability](../AUDIT.md) · [Numerical results](results.json)

## Newtonian subhorizon limit about expansion

Use physical density units here, $K=4\pi G$, $I=YQ$, $\rho=QI$, $g=K\rho$ and $Q=\sqrt{2V'(Y)}$ on the positive adiabatic circle. Both $I$ and $Y$ are the archive's corresponding quantities divided by $2K$. Take $I=I_0/a^3$, the D0 circular energy density, homogeneous ordinary baryons, radiation and $\Lambda$ for the Friedmann coefficients. The derivative corrections to this *background* scale with $H/m$ for a matched adiabatic amplitude; the heavy homogeneous solution's free radial oscillation is a separate possible input. In particular, a finite-density circular field in Minkowski space is not an Einstein solution here. [Homogeneous evolution](../../cosmology/even/results.json) · [F1A/D0 expansion and units](../../growth/growth.py)

In Newtonian gauge put $\delta Q=\dot\chi-Q\Phi$, $w=-\nabla_p\chi/Q$, $\nabla_p=\nabla/a$, and let $v$ denote the physical tilt of the independent unit vector. The leading subhorizon lapse has the Einstein scalar Poisson action $-|\nabla_p\Phi|^2/(2K)$. The polarization terms per unit proper volume are
$$ P\cdot(\dot v+Hv+\nabla_p\Phi)-KP^2/2-D|v-w|^2/2, \qquad D=d\rho,\quad d=\alpha\epsilon . $$
Here the $Hv$ is the covariant acceleration of the physical tilt and $a^3$ multiplies the proper-volume action. Varying $P$, $v$ and the lapse gives
$$KP=\dot v+Hv+\nabla_p\Phi,\qquad D(v-w)=-(\dot P+2HP),\qquad
\nabla_p^2\Phi=K[\delta\rho_{\rm ext}+Q\delta I+\nabla_p\cdot P].$$
The last equation is the leading spatial-derivative, weak-field Hamiltonian constraint. Its external source can include ordinary species. It retains the linear Hilbert density $+\nabla_p\cdot P$, which can be as important as wave density. The proof omits the relativistic $H(\dot\Psi_{\rm metric}+H\Phi)$ term, the metric source $3\dot\Psi_{\rm metric}$ in the continuity equation, induced anisotropic stress, and the response of the remaining Einstein and radiation equations. Standard subhorizon ordering is $p=k/a\gg H,|\omega|$, with regular growing velocities and small metric potentials. Claims about all gravitational characteristics or arbitrary initial data would need the other constraints.

The wave's perturbed physical spatial current is $I w+(\dot P+2HP)/Q$. Let $x=\nabla_p\cdot P/\rho$, $r=\delta I/I$, $\Delta=r+x$, $\theta=\nabla_p\cdot w$, $\nu=\nabla_p\cdot(v-w)$, and $Q_t=\dot Q/Q$. Charge conservation and the phase velocity definition then give the leading expanding equations
$$
\begin{split}
\dot\Delta&=-\theta-Q_t x,\qquad &\dot x&=-d\nu-Q_t x,\\
\dot\theta+(2H+Q_t)\theta&=-K\delta\rho_{\rm ext}-g\Delta+W(\Delta-x),\qquad&
\dot\nu+2H\nu&=gx+Q_t\theta-W(\Delta-x).
\end{split}
$$
The $Q_t x$ terms follow from differentiating the physical divergence and $\rho=QI$. For example $\nabla_p\cdot(\dot P+2HP)=d(\nabla_p\cdot P)/dt+3H\nabla_p\cdot P$. The pressure depends on $r$ while gravity couples to $\Delta$.

To see the closure, write $y=\delta Y$, $Q'=V''/Q$, $A=Q-2\alpha YQ'$, $U=V''-2\alpha Y(Q')^2$ and $T=Y(1+2\alpha)$. In the local radial equation and physical wave charge,
$$[U+(p^2-\omega^2)/(4m^2Y)]y=A\delta Q,\qquad \delta I=T\delta Q+A y.$$
Consequently $W=p^2Y/[T+A^2/(U+p^2/(4m^2Y))]$ in the slow equation. Both the temporal susceptibility and the independent tilt differ from the locked theory. Eliminating the radial mode assumes slow forcing on the radial propagator, without initial excitation of its high frequency mode. The omitted $\omega^2$ in this denominator can be retained for the frozen growing mode as described below.

## One growing mode and a continuous pressure bound

Freezing the coefficients in the accelerating cold-only subsystem gives
$$
\frac{d^2}{dt^2}\binom{\Delta}{x}
=\begin{pmatrix}g-W&W\\dW&-d(g+W)\end{pmatrix}\binom{\Delta}{x}.
$$
This isolates local forces on the evolving background; a slow root must still be propagated with Hubble drag. The determinant equals $-dg^2$ exactly. With $R=W/g$ and $t=1-d-(1+d)R$, the two squared exponential rates divided by $g$ are $(t\pm\sqrt{t^2+4d})/2$. At $R=0$ they are $1,-d$. At fixed $R$ and $d\to0$, the positive one tends to $\max(1-R,0)$. At $R=1$ it is $\sqrt{d+d^2}-d$. Thus the previously locked result $1/(1+R)$ cannot be transferred to this action. This mode count concerns the two slow sectors. It does not establish a complete relativistic scalar spectrum. If the radial denominator retains $-\omega^2=ug$ for a growing root, $R(u)$ increases with $u\ge0$, and the displayed positive root decreases with $R$. There is exactly one positive fixed point $u\le1$; this also bounds the radial delay on that root.

A sufficient pressure bound covers a continuum of wavelengths and redshifts. Define $e=YV''/Q^2$. In D0, $X=\bar I/(2\mu^2)$ with $\bar I=2KI$, and $e=X/[(1+\lambda X^2)^{3/2}+\lambda X^3]$. Hence $e\le e_0=(\lambda^{3/2}X_{z=100}^2)^{-1}$ throughout the window. Setting $b=1-0.1 e_0$, using $Q\ge1$, and dropping the positive $T$ in the susceptibility gives
$$
\frac{W}{g}\le\frac{2k_{\max}^2 e_0}{\bar I_0(101)b}
+\frac{k_{\max}^4(3401)}{2m^2\bar I_0 b^2}
+\frac{k_{\max}^2(3401)^2}{4m^2b^2}.
$$
The last term is needed only when retaining $ug$ in the frozen radial response. The inequality applies to the pressure coefficient for $k\le k_{\max}$. Interpreting it dynamically still requires subhorizon wavelengths. The envelope falls below $0.01$ at $m\ge8.208\times10^{-25}$ eV canonical or $8.210\times10^{-25}$ eV alternate. The one-percent level expresses the dust pressure-to-self-gravity interpretation of a decade in the original hold wavenumber. It is an explicit new-action diagnostic.

## Reference-forced transfer

The archive's CLASS build yields the Newtonian-gauge CDM growing transfer $D_*(a,k)$ for each F1A footing. Set $D_*=1$ at $z=3400$, and use its value and derivative for the launch of the gravitating cold contrast. Initialize $x=\nu=0$. Define the external force so the pressureless reference exactly follows $D_*$ under the displayed equations, taking $\theta_*=-\dot D_*$. Hold this forcing fixed. The new branch includes the induced cold self-gravity $g(\Delta-D_*)$ and its own pressure and polarization. Subtracting the reference equation eliminates the unknown external force and the numerical second derivative of $D_*$. This subtraction also absorbs the background difference between D0 and the CLASS reference into the prescribed common driving. It keeps the baseline imprint of photons and baryons, but leaves their induced perturbations and the metric's relativistic feedback unevolved. It is a conditional differential transfer, not a new run of the theory in CLASS.

Canonical results at $k=0.25\,{\rm Mpc}^{-1}$ use the three masses already examined in the homogeneous and galaxy calculations.

| Wave mass (eV) | Continuous $W/g$ upper bound, including radial delay | Minimum frozen squared growth fraction on 301 redshifts, slow closure | $(\Delta/D_*)-1$ at $z=1100$ | $(\Delta/D_*)-1$ at $z=100$ | $x/D_*$ at $z=1100$ |
|---:|---:|---:|---:|---:|---:|
| $10^{-20}$ | $6.74\times10^{-11}$ | $0.999999999933$ | $-1.25\times10^{-11}$ | $-2.71\times10^{-11}$ | $5.75\times10^{-17}$ |
| $7.554\times10^{-23}$ | $1.19\times10^{-6}$ | $0.999998821$ | $-2.19\times10^{-7}$ | $-4.76\times10^{-7}$ | $1.01\times10^{-12}$ |
| $1.3253\times10^{-24}$ | $0.003836$ | $0.996171$ | $-0.00071249$ | $-0.00154490$ | $3.27\times10^{-9}$ |

The conditional heavy-mass answer is effectively a dust transfer. Its quoted difference is much smaller than the accuracy of the omitted relativistic and finite-background effects. At $k=0.25$ the physical ratio $p/H$ ranges from 24.05 to 194.15; at the lowest computed $k=0.10$ it ranges from 9.62 to 77.66. The frame gap divided by $H$ spans $0.00178$–$0.00248$, while $|d\ln Q/d\ln a|<3.76\times10^{-20}$ on the circular branch. Even for the smallest tested mass, $p/m<0.0042$ and $H/m<0.00018$. A primordial polarization or relative velocity is an independent perturbation: the tiny induced $x$ quoted above uses initially zero polarization and relative tilt. The calculation neither constrains these free data nor covers early radial oscillations and superhorizon modes.

The code compares the analytic roots with direct eigenvalues at 147 parameter points, and the growing solution of an Einstein–de Sitter power-law control with a matrix exponential. It propagates perturbation *differences* rescaled by the pressure coefficient, avoiding subtraction of nearly equal numerical transfers. Increasing the CLASS time interpolation from 97 to 193 points and tightening the ODE tolerance changed the largest signal by less than $5.7\times10^{-8}$ relative on every mass/footing pair. A separate fixed-grid tolerance test changed it by less than $2.3\times10^{-8}$ relative. The saved outputs include both footings, three wavenumbers, five epochs and source hashes. From this directory run `python3 -B response.py` to regenerate the JSON on stdout. [Contract](CONTRACT.md) · [Reproduction code](response.py) · [Numerical output](results.json)

A clean repeat matched the entire numerical JSON byte for byte. The bounded runner verified unchanged input hashes and recorded completion. [Reproduction manifest](reproduction/manifest.json)

Six implications for the normalized characteristic polynomial, root signs, growing-mode bounds and Jeans crossing compile in Lean. The reduced field equations supply their hypotheses. [Formal statements](../../../GravityResponse.lean) · [Compiler and rejected controls](../../../gravity-lean-verification.txt)
