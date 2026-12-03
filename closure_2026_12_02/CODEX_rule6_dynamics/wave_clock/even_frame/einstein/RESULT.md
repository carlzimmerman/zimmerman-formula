# Linear Einstein sources of the orientation-even frame on flat FLRW

The dark density perturbation contains $+D_iP_i$. The dark momentum density contains only the phase and radial-amplitude gradients. A wave–frame momentum term is exactly cancelled by the Hilbert momentum of $P\cdot a_u$ on the unit-frame equation. The dark pressure follows from the homogeneous wave Lagrangian, and the dark anisotropic stress vanishes at first order. These statements hold for an arbitrary regular homogeneous radial history with $f>0$, including rapid radial evolution. They do not use a subhorizon, slow-frequency or time-locking limit.

## Fields, background and conventions

Use $c=1$, $K=4\pi G$, cosmic time $t$, and scalar Newtonian gauge
$$ds^2=-(1+2\Phi)dt^2+a^2(t)(1-2\Psi)\delta_{ij}dx^idx^j.$$
An unadorned spatial index below is in the unperturbed orthonormal axes, $D_i=a^{-1}\partial_i$, and $D^2=D_iD_i$. Measure energy and momentum with the perturbed hypersurface unit normal $n$, so $E=T_{ab}n^an^b$, $J_i=-T_{ab}n^a e_i^b$ and $S_{ij}=T_{ab}e_i^ae_j^b$. In coordinates $\delta T^0{}_0=-\delta E$, $\delta T^0{}_i=aJ_i$, $\delta T^i{}_j=\delta p\,\delta^i{}_j+\pi^i{}_j$.

On a polar wave patch write $\Psi_{\rm wave}=f\exp(-im\tau)$, $Y=f^2$, $X=-g^{ab}\partial_a\tau\partial_b\tau$, $S=(g^{ab}+u^au^b)\partial_a\tau\partial_b\tau$. The common wave Lagrangian is $-(\partial f)^2/(2m^2)+L(f,X,S)$. In the orientation-even member,
$$
L=\frac{Y Q_*^2}{2}\left[z+\alpha\left(P_0(z)-\epsilon g(z)l(s)\right)\right]-V(Y),\quad
z=X/Q_*^2,\quad s=S/Q_*^2,\quad Q_*(f)=\sqrt{2V'(Y)} .
$$
Here $P_0(z)=\sqrt{1+(z-1)^2}-1$, $g(z)=[1-4(z-1)^2]_+^4$, $l(s)=s/(1+s)$, $\alpha=.05\exp(-Y_s/Y)$ and $\epsilon=10^{-4}$. The physical scalar normalization gives $I_{\rm archive}=2KI$. Retain the native independent $P_au^b\nabla_b u^a$, $-\mathcal W(|P|)$ and $-\Gamma F(\Pi)$ terms and the unit/orthogonality constraints. The smooth stiffness has $F'(0)=F''(0)=0$, and $\mathcal W=K|P|^2/2+O(|P|^3)$. [Covariant source action](../../frame_action/RESULT.md) · [Orientation-even member](../RESULT.md)

The isotropic background has $u=n$, $P=0$, $U=\dot f$, $q=\dot\tau$, $X=q^2$ and $S=0$. Evaluate every material derivative below at $(f,q^2,0)$, with $L_f$ taken at fixed $X,S$. The background equations and stress are
$$
I=2qL_X,\quad \dot I+3HI=0,\quad \dot U+3HU=m^2L_f,\quad
E=\frac{U^2}{2m^2}+qI-L,\quad p=\frac{U^2}{2m^2}+L,\quad E+p=U^2/m^2+qI .
$$
The background must satisfy $3H^2=2K E_{\rm tot}+\Lambda$ and $\dot H=-K(E_{\rm tot}+p_{\rm tot})$. The phase frequency $q$ here need not equal $Q_*(f)$. Homogeneous trajectories computed in the earlier epoch test can in principle provide $f,U,q$ as functions of time. [Background calculation](../../cosmology/even/even.py)

## Matter equations and the four metric sources

Set $b=\delta f$, $\chi=\delta\tau$, $w_f=\dot b-U\Phi$, $w_q=\dot\chi-q\Phi$. The perturbations measured in the normal frame are
$$
\delta I=I_f b+I_q w_q,\quad I_f=2qL_{Xf},\quad I_q=2L_X+4q^2L_{XX},\quad
\delta L_f=L_{ff} b+I_f w_q .
$$
Let $v_i$ be the physical tilt of $u$ relative to $n$. The U(1) current is $j^a=-2L_X\partial^a\tau+2L_S(g^{ab}+u^au^b)\partial_b\tau$. It gives $j^0=I+\delta I-I\Phi$ and physical spatial flux
$$j_i=-2L_X D_i\chi+2L_S(D_i\chi+q v_i).$$
The complete first-order dark matter equations in this gauge are
$$
\begin{aligned}
\dot{\delta I}+3H\delta I+D_i j_i-3I\dot\Psi&=0,\\
\dot w_f+3H w_f-D^2b-3U\dot\Psi-\Phi(\dot U+3HU)&=m^2\delta L_f,\\
KP_i&=\dot v_i+Hv_i+D_i\Phi,\\
R_i\equiv\dot P_i+2HP_i&=2qL_S(D_i\chi+qv_i).
\end{aligned}
$$
The normal component of the constitutive polarization equation fixes the orthogonality multiplier. The normal unit-vector equation fixes the unit multiplier. No scalar evolution equation was dropped to impose a constitutive tilt. The formulas retain free polarization, relative-velocity and radial data. The last two vector equations also give the linear transverse matter sector in the absence of a vector metric perturbation. A scalar Boltzmann integration would use their longitudinal parts.

With $X_P=D_iP_i$ the **total dark** metric sources are
$$
\boxed{\begin{aligned}
\delta E&=U w_f/m^2+q\delta I-L_f b+X_P,\\
J_i&=-U D_i b/m^2-I D_i\chi,\\
\delta p&=U w_f/m^2+I w_q+L_f b,\\
\pi_{ij}&=0 .
\end{aligned}}
$$
They hold for nonzero wavelength without a small $H/k$ assumption. Polarization may contribute a spatially varying gravitating density even though its contribution to the net momentum cancels. The integrated divergence is a surface flux. The net linear transverse dark momentum vanishes even if the independent frame carries a transverse tilt. The mixed spatial stress also has no transverse traceless source. The two wave kinetic terms can give nonadiabatic pressure.

**Hilbert derivation.** Hold $u^a,P^a$ contravariant and vary $g_{ab}$ including the connection in $P_au^b\nabla_bu^a$. With unit multiplier $\lambda_u(u^2+1)/2$, its normal equation yields $\lambda_u=2L_S(u\cdot\partial\tau)^2+O(P\cdot a_u)$. Through first order the wave-plus-multiplier tensor is
$$g^{ab}\mathcal L_w+\partial^af\partial^bf/m^2+2(L_X-L_S)\partial^a\tau\partial^b\tau+\lambda_u u^a u^b.$$
Its physical flux is $qj_i-U D_i b/m^2$. The remaining linear Hilbert contribution is
$$
\nabla_c[P^c n^a n^b-n^c(n^aP^b+n^bP^a)]
=X_P n^a n^b-2 n^{(a}R^{b)} .
$$
Here $P$ is already first order, so background FLRW covariant differentiation suffices. In particular $\nabla_i n_j=Hh_{ij}$ produces one of the Hubble terms. The vector equation gives $qj_i=-I D_i\chi+R_i$, producing the stated cancellation. At $q=0$ no division by $q$ is needed.

**Independent lapse, shift and spatial-metric variation.** Use ADM lapse $N$, shift $N^i$, induced metric $h_{ij}$ and constrain $u=\gamma(n+v)$ before variation. Holding its independent spatial tilt fixed differs from the preceding fixed-$u^a$ Hilbert convention by terms proportional to the vector equations. In $N\sqrt h P\cdot a_u$, the term linear in $P$ and a lapse variation is $\sqrt h P^i\partial_i N$. Its lapse derivative yields $+D_iP_i$ in the normal energy. The remaining acceleration terms are at least quadratic in the independent perturbations for a shift or spatial-metric variation. The invariant $S$ starts at $|D\chi+qv|^2$. Varying the normal wave rates $(\partial_t-N^i\partial_i)(f,\tau)/N$ gives shift source $-U D_i b/m^2-I D_i\chi$ directly. Spatial gradients in the stress have no term linear about a homogeneous wave, and the spatial volume variation gives the displayed isotropic pressure. Lapse variation of the homogeneous phase function gives $qI-L$. These two independent variations agree on the complete sourced metric tensor.

## Conservation and the scalar Einstein system

Dark covariant conservation in this gauge reads
$$
\dot{\delta E}+3H(\delta E+\delta p)-3(E+p)\dot\Psi+D_iJ_i=0,\qquad
\dot J_i+4HJ_i+D_i\delta p+(E+p)D_i\Phi=0 .
$$
For the energy identity, use $\dot X_P+3HX_P=D_i R_i$. Subtract $q$ times the current residual and $U/m^2$ times the amplitude residual from the energy residual. What remains is
$$
[(\dot U+3HU)/m^2-L_f](w_f+U\Phi)
 +(I_fU+I_q\dot q+3HI)w_q .
$$
Both factors vanish by the background equations. The momentum residual reduces to $-[(\dot U+3HU)/m^2-L_f]D_ib-(\dot I+3HI)D_i\chi$. These checks retain all finite-amplitude time derivatives and both metric potentials.

Together with the usual minimally coupled ordinary sources, the dark quantities above enter
$$
\begin{aligned}
D^2\Psi-3H B&=K\delta E_{\rm tot},\qquad &D_iB&=-KJ_{i,\rm tot},\qquad B=\dot\Psi+H\Phi,\\
\ddot\Psi+H(\dot\Phi+3\dot\Psi)+(2\dot H+3H^2)\Phi+D^2(\Phi-\Psi)/3&=K\delta p_{\rm tot},\\
(D_iD_j-\delta_{ij}D^2/3)(\Psi-\Phi)&=2K\pi_{ij,\rm tot}.
\end{aligned}
$$
For a nonzero scalar Fourier mode $J_{i,\rm tot}=D_i J_{\rm pot,tot}$, the two exact constraints combine to $D^2\Psi=K(\delta E_{\rm tot}-3HJ_{\rm pot,tot})$. The dark contribution to $J_{\rm pot}$ is $-U b/m^2-I\chi$. Hence the Poisson step of the earlier transfer test drops precisely the momentum correction in this combination. Dark stress produces no linear potential slip; ordinary species can supply one. As a further sign check let $\mathcal E=D^2\Psi-3HB-K\delta E_{\rm tot}$ and $\mathcal M=B+KJ_{\rm pot,tot}$. The trace Einstein equation and total energy conservation imply $\dot{\mathcal E}+3H\mathcal E=D^2\mathcal M$. In the no-shear limit the momentum equation and $\Phi=\Psi$ also give $\dot{\mathcal M}+3H\mathcal M=0$. [Prior subhorizon comparison](../gravity/RESULT.md)

## Limits and verification

At $f=0$ polar coordinates do not define a perturbation basis. With nonzero conserved *homogeneous* charge and finite Cartesian first derivatives, such a node cannot occur, since the smooth Cartesian U(1) current vanishes there. For a zero-charge background that crosses zero with finite Cartesian velocity $\dot{\boldsymbol z}$, the coupling correction has vanishing first and second jets. At the crossing the wave terms reduce to their canonical values,
$$\delta E_w=\delta p_w=\dot{\boldsymbol z}\cdot(\delta\dot{\boldsymbol z}-\dot{\boldsymbol z}\Phi)/m^2,\qquad J_{i,w}=-\dot{\boldsymbol z}\cdot D_i\delta\boldsymbol z/m^2 .$$
The linear polarization $X_P$ still contributes to total density. At an identically empty wave background the linear wave sources vanish. In the exactly circular, slow limit $U=L_f=0$ the density reduces to $q\delta I+X_P$, as used in the earlier transfer. A homogeneous finite-density Minkowski condensate was not used to derive these gravitational equations.

Run `python3 -B check.py` in this directory. SymPy checks all sixteen Hilbert polarization components on FLRW, the local wave and independent ADM variations, the two full dark conservation identities and two Einstein constraint propagation identities. These equations supply an interface for a Boltzmann calculation. No anisotropy spectrum or new CMB likelihood has been computed here. [Check script](check.py) · [Exact residual check counts and hash](checks.json)
