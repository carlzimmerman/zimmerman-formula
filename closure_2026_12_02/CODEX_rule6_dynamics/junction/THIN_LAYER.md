# Charge and energy in a shrinking radial transition

The unchanged action gives an exact integral test for a proposed thin-layer limit. If a finite outward polarization on the halo side drops to zero on the falling side, the layer must retain a *negative* surface charge or develop unbounded integrated energy to cancel that charge. The statement concerns the charge on the clock's own spacelike slices. It permits nonstationary bulk phases, a moving surface, finite pressure and arbitrary internal gradients in each smooth approximant.

## Two integrals on a clock slice

Use the notation of [the radial calculation](RESULT.md), $c=1$, one fixed finite $\mu_K$, $b=1+\gamma F'(\Pi)$, $S=b/Q$, $\rho_d=\mu_K^2(Q-1)/K$. For spatial polarization $P$, $\nabla_\mu P^\mu=\Pi+P\cdot A$ and $A=-D\ln Q$. The comoving charge $\rho=-n_\mu J^\mu$ from QX17 (E3) therefore satisfies the exact identity

$$
\rho=\rho_d+Q^{-1}\nabla_\mu(bP^\mu)=\rho_d+D_i(SP^i).
$$

The second equality only uses the clock-slice identities. In spherical symmetry write $A_\ell=4\pi r^2$ for the proper area, $dV=A_\ell\,d\ell$ for proper volume, $P_s$ for the outward signed component and $Y=A_\ell P_s$. Integrate from the inner face to the outer face of any regular annulus. Let $[f]=f_{\rm out}-f_{\rm in}$, $V=\int dV$, $H=\int\rho\,dV$ and $D_m=\int \rho_d\,dV$. The divergence theorem gives

$$
H=D_m+[SY],\qquad \int\Pi\,dV=[Y].
$$

These equations retain both traces of the polarization. Dropping the boundary term would discard conserved charge.

Let $E=\int e\,dV$ be the clock-sector energy in the clock frame. QX17 (E4), equation K5, gives $e=e_d+W+\Pi+\gamma F$. Both $W$ and $F$ are nonnegative for the adopted action. For $\mu_K>0$ the exact dust-sector identity is

$$
e_d=\frac{\mu_K^2}{2K}(Q^2-1)
   =\rho_d+\frac{K}{2\mu_K^2}\rho_d^2 .
$$

Cauchy–Schwarz gives a bound valid even if $\rho_d$ changes sign,

$$
E\ \ge\ D_m+[Y]+\frac{K D_m^2}{2\mu_K^2 V}.
$$

In SI units $D_m,H,Y$ are masses, and the energy bound reads $E_{\rm SI}\ge c^2(D_m+[Y])+(2\pi G/\mu_K^2)D_m^2/V$, with $\mu_K$ in inverse metres. The integrated $W$ and stiffness terms can only increase this lower bound.

## Consequence for finite-width approximants

Consider a sequence of regular radial layers with $V\to0$, finite $[Y]$, and $[SY]\to-L<0$. A pure exterior with $P_s=0$ and an interior law face with finite $Q_{\rm in}>0$ and outward $P_s>0$ gives $L=S_{\rm in}A_RP_{s,\rm in}>0$ at nonzero limiting radius. More generally the relevant condition is on the *weighted* flux $[SY]$. If the outer polarization only approaches zero, its product with $S$ also needs a controlled trace.

* A literal continuous cumulative charge across the boundary requires $H\to0$. The first integral then gives $D_m\to L$. For fixed $\mu_K>0$ the energy inequality yields $\liminf V E\ge K L^2/(2\mu_K^2)>0$. With proper thickness $\delta\ell$ and area tending uniformly to $A_R$, the required integrated energy grows at least as $1/\delta\ell$.
* If $E$ is bounded above, then $D_m\to0$. For example, write $a=K/(2\mu_K^2)>0$. Completing the square gives $(D_m+V/(2a))^2\le(V/a)(E-[Y]+V/(4a))$, so $D_m=O(\sqrt V)$. Thus $H\to-L$, a finite **negative** surface charge. This deduction needs no bounds on $Q$ inside the transition and no positivity assumption on the local charge or on the signed energy density.
* At $\mu_K=0$, $\rho_d=0$ and $H=[SY]$ at every width. In the nominal Newtonian standing halo, $A_RP_s=M_{\rm law}(<R)$ follows from $\Pi=D\cdot P$. For a pure falling exterior, the magnitude of the negative charge approaches the entire enclosed polarization mass times $S_{\rm in}$. This identification with the nominal law mass is a weak-field statement.

If the layer energy is absolutely bounded, the second conclusion also bounds the stiffness part because $\int \Pi\,dV=[Y]$ is finite, $W\ge0$ and $e_d\ge-\mu_K^2/(2K)$. An integral over a finite *positive* stiffness density alone does less work. Its directional dependence matters here.

## What the one-sided stiffness actually controls

Let $E_F=\gamma\int F(\Pi)\,dV$, with $\gamma>0$, and $V_+(Y)=\int\Pi_+\,dV$ be the total outward positive variation of $Y$ on the layer. For the raw $F=\Pi_+^2/2$, Cauchy–Schwarz gives $V_+(Y)\le\sqrt{2VE_F/\gamma}$. The adopted smooth version equals the raw function beyond the density scale $q_0=\rho_{\rm DE}$ and is nonnegative below it, giving

$$
V_+(Y)\le q_0 V+\sqrt{2VE_F/\gamma},\qquad
E_F\ge\frac{\gamma}{2V}\bigl([Y]-q_0V\bigr)_+^2 .
$$

A fixed **positive** jump in the outward flux therefore has diverging stiffness energy as the layer shrinks. For the halo-to-pure-exterior jump, $[Y]\to-Y_*<0$. A monotone decrease of $Y$ has $\Pi\le0$ throughout and costs exactly zero stiffness there. This kinematic example need not solve the polarization equation. Under a uniform bound on $E_F$, $\int\Pi_-\,dV=V_+(Y)-[Y]\to Y_*$, where $\Pi_-=\max(-\Pi,0)$. The negative divergence stays as a surface measure. Its sign is fixed by Gauss's law, independently of a numerical discretization.

A bounded integral of one-sided stiffness does not fix the net surface energy. Positive spikes of height $O(V^{-1/2})$ on regions of volume $O(V)$ can have negligible integrated divergence and finite integrated stiffness. The charge-energy bound above already includes those contributions. An energy concentration large enough to hide a fixed dust charge in a shrinking proper volume would be unbounded.

There is a further restriction if each smooth approximant obeys the radial polarization equation (E2). Suppose the area tends uniformly to $A_R>0$, the positive inner polarization has a fixed sub-saturation limit, the outer trace is zero, proper thickness shrinks, and the inner trace $S_{\rm in}$ tends to a finite positive value. **A uniform bound on $E_F$ alone then suffices for the negative conserved sheet.** To see this, throughout the layer

$$
Y_{\rm out}-V_+(Y)\le Y(\ell)\le Y_{\rm in}+V_+(Y).
$$

Since $V_+(Y)=O(\sqrt V)$, this traps every signed $P_s$ between the two sub-saturation traces up to a vanishing error. Thus $K|W'(K|P_s|)|$ stays bounded, including on excursions in which $P_s$ changes sign. Equation (E2) implies

$$
\frac{d}{d\ell}\log S=\frac{K W'(K|P_s|)\operatorname{sgn}(P_s)}{b}.
$$

Because $b\ge1$, $S/S_{\rm in}$ tends uniformly to one. In particular $S\ge s_*>0$ uniformly for small widths. Monotonicity and the quadratic outer branch give $0\le F'(\Pi)\le q_0+\Pi_+$. Even for unbounded pointwise $Q$ this implies

$$
\int Q\,dV=\int b/S\,dV
\le s_*^{-1}\bigl[(1+\gamma q_0)V+\gamma V_+(Y)\bigr]\longrightarrow0 .
$$

Consequently $D_m=(\mu_K^2/K)(\int Q\,dV-V)\to0$ and the same exact Gauss identity yields $H\to-L$. This argument controls the *integrated* conserved charge. It still permits finite positive energy concentrated on increasingly thin subsets. In the subset with $\Pi<0$ one has $F=F'=0$, $Q=1/S$ bounded, and $e=\Pi+O(1)$ uniformly. The integral of $e$ over that subset tends to $-Y_*$.

## Scope

This excludes a particular limiting mechanism for the *literal* XJ1 profile if clock-slice circumferences remain regular, the target has no surface current, the weighted polarization drop remains finite and nonzero, and the total comoving energy stays finite. The argument applies on individual slices and imposes no front trajectory or passage count. A finite transition whose width stays resolved, a mixed exterior with continuous $SP_s A_\ell$, a surface charge explicitly included in the physical profile, or geometry in which the layer's proper volume fails to shrink changes the hypotheses. A comparison to a lab-slice mass profile also requires control of the observer tilt and the spacetime current on the chosen slices. No global spacetime solution or cosmological arrival fraction is supplied by this estimate.

The input identities are QX17 (E3) and (E4) K5, QX17B section 1 for SI normalization, and the adopted AC21/BL3 positive-side blend. HRE1 previously used Gauss's law for static edges. This estimate applies to time-dependent sequences and uses the quadratic clock energy to bound the cost of canceling the surviving charge. The proof uses only the two slice integrals and Cauchy–Schwarz.
