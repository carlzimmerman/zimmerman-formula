# The D0 complex field has a regular potential and a signed local current

A canonical complex scalar realizes the positive-density D0 equation of state in its algebraic amplitude limit. Its single conserved charge can reverse local time direction while the field is smooth, its amplitude stays positive, and its total charge stays positive. The native polarization equation cannot be continued through the vacuum by a continuous local Cartesian field equation that agrees on every smooth timelike phase configuration. These statements concern different parts of the proposed completion.

## The positive D0 branch

Use signature $(-+++)$, $c=1$, $I=K'(Q)\ge0$, and normalize the scalar Lagrangian by removing its common $1/(2K)$ prefactor, with $K=4\pi G$. In the canonical native D0 member, $\mu=10^{-3}\,{\rm Mpc}^{-1}$ and $\lambda=32420522.95609786$. Set $x=I/(2\mu^2)$ and $h=\sqrt{1+\lambda x^2}$. The native Legendre energy and its derivative are

$$E_D=I+2\mu^2(h-1)/\lambda,\qquad Q_D=E_D'=1+x/h.$$

For $Y=I/Q_D$, define $V(Y(I))=E_D-IQ_D/2$. Since $Q'_D=1/(2\mu^2 h^3)$ and $Q_D-IQ'_D=1+\lambda x^3/h^3\ge1$, the map $I\mapsto Y$ is smooth, strictly increasing, and onto $[0,\infty)$. Differentiation gives

$$V'=Q_D^2/2,\quad V''=\frac{Q_D^3 Q'_D}{Q_D-IQ'_D}>0,\quad V(Y)=Y/2+Y^2/(4\mu^2)+O(Y^3).$$

Thus $Y/2\le V(Y)\le(1+1/\sqrt\lambda)^2Y/2$. The Cartesian potential $V(|\Psi|^2)$ is smooth and strictly convex, including at zero. Its Cartesian Hessian has eigenvalues $2V'$ and $2V'+4YV''$, both bounded since $IQ'_D\le1/\sqrt\lambda$. The onto conclusion uses $\lambda>0$. [Native D0 equations and units](../../../../closure_2026_11_08/KR1_running_k_mass/kr1.py)

For expansion scale $m>0$ of dimension inverse length, write $\Psi=f e^{-im\tau}$ and take

$$\mathcal L=-\nabla_\mu\Psi^*\nabla^\mu\Psi/(2m^2)-V(|\Psi|^2),\qquad \Box\Psi-2m^2V'(|\Psi|^2)\Psi=0.$$

The positive canonical kinetic energy and the potential are regular in both real components. In polar variables this adds $-(\nabla f)^2/(2m^2)$ to $YQ^2/2-V(Y)$. The radial equation reads $\Box f/m^2+f[Q^2-2V'(Y)]=0$ on a timelike phase patch. Dropping the radial derivative term recovers the D0 Legendre action on the positive branch. Uniform circular condensates match exactly. Expanding or rapidly varying amplitudes require checking the derivative term. The wave mass $m$ is a new scale and the amplitude has independent initial data. This procedure uses only $I\ge0$. Two-field completions of purely kinetic scalar models and their low-momentum matching conditions were previously studied by Babichev, Ramazanov and Vikman. [Caustic-free completion](https://arxiv.org/abs/1704.03367) · [Recovering P(X) from a canonical complex field](https://arxiv.org/abs/1807.10281)

## A positive initial charge reverses without a node

The phase-shift current, in the same normalized units, is $j^\mu={\rm Im}(\Psi^*\nabla^\mu\Psi)/m=-Y\nabla^\mu\tau$. It is smooth, and $\nabla_\mu j^\mu=0$ on the scalar equation. Consider a periodic flat spatial interval and measure lengths and times in $m^{-1}$. The free massive equation admits the three positive-frequency modes

$$w=e^{-it}\left[1+B\cos(kx)e^{-i(\pi/2+t/4)}\right],\qquad B=9/10,\ k=3/4,\ \omega=5/4.$$

The modes have momenta $0,\pm k$, and $|w|\ge1-B$ everywhere. Initially $j^0=1+\omega B^2\cos^2(kx)\ge1$ and $|j^x|\le Bk$. At $t=2\pi,x=0$ one has $j^0=(1-B)(1-\omega B)=-1/80$ and $j^x=0$. The spatial mean of $j^0$ is $241/160$ throughout. A two-wave example gives an explicitly spacelike event. For future momenta $(1,0),(5/3,4/3)$, amplitudes $1,4/5$, and relative phase $\pi$, $(j^0,j^x)=(-1/15,-16/75)$ and $j^2=77/1875>0$. These plane waves demonstrate interference on a fixed metric. They do not identify a shell crossing or a halo boundary.

The three-mode construction also works at arbitrarily low mode speeds. Choose $0<k<1$, $\omega=\sqrt{1+k^2}$ and $1/\omega<B<1$, replacing the phase $t/4$ by $(\omega-1)t$. At $t=\pi/[2(\omega-1)]$ the same strict reversal follows. As $k\to0$ the destructive interference requires $1-B\to0$ and the waiting time diverges. A leading nonrelativistic density proportional to $|w|^2$ has no uniform relative accuracy near that cancellation.

A second example starts at rest, exactly on the positive D0 algebraic relation. Take $\Psi(0,x)=\epsilon$ and $\partial_t\Psi(0,x)=\epsilon[-iQ_D(I(\epsilon^2))+(3/2)\cos(\sqrt{15}x)]$ in the same units. Initially $Y,Q$ are spatially constant, $j^0=\epsilon^2Q>0$, $j^x=0$, and the native $A_i=0$ permits $P=0$ in the initial polarization constraint. The radial velocity is inhomogeneous. The free limit is

$$w=e^{-it}+\tfrac38\cos(\sqrt{15}x)\sin(4t).$$

Its amplitude exceeds or equals $5/8$. At $t=\pi/2,x=0$, $w=-i$ and $(j^0,j^x)=(-1/2,0)$. This second free solution includes both frequency signs.

Both reversals persist for actual solutions of the nonlinear D0 **scalar equation** for sufficiently small finite $\epsilon$. For $w_\epsilon=\Psi/\epsilon$, the nonlinear force differs from the free one by $[2V'(\epsilon^2|w_\epsilon|^2)-1]w_\epsilon=O(\epsilon^2)$ on bounded smooth sets at fixed $\mu,\lambda$. The initial rescaled data differ from the displayed solutions by zero in the first example and $O(\epsilon^2)$ in the second. On either fixed time interval, the periodic linear Klein–Gordon energy estimate for the difference in $H^3\times H^2$, Sobolev multiplication, and a bootstrap about the bounded free solution give an $O_T(\epsilon^2)$ error, including first derivatives uniformly in space. The amplitude lower bounds and strict initial and final current inequalities therefore persist. Even parity makes $j^x=0$ at the origin exactly.

A Fourier evolution of the native nonlinear equation, repeated with 32 and 64 points, gives the following $j^0/\epsilon^2$ at the reversal events. Both resolutions agree to the shown precision. The code includes each free control, the exact rational currents, and the drift in net charge. [Replay](check.py) · [Machine-readable values](results.json)

| $\epsilon^2/(2\mu^2)$ | Positive-frequency seeds | Initially matched rest clock |
|---:|---:|---:|
| 0 (free limit) | −0.012500000 | −0.500000000 |
| $10^{-5}$ | −0.012503583 | −0.499989311 |
| $10^{-4}$ | −0.012523369 | −0.499908881 |

## Nodes and the native polarization equation

A smooth field can also have a true phase vortex. Choose three equal-frequency future plane waves in a plane with momenta $k(\cos(2\pi a/3),\sin(2\pi a/3))$ and amplitudes $e^{2\pi i a/3}$ for $a=0,1,2$. At the origin their sum vanishes, with spatial expansion $e^{-i\omega t}(3ik/2)(x+iy)+O(r^2)$. The phase winds once. The core spatial current is of order $r$, its time component is of order $r^2$, and the current vanishes at the node. For an exact nonlinear Cauchy analogue take $\Psi(0)=x+iy$ near the origin, smoothly cut off with a radial function, and $\partial_t\Psi(0)=-i\omega\Psi(0)$. Combined rotational and global phase symmetry preserves the central zero for the smooth local solution. A global real-valued phase lift around this vortex does not exist.

On a future-timelike patch of the scalar core, $n^\mu=j^\mu/\sqrt{-j^2}$ is exactly the original phase normal. Normalizing the current loses its meaning already at nonzero amplitude in the reversal examples. With polarization active the native current on that patch becomes $J^\mu=j^\mu/(2K)+n^\mu J_P/Q-\ell P^\mu/Q$ in QX17's representative. The last term is tangent to the phase slices. Normalizing the full $J$ to define $n$ changes its constitutive meaning even on regular native configurations whenever the tangent flux is nonzero, and E3 supplies no globally future-timelike inequality for $J$. [QX17 definitions and E1–E3](../../../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md)

There is a direct obstruction at the vacuum even if the field stays timelike on approach. In Minkowski space use $\Psi_\epsilon=\epsilon e^{-im(qt+s tx)}$, with $q$ fixed inside the D0 pole and $s$ arbitrary, in a sufficiently small neighborhood of the origin. Every finite Cartesian field jet tends to the same zero jet as $\epsilon\to0$. At the origin every member has $Q=q$ and the same future $n$, yet $A_x=-\partial_x\ln Q=-s/q$. Choose $P$ and its derivatives identically zero. The leaf projection of the native E2 residual is then $A_x$, since the derivative of the potential at zero polarization vanishes. Different $s$ give distinct limits of this equation at the identical Cartesian vacuum jet. This is an off-shell local obstruction to a continuous finite-jet extension of the unchanged E2 response. A boundary divergence leaves the Euler–Lagrange residual unchanged. A completion could alter the polarized coupling, introduce independent foliation data, or restrict the admissible solutions with a demonstrated preservation principle. The isolated scalar evolution tests none of these modifications and assigns no positive cold mass to a third caustic.
