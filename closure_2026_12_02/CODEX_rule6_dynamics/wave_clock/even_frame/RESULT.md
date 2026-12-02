# A local relativistic wave action for both signs of charge

One explicit action has a regular wave equation where the charge changes sign, causal wave fronts on a prescribed smooth frame, and a homogeneous solution compatible with three of the project's early-universe checks. The circular positive- and negative-charge solutions both resist a small tilt of the polarization frame. At today's cosmic mean the tilt oscillation frequency is only 0.00141 times the Hubble rate. This low restoring frequency limits when one can apply the native Form B response to the new action. [Independent cone audit](AUDIT.md) · [Same-action background](../cosmology/even/RESULT.md)

## Fields and action

Use signature $(-+++)$, $K=4\pi G$, $c=\hbar=1$. The fields are the metric, the two Cartesian components of $\Psi$, an independently varied unit timelike vector $u$, and a polarization $P$ orthogonal to $u$. The constraints, gravitational term, ordinary matter, native acceleration term $P_a u^b\nabla_bu^a$, potential and smoothed divergence stiffness for $P$ are those of the [independent-frame action](../frame_action/RESULT.md). Replace its entire wave Lagrangian by the following expression. In the archive's normalization $Y=|\Psi|^2$ and $V$ is its D0 potential. The physical wave Lagrangian is the displayed expression divided by $2K$.

$$
\begin{aligned}
q&=\sqrt{2V'(Y)},\quad J_a=\mathrm{Im}(\Psi^*\partial_a\Psi)/m,\quad
S=Yq,\quad A=Yq^2/2,\quad h^{ab}=g^{ab}+u^au^b,\\
z&=-J_a J^a/S^2,\qquad s=h^{ab}J_aJ_b/S^2,\\
2K\mathcal L_w&=-\partial_a\Psi^*\partial^a\Psi/(2m^2)-V(Y)
+A\alpha(Y)\{\sqrt{1+(z-1)^2}-1-\epsilon g(z)l(s)\},\\
g(z)&=\max(0,1-4(z-1)^2)^4,\quad l(s)=s/(1+s),\\
\alpha(Y)&=0.05\exp(-Y_s/Y),\quad Y_s=2\mu^2/\sqrt{\lambda_D},\qquad \epsilon=10^{-4}.
\end{aligned}
$$

The added term is defined to be zero at $Y=0$. Exponential suppression gives a $C^3$ extension in Cartesian field variables and first derivatives at a node. At $Y>0$ the invariant $z$ is unchanged by tilting $u$. The $s$ derivative supplies the restoring force. These functions and the two dimensionless constants are exploratory choices. The normalization and potential use the existing fits. The wave mass and the conserved cosmological charge are inputs. [D0 normalization and potential](../covariant/RESULT.md) · [Node and large-boost bounds](AUDIT.md)

The $U(1)$ phase symmetry yields a local conserved current. $J_a$ above defines the invariants. To obtain the actual conserved charge one varies the full action with respect to the phase gradient. For a homogeneous phase rate $Q$ on the future frame this gives $I=YQ[1+\alpha(z-1)/\sqrt{1+(z-1)^2}]$, $z=Q^2/q^2$. The derivative with respect to $Q$ is at least $0.95Y$, so at fixed positive $Y$ the phase rate is unique for each signed charge. The homogeneous calculation conserves $a^3 I$. No boundary charge source is present in this action. [Charge inversion](../cosmology/even/RESULT.md)

## What follows from this choice

* On both aligned circular solutions $Q=\pm q$, the action supplies a positive tilt stiffness $D=\alpha\epsilon Yq^2$ in the normalized units. A fixed smooth metric and frame give a luminal amplitude front and a phase front with squared speed $(1+\alpha\epsilon)/(1+2\alpha)$ there. An analytic bound on the full wave principal symbol extends causality and hyperbolicity to arbitrary boosts, spacelike currents and nodes. A numerical Hessian comparison has maximum absolute error $1.14\times10^{-8}$ in 150 cases. The prescribed-frame wave Hamiltonian is bounded below. [Proof, assumptions and discarded coupling](AUDIT.md) · [Numerical controls](cones.json)
* At $10^{-20}$ eV one near-circular, finite-charge trajectory on each calibration passes the archived nucleosynthesis excess B1b, the instantaneous pressure bound C1(a) and the recombination energy per charge C1(c). On the canonical calibration the BBN excess is 0.0273593 (limit 0.067), $|p|/\rho\le0.00010792$ throughout $100\le z\le3400$ (limit 0.001), and $E/I$ at $z=1100$ lies in $[0.9998658,1.0004856]$ (allowed $[0.999,1.001]$). One radial initial state was specified for these comparisons. [Coupled equations, alternate fit and controls](../cosmology/even/RESULT.md)
* The unit vector itself is a dynamical field. Eliminating its tilt in the native way requires frequencies much smaller than $\sqrt{KD_{\rm phys}}$. At the mean charge today this frequency is $0.00140688 H_0$ on the canonical fit and $0.00140676 H_0$ on the alternate fit. A reduced subhorizon calculation on the adiabatic circular branch bounds the pressure at the heavy mass to below $6.74\times 10^{-11}$ of self-gravity for $k\le0.25$ Mpc$^{-1}$ and $100\le z\le3400$. The metric and radiation perturbations in the full theory still need evolving. [Perturbation equations and reference transfer](gravity/RESULT.md) In vacuum the new term vanishes and the degenerate scalar sector of the unchanged gravitational frame remains. There is no derived third-caustic rule for this action. [Gap calculation](cones.py) · [Vacuum degeneracy](../frame_action/RESULT.md)

Seven algebraic implications concerning the coupling compile in Lean. They check sign, cone and energy margins under their stated hypotheses. The analytic estimates of the derivatives, the covariant equations and the integration of the homogeneous solution are additional inputs. [Lean file](../../FrameCone.lean) · [Compiler and three rejected mutations](../../frame-cone-lean-verification.txt)

Run `python3 -B cones.py` here to replay the local coefficient checks. The cosmology report gives a separate replay for the same Lagrangian on an expanding background.
