# A dynamical polarization with a causal frozen compression system

Add $+\beta |h\nabla_u P|^2/2$ to the [regulated action](../../RESULT.md). For the original exactly luminal bare scalar tuning, every finite positive $\beta$ creates a **superluminal scalar–polarization mode** wherever $pF''\ne0$. A second, explicit action with $c_2=H=10^{-8}$, $c_1=H$, $c_{13}=0$ and $\beta=20\Gamma$ has a **causal symmetric-hyperbolic frozen compression system**. Two independent polarization components have zero front speed and no restoring spatial gradient in the principal action. The model retains static Killing-aligned polarization equilibria on twist-free stationary slices. The added kinetic term and its first variation vanish when $h\nabla_uP=0$. The altered $c_2\theta^2$ also vanishes to first order on a zero-expansion background. This establishes local principal behavior for this action. It supplies no self-consistent galaxy, nonlinear Cauchy theorem, finite-frequency stability classification or revised cosmological solution. [Original-action nonlocality](../RESULT.md) · [Axis check](results.json) · [Oblique check](oblique.json)

## Metric and polarization derivatives in a local triad

Take the same stationary local rest frame and scalar/vector gauge as the parent study, with $g_{0i}=N_i$, $\delta g_{ij}=2\zeta\delta_{ij}+h^{TT}_{ij}$, covariant tilt $v_i$ transverse to $k$, and $n$ the lapse perturbation. Write $p_i$ for the background polarization and $q_i$ for its perturbation in the symmetric orthonormal spatial triad. Then $\delta P^i=q_i-\delta g_{ij}p_j/2$, $\delta P^0=p\cdot v$. These relations follow from the orthogonality constraint. For the derivative terms one obtains

$$\delta\Pi=\partial_i q_i+2p\cdot\nabla\zeta,\qquad \delta(h\nabla_uP)_i=\dot q_i+\tfrac12[p\cdot\nabla N_i-\partial_i(p\cdot N)].$$

In $\delta\Pi$ the time derivative of $\delta P^0$ cancels $-p\cdot\delta a$, the lapse derivative cancels the divergence of the determinant, and the TT metric has zero spatial divergence. In the convective derivative $\delta\Gamma^i_{0j}p_j$ cancels the time derivative of the triad and leaves the curl of the shift. These cancellations are lost if the coordinate components of $P$ are varied as a Euclidean vector with fixed metric.

The local Legendre potential, the linear $P\cdot a$ and the $F'$ variation have fewer derivatives in this dynamical theory. Expanding $-\Gamma F$ gives the dominant $-\Gamma F''(\delta\Pi)^2/2$ plus the term linear in the second variation of the divergence, which has only one derivative. The even-frame wave depends on $g,u$ without their derivatives, so the wave's own principal sector still decouples on these backgrounds.

Let $n_k=k/|k|$, $p_k=p\cdot n_k$, $p_T=p-p_k n_k$, $M=8\pi G_b\beta$, $G=8\pi G_b\Gamma F''$, $A=6+4/c_2$, $D=4/H-2$. Here $G$ denotes the normalized **divergence coefficient**, unrelated to Newton's constant except for the explicit $G_b$ in its definition. The scalar shift and lapse are the original bare constraints and give $A\dot\zeta^2-D\zeta'^2$; the longitudinal shift drops out of the curl. A prime denotes the derivative in direction $n_k$. The remaining polar and transverse shift terms in curvature units are

$$\tfrac12|N_T'|^2+M|\dot q+L N_T'|^2-G(q_L'+2p_k\zeta')^2,\qquad Lt=(p_k t-n_k(p_T\cdot t))/2.$$

Both tensor modes have speed one. Both bare transverse frame tilts have squared speed $c_1/H$ and positive kinetic energy. They are independent of these terms. There are two additional wave modes with the [same wave action](../../../AUDIT.md).

## All directions and both choices of $c_2$

After eliminating $N_T'$ the positive kinetic matrix for $q$ is $K_q=M(I+2MLL^T)^{-1}$. At nonzero frequency the relevant polarization response is $n_k^TK_q^{-1}n_k=1/M+|p_T|^2/2$. The two squared propagating scalar/compression speeds $z=(\omega/k)^2$ satisfy

$$ (z-u)(z-s)-e z=0,\qquad u=D/A,\quad s=G(1/M+|p_T|^2/2),\quad e=4G p_k^2/A.$$

There are also two zero roots from the polarization directions transverse to the compression. For $G>0$ the two nonzero roots are positive. At $p_k=0$ and $u=s$ they cross with independent eigenvectors. The test compares the paired roots and the two zeros to the unrestricted $4\times4$ generalized eigenproblem after shift elimination, including cases with substantial mixing. The largest absolute discrepancy over 209 directions is $8.9\times10^{-16}$. [Oblique reduction and checks](oblique.py)

**Original bare tuning** $c_2=H/(1-2H)$. Then $u=1$. For $k\parallel P$ the polynomial at the metric speed is $-e<0$ at any active polarized point. One positive scalar root exceeds one for every finite $\beta>0$. An optional purely spatial curl of $P$ has no axial scalar perturbation and leaves this counterexample. With the [1,173 conditional archive edge inputs](../RESULT.md), $e=1.98\times10^{-30}$ to $1.68\times10^{-27}$. At $\Gamma F''/\beta=1/2$ the excess in speed is of order $e$; at the coincident scalar/polarization tuning $\Gamma F''/\beta=1$ it is approximately $\sqrt e/2$. These are mathematical departures from the metric cone. They do not quantify an observable timing or radiation bound. A 65-digit generalized-eigenvalue evaluation checks the computed positive excess against a cancellation-free root. [Reproduction](check.py)

**Detuned scalar** $c_2=H$, $c_1=H$ and $\beta=20\Gamma$. For $A>D$ the condition that both nonzero speeds be strictly subluminal is precisely

$$G\left[\frac{4p_k^2}{A-D}+\frac1M+\frac{|p_T|^2}{2}\right]<1.$$

This follows by subtracting the rank-one gradient matrix of $(2p_k,n_k)$ from the positive residual kinetic form $\operatorname{diag}(A-D,K_q)$. At this tuning $A-D=8$ exactly. The entire bracket reduces to $\Gamma F''/\beta+Gp^2/2$, independent of direction. It is bounded uniformly on the regulated domain. The fixed-density positive interpolation obeys $0\le F''<13.626$ by bounding its transition terms by $(734183424/8922115)(5/8)^4+(3165142806/44610575)/1024+1$. Thus $\Gamma F''/\beta<0.682$. The regulated $K_m p/a_0<1$, with $K_m=4\pi G_m$, implies $Gp^2=b(a_0L_*/c^2)^2 F'' (K_m p/a_0)^2<2\times10^{-17}$ for either physical calibration. On the archived edges $F''=1$ and the rank term is $0.05$ plus at most $8.4\times10^{-20}$. The two positive polar/scalar speeds are approximately $0.223607c$ and $0.999999990c$ there. Tensor and bare frame tilt fronts remain luminal. The detuning and $\beta$ are design choices. [Fixed-density switch](../RESULT.md) · [Numerical parameters and outputs](oblique.json)

## Meaning of the zero speeds

Although the shift elimination introduces a direction-dependent kinetic matrix, its inverse acting on the gradient direction is **local** in the resulting equation. In fact $K_q^{-1}k=T k$ with $T=(1/M+p^2/2)I-pp^T/2>0$, independent of direction. Put $d=\nabla\cdot q+2p\cdot\nabla\zeta$. The frozen coupled equations become

$$T^{-1}\ddot q=G\nabla d,\qquad A\ddot\zeta=D\Delta\zeta+2G(p\cdot\nabla)d.$$

Use $w=\dot\zeta$, $l=\nabla\zeta$, $V=\dot q$, $Z=\sqrt G\,d$. Then $l_t=\nabla w$, $Z_t=\sqrt G(\nabla\cdot V+2p\cdot\nabla w)$, $T^{-1}V_t=\sqrt G\nabla Z$ and $A w_t=D\nabla\cdot l+2\sqrt G\,p\cdot\nabla Z$. The positive local symmetrizer gives energy $Aw^2+D|l|^2+V^TT^{-1}V+Z^2$. This first-order constant-coefficient system has finite propagation bounded by its fastest real characteristic. The integral relations $\dot q=V$, $\dot\zeta=w$ recover the undifferentiated fields locally. Side constraints $l=\nabla\zeta$ and $Z=\sqrt G\,d$ are preserved. At $G=0$ the polar principal equation is simply $\ddot q=0$ and the bare scalar still propagates. The energy controls divergence in the active region. Transverse gradients carry no principal energy and the estimate does not control one full derivative of all three components of $q$ from velocity data in the same Sobolev order. Static and cosmological solutions and variable-coefficient nonlinear well-posedness require further analysis.

Reproduce from this directory with `python3 -B check.py > results.json` and then `python3 -B oblique.py > oblique.json`. The first script reads the native cell table and the original gradient script's physical input conversion. Its action parameter and all dynamical verdicts are local to this directory.
