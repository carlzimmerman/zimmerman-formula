# Can the clock select the third crossing?

The polarization cannot remember an earlier passage when the complete smooth clock leaf, lapse and boundary data return to the same values. The clock itself can lose regularity at its first focus even with the adopted finite stiffness. The explicit example below solves the full covariant equations up to that event. After it, the scalar unit-clock equation admits distinct continuations with the same past. This example carries zero charge. For positive cold charge a separate exact result excludes remaining unpolarized throughout a smooth FLRW-connected region with a positive ordinary active-density contrast. Establishing its subsequent coupled evolution remains the missing step. [Charged restriction](CHARGED.md)

## What the polarization responds to

Fix a regular clock leaf, its spatial metric, lapse \(N=1/Q>0\), and the normal boundary trace of its tangential polarization \(P\). A closed leaf also suffices. Write \(A=D\ln N\), \(\Pi=D_iP^i\), \(K=4\pi G\), and \(c=1\). At fixed clock and metric the action makes \(P\) stationary for the functional

\[
 \mathcal E[P]=\int N\sqrt{h}\,[W(K|P|)+\gamma_L F(\Pi)-P\cdot A]\,d^3x .
\]

Integration by parts gives \(\nabla_P W=A+\gamma_LN^{-1}D(NF'(\Pi))\), the exact leaf equation. Here \(F\) is the adopted convex blend. On \(K|P|<a_0\) the radial and transverse Hessian eigenvalues of \(W(K|P|)\) are \(K/(1-K|P|/a_0)^2\) and \(K/(1-K|P|/a_0)\). Both tend to \(K\) at zero. For any two regular solutions subtract their weak equations and use their difference as the test vector. The integrand becomes the sum of \((P_1-P_2)\cdot(\nabla W_1-\nabla W_2)\) and \(\gamma_L(\Pi_1-\Pi_2)(F'_1-F'_2)\). Its integral vanishes and the first term bounds \(K|P_1-P_2|^2\) from below. Thus \(P_1=P_2\). A return to identical data gives identical polarization on that leaf. This calculation fixes the full spatial forcing and boundary data, which can themselves depend on the evolving charge and metric. It supplies no uniqueness theorem for that joint evolution. [Adopted action and equations](../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex) · [Prior constraint convexity results](../../../closure_2026_11_06/EQUATIONS_IN_ORDER.md)

## A regular spherical clock focuses at a freely specified time

Take \(Q=1,\ P=0,\ \lambda=0\) with no ordinary matter. Since \(n=-d\tau\) is a smooth unit gradient, \(A=0\). Both \(W\) and its vector derivative vanish at \(P=0\), and \(F(0)=F'(0)=0\). E1 and E2 hold, the E3 charge and flux vanish, and every term of the clock stress in E4 vanishes. This works at arbitrary finite constant \(\mu_K,\gamma_L\). The remaining equation is \(G_{\mu\nu}+\Lambda g_{\mu\nu}=0\). Take its de Sitter solution

\[
 ds^2=-dt^2+a(t)^2(dr^2+r^2d\Omega^2),\qquad
 a(t)=e^{Ht},\quad H>0,\quad \Lambda=3H^2.
\]

Work locally on an annulus about \(r_0>0\). Fix the focusing epoch \(T\) and a positive slope \(p_0\). For \(x=r-r_0\) define

\[
 \gamma_p(t)=\sqrt{1+p^2/a(t)^2},\qquad
 h_p(t)=\int_T^t\gamma_p(u)\,du,\qquad
 U(t,x)=\sup_{p\in\mathbb R}\{h_p(t)+px-G(p)\}.
\]

Here \(p\) labels a scalar gradient, distinct from the vector \(P\). Put \(G=0\) on \(|p|\le p_0\) and \(G=y^2e^{-1/y}\) for \(y=|p|-p_0>0\). This is smooth, convex, and grows quadratically. For \(t<T\) the objective is strictly concave in \(p\), since \(\partial_p^2 h_p=\int_T^t a^{-2}\gamma_p^{-3}du<0\). There is a unique smooth maximizing \(p(t,x)\). Set \(\tau=U\). Differentiating at the maximizer gives \(\tau_t=\gamma_p,\ \tau_r=p\), hence the exact future-oriented unit clock \(Q=1\) throughout the smooth past.

For \(|p|<p_0\) the characteristics obey \(x=-\partial_p h_p(t)\). Their label Jacobian is positive until \(T\), when every one reaches \(r_0\). At \(x=0\), \(p=0\), \(n^t=1\), \(n^r=0\). Taking the spherical divergence of \(n=(\gamma_p,-p/a^2,0,0)\) yields

\[
 \nabla_\mu n^\mu(t,r_0)
 = 3H-\frac{a(t)^{-2}}{\int_t^T a(u)^{-2}\,du}
 =-\frac{1}{T-t}+O(H).
\]

The scalar curvature of spacetime remains \(12H^2\). The central clock measures \(dt\) of proper time. Different initial data give any chosen interval \(T-t_i>0\) from a starting slice to this first focus. This rejects a universal focus delay on this branch. The shift symmetry also leaves the absolute clock reading arbitrary. A rule based on elapsed time from a physically specified galaxy event would still need to derive that event and its connection to the ranked caustic. The focus constructed here is deliberately degenerate and has no galaxy source or infalling cold mass.

## What an almost-everywhere continuation decides

Continue \(U\) by the same supremum for \(t\ge T\). A second continuation \(V\) agrees with \(U\) for \(t\le T\), and for \(t>T\) take any \(q>p_0\) and put

\[
 V(t,x)=\max\{U(t,x),\,h_q(t)-q|x|\}.
\]

Both are continuous across \(T\), since \(U(T,x)\ge p_0|x|\). On every compact spacetime set the maximizing momenta for \(U\) are bounded by the quadratic growth of \(G\), so \(U\) and \(V\) are locally Lipschitz. At a differentiable point of \(U\), each maximizing smooth phase touches it from below and has its derivatives. It follows that \(U_t=\sqrt{1+a^{-2}U_r^2}\) almost everywhere. The same argument applies to \(V\) off \(x=0\), where both slopes of its added phase are regular.

They disagree on an open set just after the focus. Choose \(p_1\) strictly between \(p_0\) and \(q\). At \(x=0\) and sufficiently small \(t-T>0\), \(\int_T^t a^{-1}\,du<G'(p_1)\). For \(p\ge p_1\), \(\partial_p h_p\le\int_T^t a^{-1}du<G'(p_1)\le G'(p)\). Evenness then bounds every maximizing \(|p|\) by \(p_1\). Consequently \(U(t,0)\le h_{p_1}(t)<h_q(t)=V(t,0)\).

The conventional forward viscosity test distinguishes the continuations. At a central peak of \(V\) the smooth upper test \(\phi(t,x)=h_q(t)\) has \(\phi_t-\sqrt{1+a^{-2}\phi_r^2}=\gamma_q(t)-1>0\), violating the subsolution inequality. Thus an admissibility condition genuinely excludes one of the two almost-everywhere clocks. The adopted action gives differential equations for regular leaves. At the kinks \(n\) has two distinct traces, and products in expressions such as \(n^\nu\nabla_\nu n_\mu\) need a weak formulation or a controlled regularization. The construction proves nonuniqueness of the **almost-everywhere scalar reduction only**. It gives no pair of weak full-action solutions and does not establish which limit is obtained from positive-charge data. [Crandall, Ishii and Lions, §2](https://arxiv.org/abs/math/9207212)

## Relation to actual halo histories

The adopted \(R_3\) is a ranked boundary on a continued spherical shell sheet. It is a different object from the first singularity of the single-valued scalar above. A five-to-seven jump recovered that boundary in all 42 TFD1 snapshots. The same construction recovered ranks one through five. The paired streams at each regular fold carry vanishing normal momentum flux in its rest frame at the edge. The measured strength of their stress depends on the participating material. Thus identifying the radius in a specified multistream history leaves its selection and its source of force to be derived. [TFD1](../../../closure_2026_11_29/TFD1_third_caustic_dynamics/selection/RESULT.md) · [TFD2](../../../closure_2026_11_29/TFD2_stream_crossing_support/fold/RESULT.md)

CSD1 found weak delivery for its original seeds. A separately initialized, broad growing patch supplies the compact-source mass for at least 1.3 consecutive Gyr in all four closed-reservoir calculations of one galaxy. Those runs compare to \(R_3\) from an external history. When the same experiment turns polarization on globally it uses a prescribed event, and the delayed turn-on meeting both mass and regularity conditions reaches the inner guard within 0.53–2.95 Myr in the four reported runs. These results keep positive charge and its backreaction central to any proposed selection. [CSD1](../../../closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md) · [Growing patch](../../../reviews/claude_closure_review_2026_11_29/streams/growing_patch/RESULT.md) · [Polarization onset](../../../reviews/claude_closure_review_2026_11_29/streams/polarization_onset/RESULT.md)

## Verification and scope

The exact symbolic check constructs the Ricci tensor directly from the four-dimensional metric, checks the unit norm, the expansion residue, convexity derivatives and the sign of the peak test. A wrong-sign metric control breaks the eikonal identity. The continuation and uniqueness arguments above are analytic. This is a follow-up at revision c5c38532f1 with no observational grade. [Computation contract](contract.json) · [Script](check.py) · [Run manifest](run/manifest.json) · [Results](run/results.json)

From the repository root run

    python3 -B closure_2026_12_02/CODEX_rule6_dynamics/selector/check.py /tmp/form_b_focus.json
