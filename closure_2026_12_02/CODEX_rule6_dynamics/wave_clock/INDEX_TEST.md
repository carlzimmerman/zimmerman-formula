# The third spatial fold can be the first focal point on its ray

**The proposed identification of spatial rank with a ray Maslov index is refuted.** A single smooth cold sheet can have nested 1-, 3-, 5- and 7-stream regions while the three boundary-generating rays have exactly the same radial tangent path from launch. Their conjugate-point indices agree. The signed sheet–fiber intersection number is also identical in all four regions. The unsigned stream count distinguishes the boundaries once a classical sheet is supplied. Converting that count into a change of constitutive law at its third step needs a separate dynamical argument.

CKC1 already showed that an invertible single-clock flow carries no past focal crossing on its regular domain. DSW1 showed that a periodic ray can repeat its local data while accumulating more crossings. The counterexample here tests a different implication, even granting a complete, globally known and continued Lagrangian sheet. Its entire temporal tangent history on the radial subspace agrees at all three spatial boundaries. [CKC1](../../../closure_2026_11_28/CKC1_count_key_carrier/RESULT.md) · [DSW1](../../../closure_2026_11_22/DSW1_dynamical_switch/RESULT.md)

## A cold radial sheet with exact root counts

Start with free Hamiltonian motion \(H=p^2/2\), use dimensionless launch label \(q\) and time \(s\), and put

\[
 X(q)=q\prod_{j=1}^3\frac{q^2-j^2}{q^2+j^2},\qquad
 p(q)=X(q)-q,\qquad x_s(q)=q+s p(q).
\]

The launch is the exact momentum graph \(p=S_0'(q)\), where \(S_0(q)=\int_0^q p(v)\,dv\). The map \((q,p(q))\mapsto(q+sp(q),p(q))\) is an invertible canonical shear, so the full phase-space sheet stays embedded through every projection fold. At \(s=1\) the projection is \(X\). Its derivative has positive denominator and numerator

\[
 N(q^2),\quad N(u)=u^6+56u^5-98u^4-2312u^3+1393u^2+7056u-1296 .
\]

Descartes' rule gives at most three positive roots of \(N\) counted with multiplicity. Rolle's theorem gives one derivative zero between each adjacent pair of \(0,1,2,3\), the four nonnegative zeros of \(X\). There are exactly three positive critical labels, all simple. Oddness supplies their six signed critical values. In decreasing order the three positive critical values are **0.2588708655**, **0.1000055201** and **0.0719255244**. Sweeping inward on the positive side gives the following regular fiber intersections.

| Probe value of \(x\) | Number of sheets over \(x\) | Positive and negative orientations | Signed intersection |
|---:|---:|---:|---:|
| 0.300 | 1 | 1, 0 | +1 |
| 0.150 | 3 | 2, 1 | +1 |
| 0.085 | 5 | 3, 2 | +1 |
| 0.050 | 7 | 4, 3 | +1 |

The orientation here is \(\mathrm{sgn}(\partial_q x_s)\) relative to the initial radial label. The exact calculation uses Sturm counts in the full real line for each probe, isolates the critical roots with rational endpoints and encloses the corresponding critical *values* by rational interval arithmetic. All three enclosures have width below \(10^{-10}\). [Exact check](index_test.py) · [Rational certificates and orientation lists](index_test.json)

The example embeds in positive-radius spherical shells. Replace \(p\) by \(\chi(q)p(q)\), where \(\chi\) is smooth and even, equals one for \(|q|\le4\), equals zero for \(|q|\ge8\), and is nonincreasing for positive \(q\). Use physical initial radius \(L(12+q)\), \(q\ge-12\), and time \(s=t/T\) for positive units \(L,T\). The ball at the origin stays at rest. For \(q\ge4\), \(X'>0\) and \(X-q<0\). Thus the tapered final derivative \((1-\chi)+\chi X'+\chi'(X-q)\) is positive throughout the transition, also on its reflection. No extra folds occur there. The angular Jacobi factors are positive ratios of final to initial radius throughout the moving annulus. Increasing \(T/L\) makes all velocities arbitrarily small. This is an exact free-ray geometry. It does not assert a self-consistent gravitating Form B solution for those shells.

## What the two geometric indices measure

For each of the three critical labels \(q_c\), one has \(p'(q_c)=-1\). From launch to focal time its full **radial** tangent path in canonical position and momentum coordinates is

\[
 (\partial_qx_s,\partial_qp)\big|_{q_c}=(1-s,-1).
\]

In particular the projection first becomes vertical at \(s=1\), with identical transverse crossing form on all three rays. Any consistent signed Maslov convention relative to the configuration-space vertical gives the same value at all three events. Extending the path a small time beyond one avoids the endpoint convention altogether. In this example no ray can cross the vertical twice during free flight, since \(1+s p'(q)\) is affine in \(s\). Nevertheless the third radial boundary exists. For the geometric index definition, the reference Lagrangian plane, endpoints and path all matter. [Robbin and Salamon, *The Maslov index for paths*](https://doi.org/10.1016/0040-9383(93)90052-W)

The global signed fiber intersection is the degree of the proper map, here +1. New image pairs contribute opposite orientations. The full spatial Maslov loop obtained by identifying the constant tangent directions at both ends of the tapered annulus has winding zero. Indeed the canonical shear gives a homotopy to the launch graph, whose oriented tangent has first component one everywhere, followed by continuously turning its launch momentum off. This leaves the endpoint tangents horizontal throughout.

There is a genuine geometric count available on the continued sheet. For this degree-one map, the number of negative-orientation images over a regular radius is exactly \((N_{\rm streams}-1)/2\). It reaches three inside the final boundary. That integer requires all preimages, changes when the fiber crosses a fold and is equally well defined at every other step. Coupling specifically to its third step would supply the desired threshold as input. The Maslov index of a single ray and the signed topological degree supply no such threshold.

## Variation and wave phase

Native Form B varies \(g,\tau,P,\lambda\) in a local spacetime action containing \({\cal K}(Q), P\cdot A, W(K|P|), F(D\cdot P)\) and \(\lambda n\cdot P\). Neither the quadratic nor D0 kinetic choice adds a lifted multi-sheet immersion. E2 is a constitutive equation and E3 conserves the shift current. On a smooth timelike patch \(d\tau\) defines a single momentum one-form. A classical immersed sheet, or the regulator and ray reconstruction used to estimate it from a wave, is additional structure. [PAPER70 action and E1–E4](../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex) · [D0 wave extension](covariant/RESULT.md)

Even given a sheet, a constant multiple of a closed Maslov index has zero first variation under smooth deformations preserving its sector. Such a term supplies no bulk force or shift-current source there. A coupling constructed solely from a cohomology class and a nonconstant weight also needs care. For a real one-form representative \(\alpha\) on a closed curve, replacing \(\alpha\) by \(\alpha+d\zeta\) changes \(\int f\alpha\) by \(-\int\zeta\,df\). The class alone therefore fails to define that weighted coupling. Choosing a geometric connection, a particular localized crossing current or compensating fields can change this argument. These are extra data or operators, and their variation and stress must be supplied. A distinguished endpoint or a boundary interaction can also have a variation of its own.

A coherent wave can measure *relative* phases. For free propagation the stationary actions are values of \(S_0(q)+(x-q)^2/(2s)\). Their Hessian is \((\partial_qx_s)/s\), giving the familiar relative phase of a quarter cycle between the two signs in the one-dimensional stationary-phase convention. At a regular observation radius, add to \(S_0\) a smooth bump constant near one stationary label and zero near every other one. If the bump is small in first derivative, its transition lies where the original stationary equation is bounded away from zero and adds no stationary points there. The bump shifts that branch's action but leaves the streams, local Jacobians and Maslov factors at the observation radius unchanged. Hence the gauge-invariant interference intensity depends on continuous action differences and amplitudes as well. A common phase shift cancels. This test concerns a WKB decomposition away from the fold; uniformization is needed at the fold itself. [Semiclassical propagation and phase indices](https://doi.org/10.1103/PhysRevA.50.997)

The obstruction applies to deriving the third spatial boundary from the listed topological indices or their constant topological action. It leaves open a special dynamical history with a correlated index, and a different action with additional physical fields or a nonlocal sheet observable. Neither a universal impossibility result for such actions nor galaxy-scale rank selection follows from this test. Replay in this directory with `python3 -B index_test.py /tmp/index-test.json`. Action and historical comparisons were checked at revision `c54187686a`.
