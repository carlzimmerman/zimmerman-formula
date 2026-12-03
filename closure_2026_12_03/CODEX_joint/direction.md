# Local stability with a dynamical direction field

The finite profile can be realized without fourth spatial derivatives. On any bounded regular annulus, one choice of coefficients works for an entire bounded family of smooth, static, increasing spherical backgrounds. The added fields have positive quadratic energy for compact perturbations there and their linear characteristic speeds can be chosen below \(c\). The result applies to the added fields at fixed baryonic source in a preferred inertial frame.

## Equations

Keep \(s=|\nabla\chi|\), \(F(s,h)\), \(K\), \(U\), and the ordinary and cold couplings of [the scalar model](field.md). Take \(n\) as an **independent** spatial unit vector. Put \(P=I-nn^T\), \(h=\operatorname{div} n/2\), \(S=P(\nabla n)P-hP\) including its antisymmetric part, and \(w=(n\cdot\nabla)n\). Use the action
\[
\frac1K\int dt\,d^3x\,
\left(\frac{k_\chi}2\dot\chi^2+\frac{k_n}2|\dot n|^2
-F(s,h)-\alpha|S|^2-\beta|w|^2-K\rho_b\chi\right),
\qquad |n|=1 .
\]
If \(V\) is the integrated spatial energy inside the brackets with positive signs, the equations are \(k_\chi\ddot\chi=-\delta V/\delta\chi\) and \(P(k_n\ddot n+\delta V/\delta n)=0\). All four coefficients are positive constants, with dimensions set by their terms. On an outward radial state \(n=e_r\), \(h=1/r,\ S=w=0\). The direction equation holds since the only vector from varying \(F\) with respect to \(n\) is \(-\nabla F_h/2\), which is normal to the constraint manifold. The static scalar equation is exactly \(F_s=G M_b(<r)/r^2\) with the stated flux boundary condition. Thus the entire resolved spherical lensing formula survives.

## Stability proof

Work on \(0<r_1<r<r_2<\infty\), with smooth compact perturbations or homogeneous Dirichlet variations. Assume \(s,h>0\), the constitutive inverse is smooth, \(F_{ss}\) and \(F_s/s\) are bounded above and uniformly positive, and \(F_{sh},F_{hh}, r^2(F_h)'\) are bounded. Take \(n=e_r+\epsilon v-\epsilon^2|v|^2e_r/2+O(\epsilon^3)\) with \(v\) tangential and let \(\delta\chi=\psi\). Use \(D\) for covariant derivatives on the unit sphere and TF for the trace-free two-dimensional part. The spatial second derivative is
\[
\int r^2 dr\,d\Omega\,\left[
 F_{ss}\psi_r^2+\frac{F_s}{s r^2}|D\psi|^2
 +F_{sh}\psi_r\frac{\operatorname{div}_\Omega v}{r}
 +\frac{F_{hh}}{4r^2}(\operatorname{div}_\Omega v)^2
 +\frac{(F_h)'}2 |v|^2
 +\frac{2\alpha}{r^2}|\mathrm{TF}\,Dv|^2+2\beta |v'+v/r|^2\right].
\]
Indeed \(\delta h=\operatorname{div}_\Omega v/(2r)\), \(\delta^2 h=-\partial_r(r^2 |v|^2)/(2r^2)\), \(\delta S=\mathrm{TF}\,Dv/r\) in the tangent frame, and \(\delta w=v'+v/r\). These give the potential term upon integration by parts.

Put \(C=\sup[F_{sh}^2/(2F_{ss})+|F_{hh}|/4]\), \(J=\sup |r^2(F_h)'|/2\) over the family. Completing the square leaves at least half the radial scalar term at a cost bounded by \(C|\operatorname{div}_\Omega v|^2/r^2\). On the unit sphere
\[
\int(\operatorname{div}_\Omega v)^2+|\operatorname{curl}_\Omega v|^2
=\int |Dv|^2+|v|^2 .
\]
This follows by integration by parts, commuting the covariant derivatives with unit Ricci curvature. Since \(2|\mathrm{TF}\,Dv|^2=2|Dv|^2-(\operatorname{div}_\Omega v)^2\), the angular terms cost at most \((\alpha+C)|v|^2\) and retain \((\alpha-C)|Dv|^2\) after integration with measure \(dr\,d\Omega\). Radially,
\[
\int r^2|v'+v/r|^2 dr =\int r^2 |v'|^2 dr
\ge \tfrac14\int |v|^2 dr .
\]
The last inequality follows by expanding \(\int|r v'+v/2|^2dr\). Therefore \(\alpha>C\) and \(\beta>2(\alpha+C+J)\) suffice for a strictly positive form on nonzero perturbations. Choosing \(C,J\) as common bounds gives common coefficients.

For a spatial covector \(q\), the tangent principal derivative of \(v\) is rank one. Its trace-free norm squared is at least \(|q_T|^2 |v|^2/2\). Together with the scalar square completion and the radial bend term this gives a positive spatial symbol in every direction. It is bounded on the normalized covectors by the same coefficient assumptions. With any initial positive kinetic matrix, the squared speeds are positive generalized eigenvalues of the spatial symbol relative to that matrix. Multiplying both kinetic coefficients by a common sufficiently large constant puts their supremum below \(c^2\). This proof concerns speeds relative to the chosen frame. Conservation of the positive linear perturbation energy follows by multiplying the linearized equations by the perturbation velocities and integrating, with zero boundary flux.

## Where this stops

This result needs an outward radial direction field. Its boundary on a sphere has degree one and cannot be filled by a continuous unit vector on the ball. A regular center requires a defect, a field whose magnitude can vanish, or a different construction. The fields giving the same spherical response here and in the scalar-only model have different dynamics away from that branch. The collapse runs use the equilibrium response or a separate dissipative law. They do not evolve this hyperbolic system.

A positive kinetic normalization fixes neither a relaxation time nor a mechanism for selecting the radial orientation in a cosmological patch. Bounds taken over compact regular states do not extend automatically to zero gradient, zero curvature, the force cap or a caustic. Kinetic mixing with metric and clock perturbations, background stress, and effects of the physical metric on light and tensor waves require a relativistic action. Choosing large kinetic coefficients establishes a mathematical window, without proving that the field equilibrates inside a galaxy's lifetime.

