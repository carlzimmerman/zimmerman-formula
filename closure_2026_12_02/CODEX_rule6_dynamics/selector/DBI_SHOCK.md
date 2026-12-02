# The DBI clock cannot join distinct pure infall states by a sheet-free shock

Consider a timelike spherical discontinuity with finite one-sided positive conserved charges, pure unpolarized traces, and no surface layer of stress or charge. Ordinary matter is separately conserved and deposits no surface force or charge. The local equations require equal normal fluxes of charge, energy and momentum. This is necessary for a weak solution of the covariant system. In the pure sector the clock stress is that of an isentropic perfect fluid. With units $c=1$, let $n$ be its proper positive charge, $h=(e+p)/n=Q$, $X=h/n$, and $j=n\Gamma v$ the common signed normal flux in the rest frame of the surface. Energy flux is $j h\Gamma$ and radial momentum flux is $j^2 X+p$. For $j\ne0$, equality of energy flux makes $h\Gamma$ continuous. Using $\Gamma^2=1+j^2/n^2$, elimination of $j^2$ gives

$$h_2^2-h_1^2=(p_2-p_1)(X_2+X_1).$$

For the KR1 Dirac–Born–Infeld kinetic function, parameterize positive charge by $s=n/n_*$, $x=s/\sqrt{1+s^2}$, $y=1/\sqrt{1+s^2}$. Then $x^2+y^2=1$ with $x,y>0$. Direct substitution into the action gives $h=1+q_m x$, $p=n_*q_m(1-y)$, $n_*X=y(1/x+q_m)$ with $q_m=1/\sqrt{\lambda_D}>0$. A constant shift of the pressure cancels from the jump. [Published kinetic function, section 4.3.3](https://arxiv.org/html/2404.06584v2#S4.SS3.SSS3) · [Project normalization](../../../closure_2026_11_08/KR1_running_k_mass/RESULT.md)

Write $T=h_2^2-h_1^2-(p_2-p_1)(X_2+X_1)$. The circle identities give an exact factorization

$$(x_1+x_2)x_1x_2 T=q_m(y_1-y_2)(x_1-x_2)(y_1 x_2-y_2 x_1).$$

For $n_2>n_1>0$, $x_2>x_1$ and $y_1>y_2$, so $T<0$. Interchanging the labels reverses the defect and also excludes $n_1>n_2$. If $j=0$, equal normal momenta give equal pressures and strict monotonicity gives equal densities. In either case the common flux then fixes the same normal velocity on both sides. A discontinuous merger of two distinct positive pure infall streams is consequently unavailable as a conservative continuation for D0.

This calculation allows a resolved region with polarization or a solution with a genuine surface stress or charge if the equations can supply it. It assumes finite pure traces on both sides. The instantaneous constraint equations, existence of a time evolution from smooth initial data, and matching through a singular surface are different mathematical questions. [Quadratic result and continuum interpretation](CAUSTIC_CONTINUATION.md) · [Lean algebra](../PureShock.lean) · [Compiler and negative controls](../pure-shock-lean-verification.txt)
