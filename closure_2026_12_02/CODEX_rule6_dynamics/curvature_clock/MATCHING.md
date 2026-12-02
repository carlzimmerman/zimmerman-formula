# Limits on matching a galactic clock to the cosmological clock

## A chemical-potential bound for jointly convex actions

Let the clock contribution be proportional to $IQ-E(I,R)$, where $R$ is the scalar curvature of the clock slice and $Q=E_I$. Suppose $E$ is differentiable and jointly convex on a domain containing the segments from a given local state $(I,R)$ to every positive-density flat state $(J,0)$. More generally, it suffices to have arbitrarily large such $J$. Fix the flat kinetic energy to the D0 calibration. Its DBI form gives

$$
 E(J,0)=J+\frac{2\mu^2}{\lambda}
        \left(\sqrt{1+\lambda(J/2\mu^2)^2}-1\right)
 \le (1+1/\sqrt{\lambda})J=Q_{\rm cap}J .
$$

At any one curved state the supporting-plane inequality then reads

$$
 Q_{\rm cap}J \ge E(J,0)
 \ge E(I,R)+Q(J-I)-R E_R(I,R).
$$

Divide by $J$ and take it to infinity. **Every such curved state obeys $Q\le Q_{\rm cap}$.** The same proof allows a finite additive constant in the upper bound on flat energy, or additional finite environmental variables in the supporting plane. No limit on $R E_R$ across different states is needed. The result relies on the model's high-density extrapolation along the flat ray. A field-dependent shear term can also modify the auxiliary equation for $Q$ on a shearing background.

For a stationary clock with a single constant time normalization, its first integral in a static metric is $NQ\Gamma={\rm const}$, with $N$ the lapse and $\Gamma$ the clock Lorentz factor relative to static observers. For aligned endpoints and a flat outer state at exactly today's cosmological kinetic charge, the weak-field work between them can be at most $c^2\ln(Q_{\rm cap}/Q_{\rm cos})$, or **597.35 / 597.11 (km/s)²** on the two calibrations. This is conditional on a common stationary patch and those endpoint states. The physical expanding exterior is time dependent. The concrete affine and concave actions also admit a bound when the outer state has arbitrary curvature and at least cosmic kinetic density, **7165.39 / 7159.86 (km/s)²**, compared with **44,977 (km/s)²** over 8–20 kpc in the project's frozen Milky Way curve. An outer state that is both curved and kinetically depleted changes that second test. [Two concrete actions and galaxy constraints](shape/RESULT.md) · [Rotation-curve work and stationarity assumptions](../family_clock/PHASE.md)

## A moving sharp boundary

An expanding flat FLRW exterior with finite $I>0$, comoving clock normal $n$, and no polarization has $I\propto a^{-3}$, $Q=E'_0(I)$, $D\ln Q=0$ and

$$
 n\ln Q=-3H\, I E_0''/Q <0 .
$$

Use $c=1$ in these equations. Take a timelike face with a common differentiable tangential trace of $Q$, piecewise smooth bulk fields and positive $Q$. In the halo suppose $k(Q)=0$ for a timelike Killing flow $k$ and that the inward-side clock acceleration tends to zero. Since $A=-D\ln Q$, the halo-side gradient of $\ln Q$ at the face is purely temporal in the clock frame. Its contraction with timelike $k$ vanishes. This forces its full gradient to vanish. On the exterior any future timelike boundary tangent has a strictly negative derivative of $\ln Q$. The two tangential traces cannot agree. This contradiction works for a moving face and does not require the two normal derivatives to agree.

One sufficient condition for the acceleration hypothesis is an unpolarized interior collar. Another uses the native polarization equation
$$
 (1+\gamma F'(\Pi))A+\gamma D F'(\Pi)=\nabla_P W.
$$
At a face with interior traces $P,\Pi\to0$, bounded $D\Pi$, $\nabla_P W(0)=0$ and the adopted smooth blend $F''(0)=0$, its right hand side and gradient term tend to zero. Infinite gradients may change the conclusion. For the one-sided quadratic blend $F''$ need not vanish on approach from above. Continuity of the clock scalar alone also leaves room for a jump in $Q$. The two exploratory changes to $E$ preserve this polarization equation. [Native polarization variation and junction conditions](../junction/RESULT.md) · [Adopted small-divergence blend](../../../closure_2026_11_06/BL3_blend_3d/README.md)

If the velocity frames match through a continuous $n$, write the Killing and boundary velocities relative to $n$ as $V_k$ and $V_w$. Matching the common tangential derivative with arbitrary finite halo acceleration instead requires, in physical units,

$$
  (V_w-V_k)\cdot A_{\rm halo}=3Hc_s^2,
  \qquad c_s^2=c^2 I E''_0/Q .
$$

For relative speed at most 100 km/s this demands at least **2.416 (km/s)²/kpc** at redshift zero in the canonical calibration, falling to **0.0101 (km/s)²/kpc** at redshift two. This is a bound on the clock acceleration at a sharp interface, and fixes the sign of its projection along the relative velocity. The galaxy's circular acceleration is a separate observable. Negative controls are a constant exterior clock (the drift vanishes) and a time-dependent homogeneous interior identical to its own exterior (it matches with zero acceleration). The numerical implementation checks the drift against the direct derivative of the full flat $Q(a)$. [Calculation](matching.py) · [Both calibrations and input hashes](matching.json)

A separate spherical consequence applies if every location of the moving interface is a zero of the *same stationary radial polarization profile*. A continuous nonconstant areal radius sweeps an interval of radii. Throughout its interior the radial polarization profile then vanishes identically. On any open portion occupied by the regular stationary solution the native equation gives $A=0$ and the stationary scalar profile is constant there. Continuity extends this constant to the two ends of the swept interval. A fixed-radius face already carries a constant stationary scalar value. Both cases conflict with the strictly monotone homogeneous exterior trace over a nonzero proper time. This reasoning requires a single stationary profile on the swept domain. It gives no exclusion of finite-width evolving transitions, radially structured infall, a surface with discontinuous $Q$, or a genuine dynamical weak solution. The adopted exterior at the third caustic is a reference halo profile and can differ substantially from homogeneous FLRW there.

## Formal scope

Lean verifies the flat DBI upper-bound algebra, the convex segment derivative inequality, the supporting-plane cap, the curvature-sector Hessian identities and signs, the scalar trace implications, and constancy on an interval with zero derivative. It also verifies positivity of the homogeneous proper-volume Jacobian and the catchment bound from conserved nonnegative mass. The Lorentzian and variational reductions above and the cosmological fits supply the physical hypotheses. [Lean source](../CurvatureClock.lean) · [Axiom report and four semantic controls](../curvature-lean-verification.txt)
