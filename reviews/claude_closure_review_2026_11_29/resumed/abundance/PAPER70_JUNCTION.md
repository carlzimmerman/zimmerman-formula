# Can two unpolarized clock regions form a local overdensity?

For PAPER70’s finite, fixed, positive μ_K, an exactly unpolarized, regular connected clock leaf has uniform bare clock density. Allowing a discontinuity between two positive unpolarized states does not give a conservative shock in this action. A smooth transition with nonzero polarization is possible at the level of the spatial constraint. Its exterior has a specific testable tail, and exact exterior cancellation places an additional condition on the compensating shell.

## Exact statements

1. In the adopted action write K=4πG, α=K/μ_K², d=(Q−1)/α, h=Q=1+αd and p=αd²/2. Here d is proper bare clock charge density, h is enthalpy per unit charge, and p is pressure. At P identically zero on an open leaf region, the continuous limit of the right side of E2 is zero. Π and its spatial derivatives also vanish. Thus A=−D ln Q=0, and Q is constant on each connected component. If this holds over a time interval, Q=Q(τ) and E3 gives θ=∇·n=−Q(dQ/dτ)/(Q−1) wherever Q≠1. Geodesic motion and uniform volume expansion allow shear and spatial curvature. Neither E2 nor E3 makes an arbitrary unpolarized metric Friedmann. On the vacuum branch Q=1 the dust current vanishes and no expansion follows. A single instant with P=0 does not set its time derivative or imply uniform subsequent expansion. The source is PAPER70 lines 54–79, especially E2, E3 and E4. [PAPER70](../../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex#L54)

2. An FRW example with cold charge d∝a⁻³, comoving pressureless matter and Λ has ȧ²=F(a)−k_c, F=A/a+D/a⁴+Λa²/3, A>0 and D≥0. For Λ>0 its unique minimum has a_*³=(3A+√(9A²+96ΛD))/(4Λ). An initially expanding solution on the small-a branch turns at a finite time if k_c>F(a_*). Equality approaches the double root asymptotically. A large-a branch separated by a forbidden interval does not describe recollapse from the big bang. For Λ=0, positive curvature suffices; for Λ<0 monotone F crosses every finite k_c. Choosing k_c independently on either side of a proposed smooth interface does not supply a common clock or solve the gravitational matching conditions. Globally homogeneous recollapse is an exact solution under the stated stress assumptions.

3. For a timelike discontinuity with spacelike unit normal s, assume no material surface layer and separate conservation of clock number and clock stress flux. Write j=d n·s. Integrating E3 and energy-momentum conservation requires j and j h n^μ+p s^μ continuous. For j=0 this requires continuity of p, hence of d>0. For j≠0 the tangential projection fixes the tangential part of h n^μ; the normal part gives [p]=−j²[h/d]. Squaring the tangential relation using n²=−1 and eliminating j gives the Taub condition. For two positive states its residual is exactly

       h₂²−h₁²−(p₂−p₁)(h₂/d₂+h₁/d₁)
          = −α(d₂−d₁)³/(2d₁d₂).

   Consequently d₂=d₁ even without assuming Q is continuous. Shift-flux matching alone is insufficient. Nonzero polarization stress/charge, surface sources, matching across other types of hypersurface, different equations of state or additional entropy degrees of freedom require their own jump equations. Different clock-slice labels cannot create a same-leaf scalar density difference. Other species can have their own density perturbations. Smooth variation of coefficients multiplying only terms that vanish with P and its derivatives leaves the zero-P argument intact if their variations also vanish there. Spatial variation of μ_K or new terms sourcing the clock change the assumptions. [Taub’s jump conditions](https://doi.org/10.1103/PhysRev.74.328)

## Small nonzero polarization and the cost of a boundary

With S=1+γ_L F′(Π)>0, the adopted fixed-parameter E2 gives the exact relation

    −D ln(Q/S) = K P / [S(1−K|P|/a₀)].

For unpolarized endpoints with S=1 and a connecting path of proper length L, let z=max_path K|P|/a₀<1. On branches with S≥1,

    z ≥ |ln(Q₂/Q₁)| / [a₀ L+|ln(Q₂/Q₁)|]                 (c=1).

This follows by integrating the tangential projection and bounding it in absolute value. If only S≥S_min>0 is available, replace a₀L by a₀L/S_min. The estimate concerns exact spatial matching and imposes no stationarity.

For a constructive test, linearize around Q₀>1, P=0 on an unbounded Euclidean proper spatial slice, with decaying perturbations. Let ψ=δ ln Q and let δρ_Q denote the **total proper Noether charge** of E3, which includes divergence of polarization. The adopted blend has F′(0)=F″(0)=0. Then E2 gives P=−Dψ/K to first order, and the charge definition in E3 gives

    (−Δ + m²)ψ = K Q₀ δρ_Q,        m=μ_K Q₀.

In particular spatially varying charge can coexist with arbitrarily small P when the contrast amplitude is small. A compact nonnegative spherical excess has a positive exterior potential ψ=K Q₀ exp(−mr) C/r, with outward P_r=(m+1/r)ψ/K and

    C = ∫₀ᴿ r² δρ_Q(r) sinh(mr)/(mr) dr.

Thus a localized charge excess generically has an exponentially decaying exterior. An exactly vanishing exterior to this order is equivalent to C=0. Ordinary mass compensation is ∫r²δρ_Q dr=0. The weight sinh(mr)/(mr) is strictly increasing at m>0, so a positive core with a **single** compensating negative shell and zero ordinary mass has C<0. A second sign change can cancel both moments. This statement concerns clock charge; compensation of baryonic or total gravitational mass is a separate condition. The earlier current/IGNITION.txt equation (7) addresses the instantaneous rate from compression on an initially unpolarized slice. Here the source is the prescribed total charge on one slice.

A checked example uses m=1 in length units and H(t)=exp[−1/(1−t²)] for |t|<1, zero otherwise. Normalize the three radial functions H(r/0.8), H((r−1.5)/0.4), H((r−2.5)/0.4) to unit ∫r² dr mass. Their Yukawa moments are 1.03624431, 1.44796213 and 2.46589379. Coefficients (1,−1,0) yield C=−0.41171781. Coefficients (1,−1−v,v), v=(C₂−C₁)/(C₃−C₂)=0.40446508 using one-based component labels, give zero for both moments. The entire profile can be multiplied by a small common amplitude so the absolute background charge stays positive. An independent radial boundary-value solve for u=rψ/(KQ₀), on [0,6] with u″=u−rδρ_Q, u(0)=0 and u′(6)+u(6)=0, returned exp(4)u(4)=1.50×10⁻¹² for the double cancellation. The positive core alone differed from its predicted tail by 4.72×10⁻¹¹.

This gives initial spatial data for the clock constraint and a condition for exterior cancellation. Gravitational initial constraints E4, fluxes and time evolution still determine whether a proposed finite-amplitude object actually forms or collapses. Curved slices, external boundary fields or nonlinear evolution can change the tail or regenerate it.
