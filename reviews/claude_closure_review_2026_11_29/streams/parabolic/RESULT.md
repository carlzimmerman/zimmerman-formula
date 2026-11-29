# A positive parabolic angular-momentum distribution over the entire interval

For the canonical z=0.3, group 10.45, seed 13 native potential, the zero-energy incident distribution is positive for **every** accessible squared angular momentum q. An integer interval calculation proves

    π√q w(q)/F(0) ≥ 2.10075×10⁻⁵,       0 ≤ q ≤ u(R₃),

with the left endpoint interpreted by its finite limit. The direct inverse at the upper endpoint gives 2.46951×10⁻⁵. Some of its integrand is negative: the positive sign follows from the weighted integral, and holds between sampled momenta as well as at them.

This gives a stationary spherical kinetic realization of the adopted interior profile, from the centre to R₃=61.3982 kpc. Its speed at R₃ is 292.46 km/s, and its one-way incident rate is approximately 655.8 solar masses per year. The energy E=0 convention is zero speed at infinity. A formal steady stream with that energy can be specified at finite radius on its inward branch; starting a particle literally at infinity does not give finite travel time. The calculation establishes a possible boundary distribution in this particular potential. Producing the required current in a cosmological time interval and evolving a multistream clock remain separate issues.

## What is enclosed

For x=r/R₃ define c=R₃/r_s, d=4(R₃/r_m)², ℓ(z)=log(1+z)/z with ℓ(0)=1, and β equal to the coefficient of the inner NFW potential divided by the central binding potential. In the native halo the latter coefficient is G(B−M_b)/[r_s n], with n=log(1+T/r_s)−T/(T+r_s) and T the turnaround radius. Then

    P(x) = ψ(x)/ψ(0) = 1−β[1−ℓ(cx)],
    t(x) = √[u(r)/u(R₃)] = x√[P(x)/P(1)],    u=2r²ψ,
    v(x) = rg/(2ψ) = β[ℓ(cx)−1/(1+cx)]/[2P(x)],
    F(u)/F(0) = (1+dx²)⁻¹ᐟ²,                 F=C′/(2r).

The first passage to pericentre and return give F(u)=∫₀ᵘ w(q)dq/√(u−q). Integrating again against the same Abel kernel and differentiating gives

    H(s) = π√q w(q)/F(0) = ∫₀^{π/2} K(x(s sin θ)) sin θ dθ,
    s = √[q/u(R₃)],       x(t) = inverse of t(x),
    K(x) = [(1+dx²)⁻¹−v(x)] / [(1−v(x))√(1+dx²)].

Here K represents (F+2u dF/du)/F(0). On the whole parameter box and radial range the enclosure gives v<0.0451. Thus t increases strictly for x>0 since d ln t/d ln x=1−v, and is regular at zero. The inverse weight has the usual integrable 1/√q divergence as q approaches zero; H(0)=1 exactly. There is no point mass at either endpoint in this construction.

The native shape parameters are c=2.03704468530377, d=343.578385354217 and β=0.350046587653538. The proof covers the entire Cartesian box c∈[2.03704468,2.03704470], d∈[343.57838,343.57839], β∈[0.35004658,0.35004660]. The published occupancy input fixes the case; its halo constructor checks R₃ and C(R₃). An independent comparison at 101 radii recovers the original potential to 2.3×10⁻¹⁶ relative and its v to 4.2×10⁻¹⁷ absolute. This identifies the box containing the adopted numerical potential; it is not an observational uncertainty interval. [Native reference check](native.json) · [Occupancy constructor](../occupancy/check.py)

## Uniform lower bound

1. Partition 0≤x≤1 into 16,384 closed equal cells. Bound K below on each cell by kᵢ and enclose each mapped knot tᵢ for every parameter triple in the box. All arithmetic uses signed integers with endpoints rounded outward on a 2⁻⁵⁴ grid. Square-root bounds use integer square roots. For ℓ(z), take y=z/(2+z) and sum (2/(2+z))∑ y²ʲ/(2j+1) for j=0,…,29. Before multiplying by 2/(2+z), the remaining positive tail is at most y⁶⁰/[61(1−y²)]. The decreasing property of ℓ follows from ℓ(z)=∫₀¹ (1+zh)⁻¹ dh.
2. Write the lower step function as k₀+∑Δᵢ 1[t≥tᵢ], Δᵢ=kᵢ−kᵢ₋₁. Each jump has exact integral A(s,tᵢ)=√max(0,1−(tᵢ/s)²); set A=0 for s=0 and tᵢ>0. This formula retains the cancellation from the negative part of K and needs no quadrature or interpolated inverse.
3. On an entire s interval [l,h], a positive jump contributes at least Δᵢ A(l,tᵢ,upper), using the upper knot bound and a downward-rounded square root. For a negative jump use Δᵢ A(h,tᵢ,lower) with an upward-rounded root. The monotonicity in both arguments proves the lower estimate, including intervals that straddle a knot. The integer sums use denominator 2¹⁰⁸.
4. Eleven abutting closed s intervals cover [0,1]. The smallest bound is 2.10075343765×10⁻⁵ on [0.9990234375,1]. A separate 8,192-cell enclosure already gives 9.8680×10⁻⁶ over the same full interval. The certificate stores every interval and its exact lower-bound numerator, plus a radial cell on which the upper bound of K is negative.

The proof uses no scientific numerics libraries. Running `python3 -B certify.py` produces [the interval certificate](certificate.json). With NumPy, SciPy and the published occupancy dependencies, `python3 -B verify_native.py` independently checks the native input, inverts t by root-finding, and evaluates four ordinary quadratures and the dimensional incoming current. [Proof code](certify.py) · [Native comparison code](verify_native.py)
