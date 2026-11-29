# Steady open streams through the third-caustic annulus

Continuously replenished, unbound radial streams can approximate the native local density from 0.25 R₃ to R₃ remarkably closely at z=0. One incident speed is optimal even among positive mixtures of speeds and angular momenta that **all traverse this full interval**. Exact agreement is impossible in that class. Its clearest physical cost is throughput. For the canonical example near 10¹⁰ solar masses in compact baryons, matching the two endpoint shell densities alone needs at least 640 solar masses of incoming cold charge per year. The best uniform interior approximation needs 641.

TFD2 had already constructed a stationary population with angular momenta and turning points selected from the final profile, and tested phase mixing of the recorded material. Here the source is an open boundary. The density inside is set by residence times on untrapped crossings. Constant flux in this continuation is a boundary condition. It is not supplied by the clock action. [Packaged native profile](native_profile.py) · [TFD2 reference counts and examples](reference.json) · [XJ1 adopted layout](../../../../closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lib2.py)

## Shape and sharp error

Let a=R₃/4, R=R₃ and Φ′(r)=g(r)>0. Write y=C′=4πr²ρ. The native compact target is

    C_t=M_b(√[1/4+(r/r_m)²]−1/2),      (M_b/r_m)²/y_t²=1+r_m²/(4r²)=H_t.

A positive stationary beam of specific energy E and angular momentum magnitude j contributes dy=dJ/√v², with v²=2(E−Φ)−j²/r². Here dJ is gross charge per unit time, summing inward and outward passages. No sources, sinks, turning points or changes of weights occur inside the interval. The two directions need not split equally for this local shape theorem. Incident rates below assume equal branches produced by conservative through-passage.

Write u(Φ)=r⁻². Its first derivative is −2/(r³g); its second derivative is positive wherever (r³g)′>0. The compact Newtonian point potential has this property, as does the actual TFD2 reduced force inside R, g=G B_diffuse(r)/r². Hence H_t is strictly convex in Φ. Conversely, each beam's v² is concave in Φ. For f=v², the second derivative of y⁻² is

    y⁻³ ∫ f″ f⁻³ᐟ² dJ
       − (3/2)y⁻³ [∫(f′)² f⁻⁵ᐟ² dJ − (∫ f′ f⁻³ᐟ² dJ)²/y] ≤ 0.

The bracket is nonnegative by Cauchy–Schwarz. Truncations and pointwise limits give concavity for positive spectra with finite density, including integrable endpoint behavior. Equality is attained by a single radial speed. Thus the target and any through-flow have opposite curvature for their inverse-square shell densities. No adjustable speeds repair an exact fit.

Let L be the straight chord of H_t between the two endpoint potentials. Set D=max L/H_t. If a candidate lies within fractional error ε in y everywhere, concavity requires H_t/(1−ε)² ≥ L/(1+ε)². The best possible fractional error is exactly (√D−1)/(√D+1). A single radial energy makes the inverse-square shell density proportional to L; rescaling the flux balances the high and low errors. If the two endpoint densities must be exact, the greatest permissible all-through contribution inside is y_t√(H_t/L). Any extra population or source covering the deficit must supply at least the integral of y_t[1−√(H_t/L)] over the annulus. With pericentres inside it, stream support can change with radius and the theorem permits a different result.

For a launch boundary b beyond R, define the endpoint-fit energy E_* = Φ(R)−H_t(R)/L′ and E_b=Φ(b). The best available monoenergy is max(E_*,E_b). To see why other speeds or angular momenta cannot improve it when E_b>E_*, use a radial reference beam of energy E_b. For each beam launched at b, its density divided by the reference density is nonincreasing in Φ. Indeed 2(E−E_b)≥j²u(b) and convexity gives u+(E_b−Φ)u′≤u(b). These two inequalities give the sign by differentiation. Write q for the reference-to-target density ratio. For E_b>E_* its left endpoint is its maximum. In detail, q²(a)/q²(R) equals [H_t(a)/H_t(R)](E_b−Φ(R))/(E_b−Φ(a)); it equals one at E_* and grows with E_b. The derivative of H_t/(E_b−Φ) has numerator H_t′(E_b−Φ)+H_t whose derivative is H_t″(E_b−Φ)>0, so there is no interior maximum. A minimum can lie inside or at an endpoint. If r_min minimizes q, any positive mixture is q times a nonincreasing multiplier m, hence q(a)m(a)/[q(r_min)m(r_min)]≥q(a)/q(r_min). This proves the minimax assertion after optimizing the common flux normalization. For b>R the denominator E_b−Φ remains positive on the closed test interval, including when the reference orbit starts at rest at b. For the native exterior, the effective enclosed mass is positive and increasing out to turnaround; beyond it the material mass is held fixed and the subtracted polarization term decreases. Thus (r³g)′>0 extends to b. Zero entry speed gives an infimum if the supplier requires strictly positive entry speed. Taking b=∞ uses the finite-mass exterior continuation.

A second certificate uses just C at a, 0.5R, 0.75R and R. Divide the interval into its three equal bins, and let yᵢ=ΔC/Δr and φᵢ be the bin average of Φ. Each open beam has convex density in Φ. Jensen's inequality bounds the shell density at each side-bin mean potential by that side's mean density. Every middle-bin potential lies between the two side-bin means, so its density is bounded by their chord. Integrating that affine bound gives y₂≤(1−t)y₁+t y₃, t=(φ₂−φ₁)/(φ₃−φ₁). All means use uniform dr, as required for ΔC. The aperture coefficients for the signed violation, multiplied by the common bin width, are (1−t,t−2,1+t,−t). The native masses violate this in all 699 cases tested. The lower bound on the maximum fractional *cumulative* error is the signed violation divided by the sum of absolute linear-combination coefficients times their aperture masses. This finite-aperture bound is generally smaller than the shell-density bound.

## Magnitude and supply

| Epoch and calibration | Cells | Median best error in y, boundary at infinity | Median four-aperture error lower bound | Median minimum radial inflow, stocks/Gyr | Same with 5% endpoint tolerance |
|---|---:|---:|---:|---:|---:|
| z=0 canonical | 191 | 0.0724% | 0.00382% | 2.69 | 0.544 |
| z=0 alternate | 196 | 0.0630% | 0.00332% | 3.08 | 0.583 |
| z=2.2 canonical | 151 | 1.02% | 0.0481% | 1.09 | 0.586 |
| z=2.2 alternate | 161 | 0.867% | 0.0435% | 1.19 | 0.618 |

The stock is the native assigned cold charge inside turnaround. The inflow bound in these columns uses the full annulus and the two endpoint shell densities, allowing arbitrarily favorable external launch energy. For radial beams put Δ=2[Φ(R)−Φ(a)] and s=y(a)/y(R). Normalize the spectrum by its contribution to y(R). Then s is the mean of v_R/√(v_R²+Δ), a concave function of v_R. Jensen gives

    incoming charge/time ≥ (1/2)y(R)√Δ s/√(1−s²).

One speed saturates it. For fractional endpoint tolerance η substitute (1−η)y(a) in the numerator y(R)s and the conservative s_min=(1−η)y(a)/[(1+η)y(R)] in the denominator. This throughput statement assumes radial motion. The preceding shape tests also cover nonzero angular momenta for beams transiting the interval.

The canonical z=0 example has R=52.96 kpc and stock 6.02×10¹¹ solar masses. Its optimized stream has speed 480 km/s at R and 444 km/s at infinity and takes 0.0806 Gyr to cross the annulus once. It fits y to 0.174%. Continuing that same beam through the native central potential gives C(0.25R) 14.3% high and C(R) 3.18% high. Integrating a close local fit still counts the material it brings through the core. At z=0 the local optimum is accessible from infinity in every tested cell. At z=2.2 this holds in only 60/151 and 70/161 cells; the table imposes the infinity boundary on the shape test.

These interior scores exclude the *outer* one-sided limit at R. Wherever the target density jumps at R while the beams continue smoothly, any continuous shell density has two-sided relative error at least |y₊−y₋|/(y₊+y₋). The medians at z=0 are 32.6% and 37.6%. This is a statement about one-sided local densities; an enclosed mass remains continuous.

A steady source can maintain these residence times for a finite interval after the beam is established. Equal incoming and outgoing flux gives zero net gain and positive gross throughput. Sustaining rate J_in for duration Δt uses J_in Δt of distinct incident charge when arrivals are unbound and unrecycled. A preoccupied annulus can also show a transient without that boundary history. The near-fit does not generate its high-speed source, match the complete halo profile, or determine the duration for a cosmological patch. Angular momentum that creates pericentres in the interval, intervening scatter, evolving potentials and genuinely time-dependent stream weights require their own source and transport calculation.

**Verification.** Run `python3 -B check.py` in this directory. The script uses the packaged native constructor and published XJ1 inputs, checks four archived cell counts and eight representative R₃ values, compares the radial potential averages with independent dilogarithm primitives, recovers the exact monoenergy control for a force proportional to r⁻³ and tests a positive mixture carrying angular momentum. Each cell includes the turnaround and infinity energy thresholds, shape and rate tests, and core continuation in results.json. Source hashes and package versions are included. The figures inherit the native halo prescription and its fitted physical inputs.
