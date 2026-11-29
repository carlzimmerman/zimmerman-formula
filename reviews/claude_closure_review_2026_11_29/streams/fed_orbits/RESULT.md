# An exact halo sustained by successive incoming streams

**Yes, a steady supply of unbound streams can maintain the proposed cold-mass profile all the way to the centre, even if every individual stream comes back out.** In the stationary spherical kinetic interpretation there is a positive incoming distribution that does this exactly. Particles have different angular momenta and turn at different radii. This construction determines the distribution from the desired halo. A formation theory must make that distribution arise from its initial conditions or its equations at the boundary.

There is also a lower bound on what an outside source must supply, regardless of how it distributes unbound energies and angular momenta. For the 28 galaxy, epoch and calibration combinations in the seven simulated patches, **an entirely unbound stationary halo has case-specific minimum incoming rates of about 78–676 solar masses per year**, depending on the case. Crediting the material already on bound orbits at its long-time average leaves lower limits of about 51–401 additional solar masses per year if the remaining support is to come from unbound arrivals. These rates are lower bounds in each model potential. They are not measurements of astronomical accretion.

## A positive source for the full interior profile

Work inside the third-caustic boundary R of the compact-source prescription. The enclosed cold mass C, its derivative y and the positive binding potential ψ=−Φ are known. Define g=−ψ′>0, with the potential zero at infinity. Consider a spherical distribution of orbit orientations, one specific energy E≥0 for all incoming particles, and a one-way incident mass current dJ=w(q)dq at R, where q=j² is squared specific angular momentum. The outgoing branch is the same mass after pericentre. Put

    u(r)=2r²(E+ψ(r)),     v_rad²=[u(r)−q]/r².

The increasing native effective enclosed mass guarantees ψ(r)≥rg(r). Thus u strictly increases, and each accessible q has its pericentre where u=q. At a given radius both signs of the radial speed contribute. Time spent per radial distance gives the integral equation

    F(u) = y(r)/(2r) = ∫₀ᵘ w(q)/√(u−q) dq.

This equation fixes the required one-way distribution uniquely at the chosen energy. Integrating once more against the same square-root kernel gives

    J(q)=∫₀ᑫ w(l)dl = (1/π)∫₀ᑫ F(u)/√(q−u) du,

since the convolution of the two kernels is π. The singularity w(q)∝1/√q at zero angular momentum is integrable. For the native target and physical baryonic mass Mb,

    F=Mb/[rm²√(1+4r²/rm²)],                 rm²=G Mb/a₀.
    π√q w(q)=∫₀¹ [F+2u(dF/du)] at u=q(1−s²) ds.

This also constrains the directions of arrival. At the boundary write q=u(R) sin²α with α measured from inward radial motion. An isotropic monoenergetic reservoir has constant dJ/dq because projected solid-angle flux is proportional to cosα sinα dα. It would give F proportional to √u and an interior shell mass y proportional to r² near the finite central potential. The native target instead has y proportional to r. Its required current has dJ/dq ∼ F(0)/(π√q), or finite nonzero dJ/dj as j→0. The incoming population must place more weight on nearly radial trajectories than a smooth isotropic bath. This condition concerns the adopted cusp extending to the centre. A physically resolved core would change it.

A sufficient condition for a positive spectrum at *every* q is 2(E+ψ)>rg[1+4r²/rm²] throughout the ball. It makes the integrand on the right positive, as follows by differentiating F and u. Choose the explicit energy

    E=2 R³g(R)/rm².

The function r³g=G r M_eff(r) increases to R. Hence 2E≥4r³g/rm², and 2ψ>rg supplies the remaining term. The target's core behaviour, the unbound trajectories and the edge current are all covered by the same source. At R only q<u(R) is injected. The zero-flux set with exactly grazing incidence does not affect the construction. The example is a cold, monoenergetic measure in phase space. An initially empty ball needs a filling transient, and a source with an outgoing drain must continue to operate. Extending the steady beams to infinity at E>0 would give dM/dr tending to 2J/√(2E), hence infinite total exterior mass. At E=0 the exterior shell mass per radial distance grows as √r in this finite-mass potential. A finite feeding region or a finite-duration inflow avoids that divergence and needs explicit boundary physics.

For this sufficient choice the physical incident speed at the edge is 815–1,514 km/s in the 28 cases. The required incoming current is 534–3,772 solar masses per year. Maintaining an already filled halo for eight billion years uses C(R)+J·8 Gyr of distinct material. For these particular solutions that is 2.60–11.31 times the cold mass of the *entire* respective archived patch, including its exterior. This energy was chosen for a simple positivity proof. Those currents and mass factors are examples, not physical minima.

Lower-energy solutions can be more economical. We separately inverted the spectrum at E/ψ(R)=0, 1/4, 1 and 4. The regularized weight stayed positive at all sampled angular momenta in 1, 6, 16 and 28 of the 28 cases, respectively, on two meshes. A negative weight excludes that *single energy* for exact support. A sampled positive weight is numerical evidence. At E=4ψ(R) the one-way currents are 182–1,580 solar masses per year. In the one positive parabolic example (higher-mass seed 13, canonical, z=0.3), a subsequent [interval certificate](../parabolic/RESULT.md) proves the sign over every angular momentum. The already occupied interior plus eight billion years of fresh edge arrivals totals 79.4% of the complete archived stock. This counts material at the edge and in the interior. A [second residence-time bound](../turnaround/RESULT.md) shows that keeping these same streams populated between the edge and turnaround would exceed the native enclosed stock. The [direct boundary comparison](../boundary_sample/RESULT.txt) measures the actual rates and directions in this example. The real initial positions and velocities in that archive still fail the independent timing bound. A sufficient inventory alone does not deliver material with the required angular momenta or history.

## A bound that applies to any mixture of unbound streams

For a spherical orbit with E≥0,

    (1/2) d²(r²)/dt² = v²−rg = 2(E+ψ)−rg.

The function 2ψ−rg decreases outward because its derivative is −g−G M_eff′/r≤0. It is positive at R. Let h=2ψ(R)−R g(R). Measured from a pericentre p where the first derivative of r² vanishes, r²≥p²+h t². Every unbound transit therefore spends at most

    D_max=2R/√h

inside the ball. This holds for all angular momenta, all unbound energies and both halves of a transit. In a steady population the enclosed mass is the incident current weighted by transit duration. The total one-way current must be at least C(R)/D_max. Across the 28 targets D_max ranges from 0.420 to 0.608 Gyr. Trajectories that change energy in an evolving potential and particles captured onto bound orbits fall outside this proof.

Over a finite window W, credit the entire archived population with its phase-optimized average contribution U_W C(R). Each additional unbound label can supply at most its mass multiplied by D_max in integrated mass-time, including labels inside at the start. The additional distinct mass required is at least [1−U_W]C(R)W/D_max. For W=8 Gyr the case-specific lower limits range from 3.59×10¹¹ to 2.91×10¹² solar masses. The finite-window statement counts every distinct added mass once. It need not have crossed the boundary for the first time during that window.

## Scope and verification

This is an exact open-boundary interior solution in the prescribed collisionless spherical force. Setting its incoming angular-momentum distribution from C leaves open the origin of the cosmological reservoir, the selection of R₃, the exterior self-gravity and stresses, and how a smooth clock continues through crossing. The construction works across the continuum of positive acceleration scales satisfying the stated profile conditions. Exact steady replenishment with a free source consequently does not select κ=1/2 or the cosmic cold-to-baryon ratio.

We use the same 28 fixed potentials and target masses as the [complete-patch orbit calculation](../occupancy/RESULT.md). For each of 140 inverse spectra the independent forward transform recovers the differential mass profile at 84 radii to within 3.40×10⁻⁸ relative on the production mesh. The inverse also recovers the analytic constant-speed distribution. Refining the radial mesh from 1,025 to 3,073 and quadrature from 64 to 128 changes the current by at most 2.62×10⁻¹⁰ relative and does not change any minimum-weight sign.

From this directory, with NumPy and SciPy installed, run the following.

    python3 -B check.py /tmp/fed-coarse.json
    python3 -B check.py /tmp/fed-fine.json --mesh 3073 --quadrature 128
    python3 -B verify.py /tmp/fed-coarse.json /tmp/fed-fine.json

[Calculation](check.py) · [All spectra, currents and lower bounds](results.json) · [Independent controls](verification.json) · [Verification code](verify.py)
