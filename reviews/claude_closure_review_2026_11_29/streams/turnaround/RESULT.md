# How much of a stationary halo must turn around locally?

**A stationary halo built entirely from streams that travel between the third caustic and the outer turnaround would exceed the adopted cold-mass budget in all 28 archived galaxy cases.** Each returning stream spends time in the region between the two boundaries. That mass counts against the same finite supply as the material inside the halo.

For the seven simulated galaxies at two epochs and two calibrations, at least **52.3–80.8% of the cold mass inside the halo edge** must occupy orbits whose outer turning point is *inside the larger turnaround radius*. The median lower bound is 70.9%. Such orbits may still rebound across the halo edge many times. They can originate in material that came from farther out and subsequently lost energy. The bound concerns their current orbits in a stationary system.

At present-day redshift, both calibrations of the entire native mass grid give the same qualitative result in **all 387 cases**. At z=2.2 the bound requires a local population in 287 of 312 grid cases. In the other 25 this test leaves the possibility of complete through-flow open.

| Source / epoch | Number of model cases | Cases requiring a local population | Lower fraction of interior mass on local orbits, minimum / median / maximum |
|---|---:|---:|---:|
| Seven patches, z=0 or 0.3, both calibrations | 28 | 28 | 52.3% / 70.9% / 80.8% |
| Native grid, z=0, canonical | 191 | 191 | 45.5% / 84.0% / 98.2% |
| Native grid, z=0, alternate | 196 | 196 | 48.5% / 85.7% / 99.0% |
| Native grid, z=2.2, canonical | 151 | 139 | 0.0% / 52.4% / 79.1% |
| Native grid, z=2.2, alternate | 161 | 148 | 0.0% / 55.0% / 81.4% |

## Residence-time inequality

Let R be the proposed halo edge, T>R its outer turnaround, C the required cold mass inside R, and S the total allowed cold mass inside T. Consider any time-independent spherical potential Φ increasing from R to T. In the interior take g=Φ′=GM_eff(r)/r² with r M_eff(r) nondecreasing. The adopted native kinetic force satisfies these conditions. Take a particle on a complete conservative orbit or a stream passage reaching both R and T. Write V²=2[E−Φ(R)] for its **total** squared speed at R. If ΔΦ=Φ(T)−Φ(R), then V²≥2ΔΦ regardless of angular momentum or whether the orbit is bound to the galaxy.

Between the inward and outward crossings of R,

    (1/2) d²(r²)/dt² = 2(E−Φ)−rg ≥ V²−R g(R).

The derivative of the right-hand expression 2(E−Φ)−rg with respect to r is −G(r M_eff)′/r². If b=V²−Rg(R)>0, the time inside R obeys D_in≤2R/√b. This follows by integrating from closest approach where the derivative of r² vanishes. The same bound follows by integrating about the midpoint of the interior transit. From R to T each annular leg takes at least (T−R)/V because the radial speed there is no larger than V. For the pair of annular legs this gives

    D_ann / D_in ≥ k,
    k=(T/R−1) √max[0,1−Rg(R)/(2ΔΦ)].

The value zero makes no exclusion. This argument uses the potential only through T. No velocity or potential at infinity is required. It applies to bound returning streams as well as unbound ones.

In a stationary population, integrate both residence times against the same nonnegative rate of complete passages. For a closed orbit this is occupied mass divided by the orbital radial period. For an open orbit it is the one-way supply rate. Let C_cross be the time-stationary interior mass carried by orbits reaching T. Because all their annular mass is part of S−C,

    S−C ≥ k C_cross,
    C_local/C ≥ max[0,1−(S−C)/(k C)]    for k>0.

An outward leg that turns exactly at T is counted as reaching T. Matter already in the annulus that never enters the halo further reduces the capacity available to crossing streams. Counting only the inward annular branch gives the weaker coefficient k/2; even that requires more than the available S in all 28 patch cases if the whole interior comes from T. These are equilibrium bounds. A synchronized finite-time collapse can deliver mass transiently, as the [closed growing patch](../growing_patch/RESULT.md) demonstrates. A source, sink or energy-changing interaction inside the annulus also changes this accounting.

## The exact open solution in context

In the [parabolic example](../parabolic/RESULT.md), R=61.40 kpc and T=827.35 kpc. The target contains 2.588×10¹¹ solar masses inside R and allows 1.753×10¹² inside T. For any orbit that reaches T and returns, the time spent in the annulus is at least **12.109 times** the time inside R. Sustaining the whole halo this way would require at least 1.935 times its allowed total stock inside T. Even counting just the inward material between T and R takes the interior-plus-annulus minimum to 1.041 times the allowed stock. Thus the exact interior solution and its incident rate are consistent as an open-source example. Extending it through the whole finite reservoir while retaining the adopted mass profile would violate that reservoir's normalization. Local capture, an adequate bound population, a change in the force, or explicitly time-dependent supply addresses a different physical case.

The source masses and potentials for the numerical percentages inherit the project's cosmological and halo parameters. The inequality itself does not assume ΛCDM or either fitted normalization. Its inputs are a radial potential difference, the edge force and radii, and the two enclosed masses. Independent review checked the passage weighting, both annular legs and the stationary assumptions. A numerical control times twelve individual orbits in the matched potential, including orbits turning exactly at T, beyond T, parabolic orbits and unbound ones.

From this folder run `python3 -B check.py` to reproduce [all case bounds](results.json), and `python3 -B verify.py` to reproduce the [individual orbit controls](verification.json). [Calculation](check.py) · [Direct timing check](verify.py)
