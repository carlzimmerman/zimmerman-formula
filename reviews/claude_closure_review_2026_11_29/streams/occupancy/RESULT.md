# How long can all the streams of one galaxy support its halo?

Even if every stream could choose its arrival time independently, the complete populations of seven simulated galaxy patches supply at most **71.9%** of the proposed cold mass inside the third caustic over four billion years, and **58.8%** over eight. With the archived times of arrival, the eight-billion-year averages span **24.5–47.9%** across both calibrations. These are orbit tests in the gravitational field that the proposed stationary halo itself would produce. They measure the mass present through time, including later arrivals and returns.

| Enclosed radius | Calibration | Largest 1 Gyr timing bound | Largest 4 Gyr timing bound | Largest 8 Gyr timing bound | 8 Gyr average at actual phases, min–max |
|---|---|---:|---:|---:|---:|
| Full edge | Canonical | 222.3% | 71.9% | 58.8% | 27.4–47.9% |
| Full edge | Alternate | 201.0% | 64.8% | 52.8% | 24.5–43.0% |
| Half of edge | Canonical | 112.7% | 41.8% | 34.0% | 17.9–27.1% |
| Half of edge | Alternate | 101.5% | 37.5% | 30.5% | 16.0–24.3% |
| Quarter of edge | Canonical | 49.1% | 20.3% | 16.8% | 8.8–14.9% |
| Quarter of edge | Alternate | 44.0% | 18.1% | 15.0% | 7.8–13.3% |

Upper bounds in the table are rounded **upward** to a tenth of a percent. Each entry compares mass to the enclosed target at its own radius. A timing bound above 100% leaves the duration question open there. Even one billion years exceeds what the available orbits can sustain in the inner quarter in every case. Five of fourteen canonical launches and two of fourteen alternate launches already meet or exceed the target at the full edge in a single snapshot. All 28 fall short when averaged over four billion years. The two epochs of each patch are correlated observations of the same original particles.

## What was counted

The seven production realizations are the entries in the original CLA2 `passed` list. Each has 33,371 noncompact mass labels at both z=0 and z=0.3. We take positions, velocities and masses from the same epoch and realization, subtracting the archived mass-weighted bulk velocity inside 0.1 virial radii. Turnaround in the native snapshot is the outermost mass-ranked sphere passing its prescribed overdensity. The original cold fraction assigned to the matter inside that sphere is also assigned to every exterior particle. Both groups are available for every later passage. There is no mass beyond the archive in this test. No label from a second epoch, another galaxy or another calibration is added to the first.

At each epoch the measured turnaround mass fixes the matching XJ1 target. The prescribed interior enclosed cold mass is

    C(r) = Mb [sqrt(1/4 + r²/rm²) − 1/2],      rm² = G Mb/a₀.

At its third caustic R the calculation joins the exterior mass profile continuously and conserves the adopted reservoir inside the model turnaround T. Cold tracers follow the kinetic force with outward polarization included. Inside R only the inward force of the diffuse baryons remains after cancellation. Between R and T the cold and diffuse masses vary with radius, and outside T the baryonic and cold source masses are capped. The radial polarization term continues with the enclosed flux fixed at C(R). With zero potential at infinity a particle's specific binding is b=−Φ(r)−v²/2 and its squared angular momentum is j²=|r×v|². These are held fixed for each orbit. The exterior tracers serve as an additional possible supply, while the stationary target specifies the field everywhere. This test does not evolve their self-gravity.

The setup inherits the simulation's expansion, halo templates, abundance and acceleration calibrations. An agreement or failure here cannot measure either cosmological constant. The assumed stationary profile also does not specify how a real post-crossing clock field partitions itself into particles.

## Bound valid for every ordering of passages

Let P be the radial period of a bound orbit and D the time per period inside the requested radius. For a window W write n=floor(W/P). The maximum interior time, over every possible starting phase, is

    n D + min(D, W−nP).

Each complete period contributes D. The remainder is at most its own duration or one visit, whichever is smaller. Starting at entry realizes this maximum for the individual orbit. A confined orbit contributes W. An unbound orbit can supply at most min(D,W) in one transit. An inaccessible orbit contributes zero. The native effective mass is positive and increases outwards on the tested branch. Inside the edge this follows from the diffuse enclosed mass, and outside it the enclosed gravitational mass is nondecreasing while the outward polarization correction decreases in magnitude. Thus r times the effective mass increases through the joins, the radial effective potential has a single minimum, and a crossing orbit has one connected visit per radial period.

Summing the bounds with each label's mass once gives an upper bound on the integrated mass over W, even if independent placement of phases is dynamically impossible. Falling short excludes sustained support throughout that duration in this potential. The actual-phase calculation integrates the indicator of being inside using the archived inward or outward velocity. The asymptotic calculation weights each bound orbit by D/P. Unbound orbits have zero infinite-time mean. At the edge the phase-mixed populations give 27.0–47.6% canonical and 24.2–42.7% alternate of the target.

At the physical launch phases, matter initially outside the measured turnaround adds at most **0.026% of the edge target** to the eight-billion-year average. Even with freely timed arrivals, that exterior component contributes at most 4.17% canonical and 3.75% alternate. Simply scheduling a second trip for a tracer already on a long orbit cannot keep its mass continuously inside. On the canonical footing, across individual cases the eight-billion-year deficit after ideal retiming amounts to 19.5–150 billion solar masses. Changing or adding a mass m can increase its average interior contribution by at most m. The deficit therefore lower-bounds the mass that must be newly supplied or placed on different orbits if all the rest retain their original trajectories.

## Reproduction and accuracy

From the repository root set `d=reviews/claude_closure_review_2026_11_29/streams/occupancy` and run the following. Python, NumPy and SciPy are required. The source archives contain pickled NumPy dictionaries and are the tracked project inputs identified in the manifest.

    python3 -B "$d/check.py" /tmp/occ40.json --order 40
    python3 -B "$d/check.py" /tmp/occ64.json --order 64
    python3 -B "$d/verify.py" /tmp/occ40.json /tmp/occ64.json

The production integration brackets both turning points in the closed-form potential and splits radial integrals at the force joins. Changing quadrature order from 40 to 64 changes the 1,764 reported occupation and component ratios by at most 6.62×10⁻⁷. Eight independent time-domain orbit integrations check the finite-window result using direct force evolution and edge-crossing events. The largest difference is 9.25×10⁻¹⁰ in residence fraction. A further 240 random interval controls compare the bound and actual occupancy against enumerated visits. The force is also checked against the independently enclosed mass. Input Git blobs, including all seven native snapshots, were checked against the published base.

[Predeclared test](CONTRACT.txt) · [Results for every aperture, epoch and window](result.json) · [Input blobs](inputs.json) · [Independent numerical checks](verification.json) · [Orbit calculation](check.py) · [Verification code](verify.py)
