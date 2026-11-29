# How long does the incoming rank contribute?

With the finite inward force ramp and no later baryon assembly, each tested rank first spends 0.23–0.44 Gyr inside R₃ and then escapes the isolated potential. The deliberately favorable assembly at first pericentre binds 38 of 191 canonical and 34 of 196 alternate individual orbits. Even the bound ones spend at most 23.4% and 20.7% of a completed radial period inside R₃. These times quantify two specified source histories. A galaxy-wide replenishment rate still requires the distribution and return history of the other incoming material.

## Travel times and scope

Use the isolated single-rank potential and common-bang initialization in [the work calculation](RETENTION.md). For each cell integrate dt=dr/√[2(E−V)] up to the first pericentre and out to the first outward crossing of R₃. During the short switch the speed comes from integrating the actual radial force. After the switch and any pericentre assembly the potential is stationary. At negative energy we find the outer turning point and integrate to it; the time from pericentre to R₃ divided by the time from pericentre to apocentre gives the long-time orbital occupation. Positive energy means one departure and asymptotic occupation zero. All 387 cases at both switch rates have positive energy when the initial point-baryon allowance stays fixed. The force and edge do not evolve after the tested assembly.

| Switch | Baryon history | First residence, canonical (Gyr) | First residence, alternate (Gyr) | Bound orbits, canonical / alternate | Largest bound occupation, canonical / alternate |
| --- | --- | ---: | ---: | ---: | ---: |
| Sudden | Fixed after arrival | 0.236–0.453 | 0.238–0.447 | 0 / 0 | — |
| Finite | Fixed after arrival | 0.231–0.439 | 0.233–0.434 | 0 / 0 | — |
| Sudden | Remaining point-baryon budget added at first pericentre | 0.236–0.555 | 0.238–0.544 | 42 / 39 | 29.1% / 26.0% |
| Finite | Same pericentre assembly | 0.231–0.529 | 0.233–0.519 | 38 / 34 | 23.4% / 20.7% |

Some formal return periods greatly exceed a Hubble time. For the finite-ramp pericentre assembly, the shortest bound radial periods are 2.64 Gyr canonical and 2.92 Gyr alternate. The longest, especially a nearly zero-energy canonical orbit, diagnose the unphysical leverage of extending a static isolated potential to arbitrarily large radii. They supply no evidence that those orbits complete a cycle in a cosmological halo. The calculation follows the trajectory forward from first arrival at the present epoch. A rigid R₃, point baryons and continued conservation of the chosen rank after its first bounce are additional assumptions.

## Conditional replenishment rate

For a stationary flow of entrance events with differential incoming mass rate dF and residence time τ per event, the mean enclosed mass is ∫τ dF. For a single residence time it reduces to F=M/τ. For repeated bound orbits, F counts new aperture entries by the same mass; it cannot generally be interpreted as fresh accretion. The one-pass arm allows an illustrative fresh-mass scale under the additional assumption that all incoming charge shares the representative boundary rank's residence time. In the finite-ramp rows nearest log10(compact baryon mass)=10:

| Footing | Target Q (solar masses) | First residence (Gyr) | Fresh rate Q/τ (solar masses/year) | Archived turnaround cold stock / Q | Duration stock would supply (Gyr) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Canonical | 2.305×10¹¹ | 0.3576 | 645 | 2.613 | 0.935 |
| Alternate | 2.548×10¹¹ | 0.3450 | 739 | 2.364 | 0.816 |

The full stock is allowed to pass once, including material already present, and there is no external supply in this illustration. The actual calculation evolves one boundary rank for each independent halo. Q labels the cumulative mass inside that rank; it is not the mass of one stream. Computing the other ranks' velocities, potential, individual masses and first entry and return times in **that same halo** would be necessary to turn the example into a flux bound. Different rows of the tables label different halos. The archive gives a present turnaround stock, not a bound on future incoming mass rate, the time history of R₃, or the rate at which returning charge crosses that moving aperture. An open system with a specified flux or exchanging ranks remains untested.

## Reproduction

Run `python3 -B reviews/claude_closure_review_2026_11_29/resumed/transport/residence.py /tmp/residence.json` from the repository root. The versioned input energy and orbit files are read directly. For every 32nd row and the last on each footing, a separate time-domain adaptive ODE run through the first reversal and outward crossing agrees with the quadrature residence to within 2.8×10⁻⁹ relative. The sample includes every one of the 387 previously defined ranks. The source and result SHA-256 are `be0727fa0b0149da54dc0daf0ff2baa56691ba7dd01f0e358a5dadf1fd264591` and `3b60a7174e04e12a9e1f3875e8a23b438d52b0964e1b55bc62b5dbea6952be37`. The bounded-run manifest passed current-input and result hash validation. The replenishment example uses the cold stock in `rule6/diffuse_budget.json` at the matching compact mass and divides by the per-cell Q in `run_001/result.json`.
