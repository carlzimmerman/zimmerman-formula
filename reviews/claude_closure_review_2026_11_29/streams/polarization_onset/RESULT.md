# Turning on polarization in the galaxy that delivered its cold stock

In the closed spherical growing patch, the **first crossing permits an early turn-on**. The corresponding kinetic continuation evolves through 13.2 Gyr to today. It reaches only 13.0–14.6% of the compact-source mass demand. **Delaying until the first time the pressureless flow delivers that demand fails for a different reason.** Its actual central cold distribution already exceeds the largest flux on the regular fully polarized branch, including on finite annuli outside the native 1-kpc numerical core.

Later, supply and admissibility coincide briefly. Turning on in the first such state retains sufficient mass for 0.53–2.95 Myr before the regular-force guard is reached.

The inputs are the same 10¹⁰-solar-mass central galaxy, conserved turnaround stock, baryon allocation, broad z=10 growing perturbation, aperture and expansion as the [closed pressureless calculation](../growing_patch/RESULT.md). Event snapshots are extracted from the original flow at full timestep resolution. The 4,000-shell controls reproduce its stored peak and final mass ratios exactly.

## Which events admit a regular field?

On the local background-subtracted weak-field branch at μ=0, let y=G[Q_c(<r)−(4π/3)ρc(z)r³]/r². The outward clock acceleration is U(y)=a₀y/(a₀−|y|). The action's saturation law requires |y|<a₀. A pressureless initial state can have larger y while unswitched. Initializing this fully polarized force at the *same charge* is possible only on its regular domain. Neither capping y nor adding a reflection at an arbitrary new radius solves that instantaneous constraint.

In each N2 closed run, the first inversion of two neighboring cold labels is near the center at z≈8.55. The maximum |y|/a₀ for the inspected physical radii r≥1 kpc is 0.130 canonical and 0.108 alternate. Waiting for a recorded inversion at radii ≥5 kpc gives 0.142 and 0.117, respectively. These origin-crossing and adjacent-inversion events are measurements of the pressureless sheet. They supply no action-derived switch or selection of the third caustic.

At first compact-demand delivery, the canonical fine run is at z=0.38621 and the alternate fine run at z=0.35995. Peak y/a₀ is 2.278 at 1.049 kpc and 2.122 at 1.000 kpc. To check finite radial width, take all mass inside r₁, drop even the unresolved cold core, and subtract the entire homogeneous mass out to r₂. Divide by a₀r₂²/G. This gives a lower bound for y/a₀ everywhere between the two radii. It exceeds 1.009 on 1.316–1.579 kpc canonical and 1.001 on 1.194–1.433 kpc alternate. The 2,000-shell canonical control also excludes an annulus outside 1 kpc. The obstruction is concentrated close to the native force softening and is not established throughout the galaxy. Exactly at R₃ the enclosed target can still be admissible even though the required interior field cannot be initialized.

For finite constant μ the same constraint implies a minimum remaining nonpolarized density. Let ΔQ=Q_c(<r)−Q_background(<r) and M_ex=max(0,ΔQ−a₀r²/G). Averaging over the sphere gives

    mean(δh) ≥ 3G M_ex /(μ² r³),
    (μ²/8πG) ∫ (δh)² dV ≥ 3G M_ex²/(2μ²r³).

The second line follows from the first by Cauchy–Schwarz. It concerns the positive quadratic perturbation part of the stiffness energy, not net work after field or boundary energy transfers. At the two fine-run peak-flux radii, μ=1/Mpc gives a lower bound on mean δh/c² of 0.117/0.131 and a quadratic energy at least 39,000/37,100 times the instantaneous cold kinetic energy in those respective spheres. Both bounds scale as μ⁻². These are diagnostics for a weak-field finite-stiffness proposal; they do not exclude relativistic evolution, an external energy flux, or a partially polarized state with rearranged charge.

## What happens after the early event?

We split each pressureless material label into its original cold and remaining diffuse-baryon weights at the first crossing. Positions and velocities agree there. Both species then feel the ordinary gravity of their combined enclosed mass, the same fixed baryon point, and the native radiation and Λ terms. Coincident shell positions use the common average of both one-sided gravitational traces. Cold alone receives the extra outward U(y). Because the single-velocity action does not determine a multistream completion, assigning that same force to all cold branches is an explicit kinetic assumption. The calculations grant activation of the effective force without supplying the field-level work or carrier.

The regularization matches the original softened gravity. N2's enclosed cold gravity acts like GQ_c(<r)r/max(r,ε)³ with ε=1 kpc. We reconstruct the polarization from that same effective cold source, subtract the homogeneous field, and apply the Gauss law exactly for r≥ε. The fixed central core is included once. The implementation checks both radial traces, all cold shells, and the core boundary; it rejects a step leaving the regular domain. The full early continuations required no rejected timestep, force clipping or new inner wall.

| Kinetic continuation | Largest compact-mass fraction in slow era | Current fraction | Peak absolute flux / a₀ | Time ≥ demand |
| --- | ---: | ---: | ---: | ---: |
| Canonical, 2,000 labels | 0.1393 | 0.1355 | 0.793 | 0 |
| Alternate, 2,000 labels | 0.1300 | 0.1262 | 0.717 | 0 |
| Canonical, 4,000 labels and halved timestep parameter | 0.1457 | 0.1456 | 0.587 | 0 |

Turning the extra force off in the canonical two-species integrator restores a peak compact fraction of 1.733, compared with 1.732 in the native 2,000-label pressureless calculation. The phase of the recycled shells is sensitive to integration details: time above demand is 3.07 Gyr instead of 1.85 Gyr, and the final fraction is 1.108 instead of 0.909. The factor-of-ten change in peak delivery is robust to these controls. These comparisons concern a fixed initial perturbation, an externally chosen global event and the native core scale. No growing or static final halo profile is supplied to the solver.

## A delayed admissible state exists, briefly

Failing at the first delivery does not eliminate every later instant. We scanned the regularized one-sided Gauss traces at every slow-era node of the pressureless histories. At 4,000 shells, compact-demand delivery and global source admissibility overlapped for 8.88 Myr canonical and 10.97 Myr alternate, out of 11.64 and 11.96 Gyr. The longest consecutive overlaps were 2.27 and 5.38 Myr. During a regular state, the largest compact-demand ratios were 1.219 and 1.173. The corresponding maxima against the larger all-baryon demand were 0.724 and 0.695. The 2,000-shell canonical run also had a compact overlap (7.77 Myr total) and no all-baryon overlap. Durations refer to native sampled timesteps.

We then applied the two-species force at the **first simultaneous** compact delivery and regular configuration in each calculation. This deliberately target-conditioned choice is an existence test, not a predicted switching time.

| Run | Switch redshift | Compact ratio at switch | Time evolved to regularity guard (Myr) | Compact ratio at guard |
| --- | ---: | ---: | ---: | ---: |
| Canonical, 2,000 | 0.21117 | 1.101 | 2.529 | 1.073 |
| Canonical, 4,000 | 0.21484 | 1.219 | 0.531 | 1.218 |
| Alternate, 4,000 | 0.21575 | 1.173 | 2.948 | 1.170 |
| Canonical, 4,000, additionally require initial absolute flux below 0.90 a₀ | 0.21199 | 1.122 | 0.992 | 1.122 |

The last regular absolute flux ratio exceeded 0.99999996 in every case. The limiting radii were 1.07–1.91 kpc. For the same canonical fine initial state, timestep parameters 0.025, 0.010 and 0.005 gave guard times of 0.531162, 0.531093 and 0.531102 Myr. Changing spatial resolution changes the first eligible phase, so the 2,000- and 4,000-shell guard times need not coincide. The experiment establishes a short interval carrying enough cold charge after a permitted turn-on; the regular solver loses its domain while the mass is still present. It does not determine how a physical field would resolve this inner encounter, nor whether every other admissible phase would fail.

A moving, partially polarized inner region with a still self-gravitating exterior could sustain a different inflow. Its charge split, field-energy exchange and multistream evolution require independent equations. The early whole-cloud test, the inner Gauss obstruction and the short delayed evolutions quantify different conditions on such a proposal.

## Reproduction

Each of 17 bounded-run manifests passed validation against the current input and output hashes. The main scripts can be run directly from the repository root with NumPy and SciPy:

```bash
p=reviews/claude_closure_review_2026_11_29/streams/polarization_onset
python3 -B "$p/events.py" canonical 4000 /tmp/patch-events.json
python3 -B "$p/early.py" canonical 4000 first 1 0.025 1 /tmp/patch-early.json
python3 -B "$p/early.py" canonical 4000 late 1 0.05 1 /tmp/patch-late.json
python3 -B "$p/overlap.py" canonical 4000 /tmp/patch-overlap.json
python3 -B "$p/eligible.py" canonical 4000 1 0.005 /tmp/patch-eligible.json
```

Selected result SHA-256 prefixes are `f120ab10d9da` (canonical fine event states), `e7f08441790d` (early evolution), `be23949761de` (first target event), `110f146b58c8` (overlap scan) and `397d6e6d24b0` (fixed-state finest timestep). Inputs include the closed-patch source and verified mass histories.
