# A growing patch can deliver the original compact-source mass

A self-gravitating pressureless patch supplies the original compact-source mass inside R₃ for **at least 1.3 consecutive Gyr** in all four closed-reservoir runs of the 10¹⁰-solar-mass galaxy. These use two native calibrations and two spatial resolutions. The larger all-baryon target has a different outcome: a brief crossing on the 2,000-shell canonical calculation disappears on doubling its resolution. Neither alternate closed calculation reaches that larger target.

These are finite spherical, pressureless, multistream evolutions with an imposed broad growing seed. The result identifies an available mass supply in a single galaxy. It does not derive the initial perturbation, activate the native outward polarization, identify a third fold in this new flow, or demonstrate retention of the mass profile once the force changes.

## Initial conditions and stock

NED3's N2 integrator evolves the pressureless self-gravitating limit with a fixed compact baryon point softened at 1 kpc, enclosed cold and diffuse baryons recalculated by radial sorting each step, a central force softening, radiation and Λ. It thus tests a possible high-stiffness exterior phase of the clock. Its post-crossing multistream continuation is a modeling assumption. We use the original 10¹⁰-solar-mass central point on both footings, the F1A CMB-conditioned expansion used by GCR1 and N2, and XJ1's independently measured, physical R₃(z) of that compact mass. We compare at the matching native slow epochs, without imposing a final density or resetting velocities.

The unit of initial mass is S, the smaller of the native redshift-dependent turnaround cold stocks for this compact mass, 5.572×10¹¹ or 5.573×10¹¹ solar masses. Let X be the initial homogeneous comoving label and L=[3S/(4πρc,0)]^(1/3), about 1.582 Mpc. At z=10 set the **enclosed** density contrast to δ₀ exp[−X²/(2b²L²)] with b=1 or 2, and move each initial radius to aX/(1+δ)^(1/3) without changing its shell weight. Velocities use the expanding, common-bang spherical dust solution in matter domination for that enclosed contrast. Its parametric relations are 1+δ=(9/2)(θ−sinθ)²/(1−cosθ)³ and v/(Hr)=(3/2)sinθ(θ−sinθ)/(1−cosθ)². The subsequent N2 background includes radiation and Λ. The initial map has strictly increasing radii.

The lower δ₀=0.22686/0.22694 comes from the previous single-rank pressureless arrival calculation near this same compact mass. The separate δ₀=0.30 sensitivity uses the previously tested CSD1 maximum initial contrast. The b=2 profile and closed-stock test were explored after inspecting the narrower control. These values are explicit choices, rather than a fluctuation amplitude or radial correlation inferred from the clock. At δ₀=0.30, the central inward peculiar velocity is 9.492% of Hr. For b=2 the initial enclosed contrast is 0.26475 at X=L.

In the **closed calculation** we retain the original cold weights up to S, including the proper fractional boundary shell. Exterior tracers have zero gravitating mass. The associated baryons total (1−fd)S/fd, where fd is N2's original cold matter fraction. We transfer the 10¹⁰ solar masses of the central point out of those same diffuse baryons, proportionally to the original matter weights. Thus the total gravitating mass including the central point is exactly S/fd. The separately tracked original cold weights are unchanged. The unresolved native central core is included and held at the center throughout. This finite-cloud calculation has an isolated matter boundary in the native radiation and Λ background; the original full cosmological outer matter reservoir is excluded intentionally.

## Time-resolved mass compared with the target

The columns show the peak original-stock cold mass divided by the two R₃ demands, cumulative time at or above the original compact demand, the longest uninterrupted sampled time at or above it, and both ratios today. The demands use the same-epoch FRZ1/XJ1 halo inversion. All-baryon means the previously defined minimum-rearrangement candidate at R₃. Threshold timing uses native adaptive timesteps. Circulating above demand measures supply and does not imply equality of the full profile.

| Closed stock, δ₀=0.30, b=2 | Peak compact / all-baryon | Gyr ≥ compact | Longest Gyr ≥ compact | Today's compact / all-baryon |
| --- | ---: | ---: | ---: | ---: |
| Canonical, 2,000 | 1.732 / 1.032 | 1.849 | 1.701 | 0.909 / 0.525 |
| Canonical, 4,000 | 1.622 / 0.968 | 2.237 | 1.695 | 1.016 / 0.587 |
| Alternate, 2,000 | 1.585 / 0.942 | 1.496 | 1.318 | 0.963 / 0.554 |
| Alternate, 4,000 | 1.539 / 0.914 | 1.442 | 1.440 | 0.796 / 0.458 |

The coarse canonical run spends 0.093 Gyr in total at or above the larger target; its longest uninterrupted period is 0.055 Gyr. The other three closed runs spend zero sampled time there. Individual late-time phases and duty fractions are resolution sensitive. The canonical 4,000-shell stock ledger counts 5.507×10¹¹ solar masses first entering in the slow epoch, 7.020×10¹¹ returning, and 1.121×10¹² exiting. This accounts for the change from 1.839×10⁹ to 1.339×10¹¹ solar masses enclosed. The final ledger closes to 0.000016 solar masses using integer per-shell crossing multiplicities. The alternate doubled ledger closes within 0.00014 solar masses.

## What changes the result

The canonical homogeneous control reproduces all seven NED3 archived radial vectors exactly and peaks at only 0.090 compact / 0.055 all-baryon. For the original open domain, the b=1, δ₀≈0.227 patch peaks at 0.384 / 0.223 canonical or 0.359 / 0.207 alternate. Doubling canonical resolution gives 0.391 / 0.227. Increasing the width to b=2 at that same amplitude gives 0.879 / 0.508 canonical. Raising only the contrast to 0.30 at the narrower width gives 0.788 / 0.458. Both coherence scale and amplitude materially affect the time-dependent arrival.

In the wider, δ₀=0.30 open calculation, only stock labels are counted, but other matter also gravitates. The canonical 2,000-shell computation then peaks at 1.882 / 1.099 and can reach the compact target for 4.875 Gyr. Extending the outer grid fourfold at its original inner spacing reduces the outermost perturbation from 0.151 to 0.00000482 and reproduces those values. Outside-stock material can contribute as much as 57% of the instantaneous total aperture mass in the open run, making the explicitly closed comparison essential. The original NED3 dynamics and their known timestep/softening sensitivity do not establish convergence as the number of shells tends to infinity. No pressureless control here identifies a physical source of the later polarization work.

## Reproduction

Each run's manifest contains its exact command and input/output SHA-256. All 14 manifests passed current-file hash validation. The original control, open b=1 perturbation and closed doubled cases can be run directly from the repository root:

```bash
p=reviews/claude_closure_review_2026_11_29/streams/growing_patch
python3 -B "$p/evolve.py" canonical 0 1 2000 /tmp/patch-control.json
python3 -B "$p/evolve.py" canonical 1 1 2000 /tmp/patch-growing.json
python3 -B "$p/integer_current.py" closed canonical 1.322396112670807 2 4000 /tmp/patch-closed-canonical.json
python3 -B "$p/integer_current.py" closed alt 1.3219309368787886 2 4000 /tmp/patch-closed-alt.json
```

The closed source/result ledgers record original stock and baryon normalization, force assumptions, resolved time fractions and 50-Myr history. Primary closed output digest prefixes are `b18e471d9467` / `0f35366c656a` at 2,000 shells and `e7da8f5e4a9b` / `b9d725edb5bb` at 4,000. Reproduction uses the adjacent published trajectory package's matched target reconstruction and its dedicated input files.
