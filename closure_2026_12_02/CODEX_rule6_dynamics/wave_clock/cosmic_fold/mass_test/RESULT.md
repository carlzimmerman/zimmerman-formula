# The fixed-epoch transient does not generalize across the tested masses

At **$z=1.10$**, none of the eight additional mass/calibration pairs brings the baryon fold radius, compact-reference cold stock and local force simultaneously within 10% of their benchmarks on either the nominal grid or the refined grid with the same 2 kpc force softening. One additional case, canonical $10^{10}\,M_\odot$, satisfies all three and the independent fixed-aperture stock check when the softening is reduced to 1 kpc. **No additional pair meets the criterion on all three numerical controls.** The common formation condition still produces cold concentrations and folds, with the two larger masses supplying more than the required cold stock on the fine grid. The results distinguish a temporary concentration from reproduction of the mass-dependent radius and force. [Frozen contract](CONTRACT.md) · [All 30 outcomes](results.json)

## Fixed comparison

The prior $10^{10.45}M_\odot$ exploration supplied the choices of baryon smoothing mass $3M_b$, linear barrier $\delta_*=3(12\pi)^{2/3}/20$ at $z_c=1$, and comparison epoch $z=1.10$. These quantities, both calibrations, the four additional masses, the three numerical settings and the 10% diagnostic were recorded before evolving the new masses. The four masses already occur in the native archive. Independence here concerns applying this one seed prescription and fixed epoch at other masses. Neither the mass labels nor the benchmark radii are an independent observed galaxy sample. [Earlier conditioned-seed contract](../../initial_spectrum/CONTRACT.md) · [Earlier material evolution](../contract.md)

Each $3M_b$ defines a comoving baryon-density top-hat smoothing radius; it imposes a condition on the cosmological Gaussian field, without truncating the live matter at that radius. The launch uses the conditional mean of the linear baryon/charge density and peculiar-velocity divergence from the same adiabatic $m=3\times10^{-19}$ eV transfer solution. Across the masses the smoothing radii span 0.662 to 2.636 comoving Mpc, the imposed barrier spans 0.81 to 1.41 unconditional rms, and the central baryon contrasts at $z=10$ span 0.371–0.391. The first-order growing displacement is an approximation at such contrasts. No stochastic environments are sampled. Each species' pre-existing cosmic matter supplies the entire cold and ordinary stock. No compact mass is inserted at the centre. The launch is followed with the existing spherical, radial collisionless matter-plus-$\Lambda$ solver. Its KD1 background physical baryon and cold densities differ from the F1A transfer-fit densities by at most 0.059% over the two calibrations. This evolution omits dissipative baryonic physics, the nonlinear phase/radial wave and the polarization/frame equations. [Archived transfer inputs and conditioning method](../../initial_spectrum/condition.py) · [Self-gravity and cosmological integrator](../evolve.cpp)

The archive has an exact S1 history for **every** requested mass and footing. Its reported $R_3$ is an envelope for a central-passage count. We interpolate each corresponding trajectory in redshift between its two actual samples bracketing 1.10. The material simulation's radius $r_f$ is the outermost instantaneous transition from five to seven signed radial baryon preimages. It is checked against actual intersection counts on either side. The enclosed cold charge counts each material element once, by exact preimage integration on its linear element. The code also measures the independently folded cold sheet. On the refined 2 kpc-softened run its third radius differs from the baryon fold by up to 7.8% across the ten pairs. The moving baryon fold's own label had one, two or three prior centre passages, depending on mass. These are distinct radius definitions. [Native S1 trajectories](../../../../../closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells) · [Signed-sheet rank and mass calculation](../run.py)

## Refined grid at the common epoch

Let $C_{\rm req}(B,r)=\sqrt{B^2/4+a_0Br^2/G}-B/2$. Stock ratios below use the *reference* compact mass $B=M_b$ at the stated radius. The local force column uses the *actual* enclosed ordinary mass $b(r)$, namely $[b(r)+C(r)]/[b(r)+C_{\rm req}(b(r),r)]$. The last column independently reconstructs the inward acceleration supplied by the solver, including its interpolated softened peculiar gravity and the matter-plus-$\Lambda$ background acceleration, divided by the same local-law acceleration. The latter separates sensitivity to the central force treatment from the enclosed-mass comparison used in the frozen criterion. The rows marked with a star are the design mass.

| Footing | $\log_{10} M_b$ | $R_3$, kpc | $r_f/R_3$ | Stock at $r_f$ | Stock at $R_3$ | Local force at $r_f$ | Numerical force at $r_f$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Canonical | 9.4 | 16.75 | 0.260 | 0.837 | 0.649 | 1.350 | 1.005 |
| Canonical | 10.0 | 26.65 | 0.226 | 1.110 | 0.949 | 1.716 | 1.464 |
| Canonical | 10.45* | 37.71 | 1.119 | 1.134 | 1.071 | 1.022 | 1.014 |
| Canonical | 10.7 | 45.73 | 1.061 | 1.268 | 1.178 | 1.144 | 1.139 |
| Canonical | 11.2 | 67.25 | 1.338 | 1.456 | 1.345 | 1.197 | 1.195 |
| Alternative | 9.4 | 16.75 | 0.260 | 0.747 | 0.588 | 1.241 | 0.924 |
| Alternative | 10.0 | 26.64 | 0.226 | 0.982 | 0.859 | 1.583 | 1.350 |
| Alternative | 10.45* | 37.70 | 1.039 | 0.995 | 0.967 | 0.954 | 0.941 |
| Alternative | 10.7 | 45.70 | 1.061 | 1.143 | 1.061 | 1.049 | 1.046 |
| Alternative | 11.2 | 67.20 | 1.340 | 1.317 | 1.217 | 1.100 | 1.098 |

At the **prescribed archive radius**, two additional pairs do match both the stock and local force to 10% on every numerical setting. Canonical $10^{10}M_\odot$ has stock 0.949–0.955 and force 0.919–0.922. Alternative $10^{10.7}M_\odot$ has stock 1.055–1.061 and force 1.038–1.040. At the lowest mass both calibrations underfill the prescribed aperture, and at the highest both overfill it on all three grids. Thus the supplied material can give the expected force at a specified radius in some additional masses. Selecting that radius by the instantaneous stream count is a more restrictive result.

The lower-mass radii of 4.36 and 6.03 kpc sit close to the two-force-length guard of 4 kpc. At canonical $10^{10}M_\odot$, the single successful 1 kpc-softening case has $r_f/R_3=0.943$, moving stock 0.990, and local force 0.961. At 2 kpc softening the radius fraction is 0.833 on the nominal grid and 0.226 on the refined grid. This is not convergence to the successful edge. At the highest mass the refined 2 kpc-softening radius fractions are 1.338 and 1.340; the refined 1 kpc values grow to 1.640 and 1.628. The radii at $10^{10.7}M_\odot$ on the refined 2 kpc grid are close to the targets on both footings, although the stock exceeds the targets by 26.8% and 14.3% there.

## Ordinary mass profile and comparison to the original transient

The rows give actual fine-grid material masses in **billions of solar masses**. Where rounded ranges are shown, they span the two separate calibrations. The JSON also contains each raw profile at 30 kpc and the cold and ordinary masses at the contemporaneous archive radius. [Complete profiles](results.json)

| $\log_{10}M_b$ | Intended compact $M_b$ | Ordinary inside 1 kpc | Ordinary inside 10 kpc | Ordinary inside $R_3$ | Ordinary inside $r_f$ | Cold inside $r_f$ |
|---:|---:|---:|---:|---:|---:|---:|
| 9.4 | 2.51 | 0.091 | 1.39 | 2.42 | 0.69 | 3.80 |
| 10.0 | 10.00 | 0.271 | 3.95 | 11.1 | 2.29 | 12.7 |
| 10.45* | 28.18 | 1.01 | 7.91 | 29.3 | 31.4–35.1 | 173–193 |
| 10.7 | 50.12 | 0.82 | 10.4 | 51.5–51.6 | 59.3 | 326–327 |
| 11.2 | 158.49 | 2.64–2.65 | 35.1–36.2 | 151–152 | 225–226 | 1,240 |

The archive apertures enclose roughly the intended baryon mass at this epoch, but only 1.6–3.6% of it lies inside 1 kpc. Even the alternate design case that satisfies all four ratios on the refined grid has 28.1% of the intended baryons inside 10 kpc. The central profile is an extended multistream stellar proxy. Its compact-law stock benchmark assumes a compact $M_b$ irrespective of how the live baryons are distributed.

At the design mass the original launch table is reproduced byte-for-byte after its published decimal serialization on all 321 archived nodes. The nominal canonical run gives fold radii **33.9869, 15.1484 and 40.4488 kpc** at $z=1.12397,1.10000,1.09619$. At the same three times the refined solution gives **34.0302, 42.2004 and 40.4366 kpc**. The two inherited bracketing radii agree with previous archived runs to better than $10^{-5}$ kpc, including the available refined and 1 kpc-softening controls. A radius interpolated between the neighboring simulation snapshots would miss the short-lived change of rank. The near-match identified in the earlier exploration survives in specific snapshots and settings. It provides no time- or mass-independent calibration here.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B check.py --jobs 4` in this directory. This regenerates the conditional seeds from the saved transfers, compiles the existing C++ solver in temporary storage, and records the 30 fixed-epoch comparisons. The conditioning quadrature extends the original knots beyond 20 Mpc where needed for the 8.37–33.30 Mpc live domains. The unmodified force solver, cosmological inputs, transfer tables and mass-specific archive trajectories are hashed in the output. `OPENBLAS_NUM_THREADS=1 python3 -B audit.py 4` repeats the evolution and independently verifies mass identities, redshift matching and the earlier design-mass bracket. [Reproduction script](check.py) · [Independent checks](audit.py) · [Audit record](manifest.json)
