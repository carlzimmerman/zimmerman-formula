# Growing initial perturbations and delivery of the cold charge

A growing perturbation changes which masses can arrive. In the polarized single-rank equation, 19 additional canonical and 19 additional alternate ranks reach the required comoving radius by today when the homogeneous Hubble-flow start is replaced by an initially common growing perturbation. This calculation grants the full turnaround baryon allowance as a central excess from redshift 10 onward. A separate self-gravitating solution in the pressureless limit reaches each of the 387 targets from a regular common-bang growing patch, with initial contrast 0.2263–0.2276 at redshift 10. The calculations establish first passage only. They do not identify a third caustic, assemble a baryon distribution, or explain how the field stays in the observed halo configuration.

## Force and initialization

The reduced Newtonian action in COL1 has charge density N = [μ²h − div A(∇h)]/(4πG), with A(g) = a₀g/(a₀+|g|). The clock acceleration is −∇(Φ+h), the baryon acceleration is −∇Φ, and the background-subtracted Poisson equation is ∇²Φ = 4πG(δρb+δN). Linearizing at zero spatial gradient gives the cold self-gravity multiplier s = μ²/(μ²+kphys²), also obtained by ACT2’s dispersion calculation. With primes denoting derivatives with respect to log scale factor, the two contrasts obey

```text
D'' + [2 − 3 Ωm(a)/2] D' = (3/2) Ωm(a) M D
M = [[fb, 1−fb], [fb, (1−fb)s]],    D = (δb, δc).
```

This uses a subhorizon pressureless baryon and clock background and omits radiation. For s=0 in matter domination the positive eigenvalue is λ = (fb + sqrt(fb²+4fb(1−fb)))/2. Its power index is p = (sqrt(1+24λ)−1)/4 = 0.608 on both footings, and the eigenvector has δb/δc = λ/fb = 2.879. A different physical initial condition is a common density and common EdS growth velocity at z=49. Evolved with the polarized equations and scaled to a maximum species contrast of 0.30 at z=10, it gives δb=0.30, δc=0.176, δc′=0.0778, and vpec/(Hr)=−0.0221. This is linear evolution to an explicitly chosen initialization amplitude. CSD1 tested an EdS velocity with a different point-seeded radial shape and a 0.30 cap on the cold species alone. The formal s=0 calculation uses the background-subtracted FLD1 prescription: an exact homogeneous nonzero clock charge at finite h requires nonzero μ.

For each stored z=0 modified all-baryon target, Q is the required enclosed cold mass, X=(3Q/(4πρc,0))^(1/3), u=r/(aX), and the goal is u=R3/X. The common-seed initialization uses u=(1+δc)^(−1/3) and u′=−uδc′/[3(1+δc)], conserving rank and enforcing its instantaneous continuity equation. The uniform contrast and velocity inside any tested rank are one possible spherical initialization. Each row is a separate initial-value problem. For the regular polarized pre-crossing branch the scalar force is

```text
u″ + [2 − 3 Ωm(a)/2] u′
 = Ωc(a)/2 × [−(B/Q)/u² + (1/u²−u) (y/a0)/(1−|y|/a0)]
y = GQ (1/u²−u)/(aX)² .
```

Dropping the nonnegative second term gives a first-descent lower radial envelope for an overdense shell with B≤Bmax. The force in this envelope increases with u, so order is preserved up to first arrival. Bmax is the archived entire turnaround baryon mass concentrated immediately at the center. The follow-up calculation restores the second term, keeps B=Bmax and stops at first comoving goal, reversal, near-pole guard or today. A crossing can occur earlier than today because the physical goal on this diagnostic is aR3.

| z=10 initialization | Canonical excluded / 191 | Alternate excluded / 196 |
| --- | ---: | ---: |
| Homogeneous Hubble flow, favorable envelope, archived control | 182 | 191 |
| Polarized pure matter growing eigenmode, favorable envelope, cap on both species | 169 | 178 |
| Common at z=49, evolved polarized, favorable envelope, cap on both species | 163 | 172 |
| Same common seed with actual polarized recoil and B=Bmax; misses by today | 163 | 172 |
| Common at z=49, evolved as dust until z=10, polarized favorable envelope thereafter | 141 | 150 |

In the actual recoil calculation 28 canonical and 24 alternate ranks arrive. The newly arriving canonical bins have log10 compact baryon mass 10.615–11.072, and alternate bins 10.843–11.301. The other rows reach the present before the target. Two distinct adaptive integrators agree within 6.5×10⁻¹¹ X in the terminal comoving radius. The unchanged classification between envelope and actual force is a numerical property of these initial conditions and source history. The baryon force after z=10 is imposed externally in this arm, independent of the baryon perturbation evolved to z=10. A simultaneous globally ordered shell solution and an assembled astrophysical baryon source remain separate requirements.

## A self-gravitating pressureless limit

At fixed smooth density scales and large μ, h approaches 4πGN/μ² and the peculiar polarization force tends to zero. A homogeneous pressureless spherical patch with both species on the same growing flow then has a conserved enclosed total mass Q/(1−fb), without a central baryon source. Write y=r/X and τ=H0t. Its energy equation is

```text
(dy/dτ)² = Ωm/y + ΩΛ y² − κ .
```

The expanding solution starts from the same bang time as the background, eliminating the decaying mode. We choose its positive curvature κ so that the contracting branch reaches y=R3/X at a=1. With turnaround q, κ=Ωm/q+ΩΛq², and the expansion time from zero to y is the integral of the inverse positive speed. The arrival time is twice that integral to q minus the integral to the target. The small-a linear density satisfies δL/a→3κ/(5Ωm). A finite uniform patch may extend beyond the rank and taper outside it. Before crossing, exterior dust shells do not affect the interior orbit in spherical symmetry. This is a separate solution for each archived target.

| Dust-limit quantity | Canonical | Alternate |
| --- | ---: | ---: |
| Required physical overdensity at z=10 | 0.22627–0.22763 | 0.22632–0.22762 |
| Inward peculiar speed as fraction of H(z)r at z=10 | 0.07239–0.07281 | 0.07241–0.07281 |
| Turnaround time / present age | 0.5034–0.5085 | 0.5034–0.5083 |
| Required linear contrast, extrapolated to today | 1.6617–1.6702 | 1.6620–1.6702 |
| Contrast / reference linear rms on the rank scale | 0.304–0.881 | 0.304–0.928 |

Each of 387 quadrature solutions independently reproduces the inward endpoint with a direct physical-time orbit integration to relative tolerance 3×10⁻⁶. The flat EdS collapse control gives 1.68647016. The conditional RMS comparison uses CFG592's inherited no-wiggle Eisenstein–Hu transfer, h=.6736, nₛ=.965 and σ8=.811, smoothed with a spherical top hat at X. Its present-day σ(X) runs from 1.79 to 5.50. Extending the same analytic shape from kmax=100 to 400 h/Mpc changes σ(X) by at most 0.013%. The amplitudes are modest on this specific ΛCDM-normalized two-point reference. This statistic gives neither a halo abundance nor a primordial spectrum produced by the clock theory. The orbit calculation itself uses KD1's two CMB-conditioned flat expansion histories and the archived halo targets, without an assumed initial power normalization. For finite ACT2 exterior μ=8.89×10⁶/Mpc, linear modes at three representative ranks and kX=1,π,2π closely follow the common dust mode. The nonlinear dust-limit orbit does not certify finite-μ arrival through a fold or any changeover to the small-μ galaxy regime.

## A finite-μ force bound

For a smooth decaying perturbation on all space and fixed positive μ, differentiating the instantaneous constraint in any spatial direction gives μ²w − div[DA(∇h)∇w] = 4πG∂N, where w is the corresponding derivative of h. The nonlinear A has positive radial and tangential derivatives for finite gradients, including the common limit at zero. The maximum principle, applied also to −w, gives ‖∇h‖∞ ≤ (4πG/μ²)‖∇N‖∞. One may obtain the same estimate from translated solutions and difference quotients, without differentiating A twice. The norm uses physical coordinates and the spatially constant background drops out.

For example, suppose the global density gradient throughout a given pre-crossing orbit is bounded at every time by [3Q/(4πr³)]/L, with L=1 pc and r the physical orbit radius. Then the extra clock force relative to GQ/r² is at most 3/(μ²rL). In the reference dust orbits the minimum physical radius from z=10 to target is 3.31569 kpc or greater. At exterior μ=8.89×10⁶/Mpc this example gives a ratio at most 1.15×10⁻⁵ evaluated on those radii. The gradient hypothesis is an extra smoothness condition. No such control at a caustic is established, and a force estimate on reference radii alone does not prove finite-μ trajectory convergence or final halo equilibrium.

## Reproduction and coverage

All seven inherited inputs match checkpoint `23230fe0724110e03893f007bb31858f611c1d9c` byte for byte, including the six inputs to the first run and the additional CFG592 transfer source. The working branch recorded in each manifest differs from the checkpoint. Each manifest records the actual input and output hashes, versions and execution conditions. Run the following from the repository root. The second script reads the versioned primary output.

```bash
python3 -B reviews/claude_closure_review_2026_11_29/resumed/transport/check.py /tmp/transport-primary.json
python3 -B reviews/claude_closure_review_2026_11_29/resumed/transport/force_and_amplitude.py /tmp/transport-force.json
```

Primary source/result SHA-256 are `f29290d320ceda776ab06f56569689ec6a541c68d36e48f6d9593d47ece5b16d` / `60d3d61da20948b7d946c6393a133c848005975f842b0e5604c8e5314205a68f`. Follow-up source/result are `af8cb83fcf970db5d890d69a1fc545063cb130732d61bd3c982d624fdc6caa54` / `3d390dc6c981772cc45f6b9e0ecd237319ce8fcdb7041e56129dbcce4ce41445`. The two bounded-run manifests passed hash validation. The sample contains every z=0 slow-halo rank of the archived minimum-relocation construction on both footings. Per-cell thresholds and finite-μ examples are in `run_001/result.json`; first-passage and RMS results are in `force_run/result.json`.
