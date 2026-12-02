# Gravity from ordinary baryons can generate polarization in a falling finite-μ clock

At redshift ten initialize the cold clock at the homogeneous density with zero polarization and exactly the Hubble velocity. Give ordinary pressureless baryons the same velocity and a compensated spherical density perturbation with 20% central contrast. Then evolve both species under their own equations. In this initial-value problem gravity from the baryons generates a cold overdensity and a radial polarization, without a prescribed gas trajectory, capture boundary, or switch.

For the canonical background, a ball of comoving radius 2 Mpc, and μ=3.71/Mpc, the cold material sphere initially at half the box radius carries zero excess and zero polarization. By z=5 it encloses 6.356×10⁸ solar masses of cold excess and 5.909×10⁸ solar masses of polarization flux in mass units. Today the two values are 7.865×10⁹ and 2.135×10⁹ solar masses. The ordinary baryons and the clock both remain single-stream throughout.

| Redshift | Enclosed cold excess, 10⁹ solar masses | Enclosed polarization flux, 10⁹ solar masses | Polarization fraction of excess |
|---:|---:|---:|---:|
| 10 | 0 | 0 | undefined |
| 5 | 0.636 | 0.591 | 92.96% |
| 2 | 2.688 | 2.064 | 76.80% |
| 1 | 4.448 | 2.651 | 59.61% |
| 0.5 | 5.875 | 2.670 | 45.44% |
| 0 | 7.865 | 2.135 | 27.14% |

The response depends strongly on the constant μ and the size of the initial perturbation. The following ratios use the same material rank in separate balls, each with the same dimensionless initial baryonic perturbation. The initial cold stock in the 2-Mpc ball is 1.125×10¹² solar masses. The 200-kpc ball contains one thousandth as much. Each outer boundary has zero polarization flux and conserves its cold and ordinary matter stocks.

| μ, per Mpc | Present polarization fraction of enclosed excess, 200 comoving kpc | Same fraction, 2 comoving Mpc |
|---:|---:|---:|
| 3.71 | 0.973657 | 0.271395 |
| 198.25 | 0.0130244 | 0.000132205 |
| 8.89011×10⁶ | 6.57548×10⁻¹² | 6.57548×10⁻¹⁴ |

The largest coefficient is KD1's canonical early-universe value. The smaller two are COL1 brackets. A large polarization response at a small constant μ therefore establishes a formation mechanism for a *smooth perturbation* under that hypothesis. The early-universe value gives a negligible polarization fraction at both tested radii. These runs supply a finite-mass spherical boundary and a baryonic perturbation as initial data. No caustic appears in them, and the history yields no third-caustic radius, stationary galaxy halo, or XJ1 exterior. [Baryon-seeded numerical histories](baryon_run/result.json) · [Earlier finite-μ constraints and central focusing in a galaxy](../../../fable52_push/COL1_clock_collapse/RESULT.md)

## Strong infall at an evolving nonlinear radius

Increase the central baryonic density from 1.2 to 5 times its cosmic mean (ε=4), keep the comoving box radius at 200 kpc, and retain all other initial conditions of the baryon-only test. The density remains positive even in the compensating outskirts. At each step find the outermost radius at which the **mean enclosed cold density reaches twice its cosmic mean**. This is a diagnostic of where the cold perturbation has become nonlinear. We require eight interior spatial intervals before reporting a fraction. The cold clock is initially homogeneous and unpolarized, so this radius emerges during the evolution.

| Constant μ | Redshift at final regularity guard | Nonlinear physical radius | Enclosed excess | Enclosed polarization | Polarization fraction of excess |
|---|---:|---:|---:|---:|---:|
| 3.71/Mpc | 0.51000 | 64.652 kpc | 1.30814×10⁸ solar masses | 1.29294×10⁸ solar masses | 0.988379 |
| 8.89011×10⁶/Mpc | 0.64481 | 65.507 kpc | 1.75866×10⁸ solar masses | 0.00187843 solar masses | 1.06810×10⁻¹¹ |

On the fine grid the smaller coefficient develops a 98.84–99.83% polarization fraction throughout the sampled history of the resolved nonlinear radius. The early-universe coefficient peaks at 2.171×10⁻¹⁰ there, then falls. The two fine evolutions have maximum |y|/a₀ of 1.17×10⁻⁴ and 1.14×10⁻⁹ respectively, with positive local quadratic-clock dust density. The large polarization *fraction of the excess* in the first case can therefore occur at small absolute field strength. There is no inserted aperture in this measurement. The density threshold used to report it supplies no fold-selection rule. [Strong infall histories and controls](nonlinear_run/result.json)

The material-volume Jacobian is J=Δx³/ΔX³, measured relative to homogeneous expansion. The integrations record J minima of 0.01, 0.001 and 0.0001, then stop at the last positive value. In every run the first reaching element belongs to the central baryon interval. In the 3.71/Mpc run its guard redshifts are 0.64877, 0.54199 and 0.51000, with minimum cold J still 0.00453 at the last one. At the early-universe coefficient baryons and cold volume ratios remain nearly identical; the three guard redshifts are 0.75728, 0.66960 and 0.64481. The event is a stated four-order-of-magnitude compression guard before crossing. A smaller unresolved region closer to a caustic, the mathematical first fold of the finite-μ system and subsequent evolution are outside this result.

**Numerical conditioning at the early-universe coefficient.** The nonlinear solve obtains q directly and does not subtract two large masses to recover tiny polarization. A separate tridiagonal solve uses the scaled unknown s=μ²q and a symmetric positive-definite band solver, leaving a finite matrix and right-hand side as μ grows. It linearizes U and drops F′ in an independent control; the force and stiffness magnitudes in the actual solution determine whether that is accurate. The maximum discrepancy in flux-array maximum norm is 3.29×10⁻⁷ relative over all checked steps on the fine grid. The upper bound on the spectral condition number of its diagonally scaled symmetric matrix is 1.00027. Its leading local density-gradient approximation differs from the independent scaled solution by at most 1.24×10⁻⁶ relative in the same norm. At the final common J guard the measured nonlinear-boundary polarization fractions are 1.06796, 1.06812 and 1.06810, in units of 10⁻¹¹, on 96, 192 and 384 cells. Halving the nominal step at 192 cells moves 1.06812 to 1.06809. For the smaller μ the same spatial ladder gives 0.988372, 0.988377 and 0.988379. The timestep also shortens when adjacent material elements approach.

At the moving nonlinear radius itself, the scaled solver's flux agrees with the nonlinear solver within 2.97×10⁻¹⁴ relative over the sampled resolved history on the same fine mesh. This is an algebraic conditioning check; the separate mesh ladder above measures radial discretization effects.

As a gravitational benchmark, in the strictly pressureless large-μ limit the two species share a central radial scale s=r/X. It satisfies s̈=−A/s²+ΩΛH₀²s, where A=(4πG/3)[ρ̄_b,0(1+ε)+N̄₀]. An independent DOP853 integration gives J=10⁻⁴ at z=0.644826, compared with z=0.644810 in the finite-μ fine run. Its conserved energy gives central dust focusing at z=0.634001 by quadrature. That last value applies to the pressureless control. [Equations, mass threshold and independent dust calculation](nonlinear.py)

## Equations and initial data

These are the leading nonrelativistic weak-field equations for one regular clock and its independent radial polarization, using the canonical FLD1 matter-plus-Λ expansion. Write K=4πG, h=c²(Q−1), N for gravitating cold mass density at this order, P for the physical radial polarization, and Π=r⁻²∂ᵣ(r²P). Define D=μ²h/K and Γ=K L⋆²/2, with L⋆=21.7 pc. In physical radial coordinates the constitutive and total-charge relations take the form

    N = D + Π
    A = −∂ᵣh
    A + Γ ∂ᵣF′(Π) = U(y),    y = K P,    U(y) = y/(1−|y|/a₀).

The matter equations are dN/dt+N div(v_c)=0 and dρ_b/dt+ρ_b div(v_b)=0 with the material derivative of the corresponding species. For peculiar gravitational potential, ∇²Φ=K(δρ_b+δN). The clock feels −∇Φ+A and the baryons feel −∇Φ in addition to background expansion. F is the adopted convex Π⁶ blend, with the inactive negative branch, native transition polynomial and exactly quadratic high positive branch. We retain both finite μ and finite L⋆. The relativistic lapse factor multiplying A, multiplier-current correction, and relativistic energy and stresses are outside this Newtonian reduction. [PAPER70 E2 and E3](../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex) · [COL1 Newtonian reduction](../../../fable52_push/COL1_clock_collapse/RESULT.md) · [Adopted blend](../../../action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json)

The flux is solved from the density at every time. In particular define S=K(N−Π)/μ²−ΓF′(Π). Then ∂ᵣS=−U(KP). The corresponding radial spatial functional has integrand K(N−Π)²/(2μ²)+ΓF(Π)+W(K|P|) in consistent physical units, with the derivative of W with respect to P equal to U(KP). Its strict convexity in the constitutive domain gives at most one regular minimizer for fixed radial flux endpoints and prescribed N. A second independent cold component has not been introduced.

Use material coordinates for each species and fixed conserved interval masses. In an expanding background set x=r/a and p=a²dx/dt. With F the *peculiar* physical acceleration, dx/da=p/(a³H) and dp/da=F/H. Both outermost material surfaces have fixed comoving radius R. At the centre regularity fixes 4πr²P=0. At the outer surface we prescribe zero radial polarization flux, so the positive interior flux is balanced by exterior divergence within the same ball. The ordinary baryon density at launch is ρ̄_b[1+ε j₀(kX)], where kR=4.493409… is the first positive root of j₁ and X is the initial comoving radius. Its volume integral adds zero baryonic mass. Both initial peculiar velocities vanish. The radial covariant equations have not been solved on an infinite cosmological exterior; the finite material boundary is part of the initial-boundary-value problem.

On every later shell configuration let qᵢ=4πrᵢ²Pᵢ and Vᵢ be the physical volume between faces i and i+1. Use Πᵢ=(qᵢ₊₁−qᵢ)/Vᵢ and Nᵢ=mᵢ/Vᵢ. For an interior face, the discrete elliptic equation is

    [δN − Π − (μ²Γ/K)F′(Π)]ᵢ − [δN − Π − (μ²Γ/K)F′(Π)]ᵢ₋₁
       + (μ²/K) Δrᵢ U(Gqᵢ/rᵢ²) = 0.

The Jacobian is symmetric positive definite, with positive diagonal from U′ and a positive weighted radial difference term from 1+(μ²Γ/K)F″. Newton iterations stay in |y|<a₀. In the live two-species calculation we interpolate the enclosed *excess* of one species in volume to the other species' current faces, preserving the homogeneous state exactly. Independent gravity and clock accelerations drive a kick–drift–kick update. The minimum normalized face spacing exceeds 0.955 in the baryon-seeded runs. All finite masses retain their initial ranks within each species. [Field solver](evolve.py) · [Two-species evolution](baryon_seed.py)

## Why polarization starts

Linearization about homogeneous P=0 gives K P=−∇δh and (μ²−∇²)δh=KδN, since F″(0)=0 for the native blend. A radial spherical Bessel mode of physical wavenumber k/a therefore has

    Π / δN = (k/a)² / [μ²+(k/a)²].

At launch δ_c and its first time derivative vanish, but ordinary gravity gives δ̈_c=Kρ̄_b δ_b. A nonzero compensated baryonic density mode thus produces a cold perturbation at second order in elapsed time, with nonzero polarization for every finite positive μ and nonzero k. This identifies how the initially pure cold state leaves the homogeneous solution. The dust mass in a moving interior sphere changes by the opposite of its polarization flux change at this order; the total transported cold charge of that sphere stays fixed. The cosmological mean inside the sphere changes with its motion, so the table's *excess* also changes. At μ=0 the homogeneous dust carrier N=μ²h/K disappears for bounded h, and the regular zero-flux initial result of LFS1 has different hypotheses. [LFS1 charge identity](../../../closure_2026_11_10/LFS1_leafwise_flux_supply/RESULT.md)

## Numerical and physical checks

- Independently integrate the two linear mode equations. Their gravitational sources are K(ρ̄_bδ_b+N̄δ_c) for baryons and K[ρ̄_bδ_b+N̄δ_c μ²/(μ²+k²/a²)] for the clock. At ε=10⁻⁵ the nonlinear finite-volume displacement modes agree within 4.46×10⁻⁵ relative on 192 cells and 512 scale-factor steps, over all three μ values.
- For ε=0.2 and μ=3.71/Mpc on 2 Mpc, refining 96 cells/256 steps to 192 cells/512 steps moves today's central clock contrast from 0.106171 to 0.106178 and the enclosed polarization fraction from 0.271367 to 0.271395. The fine solve has maximum constitutive residual below 4×10⁻¹¹ in units of the peak density excess. The baryon and clock central contrasts today are 0.3661 and 0.1062. The normalised flux |y|/a₀ stays below 3.60×10⁻⁵.
- A second experiment starts with both densities homogeneous, leaves baryons homogeneous throughout, and seeds an inward peculiar clock velocity proportional to −j₁(kX). At μ=3.71/Mpc the 2-Mpc material midpoint polarization fraction evolves from 0/0 to 0.9301 at z=5 and 0.2780 today. The maximum Π/b is 11.71, so this run samples the adopted quadratic branch as well as the blend and inactive branches. Its largest |h|/c² is 1.96×10⁻⁶. Zero-amplitude controls stay homogeneous exactly. A material velocity perturbation is a distinct initial condition and has a larger final central density contrast. [Velocity-seeded controls](run/result.json) · [Smaller box and early-universe μ](scales_run/result.json)
- Two independently manufactured fields exercise force terms that are small in the large boxes. A 100-pc field changes the exact acceleration by 74.2% of its peak if the gradient term is omitted. The peak force error falls from 24.1% at 128 cells to 2.73% at 512; this narrow blend requires spatial resolution. A 20-kpc field with max |y|/a₀=0.4 changes the force by 40.0% when U is incorrectly linearized. At 512 cells the nonlinear solver recovers it to 5.03×10⁻⁶ of the peak. Both controls start from a chosen analytic polarization, integrate the continuum constitutive equation to obtain the input dust density, and then independently reconstruct the field from the total mass. [Manufactured checks](manufactured_run/result.json)

The five completed bounded-run manifests store the precise commands, source hashes and results. All computations use revision `c5c38532f1` with a dirty worktree. A direct replay takes the script in the appropriate manifest and a new output JSON path. The finite-μ onset leaves the separate tasks of forming the galaxy's standing profile, conserving charge through any caustic, maintaining its required stress and deriving the adopted boundary.
