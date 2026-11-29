# How much proper field energy can exceed its Noether charge?

On a smooth clock slice, with the adopted action, positive clock charge in its bare component, nonnegative polarization divergence, and 1≤Q≤1+δ≤2, the field’s proper energy obeys **E≤(1+δ)C** on any finite domain. Here C is the integrated proper Noether charge in energy units. This upper bound follows from the field equation and the shape of the adopted stiffness, without requiring a small stiffness coefficient. It constrains an energy surplus; lensing requires the spacetime metric and the full stress tensor. With sign-changing polarization divergence the more general bound below retains the separate positive-divergence contribution.

## Normal projections and boundary term

Use c=1, K=4πG, N=1/Q, B=1+γF′(Π), T=NB, s=|P|, w(s)=W(Ks), d=μ_K²(Q−1)/K and p=d(Q−1)/2. Matter and the cosmological constant are excluded from the field energy here. For a regular clock slice, E1 gives spatial P and Π=D·P. The energy and the normal Noether density from E3/E4 are

    e = d+p+w+Π+γF,                 ρ_Q = d+D·(T P).

The lapse in the four-dimensional divergence is essential in the second formula. With proper volume dV and outward proper area element dA, the exact difference on a domain Ω is

    E−C = ∫Ω (p+w+γF) dV + ∮∂Ω (1−T) P·dA.                       (1)

The surface term has either sign. Even when it vanishes, positive interior energies can make E exceed C. This is a slice identity; it does not assume spherical symmetry, time independence or a specific history. The two manufactured spherical profiles in the check give opposite surface signs and agree with direct integration of both normal densities to 3×10⁻¹⁷ in their dimensionless units. [PAPER70, lines 64–79](../../../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex#L64)

## An upper bound that includes the entire adopted blend

E2 gives D_iT=N w′(s)P_i/s. Expanding D·(T P) then gives another exact identity, now pointwise,

    e−ρ_Q = p+(1−N)Π + [w−N s w′] + γ[F−N ΠF′].                  (2)

For x=Ks/a₀<1, w is proportional to ∑_{j≥2} xʲ/j, hence s w′≥2w. For the adopted one-sided blend, ΠF′≥2F as well. This second inequality is stronger than convexity alone. To verify it, integrate the four archived rational polynomials for f″ in order with f(0)=f′(0)=0, matching both primitives at every knot. On each open interval, q f′−2f is positive at the midpoint. Exact polynomial root counts after dividing out endpoint zeros give zero interior roots on each interval. For q≤0 both sides vanish and for q≥1 equality follows from f=q²/2. Matching at q=1 gives f=1/2 and f′=1. [Adopted blend coefficients](../../../../../action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json)

With γ≥0 and N≥1/2, the two bracketed terms in (2) are nonpositive. On the positive dust branch 1≤Q≤1+δ≤2 this gives

    E−C ≤ ∫Ω [p+(1−N)Π] dV
        ≤ (δ/2)∫Ω d dV + [δ/(1+δ)]∫Ω max(Π,0) dV.               (3)

For Π≥0, ρ_Q=d+TΠ+N s w′≥d+NΠ, since B≥1. Then p≤δd/2 and (1−N)Π≤δ NΠ, proving the headline bound. It also applies locally. If Π changes sign, or if an application compares *background-subtracted* quantities, the denominator may be much smaller than the individual contributions. Equation (3) does not control such a fractional surplus by δ alone. Small metric-potential differences likewise do not establish a near-unit **absolute** Q.

## Physical-scale replay

QX17C provides an archived, regular, full static spherical solution for a nominal 10¹⁰-solar-mass, 0.5-kpc baryonic galaxy. We replayed its two parameter choices and its two radial resolutions, reproducing the stored G4 diagnostic within 10⁻¹². The following ratios divide positive proper-volume integrals by the **polarization surface contribution** S=4πr²P_s=∫Π dV. No choice of absolute N or of the bare clock density enters these ratios. [QX17C problem and diagnostics](../../../../../closure_2026_11_06/QX17C_fd_spherical_solver/RESULT.md)

| Radius | Canonical ∫w/S | Canonical ∫γF/S | Alternate ∫w/S | Alternate ∫γF/S |
|---:|---:|---:|---:|---:|
| 1 kpc | 2.69×10⁻⁸ | 1.44×10⁻¹¹ | 3.05×10⁻⁸ | 1.93×10⁻¹¹ |
| 10 kpc | 4.92×10⁻⁸ | 1.25×10⁻¹² | 5.48×10⁻⁸ | 1.67×10⁻¹² |
| 30 kpc | 5.54×10⁻⁸ | 4.02×10⁻¹³ | 6.14×10⁻⁸ | 5.38×10⁻¹³ |

The mesh uses proper radial metric factor B_metric in the volume. The discrete divergence integral telescopes to S, verified to relative precision below 10⁻¹⁰. In the solver units the potential and stiffness integrands relative to that divergence normalization are ε w_dimless(Y/B_metric) and ε Z²/4 respectively. QX17C solved the earlier quadratic stiffness. Throughout every enclosed cell used here Π/ρ_vac>1, with the smallest ratio above 1,990, so the adopted energy functions equal the archived ones there exactly. This is a diagnostic of the saved physical-scale solution. A new global solve could change its field through the outer boundary. Doubling resolution changes the displayed integral ratios by at most 7.8×10⁻⁶ fractionally. The integrated center-to-30-kpc difference in ln N is under 1.8×10⁻⁶ for both choices. The original static solver supplies neither a cosmological clock normalization nor an evolved third-caustic halo.

On these profiles w and γF together contribute below 6.2×10⁻⁸ of S at the three specified radii. Treating them as an additional mass of order S would contradict their directly integrated values. The result does not compare S to the missing shift charge of any specific moving shell.

## Why charge is not an observable lensing or active mass

An exact unpolarized homogeneous Friedmann clock at Q=1+δ has ρ_Q=d, e=d(1+δ/2) and pressure p=δd/2. Its contribution to homogeneous gravitational deceleration is e+3p=d(1+2δ). Its contribution to null Ricci focusing obeys T_{μν}k^μ k^ν=d(1+δ)(n·k)² for null k. For δ=0.01 these give factors of 1.005, 1.020 and 1.010 respectively relative to the indicated dust normalization. The same charge appears differently in the three quantities even on an exact weak-pressure solution. In an inhomogeneous system the null direction, anisotropic stress, Weyl curvature and the line of sight also enter; integrating (1) alone cannot yield an image distortion.

Reproduce from this directory with `/opt/homebrew/Caskroom/miniconda/base/bin/python3 -B check_energy.py`. The script reads all four scientific inputs directly from Git commit 23230fe0724110e03893f007bb31858f611c1d9c. Their hashes identify the published blobs even in a modified checkout. The JSON includes the four exact root counts, signed boundary checks, all profile measurements, grid comparison, software versions and SHA-256 hashes of inputs and code.
