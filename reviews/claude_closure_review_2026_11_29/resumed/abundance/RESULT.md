# Thermal partition of a primordial clock charge

A thermal baryon reaction can select a positive ratio from an open set of initial baryon partitions in a concrete extension with the existing clock and baryon current. The primordial combined charge supplies both amounts. Its magnitude cancels from the ratio. Two choices of the interaction give different ratios even with the same clock action, plasma and initial conditions. The calculation thus gives a production mechanism to test, while 5.41 remains undetermined.

## Action and equilibrium

Use signature (−+++), natural units, a future clock with Q=√(−∂τ·∂τ)>0 and u_μ=−∂_μτ/Q. In a homogeneous common rest frame write b for net baryon number per proper volume, k=4πG/μ_K² and n=(Q−1)/k for the clock charge per proper volume, in energy-density units. Add the shift-invariant operator

    L_int = e J_B^μ(∂_μτ + λ u_μ).

Here e has energy units. The test uses λ=1, so that the baryon bias vanishes in the clock vacuum Q=1. Neither shift symmetry nor the historical action imposes that matching. R541D used λ=0. An epoch-dependent e may be a function of a local matter state independent of τ. That is an additional physical hypothesis. In the aligned homogeneous action the new term is e b(Q−λ). At fixed p=P/a³, where P=a³(n+e b) is the conserved shift momentum, the joint free energy above the neutral plasma background is

    F = p + (λ−1)e b + k(p−e b)²/2 + b²/(2χ).

Here χ>0 is the susceptibility after imposing other conserved charges, taken to have zero asymmetries. This uses linear thermal response. Direct Legendre transformation gives curvature χ⁻¹+k e²>0 and the unique minimum

    b_eq = eχ(k p+1−λ)/(1+kχ e²).

At λ=1 and e,p>0 both b and n are positive, including for initially vanishing b. At p=0 both vanish. For λ≠1 the additive term prevents selection of the same ratio across a range of p at a fixed temperature. The extra operator and the nonzero seed change the premises of the negative-sign conclusion in R541D. A rotating condensate biasing sphalerons also appears in axiogenesis, whose charge is Peccei–Quinn charge. The calculation here uses the retained clock action. [Co & Harigaya](https://doi.org/10.1103/PhysRevLett.124.111602)

## What freezes and which perturbations survive

Define B=a³b, α=e kχ/(1+e²kχ). In linear, single-channel, Markovian relaxation with positive mobility γ the equation is dB/dt=−Γ(B−αP), Γ=γ(χ⁻¹+k e²). Integrating to freezeout gives

    B_f = exp(−W) B_i + P ∫ exp[−∫_t^f Γ dt′] Γ(t) α(t) dt,   W=∫ Γ dt.

This specifies both the attractor and its memory. With shared rates and thermal history in each separate-universe patch, negligible initial memory, and e going to zero after B freezes, the ratio of final dust density to baryonic mass density is P/(m_b B_f). For a common primordial amplitude fluctuation the final relative entropy δP/P−δB_f/B_f vanishes. An independent initial baryon fluctuation survives with coefficient exp(−W). A fluctuation of the transfer integral I gives relative entropy −δI/I even after complete washout. An initially fluctuating P/s_comoving can leave both components isocurvature relative to radiation. The model supplies neither P itself nor its spectrum, and this deterministic test omits thermal noise.

For sudden freezeout in equilibrium followed by complete removal of e,

    E ≡ P/B_f = e_f + 1/(e_f kχ_f) ≥ 2/√(kχ_f),    R_dust=E/m_b.

Equality requires e_f=1/√(kχ_f). A prescribed E above threshold has two positive roots, with product 1/(kχ_f). With finite washout, α(t)≤√(kχ(t))/2 bounds the response integral directly. If e remains nonzero, the bare clock mass per baryon is E−e, and the interaction contributes to the comoving stress. Identifying the late numerator with P/B_f requires the switch-off. The homogeneous linear term in F at λ=1 is p at all partitions.

The symmetric ideal SM plasma with three massless families, one Higgs doublet, zero hypercharge and B−L gives χ=(36/79)T² for a baryon bias (R541D's constrained calculation). We evaluate this only as a benchmark at 131.7 GeV. The measured-in-simulation SM sphaleron rate gives 131.7±2.3 GeV under standard expansion and SM response. The effective curvature/mobility and the expansion history of the proposed extension must be used to locate its own freezeout. In particular the large root has e²kχ above 10³⁰ for every listed μ_K. Simply importing the SM relaxation rate would miss this feedback. [D’Onofrio, Rummukainen & Tranberg](https://doi.org/10.1103/PhysRevLett.113.141602)

For each of the three native reference values of μ_K, using the proton-mass convention m_b=m_p gives R=0.00054462 for e_f=m_e and R=1.00000 for e_f=m_p, to the shown precision. These are countermodels at fixed benchmark susceptibility, without a fit. Neither identification is derived. The two masses and Planck normalization use CODATA. [2022 constants](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf)

## A release-history test independent of cold-density calibration

After B freezes the cold charge per baryon is E−e(T). Requiring its positive quadratic energy to fall below a specified fraction f of reference radiation gives an exact component-level criterion,

    |E−e(T)| ≤ sqrt[2 f ρ_rad(T)/k] / b(T).

We use a reference adiabatic history, b=Y_B s, and the historical benchmark f=0.067. For a baryon normalization independent of a CMB cold-matter fit, the standard-BBN inference from primordial deuterium gives 10¹⁰η=5.931±0.051 under the authors’ chosen nuclear rate (eq. 11). Their alternate rate raises the baryon density by 3.2% (eqs. 12, 14), raising a stiff-energy fraction by about 6.5%. Ideal instantaneous neutrino decoupling gives s/n_γ=7.040 and Y_B=8.4254×10⁻¹¹ for the central value. This is a specified reference history and sensitivity test, not a BBN likelihood in the candidate model. [Cooke, Pettini & Steidel](https://arxiv.org/pdf/1710.11129#page=14)

| Reference μ_K (Mpc⁻¹) | Maximum bare clock GeV per baryon at 131.7 GeV | Small-root stiff energy / radiation at 131.7 GeV | Electron-profile peak, large root |
|---:|---:|---:|---:|
| 198.25 | 1.82×10⁻¹¹ | 5.19×10²¹ | 2.89×10⁸ |
| 25,120 | 2.31×10⁻⁹ | 3.24×10¹⁷ | 1.80×10⁴ |
| 8,890,000 | 8.17×10⁻⁷ | 2.58×10¹² | 0.1437 |

The last two columns condition on E=5.41m_p to test the history; no cold abundance enters the bound in the second column. The small root puts almost all the charge in the clock early. The large root, e_f≈5.07605 GeV, stores nearly all in e_f b and evades the early *bare* stiffness bound. A delayed return therefore matters even with B already frozen. For a concrete late release we tried e(T)/e_f=F(m_e/T)/F(m_e/T_f), where

    F(x) = (6/π²) ∫₀∞ y² f_F(√(y²+x²))[1−f_F(√(y²+x²))]dy.

This is the normalized ideal electron-positron number susceptibility at zero chemical potential. Choosing it as the coupling profile is a testable effective ansatz, with no derived SM vertex. The code integrates the electron energy and pressure, conserves electromagnetic entropy after ideal instantaneous neutrino decoupling and includes three massless neutrinos. Between 0.01 and 20 MeV the peak bare stiff fraction occurs at 0.2203 MeV and exceeds 0.067 in all three cases. At the largest μ_K it exceeds that reference by a factor of 2.15. A different release profile can satisfy the inequality. A self-consistent thermal theory must also include the coupling's contribution to entropy and stress, remaining baryon reactions and any change to expansion. These numbers compare one component to a benchmark and do not exclude delayed release in general.

## Why a short-wavelength velocity objection depends on the action

For locally constant e and advected, conserved b in an ideal fluid of enthalpy w and sound speed c_s, take τ=Qt+π and a longitudinal displacement ξ. The pure gradient part of the interaction integrates to a boundary. Expanding the unit-vector part along fluid trajectories adds −e b(∇π)²/(2Q²)−(e b/Q) ξ̇·∇π. The K(Q)-only fixed-metric block therefore has c_π²=1−1/Q+k e b/Q². Its two longitudinal phase velocities squared obey

    (z−c_π²)(z−c_s²) − k(e b/Q)² z/w = 0.

For positive w and nonnegative bare speeds the larger root is at least c_π². Imposing metric-subluminal propagation on this reduced model requires k e b≤Q, hence E≤2 sqrt(2fρ_rad/k)/b+1/(kb) together with the stiffness bound. This does not carry over unchanged to a same-clock acceleration action. Near zero acceleration the native galactic law gives +a_clock²/(2K), K=4πG (FLH1 L2 and AEK1 A1). With the metric frozen this contributes (∇π̇)²/(2KQ²). For the clock diagonal alone the phase speed squared at physical wavenumber ℓ becomes

    [Q(Q−1)+k e b]/[Q²+(ℓ/μ_K)²].

At the largest reference μ_K and the conditional large root, dropping that term gives 1.19×10²⁴ at the temperature benchmark. Including it gives 6.49×10⁻¹⁴ at ℓ=10H_rad. These are instantaneous fixed-background coefficients with the fluid displacement held fixed. The latter slow mode need not oscillate within one Hubble time. No full characteristic or stability conclusion follows until the metric, plasma transport, expansion and the chosen law-frame action are included.

## Reproduction and status

Run from this directory with Python 3 and the versions in results.json.

    /opt/homebrew/Caskroom/miniconda/base/bin/python3 -B check_partition.py

The JSON records input and script SHA-256 hashes. Six algebraic assertions include the Legendre transform, equilibrium, sharp lower bound and direct worldline expansion. Independent ODE and integrating-factor calculations agree within 5×10⁻¹⁴. A 101-temperature grid agrees with the local peak optimization to 0.08%; the numerical peak is scoped to the tested interval. Inputs are the unchanged R541D action/chemical-response files, FLH1, AEK1, and the earlier ABUNDANCE_ORIGINS review. The observed baryon normalization enters the stiffness diagnostic only. An independent microscopic determination of e(T), its vacuum matching, the true susceptibility/rate and the primordial charge preparation remains required for a prediction of 5.41 and full adiabaticity.
