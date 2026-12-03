# Local elastic exchange and the acceleration coefficient

## What similarity can select

Consider a Newtonian self-gravitating gas with velocity-independent specific scattering cross section \(\sigma\) and elastic binary scattering. Its kinetic description is a trial for the cold component. It adds a new constitutive parameter. At fixed time rescale lengths and velocities by \(\lambda>0\), specific potential by \(\lambda^2\), and \(\sigma\) by \(1/\lambda\). The mass phase-space density transforms as

\[
f_\lambda(x,v,t)=\lambda^{-3} f(x/\lambda,v/\lambda,t).
\]

Density at corresponding points, the background matter and vacuum densities and the Hubble rate are preserved. The potential Laplacian is invariant, including in the presence of a homogeneous source. Time evolution, streaming and force advection all transform like \(f\). In the collision integral the velocity volume contributes \(\lambda^3\), the two factors of \(f\) give \(\lambda^{-6}\) and \(\sigma |v-v'|\) is invariant. The angular scattering law is fixed. Elastic energy, angular momentum and momentum conservation laws transform homogeneously. The map is a degeneracy **across scattering parameters and rescaled initial profiles**, within the Newtonian regime. A separately prescribed length, velocity scale or scattering strength breaks it.

The optical depth \(Q=\sigma\bar\rho R\) stays fixed. Even a unique attractor selecting \(Q\) and dimensionless mass and speed would give

\[
M_b=\widehat m_b\bar\rho R^3,\qquad
V=\widehat v R\sqrt{G\bar\rho},\qquad
\frac{V^4}{GM_b}=\frac{\widehat v^4}{\widehat m_b}\frac{GQ}{\sigma}.
\]

This last acceleration scales as \(\lambda\), while \(c\sqrt{G\rho_{\rm DE}}\) stays fixed. A microscopic equation determining \(\sigma c\sqrt{\rho_{\rm DE}/G}\), or an independently normalised initial length or other physics breaking this symmetry, is required for an absolute coefficient. In the [Ahn–Shapiro similarity models, v2, §4.1, Eqs. (37)–(38)](https://arxiv.org/pdf/astro-ph/0412169#page=9), a fixed cross section and Einstein–de Sitter expansion admit a special initial perturbation slope with \(R\propto t^2,\ M\propto t^4\). From the above expressions a fixed dimensionless velocity and baryon fraction then yield the fourth-power law along that sequence. The paper describes a family parameterised by collisionality. The time-similarity argument assumes the matter-era expansion. The fixed-time rescaling accommodates a cosmological constant. Neither argument includes an imposed independent acceleration or the lensing core and width.

## An entropy extremum fails the point-baryon target

Extremising ordinary Boltzmann entropy at fixed mass, energy and total angular momentum gives a Maxwellian with constant dispersion \(s^2>0\) and streaming velocity \(\Omega\times x\). This follows by varying the phase-space distribution, using energy derivative \(v^2/2+\Phi\) and angular momentum derivative \(x\times v\). With spherical gravitational potential, spherical density over complete spheres forces \(\Omega=0\) since the density contains \(\exp(|\Omega\times x|^2/(2s^2))\). The collision integral vanishes by elastic detailed balance for any \(\sigma\).

Use the point-baryon mass \(m>0\), required cold mass \(C=H-E\) and cold Newtonian potential of [the circular-orbit construction](../CODEX_joint/orbits.md). Exact agreement on any open inner annulus requires

\[
s^2 r^2 \rho_c'(r)+G(m+C(r))\rho_c(r)=0,\qquad \rho_c=C'/(4\pi r^2).
\]

The left side evaluated on the target is real analytic for all positive radii. Its vanishing on any open annulus implies the analytic identity everywhere on that domain. But \(C=a_0r^2/G+O(r^3)\) near zero, giving \(a_0m/(2\pi r)+O(1)\) on the left. This contradicts the identity for every \(a_0>0\). Analytic continuation here concerns the specified function. No physical point-source continuation of the actual halo to zero is required. Extended baryons, approximate fits, nonthermal distributions, extra constraints and nonequilibrium infall require separate tests.

## Discrete collision step

The [implementation](scatter.hpp) freezes the radii and expansion during a step. Eligible positive-mass representatives with physical radii \(0<r<300\) kpc occupy shells of constant physical width. A shell of volume \(\mathcal V\) assigns each unordered pair the hazard

\[
\Gamma_{ij}=\frac{\sigma(m_i+m_j)}{2\mathcal V}\,|v_i-v_j|.
\]

Distinct equal-mass particles give the usual density-times-relative-speed self-scattering rate, excluding self encounters. Unequal macroparticles are an approximation. The symmetric weight reproduces the mean momentum drift of equal-mass isotropic collisions at equal radii since the mean change in \(v_i\) per event is \(m_j(v_j-v_i)/(m_i+m_j)\). Higher moments generally differ. This is a mass-weighted numerical model, with no microscopic particle identification.

For \(N\) representatives in a cell, propose at rate \((N-1)\sum_i m_i\,\sigma v_{\max}/\mathcal V\). Select the first representative in proportion to mass and the second uniformly from the others. Accept with probability \(|v_i-v_j|/(2v_{\max})\). Adding the two orderings reproduces the hazard above. Exponential waiting times and immediate increases of the speed bound after each accepted event permit repeated collisions. Setting the cross section to zero bypasses the scatterer.

The two particles are represented at a common radial direction perpendicular to both angular momenta, the line of intersection of their orbital planes. A degenerate line is sampled by a random perpendicular direction. Define physical \(r_i=a x_i\), \(u_i=H r_i+p_i/a\), and \(t_i=L_i/r_i\). Tangent velocities are represented by the vectors \(t_i\), rotated by ninety degrees from the true velocities in the common tangent plane. The relative speed squared is \((u_i-u_j)^2+|t_i-t_j|^2\). For weight-normalised velocities \(\sqrt{m_i}(u_i,t_i)\), hold fixed the projections on the radial weight vector \((\sqrt{m_i},\sqrt{m_j})\) and on the two tangent copies of \((r_i\sqrt{m_i},r_j\sqrt{m_j})\). Replace the three orthogonal components by a uniform direction of the same length. This preserves the sum of physical kinetic energies, radial momentum, and the full mass-weighted angular momentum vector in exact arithmetic.

At equal radii the step preserves all three components of linear momentum. At unequal radii the transverse momentum defect has magnitude \(|\Delta(m_i L_i)|\,|1/r_i-1/r_j|\). This can be large near the origin. Peculiar kinetic energy can also change since physical radial velocities include the Hubble flow. The radial model assigns a new chart at each encounter. It omits the particles' actual orbital phases, angles and three-dimensional intersection probabilities. The pointwise collision physics and the global entropy extremum above apply directly to the continuum model only. In particular the finite-width algorithm has no detailed-balance proof.

The eight diagnostics are event count, maximum fractional physical energy error, maximum scaled radial momentum error, maximum scaled angular momentum vector error, cumulative absolute one-partner angular momentum exchange, cumulative absolute one-partner kinetic energy exchange, proposal count and maximum scaled transverse momentum defect. The momentum scales are \(\sqrt{2E(m_i+m_j)}\) and \(\sqrt{2E(m_i r_i^2+m_j r_j^2)}\), with \(E\) the initial total kinetic energy. Exchange units are \(M_\odot\,{\rm kpc}^2/{\rm Gyr}\) and \(M_\odot\,{\rm kpc}^2/{\rm Gyr}^2\).

## Unit checks

From the repository root, Apple Clang 21.0.0, ARM64, C++17, deterministic seeds 1882 and 1.

~~~sh
clang++ -std=c++17 -Wall -Wextra -pedantic -O2 closure_2026_12_03/CODEX_exchange/check_scatter.cpp -o /tmp/exchange-check-1882
/tmp/exchange-check-1882
~~~

The control checks the zero cross section and a two-body Poisson mean of 5,000 events, with 5,101 realised. Among 20,000 random equal- or unequal-radius pairs including parallel and zero angular momenta, independent before/after sums give maximum energy error \(1.82\,10^{-15}\), radial momentum error \(4.36\,10^{-16}\), and angular momentum component error \(2.04\,10^{-16}\) or less. This independent angular error uses the larger radius times the momentum scale. A further 20,000 coincident head-on collisions give mean squared outgoing radial cosine 0.33313. The mixed trials include extreme ratios and give a maximum transverse momentum defect of 1.727. These are finite implementation checks. Closer radial pairing and convergence of the simulated observables remain important.

Working revision 7c64062cba3fd30ef0886e9604d2b01b4149268e with local changes. SHA-256 of scatter.hpp is 54029bb5703ae2101182788394b47eb5f5edadc18e06be22f2875779d022a030. SHA-256 of check_scatter.cpp is f5ac89067cd7aece0190a13465cb3f05f8e410864fd318f27f318553e295469e.
