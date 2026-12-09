# A curvature term that regularizes the filtered clock

The paired action below removes the short-wavelength instability in the frozen scalar equations on both Solar external-field benchmarks, including the metric lapse and shift. The weak-field static solution of the symmetric Gaussian filter survives. The correction vanishes on homogeneous FRW and leaves its linear tensor equation intact. The global star, the causal evolution of the spatial filter, post-Newtonian terms, and cosmological scalar perturbations still need work. This is an exploratory derivation and changes no gate grade.

## Candidate action

Use the filtered C5 action of [SFR1](../closure_2026_12_08/SFR1_filter_relativistic_lift/RESULT.md) at the shared Gaussian point \(\ell=6{,}978\,\mathrm{AU}\), with \(\mu_K=0\) for this check. Add the following to its ADM action, in units with \(x^0=ct\) and the same gravitational prefactor as the Einstein term.

\[
\Delta S=\frac{M_{\rm Pl}^2}{2}\int dx^0\,d^3x\,N\sqrt h\ L^4
\left[-D_iD_jK D^iD^jK+\frac{3}{16}D_i\mathcal R_N D^i\mathcal R_N\right],
\qquad L=4\ell=27{,}912\,\mathrm{AU}.
\]

Here \(h\) is the metric on the clock's leaves, \(D\) its connection, \(K=\nabla_\mu u^\mu\) their mean extrinsic curvature, and \(a_i=D_i\ln N\) the clock acceleration in unitary gauge. The scalar is

\[
\mathcal R_N={}^{(3)}R[h]-4D_i a^i-2a_i a^i=N^2\,{}^{(3)}R[N^2h].
\]

The clock normal and its projected derivatives define these operators covariantly. The combination is insensitive to reparameterizing the clock by a monotonically increasing function, since this rescales \(N\) by a spatial constant on each leaf. The chosen length ratio \(L/\ell=4\) is exploratory. It does not follow from the core acceleration law.

- For a time-aligned static branch, \(K=0\). Write \(N=1+n\) and \(h_{ij}=(1+2\zeta)\delta_{ij}\) at leading order. Then \(\mathcal R_N=-4\Delta(\zeta+n)\). The original no-slip static solution has \(\zeta+n=0\), so both squares and their first variations vanish at the order of the weak-field force calculation. This also holds exactly for time-aligned static configurations with flat \(N^2h\). A post-Newtonian solution has to be checked separately.
- On homogeneous FRW, \(K\) and \(\mathcal R_N\) are spatial constants. The two squares and their first variations vanish. For linear transverse-traceless perturbations of that background, \(\delta K=\delta\mathcal R_N=0\), so the correction contributes no tensor quadratic term. The baseline tensor equation carries over. The same vanishing holds for a tensor perturbation on the flat conformal static ansatz when it is TT with respect to \(N^2h\) and the lapse and shift perturbations are held at zero.
- In clock gauge the first square contains spatial derivatives of first time derivatives of \(h_{ij}\). The second has spatial derivatives only. Neither introduces a time derivative of the lapse or shift. The eliminated scalar system below has one second-order mode. Constraint rank on more general backgrounds and any strong-coupling scale remain to be checked.

## Frozen scalar calculation

This retains the shift, the time derivative of the scalar spatial metric and the signed background charge in the frozen weak-field reduction. Write \(v=\partial_0\zeta\), choose the scalar shift amplitude \(s\) such that \(\delta K=-(3v+s)\), and put

\[
\lambda=(kL)^4,\quad d=3\lambda,\quad C=\tilde\rho/c^2,\quad
\Gamma=2C/k^2,\quad \alpha=\frac{2wF(k)^2}{1+wF(k)^2},\quad F(k)=\exp[-(k\ell)^2/2].
\]

The dimensionless \(w>0\) is the frozen longitudinal Hessian of the C5 response. The lapse coefficient \(\alpha\) follows from eliminating the C5 auxiliary sector. The normalization of the shift-charge term agrees with the held, \(\mu_K=0\) reduction of [NEON05](../neon_round2_2026_11_29/results/NEON05_RESULT.md), with its \((Z-K)/K\) replaced by \(1/(wF^2)\) at \(d=0\). The new terms add \(-\lambda(3v+s)^2\) and \(k^2d(n+\zeta)^2\) to the Fourier Lagrangian. The complete frozen expression used here, up to the common prefactor, is

\[
 -6v^2-4vs-\lambda(3v+s)^2-\Gamma s^2
 +k^2[2\zeta^2+4n\zeta+\alpha n^2+d(n+\zeta)^2].
\]

For a static lapse source, the \(\zeta\) equation yields \(\zeta=-n\) and the static lapse equation is independent of \(d\). In the dynamic problem, eliminating \(s\) and \(n\) gives

\[
\mathcal K_\zeta=\frac{(2+3\lambda)(2-3\Gamma)}{\lambda+\Gamma},\qquad
\mathcal U_\zeta=k^2\frac{(2-\alpha)(2+d)}{\alpha+d},\qquad
\frac{\omega^2}{c^2 k^2}=\frac{(2-\alpha)(\lambda+\Gamma)}{(\alpha+3\lambda)(2-3\Gamma)}.
\]

The lapse is \(n=-(2+d)\zeta/(\alpha+d)\). For \(C\le 0\), \(w>0\) and \(\lambda+\Gamma>0\), both quadratic coefficients are positive and \(0<\omega^2/(c^2 k^2)\le 1/3\). At large \(k\), \(\mathcal K_\zeta\to6\), \(n/\zeta\to-1\), and \(\omega/k\to c/\sqrt{3}\) without dividing by the small filter symbol. At \(C=\alpha=0\), the reduced homogeneous wave has this dispersion exactly. Keeping the trace term alone would retain the inverse-filter divergence. Keeping the curvature term alone would leave the negative shift-charge sign in the lobe.

## Solar check and remaining kill test

The table uses the Gaussian SFR1 minimum charges at \(\ell=6.978\,\mathrm{kAU}\) and recovers \(w=|\tilde\rho|\tau^2\) from the unfiltered times in [FSY1](../closure_2026_12_08/FSY1_floored_filter_symbol/RESULT.md). The sign threshold is \(k_{\rm cut}=(2|C|/L^4)^{1/6}\). The sampled interval is \(1/12\le k\ell\le100\), with the lower end set by the outer edge of the simulated \(4\ell\) to \(12\ell\) shell. This is a conservative dimensional benchmark for modes inside the lobe. It is not a boundary condition on the actual star.

| Footing | \(-\tilde\rho\) at lobe minimum (s⁻²) | \(w\) | \(k_{\rm cut}\ell\) | Peak sampled radial group speed / \(c\) |
|---|---:|---:|---:|---:|
| Canonical | \(2.59\times10^{-28}\) | 0.308084 | 0.00170462 | 0.721393 |
| Alt | \(2.92\times10^{-28}\) | 0.358679 | 0.00173903 | 0.708662 |

The radial group-speed scan holds the Hessian direction fixed. It does not show a finite domain of dependence. For example, if the existing Gaussian is replaced by the rational spatial filter \(F=(1+(k\ell)^2/24)^{-12}\), the zero-charge squared dispersion is proportional to \(k^2\lambda F^{-2}/[3\lambda F^{-2}+w(2+3\lambda)]\). The denominator has uncancelled complex spatial poles. This gives noncompact propagation kernels for the reduced scalar evolution even though the large-\(k\) phase speed is finite. A strictly causal completion must handle the spatial filter itself. The pole check does not rely on any particular method of discretizing the star.

Run `python3 neon_push/codex_clock_curvature_probe.py` from the repository root with SymPy installed. The script verifies the constraint elimination and the static response symbolically, checks the rational poles, and reconstructs both Gaussian benchmarks.

The next discriminating calculation is the variable-coefficient scalar evolution on the SFR1 Solar sign map, with lapse, shift and the auxiliary filter equations included. A boundary- and resolution-converged growing mode kills this parameter choice even if every frozen benchmark survives. A causal version should also propagate compatible localized initial data and test the domain of dependence of the intrinsic scalar curvature of the physical leaves. SPARC, external-field galaxies, the moving Solar System and FRW scalar perturbations are separate checks. This candidate does not supply the cold-sector placement or resolve the lensing residuals.
