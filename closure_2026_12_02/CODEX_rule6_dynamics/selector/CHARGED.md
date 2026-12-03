# When positive cold charge must leave the unpolarized branch

An exact expanding FLRW clock and a localized overdensity of ordinary gravitating matter cannot share a connected regular region of identically zero polarization at positive clock charge. This follows from the *smooth covariant equations before crossing*. It gives a reason that spatially varying infall requires a response. The response time, its size, its ability to stop the inflow, and the rank of a later boundary still require an evolution. [Adopted action and equations](../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex) · [Previously derived linear response](../../../closure_2026_11_29/TFD1_third_caustic_dynamics/INITIAL_RESPONSE.md)

## Expansion and charge

Use \(c=1\), \(K=4\pi G\) and the future unit normal \(n_\mu=-\nabla_\mu\tau/Q\). Consider a smooth spacetime tube with \(P=0\) throughout an open time slab. Take finite constant \(\mu_K>0\), and require connected intersections of the tube with each clock leaf over the comparison interval. Positive proper shift-charge density means \(\rho_Q=\mu_K^2(Q-1)/K>0\). For the comparison with FLRW, each such connected intersection must contain a portion of an exact FLRW solution in its comoving clock foliation. Equivalently, matching data with the needed values and derivatives could be justified by a sufficiently regular exterior limit.

The constitutive equation E2 at \(P=0\) gives \(A=-D\ln Q=0\), since the gradient of \(W(K|P|)\) and the stiffness term vanish there. Consequently \(Q=q(\tau)\) on each connected leaf portion. The current E3 reduces to \(\nabla_\mu[(q-1)n^\mu]=0\). With \(n^\mu\partial_\mu\tau=q\) and \(\theta=\nabla_\mu n^\mu\) it gives

\[
 \theta=-\frac{q\,q'}{q-1},\qquad n^\mu\nabla_\mu\theta=q\,\frac{d\theta}{d\tau}.
\]

Both quantities are constant on the connected leaf portion. This step works also at negative nonzero pure charge; \(q=1\) is the degenerate case in the separate [vacuum clock example](RESULT.md). The open time slab matters because terms containing time derivatives of \(P\) need not vanish when \(P\) happens to vanish at one time.

For a transported infinitesimal material volume \(J\) in the normal rest frame, proper time obeys \(ds=d\tau/q\) and \(d\ln J/ds=\theta\). Hence

\[
 \frac{J(\tau)}{J(\tau_i)}
 =\frac{q(\tau_i)-1}{q(\tau)-1}.
\]

When matched to the comoving FLRW portion this ratio equals \([a(\tau)/a(\tau_i)]^3\), where \(a(\tau)\) is the FLRW scale factor expressed in clock time. It stays positive as long as that exterior is regular and its scale factor stays positive. A physical isolated volume caustic cannot develop with a regular exterior under these hypotheses. At a spherical fold of nonzero finite area, vanishing proper radial thickness would make \(J\) vanish. An extremum of areal radius on an otherwise regular spatial slice has a different interpretation. Shell intersections in an imposed kinetic continuation or crossing of trajectories originating on disconnected tubes are outside the argument.

## An overdensity excludes the pure branch before a caustic

Raychaudhuri for this hypersurface-orthogonal, geodesic clock gives, with \(\sigma_{\mu\nu}\) its shear,

\[
 n^\alpha\nabla_\alpha\theta
 =-\theta^2/3-\sigma_{\mu\nu}\sigma^{\mu\nu}-R_{\mu\nu}n^\mu n^\nu .
\]

Define \(e=T^{\rm ordinary}_{\mu\nu}n^\mu n^\nu\) and \(S=h^{\mu\nu}T^{\rm ordinary}_{\mu\nu}\). These include all gravitating non-clock material, with stresses measured in the local clock frame. E4 implies

\[
 R_{\mu\nu}n^\mu n^\nu
 =K(e+S+e_Q+3p_Q)-\Lambda,\quad
 e_Q=\frac{\mu_K^2}{2K}(q^2-1),\quad
 p_Q=\frac{\mu_K^2}{2K}(q-1)^2 .
\]

To see the factor, \(T^\alpha{}_\alpha=-e+S\), so \(2K(T_{nn}+T^\alpha{}_\alpha/2)=K(e+S)\) for the ordinary sector. The pure-clock pressure is isotropic. Its density and pressure are equal at every point of the same connected leaf. Subtract the Raychaudhuri equation on its comoving FLRW portion, where shear vanishes. The equal \(\theta\), \(n\cdot\nabla\theta\), clock stresses and cosmological constant cancel, leaving

\[
 \boxed{\ \sigma_{\mu\nu}\sigma^{\mu\nu}
 +4\pi G\big[(e+S)-(e+S)_{\rm FLRW}\big]=0.\ }
\]

Since the shear norm is nonnegative, any **positive ordinary active-density contrast** contradicts the pure-branch hypotheses. An underdensity can pass this necessary condition only if its deficit equals the shear contribution. In a pressureless matter example with proper density \(\rho_b\) and Lorentz factor \(\Gamma_b\) relative to \(n\), \(e+S=\rho_b(2\Gamma_b^2-1)\). If other matter contributions match their exterior values, a baryon rest-density excess already has the required sign.

## A regular spherical center can replace the FLRW comparison

Retain the smooth, positive-charge pure tube. Suppose a spherical leaf portion extends from a regular center to the point of interest and the total ordinary momentum density measured by the clock normal vanishes throughout that portion. This last condition is imposed on the comparison leaf. The pure clock already has zero normal-frame momentum. The Einstein momentum constraint and \(D_i\theta=0\) then give \(D_j\sigma^j{}_i=0\). In proper radial distance \(\ell\), write the intrinsic metric as \(d\ell^2+r(\ell)^2d\Omega^2\). The mixed shear eigenvalues are \(2s,-s,-s\), with the first in the radial direction. Its radial divergence is

\[
 D_j\sigma^j{}_\ell=2\partial_\ell s+6(\partial_\ell r)s/r
                   =2r^{-3}\partial_\ell(r^3s).
\]

Hence \(r^3s\) is spatially constant; bounded shear at \(r=0\) fixes it to zero. The Raychaudhuri equation now gives the same \(e+S\) everywhere on this leaf portion because \(\theta\), \(n\cdot\nabla\theta\), and the pure-clock stresses are spatially constant. An ordinary active-density gradient on such a slice is incompatible with the smooth positive-charge pure tube, even without an FLRW exterior. The conclusion requires a regular center and zero net matter momentum on the indicated portion. A central point mass, an excised center or matter flux permits additional terms or boundary data.

A polarized solution has additional terms in its shift current and stresses. The pure-branch identity gives no value of \(P\) for that solution. A globally pressureless shell evolution can model the supply of cold material under its chosen forces, but an exact smooth pure clock on an FLRW-connected positive-charge tube cannot sustain the positive ordinary contrast through a finite open interval. A charged solution might polarize or lose regularity before the inferred third radius is defined. [Positive-stock pressureless calculation](../../../reviews/claude_closure_review_2026_11_29/streams/growing_patch/RESULT.md) · [Forced polarization calculation](../../../reviews/claude_closure_review_2026_11_29/streams/polarization_onset/RESULT.md)
