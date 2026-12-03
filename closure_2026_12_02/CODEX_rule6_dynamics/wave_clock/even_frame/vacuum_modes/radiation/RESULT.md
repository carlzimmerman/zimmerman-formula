# Moving matter emits the slow curvature mode

**Minimal coupling gives a nonzero one-wave Cherenkov source in the regulated galaxy cell.** A relativistic particle excites the scalar curvature polarization for either symmetry axis. Away from those axes the two in-plane modes share the emitted energy. The independent transverse vector outside the acceleration–wavevector plane has zero linear metric overlap. For a \(10^{20}\) eV particle crossing a 100 pc homogeneous region at \(g=a_0\), the calculated fractional loss in the band \(1/k=1\)–10 AU is \(1.81\times10^{-55}\). That band provides no observational exclusion of the vacuum repair. [Numerical calculation](check.py) · [Results](results.json)

## On-shell metric seen by the particle

Use the [parent quadratic action](../RESULT.md), with \(\Psi=0\), a stationary background, and zero projected divergence of the polarization. All fields below are perturbations at a point. Frequencies and wavevectors use \(c_{\rm light}=1\) until the final estimate. Take the Fourier phase \(e^{i(kz-\omega t)}\), \(s=\omega/k>0\), and set \(c=C_{kk}\), \(m=C_{k v}\) for the tilt \(v\) in the plane containing \(k\) and the background acceleration. The curvature, lapse and longitudinal shift are \(\zeta,n,\partial_k\sigma\). The two vacuum constraints give
\[
 n=-2\zeta/c+(m/c)s v,\qquad
 \partial_k\sigma=-L_0s\zeta,\qquad L_0=3+2/c_2 .
\]
The transverse metric shift of a freely propagating mode vanishes at \(c_{13}=0\). Tensor polarizations and minimally coupled Cartesian waves supply no additional subluminal linear poles here. For the field of a conserved source the constraints also have instantaneous terms. Such terms have no outgoing-wave pole. It is therefore sufficient to contract the source with the homogeneous mode to obtain each radiation residue.

Write \(T^{00}=\mathcal E\) for the spatial Fourier coefficient of a point particle, \(T^{ii}=\beta^2\mathcal E\) summed over \(i\), with \(\beta=|\boldsymbol V|\). Conservation on the Cherenkov cone gives \(T^{0k}=sT^{00}\). Minimal coupling yields
\[
 \tfrac12h_{\mu\nu}T^{\mu\nu}=-nT^{00}
 +\partial_k\sigma\,T^{0k}+\zeta T^{ii}
 =\mathcal E\big[(\beta^2+2/c-L_0s^2)\zeta-(m/c)s v\big].
\]
The curvature equation for a free mode is
\((As^2-D)\zeta+2(m/c)s v=0\), where \(A=2L_0=6+4/c_2,\ D=4/c-2\). Substitution cancels both the lapse anisotropy and the apparently large shift contribution. The result is
\[
                 \tfrac12h_{\mu\nu}T^{\mu\nu}=\mathcal E(1+\beta^2)\zeta .
\]
For a general conserved source the same expression is \((T^{00}+\sum_iT^{ii})\zeta\). Thus the source has no zero at relativistic speed. A pure tilt with \(\zeta=0\) has zero overlap. On symmetry axes the in-plane vector is such a tilt. At generic oblique angle \(m\ne0\), both in-plane eigenvectors carry curvature. The constant-background Einstein–æther result that vector emission is proportional to \(c_{13}^2\) is an independent comparison for the pure vector sector. [Elliott, Moore and Stoica, section 4](https://arxiv.org/abs/hep-ph/0505211)

## Canonical normalization and emission rate

Let \(E_v=C_\perp C_\parallel/c\), and \(z_-<z_+\) be the two squared phase speeds. The curvature entry in the inverse reduced quadratic form is
\[
 \sum_{j=\pm}\frac{Z_j}{(\omega+i0)^2-z_jk^2},
 \qquad
 Z_j=\frac{z_j-c_1/E_v}{A(z_j-z_{\rm other})},\qquad
 Z_++Z_-=\frac1A .
\]
The characteristic polynomial at \(z=c_1/E_v\) is nonpositive. This places the bare vector root between the mixed roots, giving both \(Z_j\ge0\). Here \(1/A=2.5000000125\times10^{-9}\). The physical retarded response has another factor \(8\pi G_b\), because the quadratic curvature action has prefactor \(1/(16\pi G_b)\) and was written without a factor \(1/2\).

Put \(\mu=\hat k\cdot\hat V\), and let \(s_j(\hat k)=\sqrt{z_j(\hat k)}\). The retarded power formula contains \(\pi\omega[\delta(\omega-s_jk)-\delta(\omega+s_jk)]/(2s_jk)\). At \(\omega=\boldsymbol k\cdot\boldsymbol V\), integrating both signs over the sphere gives one positive-frequency angular integral for the time-averaged power. Dividing by the speed gives the fractional energy lost per path length. Integrated over a uniform segment of length \(L\), for a fixed wavenumber band,
\[
 \frac{\Delta\mathcal E}{\mathcal E}
 =\frac{G_b\mathcal E L}{c_{\rm light}^4}
 \frac{(1+\beta^2)^2}{A\beta^2}
 (k_{\max}^2-k_{\min}^2)\,\mathcal B,\qquad
 \mathcal B=\frac{\beta}{2\pi}\int d\Omega
 \sum_j A Z_j\,\delta\!\left(\beta\mu-s_j(\hat k)\right).
\]
Each delta accounts for the angular Jacobian of its anisotropic phase cone. For an isotropic speed below \(\beta\), \(\mathcal B=1\). The formula describes emission along the interior of a nearly straight track in the steady-state limit. Radiation from acceleration at the endpoints is outside this calculation.

At \(g=a_0\), the null-particle limit \(\beta=1\) gives the following contributions to \(\mathcal B\).

| Angle between particle velocity and galactic acceleration | Slower in-plane pole | Faster in-plane pole | Total |
|---|---:|---:|---:|
| Parallel | 1.0000000011 | \(8.89\times10^{-9}\) | 1.0000000100 |
| \(45^\circ\) | 0.869979 | 0.130021 | 1.0000000025 |
| Perpendicular | 0.629329 | 0.370671 | 0.9999999950 |

The particle direction and wavevector direction differ. Even for a trajectory parallel to the external field, the emitted wavevectors satisfy \(\mu=s_j/\beta\) and are slightly oblique. This explains the small but nonzero fast-branch fraction in that row. Independent metric eigenvectors reproduce the contracted source within \(1.4\times10^{-19}\) in the chosen normalization. Doubling azimuthal quadrature from 64 to 128 nodes, and replacing the delta-function Jacobian by direct integration over a narrow angular interval, each change the individual branch factors by less than \(10^{-9}\).

## Which wavelengths can test this result?

For the illustrative 100 pc segment take \(G_m\mathcal E/c_{\rm light}^4=1.324\times10^{-43}\) m and use \(G_b=(1-H/2)G_m\). In the 1–10 AU reduced-wavelength band, the slowest mode accumulates at least 145 radians of phase during transit, or 23 cycles. A rectilinear track and an effectively uniform medium over the formation length are inputs. This is the loss predicted in a resolved band of the local classical model, conditional on its applicability there. Finite-track corrections and realistic Galactic trajectories are not included. No cutoff at particle momentum or at the Planck scale enters the number.

The quadratic wavenumber dependence also locates the missing physics. Extending the *same* dispersion and coupling over the same path would require \(1/k_{\max}\simeq6.39\times10^{-17}\) m for unit fractional loss. The particle’s own diagnostic MOND radius, \(\sqrt{G_m\mathcal E/(c_{\rm light}^2 a_0)}=1.13\times10^{-8}\) m, is about \(1.8\times10^8\) times larger. The assumed homogeneous linear medium cannot justify using the formal unit-loss scale. Equating \(1/k_{\max}\) with that radius would give \(3.21\times10^{-17}\) as a dimensional comparison; the cutoff itself has not been derived for this action. Milgrom proposed this radius as a suppression scale for high-acceleration GR-compatible theories. The actual suppression depends on the source’s nonlinear field and radiation matching. [Milgrom, Phys. Rev. Lett. 106, 111101](https://doi.org/10.1103/PhysRevLett.106.111101)

The slow scalar genuinely radiates. Its small curvature residue and the finite macroscopic bandwidth make the computed loss negligible. An absolute upper bound on total loss would require the high-wavenumber dispersion and source form factor, including the dynamical screening in a nonzero-divergence cell. The calculation also leaves multiple-wave emission and strong-field sources open.
