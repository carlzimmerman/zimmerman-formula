# Solar System tests of the July modified-inertia prescription

**The July law fails the planetary radial-force test.** Its small direction-dependent response to the Milky Way gives no comparable Cassini quadrupole conflict. The often-quoted Cassini exclusion in the July preregistration applies to its modified-gravity comparison. The Solar System passes in the later ARA4 table use the August exponential kernel. The July calculation uses a different high-acceleration limit. [July preregistration](../../../real_research/PREREGISTERED_EMPIRICAL_FLEET_2026-07.md) · [July velocity calculation](../../../real_research/reviews/wb_dr4_prereg_framework_curve.py) · [ARA4 assumptions](../../../closure_2026_12_03/ARA4_modified_inertia/RESULT.md)

## The radial anomaly and its measurable size

Extending July's instantaneous per-body rule to the Solar System, the inward anomaly for an isolated test orbit in the Newtonian field of a point Sun is

\[
D(g)=g\bigl(\sqrt{1+a_0/g}-1\bigr)
     =\frac{a_0}{1+\sqrt{1+a_0/g}}.
\]

At the planets this approaches a constant inward acceleration of \(a_0/2\). We integrated the Gauss apsidal equation to first order in the perturbation on a Kepler ellipse, retaining the exact \(D(GM/r^2)\) and the measured eccentricity. A strictly constant inward acceleration \(D\) gives \(\langle\dot\varpi\rangle=-D\sqrt{1-e^2}/(na)\), where \(a\) is the semimajor axis and \(n\) is the Kepler frequency. The computed rates agree with this independent limit within one part per million. A change to the coefficient of the inverse-square force gives zero secular precession in the same integration. [JPL orbital elements](https://ssd.jpl.nasa.gov/planets/approx_pos.html)

| Planet | July canonical, mas/century | Alternate, mas/century | INPOP10a supplementary interval, mas/century |
| --- | ---: | ---: | ---: |
| Mars | −1,257 | −1,518 | −0.19 to +0.11 |
| Saturn | −3,154 | −3,808 | −0.50 to +0.80 |

The canonical Saturn rate is 3,942 times the larger absolute endpoint of its interval. INPOP10a's table gives the range over which post-fit residuals change by less than 5%. It does not supply a Gaussian significance for this model. The comparison isolates the central monopole and uses published ephemeris tolerances. A dedicated full ephemeris fit would also propagate the Sun's response to the planets, external accelerations, photon tracking and nuisance parameters. [Fienga et al., Table 5](https://arxiv.org/pdf/1108.5546#page=7)

## What Cassini actually tested

The radio-link Shapiro measurement gave \(\gamma-1=(2.1\pm2.3)\times10^{-5}\). If photons follow the GR baryonic metric and the Sun sources that metric as in GR, \(\gamma=1\). A different photon metric requires its own calculation of light propagation. The July velocity law alone specifies no photon metric. [Bertotti, Iess and Tortora](https://doi.org/10.1038/nature01997)

Park et al. jointly fitted a Galactic-direction quadrupolar potential and the ephemeris, obtaining \(Q_2=(1.6\pm1.8)\times10^{-27}\,\mathrm{s}^{-2}\). They computed the signature for AQUAL/QUMOND with a field equation sourcing an extra gravitational potential. Bare inertia modification with a GR baryonic metric has no such additional metric potential. Bodies can still respond anisotropically in the external field, so we tested that signature in the July algebraic prescription. [Park et al., Eq. 6 and observational fit](https://arxiv.org/html/2602.17884v1)

At fixed radius let \(g=GM/r^2\), \(E\) be the uniform Newtonian external field obtained by inverting July's observed Galactic field, and \(z\) be the cosine of the angle from that field to the radial outward direction. The radial anomaly is \(D(h)(Ez-g)/h\) with \(h^2=g^2+E^2-2gEz\). Projecting onto \(P_2(z)\) removes every uniform acceleration of the coordinate origin and the spherical monopole. For Park's potential the radial \(P_2\) coefficient is \(2rQ_2/3\). Dividing our coefficient by \(2r/3\) gives a radius-specific proxy. At high acceleration it tends to \(-a_0(E/g)^2/(4r)\), which varies as \(r^3\). The direct 48-digit angular integral gives the following magnitudes.

| Radius | Canonical radial proxy, s⁻² | Alternate radial proxy, s⁻² |
| --- | ---: | ---: |
| Mars | 2.96 × 10⁻³⁷ | 3.22 × 10⁻³⁷ |
| Saturn | 7.25 × 10⁻³⁵ | 7.88 × 10⁻³⁵ |

The actual ephemeris fits one radius-independent tidal tensor. The proxy compares the radial amplitude at the named radii and does not calibrate a full Solar System likelihood. Adding field dynamics, photon couplings or screening can change the result.

## Can the archived frequency filter rescue the same forecast?

The archive considers a single-pole response with real part \(1/[1+(\omega/\omega_c)^2]\). At the upper edge of the canonical lunar-compatible window, \(\omega_c=2.211\times10^{-14}\) rad/s, circular 1.5-solar-mass binaries at 7, 10, 20 and 30 kAU retain respectively 0.28%, 0.82%, 6.17% and 18.17% of the anomalous force at the orbital frequency. Multiplying the undiluted July plateau force excess \(1.1015^2-1\) by those fractions gives illustrative speed ratios **1.0003, 1.0009, 1.0066 and 1.0192**. Using the enhanced orbital frequency would further reduce the response at fixed radius. The later registration withdrew the argument fixing which frequency a binary samples. This test assumes the internal frequency and circular true separations. A velocity distribution for eccentric binaries at projected separations requires an off-circular equation of motion. [Amendments and withdrawal](../../../prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md) · [Planetary window](../../../prep_2026/mi_planetary_falsification/window_joint.out)

The experiment uses two acceleration scales, \(9.36\times10^{-11}\) and \(1.13\times10^{-10}\,\mathrm{m\,s}^{-2}\), and holds the observed external field fixed. Reproduce with `python3 check.py` from this directory. The script checks the constant-acceleration limit, an inverse-square control, radial harmonic normalization, and resolution doubling. The archived output includes SHA-256 hashes of the script and local prescription inputs. [Computation](check.py) · [Output](results.json)
