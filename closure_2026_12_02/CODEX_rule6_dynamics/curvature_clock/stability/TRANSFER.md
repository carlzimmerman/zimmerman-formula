# Ordinary-matter and kinetic-charge transfer through turnaround

On a closed patch, a 234 kpc ordinary-matter perturbation with **zero initial total clock-charge contrast** grows by **0.423%** in D0 and **0.142%** in the affine repair over 400 Myr. In the concave repair it falls by **0.925%**. The induced total clock-charge contrasts, per unit initial ordinary contrast, are \(+0.004233,+0.004758,-0.007005\), respectively, without shear compensation. When the two total densities start equally perturbed with growing compression, both increase in all models. The tensor shear term can amplify the total charge transfer even when the fixed-curvature susceptibility is unchanged. These are linear changes on ordinary-matter proper-time slices in a homogeneous turning region. They do not give the mass accreted by an isolated nonlinear galaxy. [Stability and definitions](RESULT.md) · [Complete sampled histories](run/transfer.json)

## Perturbations on the evolving closed patch

Use background proper time and the clock slicing. Give the ordinary dust a velocity potential \(t_b=t+\pi(t)Y\) and a density multiplier, with action \(-\tfrac12\int\sqrt{-g}\rho_b[(\partial t_b)^2+1]\). This implements minimally coupled irrotational pressureless matter. For a scalar harmonic \(Y\) on the unit comoving three-sphere choose \(\langle Y^2\rangle=1\). Write the spatial metric as \(a^2e^{2zY}\gamma_{ij}\), the lapse as \(1+\alpha Y\), and the shift such that minus its spatial divergence equals \(bY\). The instantaneous physical \(k^2=\ell(\ell+2)R/6\), \(\ell\ge2\), and \(\delta R=f zY,\ f=4k^2-2R\). Work at quadratic order in the action, allowing arbitrary spatial wavelength among these harmonics.

The auxiliary clock variation and the ordinary-density variation give

\[
 \delta I=(-Q\alpha-B fz)/A,\qquad \dot\pi=\alpha .
\]

Set \(g_b=K\bar\rho_b=I/(2X),\ P_0=R-2\Lambda+2(IQ-E),\ G=T+2QB/A,\ J=Q^2/A+2k^2\). Symbols \(B,T,S_c,D_b\) are as in the stability note. The background obeys

\[
 I=I_{\rm ta}/a^3,\quad R=R_{\rm ta}/a^2,\quad
 6H^2+R=2\Lambda+2E+4g_b,\quad
 \dot H=RT/6-IQ/2-g_b.
\]

With \(v=\dot z-H\dot\pi\), the momentum constraint gives \(b=-2(v+g_b\pi)/D_b\). After applying these algebraic constraints, the full quadratic scalar action per mode, divided by \(a^3/(4K)\), is

\[
\begin{split}
 -6v^2+\frac{4}{D_b}(v+g_b\pi)^2-36Hz\dot z
 +(12g_b+Gf)z\dot\pi+J\dot\pi^2-2g_b k^2\pi^2\\
 +\left[-27H^2+\tfrac92 P_0+T(2k^2-4R)-S_c f^2\right]z^2 .
\end{split}
\]

For example, the spatial curvature expanded to second order is \(R+fzY+R_{(2)}\) with \(\langle R_{(2)}\rangle=(2R-10k^2)z^2\). The trace kinetic term is \(-2\theta^2/3\) and the shear term is \(T_\sigma\sigma^2\), producing \(D_b\) after spatial integration. The ordinary action contributes \(-4g_b b\pi-2g_bk^2\pi^2\) after \(\dot\pi=\alpha\). The lapse equation still reconstructs the ordinary density,

\[
 4g_b\,\delta_b=12Hv+4Hb+G fz+2J\alpha .
\]

The reported dimensionless contrasts on the **ordinary dust proper-time slices** are \(\Delta_b=\delta_b+3H\pi\), \(\Delta_I=\delta I/I+3H\pi\) for the auxiliary kinetic charge, and

\[
 \Delta_{\cal J}=\frac{\delta I-2k^2\alpha/Q}{I}+3H\pi
\]

for the full normal shift charge, in the adopted E3 current convention. To see the extra term, E2 gives \(P=D\alpha/K\) at linear order, hence \(\Pi=-k^2\alpha/K\). Native E3 then contributes \(\Pi/Q\) to the normal charge, with background \(I/(2K)\). The added geometric operators depend on the clock foliation through \(n\) and its derivatives. After integrating derivatives of \(\delta n_a\) by parts, \(\delta n_a=-h_a{}^b\partial_b\delta\tau/Q\) projects their additional current tangentially. The auxiliary \(IQ\) gives the kinetic normal part. The shear-dependent auxiliary equation has zero linear correction at isotropy. The difference between projecting this current on the ordinary and clock normals enters at second order here since the homogeneous spatial current vanishes. The \(3H\pi\) time-slicing term follows from \(\bar I\propto a^{-3}\). On each sampled solution the code independently reconstructs total charge from the Hamiltonian as \([12Hv+4Hb+Tfz-4g_b\delta_b]/(2QI)\) on the clock slice. [Native current and polarization equations](../../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex)

## A physical check from the initial ordinary acceleration

At turnaround seed \(\delta I=0,\ \pi=0,\ v=b=0\), and give the ordinary matter a small density contrast. Then

\[
 [T-4k^2B/Q]\delta R=4K\delta\rho_b,\qquad \alpha=-B\,\delta R/Q.
\]

An independent first-time-derivative prediction comes from the geodesic Raychaudhuri equation for the ordinary dust. In ADM language the energy of the clock is \(E/(2K)+\Pi\) at this order, with \(\delta\Pi=-k^2\alpha/K\), and its spatial stress trace times \(2K\) is \(3(IQ-E)+2RE_R+4\Delta(NE_R)/N\). The latter follows by variation of the spatial Ricci scalar with spatial metric. The isotropic background shear vanishes and the shear correction has traceless linear stress there. Consequently,

\[
 \frac{\delta(d\theta_b/dt_b)}{-K\,\delta\rho_b}
 =1+\frac{2[3IB+2(R-2k^2) C_R+2k^2(1+2E_R) B/Q]}{T-4k^2B/Q}.
\]

At 234 kpc this gives **−0.711594** (affine), **−0.841712** (concave), and **+1** (D0), canonical. These signs compare the *perturbation* in ordinary Ricci focusing with that of GR for the same seed. The finite-time code reproduces them independently from \(\Delta_b\) after 1 Myr. The homogeneous \(k=0\) limit of the algebraic formula also follows by differentiating the background acceleration and Hamiltonian equations at fixed \(I\). [Checks](check.py)

For a **zero total-charge** seed instead set \(\delta I=2k^2\alpha/Q\). Then \(\delta R=4K\delta\rho_b/T\) and \(\alpha=-QB\delta R/(Q^2+2k^2 A)\). The ordinary Ricci ratio at turnaround is **+0.331211** (affine), **−2.199311** (concave), and **+1** (D0). Both versions with shear give the same instantaneous value and different subsequent evolutions. The finite-time integrator recovers these alternate Ricci signs as well.

## 400 Myr of coupled evolution

Each model turns at \(t=0,\ a=1,\ I_{\rm ta}=149.85I_0\), with its own \(R_{\rm ta}\) fixed by the constraint. The comoving harmonic is chosen nearest to 234 kpc at turnaround, giving 233.997 and 234.003 kpc on the two calibrations. We integrate the growing background forward to turnaround and then contraction through \(+200\) Myr, using time reversal of the homogeneous solution to initialize at \(-200\) Myr. The two scalar Hamilton equations from the displayed quadratic action are integrated on that continuous background. Each counterfactual compares the nearest physical harmonic for its own turning patch.

All values below divide by the small *initial* baryon contrast; 1 denotes its linear response coefficient for an arbitrarily small seed amplitude. The initial ordinary and clock normals coincide.

### Total-charge initial conditions

Set \(\pi=0\) and prescribe the common expansion perturbation \(\vartheta\). Given a desired initial total fractional charge \(c_0\), the two constraints fix

\[
 \delta R=(4g_b\delta_b+2QI c_0-4H\vartheta)/T,\qquad
 \alpha=-Q(AI c_0+B\delta R)/(Q^2+2k^2 A).
\]

The canonical results below give final **(ordinary density, total shift charge, kinetic charge)**. The first column has \(c_0=0,\ \vartheta=0\). The second has \(c_0=\delta_b,\ \vartheta=0\). The third has \(c_0=\delta_b\) and the common initial growing compression defined below.

| Action | Baryon seed, zero total charge | Equal total contrast, at rest | Equal total contrast, initially growing |
|---|---:|---:|---:|
| GR with two pressureless components | (1.004233, 0.004233, 0.004233) | (1.027132, 1.027132, 1.027132) | (1.250799, 1.250799, 1.250799) |
| D0 | (1.004233, 0.004233, 0.004232) | (1.027136, 1.027133, 1.026990) | (1.250803, 1.250800, 1.250626) |
| Affine curvature response | (1.001417, 0.004758, 0.149523) | (1.027121, 1.027146, 1.020858) | (1.250572, 1.250937, 1.210380) |
| Affine with shear compensation | (1.001476, 0.018797, 0.161507) | (1.027460, 1.107262, 1.089248) | (1.256482, 2.000994, 1.850330) |
| Concave curvature response | (0.990746, −0.007005, 0.093631) | (0.952787, 0.947215, 0.720407) | (1.169931, 1.163463, 0.861119) |
| Concave with shear compensation | (0.990934, −0.035563, 0.074966) | (0.954201, 0.732089, 0.579805) | (1.159738, 1.792987, 1.273459) |

For the zero-total 234 kpc seed the **initial** kinetic fractions are +0.14670 (affine) and +0.09768 (concave), exactly offset by polarization in each case. At 117 / 468 kpc the final total responses for the same seed are +0.00478 / +0.00468 (affine), −0.04156 / +0.00183 (concave); the shear-compensated results are +0.06306 / +0.00810 (affine) and −0.35078 / +0.00377 (concave). Thus the concave zero-total result even changes sign across this wavelength bracket. Equal-total growing seeds still employ a specified comparison compression rather than a computed primordial transfer.

### Fixed-kinetic-charge controls

The contrasting perturbations below fix the kinetic part at \(-200\) Myr. In particular \(\delta I=0\) corresponds to an **initial total underdensity** of −0.171526 for the affine denominator and −0.150037 for the concave denominator, per unit baryon density perturbation, on the 234 kpc harmonic. The displayed kinetic contrasts are useful for isolating how polarization responds to the prescribed charge split.

* **Fixed kinetic charge, at rest** has \(\delta I=0\) and zero perturbation of the shared expansion. Metric and lapse are found by both constraints.
* **Equal contrasts, at rest** has \(\delta I/I=\delta_b\) and zero expansion perturbation.
* **Equal contrasts, initially growing** has the same two density contrasts and a common expansion perturbation \(-(\dot D_{\rm GR}/D_{\rm GR})\delta_b\), taken from the growing dust mode of the comparison closed-GR patch at launch. The canonical input logarithmic growth rate is \(0.00181271/{\rm Mpc}\) in \(c=1\) units. This is a specified correlated initial perturbation; its equivalence to a primordial adiabatic mode of the repaired action has not been established.

| Canonical action | Fixed kinetic charge, at rest \((\Delta_b,\Delta_I)\) | Equal kinetic contrasts, at rest \((\Delta_b,\Delta_I)\) | Equal kinetic contrasts, initially growing \((\Delta_b,\Delta_I)\) |
|---|---:|---:|---:|
| GR with two pressureless components | (1.004233, 0.004233) | (1.027132, 1.027132) | (1.250799, 1.250799) |
| D0 | (1.004233, 0.004232) | (1.027139, 1.027132) | (1.250806, 1.250768) |
| Affine curvature response | (0.997008, 0.000067) | (1.027062, 1.018862) | (1.249499, 1.174009) |
| Affine with shear compensation | (0.997020, 0.002376) | (1.027400, 1.087123) | (1.255398, 1.811605) |
| Concave curvature response | (0.996442, −0.000409) | (0.938135, 0.962342) | (1.156589, 1.081426) |
| Concave with shear compensation | (0.996446, −0.000779) | (0.940023, 0.774673) | (1.146827, 1.450906) |

For the alternate calibration the initially growing concave results are (1.156610, 1.081425) without compensation and (1.146864, 1.450805) with it. The D0 result is (1.250750, 1.250711). A canonical fixed-kinetic-charge affine seed at 117 / 468 kpc gives final \(\Delta_I=-0.000138/+0.000722\) without shear compensation. With it those values are \(+0.007372/+0.001688\). This serves as a scale test of the response near 234 kpc.

The background constraint residual is below \(1.5\times10^{-14}\) relative to \(R\). A 100-fold tighter tolerance reproduces all five alternate 234-kpc fixed-kinetic-charge variants within \(2\times10^{-7}\) absolute in the baryon contrast. An independent two-geodesic-fluid growth equation gives the GR comparison, and the D0 baryon response agrees with it to \(1.1\times10^{-5}\) in the canonical examples. The theory changes the evolution of ordinary matter, but the growing input still **increases** the kinetic contrast even on the concave branch. These scalar harmonics on an entire closed homogeneous region do not compute an exterior matching condition, a physical halo aperture, the galaxy's capture fraction, or post-collapse retention.

Replay from the repository root with

    python3 -B closure_2026_12_02/CODEX_rule6_dynamics/curvature_clock/stability/check.py
    python3 -B closure_2026_12_02/CODEX_rule6_dynamics/curvature_clock/stability/transfer.py

[Full mode integrator](transfer.py) · [Curvature coefficients and local checks](run/results.json) · [Per-mode histories, controls and source hashes](run/transfer.json)
