# Adiabatic charge and baryon seeds for radial infall

Conditioning the canonical linear baryon field on a spherical collapse barrier for \(10^{10.45}M_\odot\) in baryons gives enclosed **baryon contrast 0.18916 and conserved cold-charge contrast 0.19689 at \(z=10\)** for a barrier today. An earlier barrier at \(z=1\) gives 0.31258 and 0.32534. The cold fluctuation and its radial peculiar velocity follow from the same primordial curvature perturbation as the baryons. No turnaround supply, halo width or target cold stock enters the conditioning. Twenty launch profiles, including environmental variants, reproduced byte for byte. [Profiles](profiles) · [Conditioned moments](results.json) · [Cold infall test using these launches](../cosmic_fold/RESULT.md)

## Normalization and the conditional ensemble

Use the archived canonical and alternate F1A cosmologies separately, the matched \(3\times10^{-19}\) eV orientation-even adiabatic branch, massless ordinary neutrinos with \(N_{\rm ur}=3.046\), and Newtonian-gauge scalar transfer functions. The fitted \(\omega_c\) normalizes conserved rest charge. The background CLASS energy density includes \(E_D(I_0)/I_0\). The wave and dust runs use the helium abundances from their respective nuclear calculations. For example the canonical pair uses 0.247863 and 0.246824. The linear gravity calculation includes the independent frame and polarization, with the finite-mass pressure from the slowly varying radial susceptibility. This approximation omits an independently excited radial mode and extrapolates the adiabatic background through the early matching region. [Background and Einstein closure](../even_frame/einstein/spectra/RESULT.md) · [D0 parameters](../growth/results.json) · [Nuclear histories](../cosmology/nuclei/results.json) · [CLASS method](https://arxiv.org/abs/1104.2932)

At each \(k\), the diagnostic species columns record the Newtonian energy contrast converted to proper Noether contrast \(\delta_J=\delta_E/(1+w)-x_P\) and its velocity divergence \(\theta_J=\theta_E-d\,\theta_{\rm rel}\). Here \(x_P\) is the polarization divergence divided by dark enthalpy and \(d=10^{-4}\alpha\) in the reduced system. These replacements affect the stored output alone. The independently computed total-matter power uses the original Einstein source. Before conditioning, transform each species' conserved density to baryon-comoving slicing by adding \(3\mathcal H\theta_b/k^2\). The velocity columns retain the physical peculiar velocity of the Newtonian-gauge launch. This linear choice is explicit when the profiles are mapped to a nonlinear shell calculation. The largest change in the canonical primary baryon seed when omitting its density gauge correction is \(2.85\times10^{-6}\) in absolute contrast. [Diagnostic code](transfer.py) · [Covariant stress and current derivation](../even_frame/einstein/RESULT.md)

Define \(W(x)=3j_1(x)/x\), \(R_b=[3fB_*/(4\pi\bar\rho_{b0})]^{1/3}\), \(B_*=10^{10.45}M_\odot\), and \(f=1\) or 3. The benchmark would require eventual compact conversion fractions 1 or 1/3 respectively. The conditioning variable is the enclosed **linear baryon** contrast at \(z_c\) with transfer \(B=T_b(k,z_c)W(kR_b)\), set to \(\delta_*=3(12\pi)^{2/3}/20=1.6864702\). With \(\langle fg\rangle=\int d\ln k\,A_s(k/0.05\,{\rm Mpc}^{-1})^{n_s-1} f(k)g(k)\), a species transfer \(T_i\) gives
\[
 \overline{\Delta}_i(q,z_i)=\delta_*\frac{\langle W(kq)T_i(k,z_i) B\rangle}{\langle B^2\rangle},\qquad
 {\rm Var}(X\mid B)=\langle X^2\rangle-\frac{\langle XB\rangle^2}{\langle B^2\rangle}.
\]
The spherical divergence theorem gives the outward physical peculiar velocity \(v_r=cq\,\overline\theta/3\) for a comoving radius \(q\) in Mpc and a CLASS conformal divergence in inverse Mpc. Each CSV tabulates \(q\) in comoving kpc, two enclosed contrasts and the two proper peculiar velocities in km/s for 321 radii from 0.05 kpc to 20 Mpc. Their center limits have finite densities and vanishing radial velocity. [Seed construction](condition.py) · [Primary transfer arrays](transfers.npz)

| Footing | Reservoir | \(z_c\) | \(R_b\), Mpc | \(\sigma_B\) | \(\delta_*/\sigma_B\) | \(\overline\Delta_b(R_b,10)\) | \(\overline\Delta_J(R_b,10)\) | \(\sigma_{J\mid B}\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Canonical | \(B_*\) | 0 | 1.02737 | 2.92562 | .57645 | .189160 | .196885 | .0002202 |
| Canonical | \(3B_*\) | 0 | 1.48172 | 2.53535 | .66518 | .189146 | .196873 | .0001931 |
| Canonical | \(B_*\) | 1 | 1.02737 | 1.77046 | .95256 | .312579 | .325345 | .0002320 |
| Canonical | \(3B_*\) | 1 | 1.48172 | 1.53420 | 1.09925 | .312574 | .325344 | .0002314 |
| Alternate | \(B_*\) | 0 | 1.02768 | 2.93356 | .57489 | .189172 | .196898 | .0002210 |
| Alternate | \(3B_*\) | 0 | 1.48217 | 2.54222 | .66339 | .189158 | .196886 | .0001937 |
| Alternate | \(B_*\) | 1 | 1.02768 | 1.77534 | .94994 | .312586 | .325353 | .0002321 |
| Alternate | \(3B_*\) | 1 | 1.48217 | 1.53842 | 1.09624 | .312582 | .325352 | .0002320 |

The small conditional scatter applies to charge **inside that same top hat** under the chosen adiabatic Gaussian covariance. The radial environment has substantially more freedom. For canonical \(f=1,z_c=0\), the conditional mean baryon contrast inside \(2R_b\) at \(z_c\) is 1.1281 with conditional RMS 1.0222. Shifting that independent residual by one standard deviation gives 0.10594 or 2.15030 there while preserving the inner conditioning variable. At the smallest tabulated radius the corresponding launch charge contrasts are .33562 and .13814, against .23688 for the conditional mean. These are deterministic profiles along one environmental direction. Their frequencies in a halo population, and conversion of their baryons into compact galaxies, have not been inferred.

## Matter power and the failed intermediate-redshift equality

For one adiabatic primordial mode, physical linear matter power is
\[
 P_m(k,z)=\frac{2\pi^2}{k^3}\mathcal P_{\cal R}(k)\,|T_m(k,z)|^2.
\]
The tables supply \(k=h k_{\rm printed}\) in inverse Mpc and independent Fourier power \(P_{\rm printed}/h^3\) in Mpc³. The total matter transfer uses CLASS's comoving matter source. Using the printed power as Mpc³ would give a canonical multiplicative discrepancy of 3.26489. The output units, gauge and species identity matter independently of the transfer's sign.

The initial attempt imposed a pointwise \(10^{-8}\) relative equality at every output redshift. At \(z=0\), a stored source epoch, the normalizations agree across all modes within \(2.3\times10^{-12}\). Between stored epochs CLASS splines the signed density transfer and the log of the power separately. Squaring the first interpolant does not commute with interpolating the second. On the refined ordinary time grid the largest discrepancy is **43.17%** for the canonical wave at \(z=1,k=115.00\,{\rm Mpc}^{-1}\); below 3 per Mpc it is below \(5.8\times10^{-5}\). The large single-mode error cannot be used as a uniform bound on a conditioned top-hat integral. [CLASS transfer interpolation](../../../../real_research/handoff_resolution_2026_09_27/turnaround/mirror/real_research/cross_thread_review_2026_09_26/classy/source/perturbations.c) · [CLASS Fourier interpolation](../../../../real_research/handoff_resolution_2026_09_27/turnaround/mirror/real_research/cross_thread_review_2026_09_26/classy/source/fourier.c)

A separate private build moves the nearest interior source-time nodes to precisely \(z=1,10\), preserves the order and the number of time nodes, and leaves \(z=0\) at the endpoint. With the same initial conditions and differential equations, all **2,886 comparisons** (481 wavenumbers, three epochs, wave and native dust) now agree to **\(2.10\times10^{-12}\)** through \(k=115.00\,{\rm Mpc}^{-1}\). This identifies the interpolation failure directly. It checks that the two output paths use the same primordial and unit normalization. They share the perturbation integrator. [Refined ordinary-grid errors](refined_transfers.power.json) · [Exact-time normalization](exact_transfers.power.json) · [Exact-time transfers](exact_transfers.npz)

At \(z=0\), the first half-power point of the canonical total matter spectrum relative to its native dust counterpart is **\(k=8.0061\,{\rm Mpc}^{-1}\)**. The alternate value also rounds to 8.0061. The associated half-wavelength mass \((4\pi/3)\bar\rho_{m0}(\pi/k)^3\) is \(1.007\times10^{10}M_\odot\) canonically. The canonical ratios at 1, 3, 10 and 30 per Mpc are .9902, .9117, .3262 and .00249. The shape changes with epoch: the exact-time canonical first half-power point moves to 67.1909 per Mpc at \(z=1\), with no crossing on the computed grid at \(z=10\). Present canonical \(\sigma_8=0.8405629\) for the wave and 0.8405615 for dust. These are **linear total-matter** predictions of this fixed-parameter completion. Nonlinear halo abundances and lensing or Lyman-forest likelihoods would require additional modeling. The high-\(k\) suppression at \(z=0\) persists when the finite-mass susceptibility is removed. Its existence does not identify a finite particle mass. [Power and control results](checks.json)

## Robustness of the actual launch profiles

The primary wave/dust tables on each footing request 85 per Mpc and 36 sampling points per decade for the power grid. The canonical refinement requests 113 and 66; CLASS's realized endpoints are about 88 and 115 per Mpc. A separate early run begins the smooth finite-mass pressure term at \(a=10a_*\), with radiation-era \(H(a_*)=mq_s\), or \(z_{\rm switch}=14{,}751{,}394\), versus the nominal 3,400. Both switches ramp in over a factor of two in scale factor. Both assume the adiabatic D0 branch before the switch. The infinite-mass circular control removes only the finite-mass susceptibility and retains the matched helium input. Replacing the reported charge output with energy leaves the total-matter transfer identical at the sampled wavenumbers. [Refined control arrays](refined_transfers.npz) · [Early-switch arrays](early_transfers.npz)

| Canonical primary \(B_*,z_c=0\) check | \(\sigma_B\) | \(\overline\Delta_b(R_b,10)\) | \(\overline\Delta_J(R_b,10)\) |
|---|---:|---:|---:|
| Original | 2.92561619 | .189159631 | .196885172 |
| Refined \(k\) grid and range | 2.92561428 | .189159631 | .196885178 |
| Earlier finite-mass switch, refined grid | 2.92561567 | .189159647 | .196885181 |
| Infinite-mass control, refined grid | 2.92561396 | .189159627 | .196885178 |
| Exact source epochs, refined grid | 2.92561428 | .189161758 | .196887310 |
| Cut baseline integral at 40 per Mpc | 2.92561502 | .189159614 | .196885153 |

Across the four canonical mean profiles and two environmental profiles, normalize each column difference by that column's own peak absolute value over all 321 radii. The largest change is \(3.21\times10^{-5}\) for wave-number refinement, \(3.18\times10^{-5}\) for the earlier switch, and \(4.29\times10^{-5}\) for exact source epochs. These are peak-normalized changes, so a near-zero local velocity may have a larger pointwise fractional difference. The early-switch change in total matter transfer can reach \(5.34\times10^{-4}\) of the same-mode dust amplitude across 0.03–40 per Mpc at \(z=10\). The tighter conditioning stability concerns the supplied launch integrals. [Audit and finite ranges](audit.py) · [All comparisons](checks.json)

## Reproduction

From the repository root, the following commands build CLASS into temporary storage and leave regenerated products there. They require a C/C++ toolchain, make, patch, Python, NumPy and SciPy. The primary transfer archive SHA-256 is `5973a71977919b95e030f35621789ce9e5d73eb52150aba57f7a87887a84ab4c`. In the independent replay the archive, primary moments JSON and all 20 CSV files matched the supplied files byte for byte.

```sh
S=closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/initial_spectrum
T=$(mktemp -d)
python3 -B "$S/transfer.py" "$T/primary" --out "$T/transfers.npz"
B="$T/primary/build/class"
python3 -B "$S/condition.py" "$T/transfers.npz" "$T/results.json" --profiles "$T/profiles"
python3 -B "$S/transfer.py" "$T/fine" --built "$B" --feet canonical --configs wave,circular,energy --kmax 113 --sampling 66 --out "$T/refined_transfers.npz"
python3 -B "$S/transfer.py" "$T/early" --built "$B" --feet canonical --configs early,dust --kmax 113 --sampling 66 --out "$T/early_transfers.npz"
python3 -B "$S/transfer.py" "$T/exact" --built "$B" --feet canonical --configs wave,dust --kmax 113 --sampling 66 --exact-times --out "$T/exact_transfers.npz"
python3 -B "$S/audit.py" "$T/transfers.npz" "$T/refined_transfers.npz" "$T/early_transfers.npz" --exact "$T/exact_transfers.npz" --out "$T/checks.json"
```

The fitted primordial spectrum, single spherical constraint and epoch assumptions are part of the experiment. Conservation of mean dark charge fixes the available mass per comoving volume. It does not select the conditioned environment, turn-around time, material fold or final galaxy. [Computation contract](CONTRACT.md)

For the shorter deterministic replay from the four published transfer archives, run `python3 -B "$S/verify.py"`. It regenerated both JSON results and all twenty launch profiles in temporary storage, checked them byte for byte and recorded the input and output hashes. [Replay script](verify.py) · [Validated execution record](manifest.json)
