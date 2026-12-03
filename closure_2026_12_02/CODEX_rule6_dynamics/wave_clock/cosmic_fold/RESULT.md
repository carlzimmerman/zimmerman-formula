# Cosmological cold charge at the third baryon caustic

A perturbation normalized by the cosmic mean charge can exceed the compact Rule 6 stock at a dynamically measured third baryon fold. For the canonical \(10^{10.45}M_\odot\) comparison, a baryon perturbation conditioned to collapse at \(z_c=1\) supplies **1.14 times** the local compact-law requirement at \(z=0\). The fold then lies at **402 kpc**, versus the archived **74.55 kpc**, and contains \(3.63\times10^{11}M_\odot\) of ordinary baryons. The same mass constraint at \(z_c=0\) gives **0.308 times** the required cold stock at **112 kpc**. These are Newtonian collisionless continuations of cosmologically initialized matter. The dynamically evolved orientation-even field, polarization and energy exchange remain open. [Initial transfer and conditioning](../initial_spectrum/CONTRACT.md) · [All conditioned trajectories](class_results.json) · [Numerical and environmental checks](class_checks_result.json)

## How the material is evolved

The flat background uses the native KD1 \(h,\omega_b,\omega_d\), homogeneous matter and \(\Lambda\), starting at \(z_i=10\). For the canonical run the present cold density is \(33.5653\,M_\odot\,{\rm kpc}^{-3}\). A species with mean \(\bar\rho_0\) carries \(dm=4\pi\bar\rho_0 q^2dq\) on comoving Lagrangian labels \(q\). Both species gravitate. Independent CLASS linear density and proper peculiar velocity profiles set \(x(q)=q(1-\bar\delta_i(q)/3)\), \(p(q)=a_i v_{\rm pec}(q)\) for each species. The assumed Lagrangian baryon reservoir is \(B_*=10^{10.45}M_\odot\) or \(3B_*\). The source is a conditional spherical mean, with a linear barrier on the **baryons** at \(z_c=0\) or 1. Neither halo width nor available cold stock is fitted. The CLASS runs contain only the two moving sheets. No extra compact baryon mass is supplied. \(B_*\) sets the compact mass assumed in the comparison law. This makes the two baryon-to-compact efficiencies explicit. [Cosmological inputs](../../../../closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json) · [Conditioning calculation](../initial_spectrum/condition.py)

With signed comoving radius \(x\), physical \(r=a|x|\), and \(p=a^2\dot x\), the equations are \(\dot x=p/a^2\) and \(\dot p=a\,g_{\rm pec}\). In the signed radial direction,
\[
 g_{\rm pec}=-G\,\mathrm{sgn}(x)\,r\left[
 {C(<r)+B_d(<r)-\tfrac{4\pi}{3}(\bar\rho_{c0}+\bar\rho_{b0})(r/a)^3
 \over (r^2+\epsilon^2)^{3/2}}
 +{M_*(t)\over(r^2+(1\,{\rm kpc})^2)^{3/2}}\right].
\]
\(M_*=0\) for the CLASS rows. The CSD1 comparison optionally grows the original compact Plummer source over one Gyr. Material passes freely through the center and after crossings sources gravity at its current Eulerian radius. There is no force term conditioned on fold order, polarization pole, conserved enclosed gravity by initial label, or fixed reflecting wall. The code deposits exact cubic label mass between affine sheet positions onto a radial mesh and uses a second-order kick–drift–kick update. A separate preimage calculation measures aperture stock directly. The physical gravity mesh is finer inside 512 kpc and eight times coarser outside. The default run uses 3,200 label intervals inside \(8X_M\), \(X_M=[3B_*/(4\pi\bar\rho_{c0})]^{1/3}\); coarser exterior material extends to \(32X_M\), about 18.7 comoving Mpc. The numerical central force length \(\epsilon\) has no interpretation as a particle or wave scale. [Solver](evolve.cpp) · [Launch, force and aperture conventions](run.py)

Scan toward the center. The **third fold** is the outermost transition from five to seven baryon streams. For each reported rank the code independently counts the intersections of both \(x_b(q)=\pm r/a\) on either side. XJ1 instead used the largest present radius of a shell with at least three center passages, in a different force model. Even on the same new sheet these observables differ: in the canonical default \(B_*,z_c=0\) run, the geometric third fold lies at 111.85 kpc, the three-passage envelope at 37.49 kpc and the particle at the third geometric fold has passed the center once. The output stores both diagnostics as well as the contemporaneous and present-day archived apertures. [Archived passage radius](../../../../closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells/xj1_shells_canonical_M10.45.json)

## Moving and fixed apertures today

For any baryon mass \(b\), let \(C_L(b,r)=\sqrt{b^2/4+a_0br^2/G}-b/2\). In the table, \(D=C/C_L(B_*,r)\), and \(g/g_L=[B(<r)+C(<r)]/[B(<r)+C_L(B(<r),r)]\) at the measured fold. The latter uses the actual total enclosed baryons and is the Newtonian spherical mass-force diagnostic. A circular equilibrium and exact form-B slip or pressure have not been assumed. The compact target at 74.55 kpc is \(3.1055\times10^{11}M_\odot\). The absolute inventories and the homogeneous-mean-subtracted ratios are both recorded.

| Footing | Baryon reservoir | Barrier \(z_c\) | \(R_3\), kpc | \(C(R_3)\), \(10^{10}M_\odot\) | \(B(R_3)\), \(10^{10}M_\odot\) | \(D(R_3)\) | \(D(R_{\rm arch,0})\) | \(g/g_L(R_3)\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Canonical | \(B_*\) | 0 | 111.85 | 14.58 | 2.67 | .308 | .319 | .354 |
| Canonical | \(3B_*\) | 0 | 192.43 | 47.36 | 8.67 | .575 | .639 | .371 |
| Canonical | \(B_*\) | 1 | 402.40 | 198.03 | 36.31 | 1.140 | 1.461 | .362 |
| Canonical | \(3B_*\) | 1 | 540.00 | 497.31 | 91.25 | 2.130 | 3.384 | .426 |
| Alternate | \(B_*\) | 0 | 112.20 | 14.63 | 2.68 | .280 | .288 | .322 |
| Alternate | \(3B_*\) | 0 | 191.84 | 47.34 | 8.67 | .524 | .578 | .339 |
| Alternate | \(B_*\) | 1 | 396.63 | 197.13 | 36.16 | 1.047 | 1.272 | .334 |
| Alternate | \(3B_*\) | 1 | 631.95 | 522.88 | 95.86 | 1.738 | 3.002 | .342 |

The early-formation rows demonstrate positive supply. The large ordinary masses and large edge radii change their interpretation as models of the comparison galaxy. In the four baseline canonical cases replacing the initial wave transfer by the dust transfer gives moving \(D=.308,.576,1.197,2.071\) in the same order. Both transfer cases use the same collisionless nonlinear equations. The difference measures propagation of the initial linear profiles. [Case definitions](class_cases.json) · [Fitted spectra and launch profiles](../initial_spectrum/results.json)

## First sampled appearance

The following four canonical runs locate the first five-to-seven count to a 2.5 Myr output bracket. The age quoted is its upper endpoint. A fold can be born at zero radius. The mesh cannot resolve its exact formation instant or the enclosed-charge limit there. Even the formal first sampled charge at a sub-resolution radius can exceed the compact law because that comparison vanishes quadratically with radius. The final column reports the ratio at the first sampled fold exceeding twice the 2 kpc self-force length.

| Reservoir, \(z_c\) | First age, Gyr | \(z\) | \(R_3\), kpc | \(C\), \(10^9M_\odot\) | \(B\), \(10^9M_\odot\) | Formal \(D\) | First \(D\) with \(R_3>4\) kpc |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(B_*,0\) | 10.7825 | .24617 | 1.469 | 1.608 | .292 | 1.164 | .395 |
| \(3B_*,0\) | 10.4575 | .27865 | 1.536 | 2.903 | .527 | 1.929 | .488 |
| \(B_*,1\) | 5.1200 | 1.19773 | .032 | .373 | .083 | 537.35 | .798 |
| \(3B_*,1\) | 4.8850 | 1.27195 | .145 | .278 | .050 | 19.80 | 1.265 |

## Seed and resolution sensitivity

The CSD1 compact-source-only run with homogeneous expanding cold and diffuse baryon sheets gives \(R_3=164.7\) kpc, \(D(R_3)=.0508\), \(D(74.55)=.0592\). Doubling the inner labels and halving both time step and mesh width gives 166.9 kpc, .0510 and .0585. Adding the archival \(\bar\delta=\min(11.3B_*/M_q,0.3)\) and its CSD1 peculiar velocity to both species gives 2,209 kpc, .397 and 2.113. The amplitude 11.3 was previously **tuned to turnaround mass** with its own law switched off. The capped central overdensity can undergo a nearly synchronous collapse and eject material very far out. The geometric rank ranges from 2,209 to 3,007 kpc when varying resolution independently, whereas the fixed-aperture cold ratio remains 2.11–2.33. Starting the diffuse baryons on pure Hubble flow gives 1,426 kpc and .359 at the third fold. Evolving from \(z_i=20\) with the same seed amplitude scaled back by linear growing-mode growth gives 2,195 kpc and .400. With the compact source removed, the capped seed can give a geometric third fold even before any label completes three passages. [CSD1 pre-existing turnaround calibration](../../../../closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_tune.json) · [CSD1 growth, ramp and wall conventions](../../../../closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py) · [Live material comparisons](results.json)

For the primary canonical \(B_*,z_c=0\) CLASS launch, joint label/mesh/step refinement at fixed 2 kpc central force length gives \(R_3=113.37\) kpc, \(D(R_3)=.303\), \(D(74.55)=.311\). Reducing the central length to 1 kpc, and refining further to 9,600 labels, 0.25 kpc mesh and 0.25 Myr steps, gives 135.56–151.42 kpc, .278–.259 and .302–.312. The deficit survives these changes. The geometric radius has no established zero-softening limit. Replacing the linear displacement by \(q/(1+\bar\delta)^{1/3}\) while holding the supplied linear peculiar velocity gives 39.51 kpc, .266 and .198. The two displacements agree to first order, so nonlinear launch assumptions matter. For the earlier barrier \(B_*,z_c=1\), the two higher-resolution moving ratios are 1.110 and 1.125, with fixed ratios 1.376 and 1.404. For \(3B_*,z_c=1\), the corresponding values are 1.781 and 1.870 moving and 3.456 and 3.742 fixed. These finite comparisons support the supply distinction while leaving substantial uncertainty in the radii.

Holding the same \(B_*,z_c=0\) barrier, the independent baryon environment at twice its conditioning radius was shifted by plus or minus one conditional standard deviation. At \(z=0\), the canonical minus/mean/plus runs give moving radii 237/112/4,812 kpc, \(D=.167/.308/2.578\), and fixed ratios .223/.319/4.727. The respective actual moving baryon masses are \(3.14\times10^{10},2.67\times10^{10},9.93\times10^{12}M_\odot\), with \(g/g_L=.183/.354/.160\). The plus environment produces a group-scale fold and has enclosed mean-background charge equivalent to .749 of the compact-law requirement there. The excess alone is still 1.829 times that requirement. The two profiles sample one conditional direction and provide no ensemble frequency. [Environmental and force checks](class_checks_result.json)

## A transient boundary match near redshift 1.1

Searching the four baseline canonical mean trajectories after evolution revealed a near coincidence for the \(3B_*,z_c=1\) seed. At \(z=1.0962\) its third baryon fold is at 40.45 kpc, the contemporaneous archive at 37.79 kpc, \(D=1.0925\), and \(g/g_L=1.0229\). The measured baryon mass there is \(3.22\times10^{10}M_\odot\). The alternate baseline at this epoch gives 40.39 versus 37.77 kpc, \(D=.9824\), \(g/g_L=.9355\). This alignment motivated a closer time scan. Its timing and choice of seed are retrospective.

The follow-up sampled cosmic ages 5.25–5.585 Gyr every 2.5 Myr, plus four intervening ordinary outputs, for each of five runs. At each sample it computed \(R_3/R_{\rm arch}(z),D(R_3),g/g_L(R_3)\) and minimized the largest absolute fractional deviation from unity. No force or initial condition depends on those diagnostics. The following rows report each run's individually selected best epoch.

| Footing and grid | \(z\) | \(R_3/R_{\rm arch}(z)\) | \(D(R_3)\) | \(g/g_L(R_3)\) | \(g/g_L(R_3/2)\) | \(g/g_L(R_3/4)\) |
|---|---:|---:|---:|---:|---:|---:|
| Canonical baseline | 1.1063 | .9643 | 1.0824 | 1.0655 | 1.447 | 2.055 |
| Canonical finer mesh and step | 1.1161 | .9518 | 1.0922 | 1.0786 | 1.451 | 2.058 |
| Canonical finer mesh, 1 kpc central length | 1.1273 | .9229 | 1.1157 | 1.1062 | 1.408 | 1.966 |
| Alternate baseline | 1.1155 | 1.0044 | 1.0126 | .9792 | 1.296 | 1.850 |
| Alternate finer mesh and step | 1.1002 | 1.0364 | .9951 | .9553 | 1.308 | 1.767 |

The alternate baseline gives the closest numerical example. At age 5.4025 Gyr, \(R_3=37.5564\) kpc and the archive gives 37.3902 kpc. The stock agrees to 1.26% and the local gravitational diagnostic to 2.08%. The particle three-passage envelope on the same sheet is just 8.56 kpc. Across all 182 sampled run–epoch pairs with all three edge diagnostics within 15%, the force at one quarter of the live fold is at least **1.640 times** the law evaluated with its actual ordinary matter. At half the fold the minimum is **1.251 times**. These are five revisits to related seeds and nearby epochs. They establish a finite material example of approximate agreement of three boundary quantities and rule out agreement over the interior at those samples. The longest interval spanned by consecutive 10%-passing samples is 17.5 Myr on the alternate finer mesh, and no 10%-passing sample occurs on the canonical 1 kpc run. Discrete sampling does not establish continuous persistence. [Zoom method](transient.py) · [Every radial sample and time window](transient.json)

The identical-sheet control copies both the CLASS baryon displacement and the baryon peculiar velocity to the cold component at launch. Because both species experience one gravitational field, their normalized signed maps remain identical through every crossing. Analytic label weighting then gives \(C/B_d=\bar\rho_{c0}/\bar\rho_{b0}=5.4092084793\) for every nonempty aperture. The measured maximum fractional deviation across the moving and archived apertures and times is \(2.23\times10^{-16}\) or less. Differential initial conditions and subsequent independent species interactions would have to supply any appreciable segregation. In the CLASS calculations only the former is present. [Clone result](transient.json)

## Reproduction

From the repository root run the following commands with Python 3, NumPy, SciPy and a C++17 compiler. The input hash list includes each CLASS launch table. The reported starting revision was supplied as \(\mathtt{adc8920d79}\).

```sh
python3 -B closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/cosmic_fold/audit.py 5
python3 -B closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/cosmic_fold/transient.py
```

The main audit executed 48 cases. In the vanishing-source homogeneous control, all comoving labels remain fixed to the reported precision and no geometric fold forms. A separate physical-coordinate spherical top-hat ODE gives a final radius of 910.671049 kpc, versus 910.671051 kpc in the expanding sheet solver. The relative difference is \(2.15\times10^{-9}\) or less. A synthetic signed sheet also verifies five and seven direct preimages on the two sides of a known third radius. The SHA-256 execution manifest validated with its declared results and inputs. The separate six-run zoom and clone store their input hashes. These controls test expansion, mass transport and fold counting. They cannot bound the error of the full wave/frame theory at a caustic. [Verified execution manifest](manifest.json) · [Independent tests](audit.py) · [Calculation contract](contract.md)
