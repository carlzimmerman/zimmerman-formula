# Two DBI clock actions at the BBN and host gates

Both tested members of an existing covariant clock family satisfy the BBN and isolated KiDS-host diagnostics that exclude the constant quadratic clock in RPS1. The previously studied KR1 member D0 also satisfies the inherited forest sound-speed criterion. Its homogeneous clock has too little available lapse change to support the isolated host potential if matched directly to that same charge. The original positive-charge capture test fails as well. Neither member derives the adopted halo. [RPS1](../../RPS1_relativistic_parameter_search/RESULT.md) · [Previous four-member calculation](../../../closure_2026_11_08/KR1_running_k_mass/RESULT.md)

## Models and diagnostics

Replace only the quadratic kinetic function by the published Dirac–Born–Infeld (DBI) choice

\[
 {\cal K}(Q)=\frac{2\mu^2}{\lambda_D}\big[1-\sqrt{1-\lambda_D(Q-1)^2}\big].
\]

The first parameter pair uses the authors' nominal illustrated values \(\mu^{-1}=22.3\) Mpc, \(\lambda_D=1\). KR1's D0 uses \(\mu=0.001\,{\rm Mpc}^{-1}\) and fixed \(\lambda_D\) by requiring the corrected growth-scale line at \(z=3\). Its canonical and alternate values are \(3.24205\times10^7\) and \(3.24467\times10^7\). Each background uses the corresponding F1A cold-fit charge \(I_0=3(100/c)^2\omega_c\), as in KR1. Thus the abundance and D0 growth calibration are inputs. [Published action, equations 87–94 and Figure 1](https://arxiv.org/html/2404.06584v2#S4.SS3.SSS3) · [KR1 implementation](../../../closure_2026_11_08/KR1_running_k_mass/kr1.py)

| Diagnostic | Published member, canonical / alt | KR1 D0, canonical / alt | Project comparison |
|---|---:|---:|---|
| BBN excess / radiation at 0.1 MeV | \(6.80/6.79\times10^{-6}\) | \(1.194/1.193\times10^{-9}\) | \(\le0.067\) |
| Isolated host G6, dex | −0.00763 / −0.00774 | −0.0000274 / −0.0000298 | \(|{\rm G6}|\le0.05\) and positive pull on all 59 radii |
| Adiabatic sound speed at \(z=2\), km/s | 4,935 / 4,934 | 1.280 / 1.280 | \(\le13\) |
| Excess over the fitted rest-dust abundance at \(z=1100\) | 0.99993 / 0.99993 | 0.000176 / 0.000176 | KR1 sufficiency check \(\le0.001\) |

On the homogeneous pure branch, \(n={\cal K}'=I_0/a^3\) in length units. With \(Z=n/(2\mu^2)\) and \(R=\sqrt{1+\lambda_DZ^2}\), \(Q=1+Z/R\). The exact excess energy over rest dust as a fraction of rest dust is \(Z/(1+R)\). The adiabatic speed satisfies \(c_{\rm ad}^2/c^2=Z/[R^2(R+Z)]\). Holding the F1A input fixed therefore gives the published member nearly twice the fitted dust energy at recombination. With a changed abundance its cosmology would need a new fit. The 13 km/s comparison is FLH1's adiabatic criterion. The published perturbation speed depends on wavenumber through equation (71). A forest flux or CMB likelihood for these parameters requires its own perturbation calculation. [FLH1](../../../closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/RESULT.md) · [Linear sound speed, eq. 71](https://arxiv.org/html/2404.06584v2#S4.SS2)

For the host test we retained the four original Hernquist masses, EW2's zero-offset boundary condition, the native length and acceleration units, and every QX5 host radius with a positive observed acceleration. G6 is the mean of \(\log_{10}(g_{\rm law}/g_{\rm model})\) at those points. On the weak static branch \(q=Q-1=-\Phi/c^2\) to leading order. In EW2's radial mass-source equation we included the exact DBI charge factor \(1/\sqrt{1-\lambda_D q^2}\). Other post-Newtonian terms remain outside that host diagnostic. The quadratic control recovers the archived \(0.0630957\,{\rm Mpc}^{-1}\) G6 rows within \(2.4\times10^{-7}\) dex. EW2 derived its host line in a related static AeST reduction and allowed a wider range when the universal potential offset varied. G6 checks the host's departure from the law under that specified boundary condition. It does not measure how much cosmological charge actually stays there. [EW2 host statistic](../../../closure_2026_11_07/EW2_aest_nonlinear/README.md) · [Computation and individual checks](results.json)

## How much lapse change can D0 support?

A standing, hypersurface-orthogonal clock aligned with a static Killing vector has \(Q=\dot\tau/N\), where the same \(\dot\tau\) applies across a connected time slice. Given a boundary trace \(Q_{\rm out}\) and an inward decrease of lapse \(N\), the DBI domain requires

\[
 c^2\ln\frac{N_{\rm out}}{N_{\rm in}} <
 c^2\ln\frac{1+\lambda_D^{-1/2}}{Q_{\rm out}}.
\]

Impose \(Q_{\rm out}=\bar Q(a=1)\) at the outermost sampled radius of each bin. The right side for D0 is **597.35 / 597.11 \(({\rm km/s})^2\)**. The following potential differences between the innermost and outermost host sampling radii were computed on the isolated EW2 profiles and approximate \(c^2\ln(N_{\rm out}/N_{\rm in})\) at weak field. The last two columns invert the exact pole condition for the maximum exterior DBI kinetic charge \({\cal K}'(Q_{\rm out})\), divided by the homogeneous value \(I_0\), using those same potential differences.

| \(\log_{10}(M_b/M_\odot)\) | Potential drop canonical \(({\rm km/s})^2\) | Alternate | Maximum outer charge / mean, canonical | Alternate |
|---:|---:|---:|---:|---:|
| 9.4 | 19,798 | 21,730 | 0.174 | 0.166 |
| 10.45 | 74,476 | 81,696 | 0.089 | 0.085 |
| 10.7 | 99,907 | 109,587 | 0.077 | 0.073 |
| 10.9 | 126,245 | 138,475 | 0.068 | 0.065 |

The least demanding bin needs 33.1 / 36.4 times the available lapse difference. Thus D0's isolated force profile and a static clock interval with the indicated cosmological boundary trace cannot coexist. To retain the same forces on this branch, the outer local kinetic charge must already be depleted, even before one asks what happens inside the third caustic. Total shift charge can also contain polarization. Time dependence, a different lapse profile, a moving matching surface or another outer kinetic trace changes the calculation. The earlier KR1 capture criterion gives D0 a 2.78 kpc Jeans length at the stipulated turnaround density, against 234 kpc required for exclusion. Both tests preserve the distinction between these boundary conditions. [KR1 capture convention](../../../closure_2026_11_08/KR1_running_k_mass/RESULT.md) · [Lapse-budget results](results.json)

## Required change in the kinetic response

For a positive convex pure clock define \(M(Q)=Q\sqrt{{\cal K}''/2}\). Then \(c_{\rm ad}^2/c^2=nQ/(2M^2)\). If a model requires \(M(I_0)\le0.063\,{\rm Mpc}^{-1}\) as a further *homogeneous-response* condition, and meets the 13 km/s line at \(27I_0\), \(Q\ge1\) implies \(M(27I_0)\ge17.024/17.021\,{\rm Mpc}^{-1}\). Somewhere on that interval its logarithmic slope \(d\ln M/d\ln n\) must reach at least **1.6989 / 1.6988**. This is a condition on trying to reconcile two density-response scales. The host G6 condition by itself places no such limit on the homogeneous \(M(I_0)\), as D0 demonstrates.

For DBI, \(M=\mu Q R^{3/2}\), which gives exactly

\[
 \frac{d\ln M}{d\ln n}
 =\frac32+\frac{(Q-1)/Q-3/2}{R^2}<\frac32 .
\]

It follows that a DBI background meeting that forest speed line has \(M(I_0)\ge0.12135/0.12132\,{\rm Mpc}^{-1}\), independently of the choice of positive \(\mu,\lambda_D\). The two calibrated and isolated host tests above show why imposing a condition on the correct physical configuration matters. The static host can pass G6 while the transported, cosmological solution fails its own independent test.

The [script](published_dbi.py) and [record](results.json) list the local input hashes. Run from the repository root with

    python3 -B closure_2026_12_02/CODEX_rule6_dynamics/mixed_clock/published_dbi.py

The DRX1 survey contributes forecasts rather than a new clock equation or measurement. Its corrected globular-cluster estimate is about one standard deviation or less once the uncertain mass profile is allowed to vary. [DRX1 survey](../../DRX1_dr4_reframing_search/SURVEY.md)
