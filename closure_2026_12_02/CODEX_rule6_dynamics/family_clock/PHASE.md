# Milky Way gravitational work and the rate of a DBI clock

The rotation curves of Eilers et al., Ou et al. and the project's self-built Gaia DR4 curve give gravitational potential drops of **44,401–45,889 (km/s)²** between 8 and 20 kpc. The D0 clock has only **597.35 / 597.11 (km/s)²** of stationary aligned headroom above today's cosmological kinetic density on the canonical / alternate calibrations. Consequently, if the 20-kpc kinetic density is at least that reference value, a stationary D0 clock at 8 kpc needs a speed of at least **296–301 km/s** relative to local static observers. Alternatively, alignment at 8 kpc requires the 20-kpc kinetic density to be below **11.4–11.6%** of the reference. The measured input is the tracer-inferred radial gravitational force. Neither the clock's velocity nor its density at either endpoint has been measured. [Numerical results](phase_run/results.json)

## Three determinations of the work

In a static metric use circumferential radius \(R\), lapse \(N>0\), and a reflection plane containing circular timelike geodesics. Their local speed satisfies \(v_c^2=c^2\,d\ln N/d\ln R\), hence

\[
 W=c^2\ln(N_o/N_i)=\int_{8\ {\rm kpc}}^{20\ {\rm kpc}}v_c^2\,d\ln R .
\]

The Galactic Jeans analyses estimate the radial force under dynamical assumptions. Their use as lapse measurements takes the leading weak-field disk interpretation. In a general rotating metric the force also has a frame-dragging term and a single signed tracer speed would require that correction. Each table retains its authors' native distance calibration. We interpolate \(v_c^2\) linearly in \(\ln R\), including both endpoints from adjacent tabulated radii. Each integral uses 26 positive bin weights summing to \(\ln(20/8)\). The determinations share data, tracers or methodology, especially Ou and the DR4 reconstruction. They are reported separately. [Eilers et al., Table 1 and §5.2](https://arxiv.org/pdf/1810.09466) · [Ou et al., Table 1 and systematics](https://arxiv.org/pdf/2303.12838) · [DR4 construction and diagnostics](../../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md) · [Exact circular-metric correction](../rotating_clock/RESULT.md)

| Curve, 8–20 kpc | Work (km/s)² | Work stress range (km/s)² | Canonical speed infimum (km/s) | Alternate speed infimum (km/s) | Maximum aligned outer kinetic density / cosmic, canonical / alternate |
|---|---:|---:|---:|---:|---:|
| Eilers et al. | 44,401.49 | 39,713–49,338 | 295.987 | 295.988 | 0.115747 / 0.115724 |
| Ou et al. | 45,889.36 | 41,093–50,970 | 300.972 | 300.973 | 0.113847 / 0.113824 |
| Self-built DR4, frozen | 44,977.41 | 39,458–50,497 | 297.926 | 297.927 | 0.115001 / 0.114977 |

For the two published curves, Table 1 gives asymmetric random errors and no full inter-bin measurement covariance. For a systematic stress test we move every speed together by −5% or +5% and then subtract its own lower random error or add its upper random error, respectively. Both published papers discuss velocity systematics of a few percent in this radial range. These are deterministic variations, with each paper's named asymmetric columns read individually. Their implied canonical speed-infimum ranges are **279.70–312.22** and **284.59–317.40 km/s**. [Eilers input and column ordering](../../../real_research/data/mw_rc_eilers2019_table1.tsv) · [Ou input and column ordering](../../../real_research/data/mw_rc_ou2024_table1.tsv)

For DR4 the project's formatted data supply \(\sigma_j\) combining bootstrap errors and a 3% per-bin term here, plus a separate 3% common normalization. The measurement covariance convention is \(C=\operatorname{diag}(\sigma_j^2)+0.03^2\,v v^T\), with zero radius stretch. For \(W=\sum w_j v_j^2\) its linear propagated standard deviation is \(2\sqrt{(wv)^TC(wv)}=2,759.64\ {\rm (km/s)^2}\), with \(wv\) denoting entrywise products. The displayed range is central work ± twice this propagated value and corresponds to **278.79–315.91 km/s**. This uses the supplied measurement terms only. The MWB1 scorer's extra model-speed floor belongs to its theory-comparison statistic. A five-star outer bin drove the frozen DR4 radial-dispersion scale length to infinity. The project's diagnostic finite-scale-length reprocessing gives \(W=45,482.44\), and its separate single-candidate diagnostic gives \(44,950.36\ {\rm (km/s)^2}\). Their canonical speed thresholds are 299.62 and 297.84 km/s. This test assigns no new status to the release-day data. [Frozen DR4 file](../../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json) · [Measurement construction](../../../closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/smf1_build.py) · [MWB1 covariance](../../../closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py)

## Exact stationary endpoint condition

Write \(Q=\sqrt{-\partial\tau\cdot\partial\tau}\) and \(n_a=-\partial_a\tau/Q\) in \(c=1\) units. The future-directed static observer is \(u=N^{-1}\partial_t\) and \(\Gamma=-n\cdot u\) measures the local clock speed. Its time rate is

\[
 \partial_t\tau=NQ\Gamma.
\]

This identity holds for a moving or varying clock. If \(d\tau\) is stationary, Cartan's identity gives \(d(\partial_t\tau)=0\), so this rate is constant on a connected interval even when the tilt changes direction or vanishes inside. Normalize \(N_o=1\). On the physical D0 branch put \(p=\lambda_D^{-1/2},\ Q_{\rm cap}=1+p\), and \(x={\cal K}'/(2\mu^2)\). The exact inverse is \(Q(x)=1+x/\sqrt{1+x^2/p^2}\). Today \(x_{\rm cos}=I_0/(2\mu^2)\) with \(I_0=3(100/c)^2\omega_c\) in the native units. At canonical / alternate \(Q_{\rm cos}\) is 1.0001756198304 / 1.0001755490788 and \(Q_{\rm cap}\) is 1.0001756264780 / 1.0001755557237. This analysis fixes the two KR1 D0 parameter pairs. The quadratic limit has no finite upper \(Q\) cap. [DBI action, Eqs. 87–89](https://arxiv.org/html/2404.06584v2#S4.SS3.SSS3) · [Clock definition and field equations](../../../qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex) · [KR1 parameters](../../../closure_2026_11_08/KR1_running_k_mass/kr1.json) · [F1A cosmological densities](../../../closure_2026_11_07/F1A_primary_cmb_audit/f1a.json)

If the outer **kinetic** charge density is at least its present homogeneous value, \(Q_o\ge Q_{\rm cos}\). Then \(\Gamma_o\ge1\), \(Q_i<Q_{\rm cap}\), and equality of the stationary rates imply

\[
 \Gamma_i>e^{W/c^2}\frac{Q_{\rm cos}}{Q_{\rm cap}},\quad
 v_{i,\inf}=c\sqrt{1-e^{-2(W-W_{\rm cap})/c^2}},\qquad
 W_{\rm cap}=c^2\ln(Q_{\rm cap}/Q_{\rm cos}).
\]

Here all measured \(W>W_{\rm cap}\). The tabulated infimum requires taking the inner kinetic density to infinity at its cap. If instead the inner clock is aligned, the necessary condition is \(Q_o<Q_{\rm cap}e^{-W/c^2}\). Inverting this value gives the tabulated supremum of \({\cal K}'(Q_o)/I_0\). Outer tilt would further tighten either bound. Polarization can contribute to total conserved charge, so the depletion bound concerns only its kinetic part. An aligned regular centre with lapse no higher than at 8 kpc would give the same stationary contradiction under the cosmic outer condition. Applying that centre argument to the Milky Way would require establishing its boundary geometry in the presence of the central black hole. All numbers here use the two rings alone.

## A time-dependent clock with persistent endpoint conditions

On a fixed static metric assume throughout an interval of duration \(\Delta t\) that \(Q_o\ge Q_{\rm cos}\), that every local value lies on the D0 branch, and that the inner speed has Lorentz factor at most \(\Gamma_{i,\max}\). With \(t\) in units of proper time of the outer static observer, define

\[
 b=Q_{\rm cos},\qquad a=e^{-W/c^2}Q_{\rm cap}\Gamma_{i,\max}.
\]

If \(b>a\), the difference \(\delta(t)=\tau_o(t)-\tau_i(t)\) grows by at least \((b-a)\Delta t\). Its initial value is unrestricted. Two separate bounds follow.

1. On a simultaneous spatial path of proper length \(L\), the exact gradient along that path has magnitude at most \(Q\Gamma\beta/c\), with \(\tau\) in seconds, \(\beta=v/c\). If \(\Gamma\beta\le M\) on the path at the initial and final times, \(|\delta|\le Q_{\rm cap}LM/c\) on each slice. Therefore \(\Delta t\le2Q_{\rm cap}LM/[c(b-a)]\). The endpoint rate conditions must persist throughout. The full path speed limit is only required on the two comparison slices.
2. Let a future causal signal go from inner to outer in coordinate time at most \(T_{\rm out}\), and a return signal in at most \(T_{\rm in}\). Starting at the inner event at time zero, spend an intermediate interval at the outer endpoint, and finish at the inner endpoint at time \(\Delta t\). The scalar strictly increases on the causal legs. Thus \(a\Delta t\ge b(\Delta t-T_{\rm out}-T_{\rm in})\) if the round trip fits, giving \(\Delta t\le b(T_{\rm out}+T_{\rm in})/(b-a)\). For shorter intervals this bound holds immediately. This uses only the inner speed hypothesis and causal travel times.

For illustration assume the radial proper length is 12 kpc. Only the circumferential coordinate difference of 12 kpc comes from the data. \(L/c=39,139\) years and the positive interpolated force gives \(N\ge e^{-W/c^2}\) along the assumed static path. Each optical time is therefore at most \(e^{W/c^2}L/c\). In the spatial columns take the indicated speed bound both at the inner endpoint and throughout the comparison paths. In the causal column impose alignment only at the inner endpoint.

| Curve | Duration ceiling, path and inner speed ≤100 km/s (Myr) | Duration ceiling, path and inner speed ≤200 km/s (Myr) | Causal ceiling, aligned inner ring (Gyr) |
|---|---:|---:|---:|
| Eilers et al. | 60.48 | 197.17 | 160.61 |
| Ou et al. | 58.24 | 185.57 | 155.33 |
| Self-built DR4 | 59.59 | 192.51 | 158.52 |

These duration examples use the canonical D0 parameters and central curves. The output also contains alternate parameters, the work stress tests and a 250 km/s speed case. All bounds scale linearly with the assumed path length or optical time. As the inner speed approaches its stationary threshold the rate gap tends to zero and either duration bound weakens. The observed stars constrain the work on a contemporary disk. They provide no measurement of a sustained cosmological outer kinetic density, clock bulk speed, or duration for which these boundary and metric conditions held.

The output records hashes of both published table transcriptions, three DR4 inputs, both calibration sources and the script. It checks the interpolation against independent segment quadratures and the density inversion by substitution. [Script](phase.py) · [Outputs and input hashes](phase_run/results.json)

Replay from the repository root with

    python3 -B closure_2026_12_02/CODEX_rule6_dynamics/family_clock/phase.py /tmp/phase-results.json
