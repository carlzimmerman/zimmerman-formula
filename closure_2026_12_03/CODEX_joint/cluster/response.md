# What can repair the two lensing tests?

Adding the finite Weyl mass defined below with constant width 1.43 Mpc and an enclosed-baryon-dependent core meets **all 120 cluster shear inequalities** in the original forward model. The companion [galaxy calculation](../galaxy/RESULT.md) tests the same shape against the isolated stack. The finite correction is phenomenological. Its derivation from a stable action, production during halo formation and the origin of the acceleration coefficient remain open.

Exploratory calculation from checkpoint joint-1, b53f9e57cfe7e4ca6d2c9b61e909580d5bab6969, 3 December 2026. The source measurements and registered results were already known. Canonical and alternate calibrations are graded independently. The theoretical tests below use the existing Form B mass profiles, distances and reference templates. Agreement with numerical cutoffs in reused data measures feasibility. It carries no independent significance.

## Multiplicative response

At fixed reference, scaling every predicted cluster shear by \(q>0\) scales all 15 ZN4 keys by \(q\), including both temperature slopes because the weighted least-squares normal matrix is fixed. This holds for a change to the observed shear statistic after reduced-shear correction. A constant potential slip realises that transformation approximately in the weak-convergence limit. Each key requires \(q\in[(A-2s)/p,(A+2s)/p]\), with measured \(A\), predicted \(p>0\) and saved standard error \(s\).

Within each calibration, intersect all 60 constraints from both stellar fractions and both distances. The bounds are from outer M3 and inner all-mass, respectively. For galaxy model vector \(m\), data \(d\) and group covariance \(C\), ISO1 uses

\[
A=m^\top C^{-1}d/(m^\top C^{-1}m),\qquad s=(m^\top C^{-1}m)^{-1/2}.
\]

Replacing \(m\) by \(qm\) divides both by \(q\). Each group's exact allowed interval is thus \([A-2s,A+2s]\). All 18 saved W10 combinations of two calibrations, three Rule 6 variants and three nuisance prescriptions have an empty intersection even before the full covariance test.

| Calibration | Cluster interval | Central galaxy lower bound | Central galaxy upper bound |
|---|---|---|---|
| Canonical | 1.272733–1.526509 | 1.600445 at 1.3–2.7 Mpc | 1.185091 at 150–250 kpc |
| Alternate | 1.272700–1.526513 | 1.598815 at 1.3–2.7 Mpc | 1.111345 at 80–130 kpc |

A split near the cluster inner/middle boundary of 0.46 Mpc permits all scalar inequalities. The least central galaxy \(\chi^2\) allowed by those intervals is 110.15 / 114.15, versus the existing 48-point ceiling 73.683. The [independent galaxy calculation](../galaxy/RESULT.md) also tests a separate gain at each of the 12 radii. These bounds concern multiplication **after projection**. A nonconstant three-dimensional force law generally gives a different result after projection.

## An additive profile changes the answer

Use the same excess surface density in every galaxy mass bin. The following witnesses were selected after a scan of 60 radii from 0.05 to 1.5 Mpc with the amplitude fitted by least squares. They meet the 48-point ceiling and all five two-standard-error bands on both central calibrations. In these expressions \(R,b\) are numerical radii in Mpc, \(\ell=\sqrt{R^2+b^2}\) and \(\Delta\Sigma\) is in solar masses per square parsec.

| Addition | \(b\) | Central \(\chi^2\), canonical / alternate | Largest central absolute band residual | Favourable \(\chi^2\), canonical / alternate |
|---|---|---|---|---|
| Plummer \(2.55R^2/\ell^4\) | 0.73 | 59.56 / 58.88 | 1.25 / 0.53 | 109.88 / 116.04 |
| Cored isothermal \(1.35[2/(\ell+b)-1/\ell]\) | 0.21 | 63.33 / 64.25 | 1.73 / 1.63 | 138.62 / 146.64 |

The nuisance corner named FAVOURABLE in ISO1 maximises the original outer signal. Both additions overshoot it. The singular isothermal \(A/R\) gives \(\chi^2\ge105.67/120.76\) centrally even allowing separate signed amplitudes per mass bin. A Plummer effective density with the displayed amplitude has total mass \(2.55\pi\,10^{12} M_\odot\). The [matter construction](tension.md) explains how a cored isothermal stress can lens without adding active mass at leading order, and why this stress-only mechanism conflicts with finite total mass.

## Transferring a fixed additive profile

X30's measured numerator for a selected stack is \(n=\sum w B (D-\mathrm{leakP})\), with global boost \(B\) per radial bin. The denominator is \(t=n/A\). A change in projected shear, expressed as ESD, contributes \(\sum w\,\delta\Delta\Sigma/t\). This recovers the original relative template weights without using a median cluster. Combining outer terciles reconstructs the all-sample measured and predicted numerators within \(10^{-9}\) relative. X7 contains 326 clusters, of which 109 are in the heaviest gas tercile. The KT subsample contains 106.

At canonical \(f_*=0.034,\ h=0.672\), one cored isothermal addition changes M3 by 0.02018 in template units. The minimum is 0.28372, equivalent to **14.06** such additions. Plummer needs **16.26**. These multipliers apply to concentric profiles of identical scale, with the corrections defined at the observable level. Physical satellite counts would require a separate treatment of offsets. Even a common multiplier for all clusters at this stellar fraction fails since the outer temperature subsample permits at most 13.63 / 15.79 respectively across both \(h\). Alternate calibration yields the same contradiction. At \(f_*=0.0615\) alone, multipliers near 12.6 and 14.7 respectively meet the 13 amplitude keys. The two slopes are excluded from this fixed-amplitude diagnostic.

## Finite mass-dependent addition

An alternative is the difference of two cored isothermal profiles. Set \(m=M_b/(5\,10^{10} M_\odot)\), \(b=0.25m^{1/6}\) Mpc and either \(d=6.5b\) or \(d=b+1.43\) Mpc. In the point prescription \(M_b\) is the recalibrated baryonic mass inside \(R_{500}\), including stars. In the enclosed prescription \(M_b=M_b(<r)\) according to the same radial table the ZN4 grader uses. The added **effective Weyl mass**, in consistent physical units, is

\[
{\cal M}(r)=\sqrt{M_b a_0/G}\,[d\arctan(r/d)-b\arctan(r/b)] .
\]

The normalisation uses the existing fitted acceleration. The common profile and width were selected after seeing the data. With enclosed baryons the corresponding effective density is \({\cal M}'/(4\pi r^2)\), including the radial derivatives of \(M_b,b,d\). For a fixed mass this becomes \(\sqrt{M_b a_0/G}[(r^2+b^2)^{-1}-(r^2+d^2)^{-1}]/(4\pi)\). The total effective mass is \((\pi/2)\sqrt{M_{b,\infty} a_0/G}(d_\infty-b_\infty)\).

### Cluster forward test

Add the new **surface density** to the projected ZN4 baryon and cold profile before X30's offset, excess surface density and reduced-shear operators. The source and original halo have the same centre. Reuse the measured distance, gas, KT and shear samples. As in the inherited grader, project the host in the stack, without an extra calculation of the new sector for other correlated clusters or large-scale structure. This tests the response of the 15 registered shear summaries, including both slopes. The inequalities have overlapping samples and duplicated calibrations. Counts below refer to evaluated cells.

| Enclosed baryons used for the correction | Width prescription | Max absolute Z canonical / alternate | Heavy outer Z at 0.034 and 0.672, canonical / alternate |
|---|---|---|---|
| Original model, no correction | — | 4.408 / 4.407 | +4.408 / +4.407 |
| Fixed at the calibrated \(R_{500}\) value | \(d=6.5b\) | 1.703 / 1.691 | +1.569 / +1.286 |
| Local \(M_b(<r)\) | \(d=6.5b\) | 1.988 / 2.251 | +1.180 / +0.857 |
| Local \(M_b(<r)\) | \(d=b+1.43\) Mpc | **1.901 / 1.836** | **+1.886 / +1.635** |

Both corrected successes meet \(|Z|\le2\) in each of 15 keys, two distances, two stellar fractions and two calibrations. The enclosed fixed-ratio failure is an overprediction of the temperature subsample in the OUTER band. For the fixed width, the closest constraint in both calibrations is the hottest tercile's MID band. These tests use the original statistical errors. The original registrations, the measured values and other Form B gates are independent of this post-hoc calculation.

For fixed baryons the added unshifted surface density is analytic. For enclosed baryons the code evaluates and differentiates the effective mass on the grader's 3,000-point radial grid, checks nonnegativity and a constant exterior baryonic mass, projects with the native X2 routine, then adds the exact residual column from radii beyond 30 Mpc. With \(s^2=R^2+b^2\), the fraction of a single core's column beyond line-of-sight coordinate \(z_{\max}=\sqrt{30^2-R^2}\) is \(2\arctan(s/z_{\max})/\pi\). Amplitude in \(M_\odot \,\mathrm{Mpc}/\mathrm{pc}^2\) is \(1.44864246576\sqrt m\) / \(1.59252414705\sqrt m\). These numerical values carry the companion galaxy calculation's unit conventions.

An independent integration of the added column uses piecewise-linear \({\cal M}\) and the exact spherical shell contribution \({\cal M}'\,\Delta\arccos(\min(1,R/r))/(2\pi R)\). Both integrations share the underlying baryon grid, analytic exterior column and native offset and reduced-shear estimators. The largest change among all 120 fixed-width residuals is \(1.474\,10^{-5}\) standard errors. [Completed shell run](shell/manifest.json)

### A positivity property of the width law

For \(d=b+W\) with \(W>0\) fixed, write \(b=b_0m^p\). The expression above is proportional to

\[
\sqrt m\int_0^W F\big(r/(b+t)\big)\,dt,\quad
F(x)=\arctan x-x/(1+x^2)=\int_0^x\frac{2u^2\,du}{(1+u^2)^2}.
\]

It increases with \(r\) at fixed positive \(m\). Since the denominator in the integrand of \(F\) increases with \(u\), \(0<xF'(x)\le3F(x)\). The logarithmic derivative of \(\sqrt m F\) with respect to \(m\) at fixed \(r,t\) is \(1/2-p[b/(b+t)] xF'/F\). It is nonnegative for \(0\le p\le1/6\), including the tested exponent. Consequently **every nondecreasing enclosed baryonic profile gives a nonnegative effective density**. At \(m=0\) use the continuous zero-mass limit. For \(p>1/6\) and arbitrarily large \(m\) at fixed \(r\), the derivative tends to \(1/2-3p<0\) uniformly in \(t\), so monotonicity with respect to the mass variable fails in that generality. This identifies an endpoint for the exponent under a selected profile assumption. It fixes neither the profile, its length scale nor the acceleration normalisation.

## Reproduction

Run from the repository root. Use Python with NumPy and SciPy for the first command and with NumPy and Astropy for the second. The first uses the galaxy calculation's saved vectors. Recovered baseline global and band values are checked against ISO1. Scalar intervals use rational arithmetic on saved decimals. Optimisation checks the normal-equation residual or bound-constrained optimality and evaluates the result with Cholesky whitening and direct covariance solves. Cluster transfer uses floating point.

~~~sh
python3 -B closure_2026_12_03/CODEX_joint/cluster/response.py
python3 -B closure_2026_12_03/CODEX_joint/cluster/transfer.py
~~~

Input and output hashes, actual execution revision and software versions are in [the gain and galaxy manifest](run/manifest.json) and [the cluster projection manifest](transfer/manifest.json). Both runs completed. The repository revision moved during this work. The checks use the file contents pinned in those manifests. The grading definitions are in [KRR1](../../../closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.py), [X73](../../../rebuild_2026_10_22/X73_smooth_core_all_measured/x73_all_measured.py), [X30](../../../rebuild_2026_10_22/X30_sheet_cluster_profile/x30_sheet_cluster_profile.py) and [RTG13](../../RTG13_red_team_cluster_shear/rtg13_grade.py).

The full replays require the RTG13 dependencies. Each command accepts a fresh output path. The extraction independently reruns the baseline for both stellar fractions and checks all returned values against both cached baseline files to \(10^{-9}\) absolute tolerance before writing masses and slope operators. Its generated operators file is pinned as an input in the forward manifests. The displayed commands use the supplied operators by default. The original grader builds its worker with dynamically selected modules and external tables. Its complete dependency tree extends beyond the principal inputs in the manifests.

~~~sh
lane=closure_2026_12_03/CODEX_joint/cluster
python3 -B "$lane/extract.py" /tmp/operators-rerun.npz
python3 -B "$lane/forward.py" point /tmp/point-rerun.json
python3 -B "$lane/forward.py" enclosed /tmp/ratio-rerun.json
python3 -B "$lane/width.py" enclosed /tmp/width-rerun.json .25 0.16666666666666666 1.43
python3 -B "$lane/shell.py" enclosed /tmp/shell-rerun.json .25 0.16666666666666666 1.43
~~~

The completed [fixed mass](point/manifest.json), [enclosed ratio](enclosed/manifest.json) and [enclosed width](width/manifest.json) runs check all measured amplitudes, errors and standardised residuals. [screen.py](screen.py) supplied a fast preliminary approximation for three limiting keys during selection. All table entries come from the full replay.
