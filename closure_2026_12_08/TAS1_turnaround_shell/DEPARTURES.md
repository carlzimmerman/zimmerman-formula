# TAS1 departures (dated; each written before the number it touches is read)

## D1 (2026-12-08): the cluster projection missed K1-pipe; the pre-registered fallback is run

`tas1_clusters.out`: X30's projection of the shell alone (base + shell minus base, centred) is off the thick closed form by
up to 3.07 % of M_s / (pi R^2) at bin radii clear of the shell (line 2 %). The worst cases are shells at 1.0-2.0 Mpc
(1.5-3.1 %); shells at 3.5 Mpc and beyond are within 0.01 %. The cause is the 90-point R grid of `dsig_from_sig`
(spacing 0.084 in ln R) integrating the shell's sharp Sigma peak. As criteria section 6 pre-registers, the words are read on
the analytic route. In `dvecN` the shell's DeltaSigma comes from the thick closed form at the 8 bin centres, centred,
times the base's own reduced-shear factor and the cluster's weight. The X30 route (`tas1_clusters.out`) is reported
beside. Not a departure from the criteria. It is recorded here because it changes which run the words read.

## D2 (2026-12-08): the frozen MUTATE was placed outside X-COP's radii. Frozen consequence: NOT EVALUABLE

The frozen MUTATE shell (f_s 0.10, eta 0.5) left X-COP's mean and rms unchanged to 1e-4 on both footings, so it reads
NOT CAUGHT. By criteria section 4, every TAS1 word is **NOT EVALUABLE**. That consequence stands and is not changed here.

The run itself shows why. At the fitted point (f_s 0.075, eta 0.1), Run X moved X-COP's mean by -0.0023 / -0.0028
(f* 0.034 / 0.0615). At f_s 0.10 nothing moved. So X-COP's graded radii lie between about 0.07 and 0.09 of its clusters'
r_ta. The criteria's estimate ("r_s about 0.4-0.8 Mpc on X-COP's clusters") assumed a smaller r_ta than the grader
computes for these massive clusters. The shell theorem in the code is therefore shown: a shell outside the data does
nothing, and one inside them moves X-COP.

**Post hoc, information only:** the same mutation at the grid's smallest f_s (0.05, eta 0.5) is run. If it moves X-COP
by more than 0.01, the RESULT reports what the words would read with a caught mutation. Those words are labelled
POST HOC and do not replace NOT EVALUABLE. Changing that needs Carl's dated decision.

## D3 (2026-12-08): admissibility (c) applies to the X30 route only

Criterion (c), that Run X's G-OUT-M3 equals Run S's to 1e-6, compares two runs that use the same projection. Under D1's
fallback, the shear numbers come from the analytic route, while Run X still projects through X30. So (c) is checked on
the X30 route, and there it holds (1.3e-7 and 5.0e-7 at the fitted point). On the analytic route, Run X supplies X-COP
only, through the enclosed mass, which uses no projection.
