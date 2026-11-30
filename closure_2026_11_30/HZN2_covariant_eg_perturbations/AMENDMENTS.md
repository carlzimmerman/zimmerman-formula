# HZN2 amendments and POST HOC notes (kept apart from the frozen criteria)

Every item here was decided after the criteria were frozen (8639145fbf) and after some numbers were seen. None changes a
gate line. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

**A1 (POST HOC, reading P): the force sign is set by A alone.** Criteria sec. 2 defined reading P as "printed sign
A > 0, coupling sign chosen attractive". sympy (hzn2_sym.py S2) shows the static radial equation
A (3/(2 sqrt 2)) L^3 r^2 |p'| p' = -s_c M(r)/(4 pi). This gives sign(p') = -sign(s_c A), and the force on matter is
-s_c p', whose sign is sign(A). The coupling sign enters twice, at the source and at the force, so it cancels.
Attraction therefore needs A < 0, which is reading N. Reading P cannot be made attractive. It is reported as "printed
sign: the static force is repulsive" and is not graded as a candidate. Reading N is the operative reading
everywhere. This is MT1's flip, read as a theorem about the printed Lagrangian rather than as a twin.

**A2 (POST HOC, Q3 wording): complex c_s^2.** Criteria sec. 3 Q3 wrote GRADIENT INSTABILITY "if a dispersion root has
omega^2 / k^2 < 0". The scalar roots turned out complex, c_s^2 = (2x^2 + 87x + 132 +- (1 - x) sqrt(-6(5x^2 + 120x +
174))) / (2x^2 + 48x + 171). The discriminant is negative wherever chi_b > 0, except at x = 1. A complex omega^2 means
a mode that grows at a rate proportional to k, with the gradient energy of the wrong sign (reading P) or the kinetic
energy of the wrong sign (reading N), and with a gyroscopic omega-k coupling between u_0 and v. This lane grades it
as GRADIENT INSTABILITY (complex omega^2, growth proportional to k). The physics is the same: the instability rate
grows without limit at short wavelength. x = 1 exactly (U proportional to a) is a double root c_s^2 = 1, which is
marginal, not exponential. It is reported. No background was found to sit there.

**A3 (POST HOC, integrator endings in Q1).** A first probe (scratchpad, not a lane file) integrated four phi_0 values
on the canonical footing. It showed the endings later seen in the graded run: chi_b -> 0 at x -> -1.18 or -22.8, and
bounces (H -> 0). One run hung on a slow Lambda-dominated backward history. So the following were added before the
graded run:
- a bounce event (H -> 0), which counts as not reaching z 3400;
- a 60 s wall-time guard per datum, which counts as NOT EVALUABLE;
- a NaN guard: when chi_b crosses zero between two steps, the right-hand side raises, and the datum is classed
  chi_b -> 0;
- an integrator failure whose last chi_b/(H U)^2 is below 0.05 is classed as an approach to chi_b = 0.
The time span of the backward integration was widened from -1.2 to -200 Hubble times after the probe.

**A4 (POST HOC, priors).** Prior (b) of the criteria, omega^2 = -(3/2) k^2, was wrong once the longitudinal mode v and
the (delta_1 chi)^2 term were kept. The roots are complex, as in A2. Prior (c), beta g_x = a0, and prior (e), rho_u
negative in reading N, were confirmed (sympy, Lean). The u_0-only estimate ignored the mixing that sympy shows.

**A5 (reported, Q4).** In PD1's statistic the per-galaxy mass-to-light grid absorbs much of the interpolation
difference: CEG's median mass-to-light ratio is 0.39 / 0.34 against the law's 0.52 / 0.44 (algebraic,
exact-field term off). The rms difference is therefore smaller than the 0.092 dex knee offset at fixed mass. This is
the record's own statistic, used as frozen. The comparison at fixed mass is the max |dlog g| line.

**A6 (POST HOC, Q1 compute).** After the graded run, five data per footing ended on the 60 s wall-time guard (NOT
EVALUABLE). The script gained an environment knob HZN2_WALL (default 60, unchanged for the graded run), and
hzn2_rerun.py re-ran those data at 900 s. The first datum stayed unsettled on both footings and the rerun was stopped
by hand. The Q1 word therefore stays NOT EVALUABLE by the frozen rule. Had those five settled the same way as the
other 31, the word would have been NO HOMOGENEOUS SOLUTION. That is reported, not graded. The graded run itself was
split into one process per footing (argv), and the reported readings N2 and P were cut to a subset (S17's mass term,
phi_0 0.01 and 0.606) after a first full launch was too slow and was stopped part-way. The first launch's partial log
was discarded; its lines agreed with the graded run's.
