# QW5_TC_SWITCH DEPARTURES (D1..D8)

Departures from `FROZEN_CRITERIA.md` (commit `ed0969c132`). **No frozen threshold was moved after
a run.** Each entry is either (a) an equation/implementation choice declared at the freeze, or (b)
a measured property of an instrument that the frozen text did not anticipate, recorded with the
evidence and with the frozen line still applied. Where a criterion is demonstrably wrong as
written, the row keeps its frozen grade and the evidence is printed beside it.

## D1 (declared at the freeze). The momentum-conserving photon-baryon drag.

The reference engine (QW4_BOLTZ/QW5_BOLTZ2) carries `+Gamma(Theta_1 - v_b)` in the photon Euler
equation with `Gamma = tau' > 0`, while its baryon equation carries `+(Gamma/R)(Theta_1 - v_b)`.
With `R = 3 Omega_b/(4 Omega_gamma)` the exchange is
`(4/3) rho_g Gamma (v_b - theta_g)` on the photons and `rho_b (Gamma/R)(theta_g - v_b)` on the
baryons; the two are equal only for the pair `-Gamma(Theta_1 - v_b)` / `+(Gamma/R)(Theta_1-v_b)`,
so the printed photon sign is an anti-drag that violates the exchange. This lane uses the
conserving pair and keeps the legacy sign selectable as twin X3, whose measured effect is a
**85.192 cv** shift in TT (and `l_peak` 229 -> 198). Declared at the freeze (criteria section 3a);
no threshold moved.

## D2 (instrument property, measured after the freeze). T1 is phase-dominated.

T1 as frozen is the maximum relative difference of `Delta_l` over `l = 560..820` (with the
`>= 10 %` band filter). Measured: **T1(20.0 vs 10.0) = 0.872 robust (1.666 raw)** — two lines high
enough that the truncation error is `O((k/Gamma)^2) < 0.1 %` disagree by 87 %. The band spans
several zero crossings of `Delta_l` at this `k` (`k eta_0 = 697`, so l = 560..820 reaches and passes
the last-scattering horizon and the tail above l = 697 is exponentially small), and near a zero any
small phase shift produces a large relative difference. So T1 measures a **phase/equation
difference**, not a truncation. The frozen line (5 %) is applied unchanged and **T1 FAILS**; the
diagnosis is reported through `phase_check.out`, which is a direct measurement on the same state
(section 4 of REPORT.md). No threshold moved; the instrument's reading is qualified in the REPORT.

## D3 (declared at the freeze; reported beside the frozen L1(c)). Superhorizon conservation is not exact.

`(Theta_0+Psi)` is not exactly conserved at `k eta ~ 1`: from `(Theta_0+Psi)' = -k Theta_1` and
`Theta_1' = k(Theta_0+Psi)` it decays as `exp(-(k eta)^2/2)` in the `R -> 0` limit, i.e. by 36 %
across `k eta = 0.3 -> 1.0`. The frozen L1(c) 2 % line is applied unchanged to the frozen ratio
(measured: 3.021 at k = 1e-3, 0.153 at 3e-3, 3.649 at 1e-2 -> FAIL), and the measured drift is
reported against the analytic value per k: k = 1e-3 gives -0.756 against -0.366 (ratio 2.07),
k = 3e-3 gives -0.344 (ratio 0.94), k = 1e-2 gives -0.407 (ratio 1.11). The analytic comparison is
the physical reading; the frozen grade stands.

## D4 (measured; the `tau_tc = 40-100` option does not exist in this history).

The task offered three routes: a first-order slip, a `tau_tc >= 40-100` line, or an
implicit/exponential integrator. `tau'` **peaks at 29.02 /Mpc** in this recombination history (at
z = 8000, the top of the table), so a line of 40-100 never fires and the switch would sit at the
table's first entry. The first-order slip route was therefore taken (criteria section 3). Printed
here because it removes one of the three named options on a measured ground, before any result.

## D5 (instrument caveat). T1's "reference" line is not a converged truth.

The frozen T1 reference is `tau_tc = 10`. The phase-consistency measurement (D2, REPORT section 4)
shows that the two phases disagree at every line, with the ratio growing with the line
(3.18 at tau_tc = 2, 3.80 at 6, 6.54 at 10). So no line is a converged reference: T1's numbers
measure the switch's effect and are not an error against a truth. The frozen line is applied; the
caveat is recorded.

## D6 (measured defect, not repaired). The high-l tail is flat in D_l.

The L3 run (l_max = 2100, production settings) gives `D_l = 701.2 muK^2` at l = 550, 1000 and
2000 alike (C-KA: ratio 0.274, 0.659, 3.035 against CAMB), so the envelope fit has no damping to
measure: `l_D,fit = inf`, correlation 0.775, L3 **FAIL**. The flat tail is a defect of this scheme's
high-l end (candidate: the late-time radiation truncation at `eta_rec + 100 Mpc` combined with the
algebraic-Phi substitution acting on the k > 0.02 columns, whose Bessel tail peaks above l ~ 600 at
the projection's largest chi). Named as open step 3; not repaired in this lane, and no threshold
moved.

## D7 (cost choice, declared). The twins and the twin baseline run at N_k = 60, l_max = 350.

X1-X4 and their baseline (`qw5_tc_smoke_prod.json`) are run at N_k = 60, l_max = 350, tau_tc = 2.0,
dtmax = 0.2 rather than the production settings, because X1 (the full hierarchy from eta_start with
the stiffness guard) costs ~10x the production run (~85,000 steps). The twin criterion is a
shape test (`> 0.1 cv` in TT) applied at matched settings on both sides, so the substitution is
sound; recorded so the record does not read the twins as production-settings runs.

## D8 (deviation in one inherited check's implementation). K3's grading column set.

K3 is implemented as in the predecessor (the (0-0) Poisson constraint against the evolved Phi,
graded on the subhorizon columns k = 0.05, 0.1, superhorizon columns printed; predecessor D5).
Measured **3.812e-03** against the 1e-3 line (the predecessor measured 1.014e-02): FAIL, 3.8x the
line. No threshold moved.

## D9 (twin X1 cannot be evaluated as frozen: the mutation is unaffordable).

Twin X1 disables the tight-coupling phase (the full hierarchy from `eta_start`). In the deep
radiation era the baryon-photon ratio `R -> 0`, so the slip relaxation rate `Gamma(1+1/R)` diverges
and the frozen stiffness guard (criteria section 3d) forces `dt = 5.738e-07 Mpc` at
`eta_start = 0.0455` (`R = 6.661e-05`), i.e. ~1.6e6 steps to reach `eta = 1` and ~1e7 for the run
(measured). The twin is therefore **NOT EVALUATED**, and the measurement is itself the reason the
tight-coupling phase exists: the baryon-photon slip is not a mode that can be integrated explicitly
far into the radiation era. No other twin is affected (X2-X4 keep the tight-coupling phase).
Recorded because a twin that cannot run is not a twin that passes; the criterion is not shown wrong,
it is shown inapplicable at the frozen cost.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
