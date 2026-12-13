# QW5_TC_SWITCH FROZEN CRITERIA — the tight-coupling switch: a first-order slip, a resolved switch line, and the frozen battery re-run

Committed ALONE, before any script, number or output exists in this folder
(`git log --oneline -1 -- qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/FROZEN_CRITERIA.md`).
TEST lane, quarantined. Adopts nothing, relabels nothing, changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled. **No a0 enters this lane**
(the Boltzmann step is GR plus the record's own B2 fit): both footings give bit-identical C_l, a
stated identity by construction, never a pooled average. No network. No fabricated numbers. An
honest FAIL is a deliverable.

This lane is the successor of QW5_BOLTZ2 (wave 2026-12-12, **PARTIAL**), which measured the single
bottleneck named in its REPORT section 8 item 1: the tight-coupling switch. At the frozen
production line `tau_tc = 2.0` the transfer function at `k = 0.05 /Mpc` differs from the
`tau_tc = 10` reference by **3.657e+02 (366 %)** in the physical band `l = 560..820`, and by
**5.303e+01 (53 %)** at `tau_tc = 6.0`; `C1 = 134.1` against the 0.1 line. This lane does four
things and nothing else: (1) implements a **first-order** tight-coupling treatment (the O(1/tau')
slip and quadrupole kept, the momentum-conserving photon-baryon drag restored) with a resolved
switch line and an adaptive `dt`; (2) re-runs the frozen settings-convergence study (N_k
60/120/240, l_max 350/500/700) and the **frozen check battery inherited verbatim** from
`qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/FROZEN_CRITERIA.md` (commit 0296028457); (3) measures
the superhorizon evolution of `(Theta_0 + Psi)` under the improved scheme; (4) reports the table
honestly. The floor is delivered only if the inherited frozen thresholds pass.

## 1. The frozen question

Does a proper tight-coupling treatment — the first-order slip and quadrupole with the
momentum-conserving drag, at a resolved switch line with an adaptive time step — remove the
measured 366 % / 53 % transfer error at the frozen `k = 0.05 /Mpc`, and which of the record's
frozen Boltzmann checks then pass? The floor is delivered only if they do; a failing check is
named first with its measured value and threshold printed separately.

## 2. The inherited frozen checks (verbatim thresholds; not re-opened, not moved)

The checks and thresholds of `QW5_BOLTZ2/FROZEN_CRITERIA.md` sections 3-5 and 7 are inherited
**exactly**, with the same grading rules:

- **R1** `|z_rec/1090.0334067 - 1| <= 0.02` (z_rec = the visibility peak, parabola refined).
- **R2** `|r_s/144.20504364 - 1| <= 0.05`.
- **R3** helium Saha: z(He III->II) in [5000, 7000]; z(He II->I) in [1800, 2800]; helium electrons
  per H at z = 1500 <= 0.01.
- **R4** `tau(1100)` in [0.5, 2.0].
- **L1(a)** max/min of D_l over l = 2..10 <= 1.30. **(b)** mean D_l(2..10) within 25 % of
  `A_s T_0^2`, `T_0 = (Theta_0+Psi)/zeta` at eta_rec from this code's own k = 1e-3, 3e-3 solutions.
  **(c)** for k = 1e-3, 3e-3 /Mpc, `|(Theta_0+Psi)(eta_rec)/(Theta_0+Psi)(eta_hc) - 1| <= 0.02`
  with eta_hc = 1/k. L1 PASS iff (a) and (b) and (c).
  *Graded as frozen. The predecessor's D6 (L1(b) miscalibrated: CAMB itself is 8.42x the line) and
  D7 (L1(c) ill-posed: both frozen k are superhorizon at eta_rec) are cited, not re-decided, and
  no threshold moves here.*
- **L2** `l_A` within 15 % of CAMB 301.866; `l_peak` in [200, 260] over l in [150, 300];
  `l_peak/l_A` in [0.68, 0.78].
- **L3** fit `ln D_l = c - (l/l_D)^2` over l = 800..2000 on a dedicated `l_max = 2100` run:
  correlation >= 0.98, `l_D > 400`, `|l_D,fit/l_D,analytic - 1| <= 0.30`, with
  `k_D^-2 = (16/15) int_0^{eta_rec} d eta / tau'`.
- **L4** the Lean DRV1 CDM reductions L4a-L4d at 1e-12, 4096 points, seed 20261211; L4e (the
  record MUTATE v = 1/10) must FAIL.
- **C0** the record's frozen CAMB 1.6.6 check (production vs approximations off/late, lensed
  TT/EE/TE, l = 2..2500) each against 0.1.
- **C1** the frozen statistic `max_l |C_l^B - C_l^A|/(C_l^A cv)`, `cv = sqrt(2/(2l+1))`, between
  this lane's **production** and **high-accuracy** settings (section 3), TT, against **0.1**.
- **K-REC** x_e against CAMB's own Recfast at z = 1500..800, every ratio in [0.90, 1.10].
- **K1** the same settings twice, TT relative difference <= 1e-10.
- **K2** the RHS against a 4th-order difference of the solver's own trajectory, <= 1e-8.
- **K3** the (0-0) Poisson constraint residual on the subhorizon columns (k = 0.05, 0.1) <= 1e-3.
- **K-E** the TE cross-correlation coefficient against CAMB over l = 2..1500 >= 0.9.
- **K-ISW** D_l over l = 2..15 against CAMB: correlation >= 0.95 and mean ratio in [0.8, 1.2].
- **M1** the sign of the gravitational driving term flipped: L1 must FAIL. **M3** QW4's
  recombination substituted: R1 and L2 must FAIL.

## 3. The scheme, frozen here (equations, not a promise of accuracy)

Background, recombination, neutrino hierarchy, line of sight and projection: **exactly
QW5_BOLTZ2** (`qw5_boltz2_recomb.py`, `qw5_boltz2_rhs.py`, `qw5_boltz2_solve.py`, unchanged
physics), with these three changes and no others.

**(a) The momentum-conserving photon-baryon drag (full hierarchy).** With
`Gamma = tau' = a n_e sigma_T >= 0` and `R = 3 Omega_b/(4 Omega_gamma)`:

    Theta_1' = k(Theta_0 - 2 Theta_2)/3 + k Psi - Gamma (Theta_1 - v_b)
    v_b'     = -H v_b + c_b^2 k^2 delta_b + k^2 Psi + (Gamma/R)(Theta_1 - v_b)

so the slip `S = theta_g - theta_b` obeys `S' = -Gamma S (1 + 1/R) + [...]` and the two fluids
exchange momentum with the weights `(4/3) rho_g` and `rho_b` (equal: `rho_b/R = 4 rho_g/3`).
The reference implementation carries `+Gamma(Theta_1 - v_b)` in the photon Euler equation — an
anti-drag that violates the exchange — and the correction is declared as DEPARTURES D1, with the
legacy sign kept as a twin (X3, section 6) so its effect is measured, not asserted.

**(b) The first-order tight-coupling phase (`tau' >= tau_tc_line`).** Zeroth order is
`Theta_l = 0 (l >= 2)`, `E_l = 0`; first order keeps the leading `O(1/tau')` slip and quadrupole:

    theta_g = k Theta_1,  theta_b = k v_b,  Theta_2 = 2 k Theta_1/(5 Gamma),  E_2 = Theta_2/9,
    Pi = Theta_2 + E_2 = 10 Theta_2/9,
    S = (R/(1+R)) [ k^2 ( (Theta_0 - 2 Theta_2)/3 - c_b^2 delta_b ) + H theta_b ] / Gamma,
    Theta_0' = -theta_g/3 + Phi',
    Theta_1' = ( k^2 Theta_0 + k^2 Psi - Gamma S ) / k,
    delta_b' = -theta_b + 3 Phi',
    theta_b' = -H theta_b + c_b^2 k^2 delta_b + k^2 Psi + (Gamma/R) S,
    E_0'     = -k E_1 - Psi' + Gamma sqrt(6) Pi,
    E_1'     = k(E_0 - 2 E_2)/3 + k Psi,
    delta_c' = -theta_c + 3 Phi',  theta_c' = -H theta_c + k^2 Psi,

with `Theta_2`, `E_2` algebraic (they enter only through `S`, `Pi` and the slip term of `Psi`).
This is the standard first-order expansion: the `Gamma S` term is exactly the Silk-damping
channel, and it reduces the sound speed to `c_s^2 = 1/(3(1+R))` identically (the slip and the
`Theta_0` term combine to that value).

**(c) The switch.** At `tau' = tau_tc_line` the state is seeded from the same first-order
relations — `Theta_2 = 2k Theta_1/(5 Gamma)`, `E_2 = Theta_2/9`, the baryon velocity from the
algebraic slip (`theta_b = k Theta_1 - S`, with `S` the expression of (b) evaluated at the switch
epoch), `Theta_l = E_l = 0` for `l >= 3` — so the transition is continuous to `O(1/Gamma^2)`, and
then the full hierarchy of (a) is integrated.

**(d) The adaptive time step.** Explicit RK4 is stable only for `dt * lambda_max < 2.8`, and the
stiff rates of the full hierarchy are `Gamma(1 + 1/R)` (the slip relaxation), `Gamma` (the
quadrupole and polarization damping) and `Gamma sqrt(6) x O(1)` (the `E_0`-`Pi` coupling). The
step is therefore

    dt = min( dtmax, 0.1 * 2 pi / max(k), cfl / (Gamma (1 + 1/R)) )   in the full phase only,
    dt = min( dtmax, 0.1 * 2 pi / max(k) )                            in the tight-coupling phase,

with **cfl = 0.25** for every graded run. The tight-coupling phase is not stiffness-limited (its
RHS carries `S` algebraically and no `Gamma` damping), so the guard applies only after the switch.
`dtmax = 0.2 Mpc` (production) and `0.1 Mpc` (high accuracy), as frozen in the predecessor.

**Why this scheme and not the alternatives (printed here, before the runs).**
(i) *First-order slip, not a switch line of 40-100.* `tau_tc` is the value of `tau'` at which the
switch fires. In this history `tau'` **peaks at 29.0 /Mpc** — at `z = 8000`, the top of the
recombination table (development measurement on the reference lane's own `x_e(z)`: `tau'` is
monotone below `z = 8000` and 29.02 there) — so a line of **40-100 never fires**: the switch would
sit at the table's first entry, at `z = 8000`, and gain nothing. The resolvable lines are 2-10, and
there the zeroth-order truncation is what carries the measured 366 % / 53 %. The first-order system
keeps exactly the term that is missing.
(ii) *Not an implicit/exponential integrator swap.* Once the stiffness is respected by (d) the
explicit RK4 is stable, and swapping the integrator would invalidate the frozen K2 control (which
tests the RHS against the trajectory of *this* integrator).
(iii) *Adaptive dt, not a globally tiny dt.* The stiffness guard is needed only in the full phase;
a global `dt < 2.8/Gamma_max` would cost ~6e5 steps per run at `Gamma_max = 30` and buys nothing
(measured in development: 594,184 steps for one N_k = 60 run, 323 s).

**(e) Settings (the C1 pair, frozen).**
- **Production:** N_k = 120 log-spaced k in [3e-5, 0.22] /Mpc, `l_max = 500`, `tau_tc_line = 2.0`,
  `dtmax = 0.2`, `cfl = 0.25`.
- **High accuracy:** N_k = 240, `l_max = 700`, `tau_tc_line = 6.0`, `dtmax = 0.1`, `cfl = 0.25`.
- **Convergence sweeps:** (i) N_k in {60, 120, 240} at `l_max = 500`, `tau_tc = 2.0` (production
  step); (ii) `l_max` in {350, 500, 700} at N_k = 120, `tau_tc = 2.0`; (iii) the switch line
  `tau_tc` in {2, 4, 6, 10} at N_k = 120, `l_max = 500` with `dt = 0.05` for the sweep only (the
  frozen-k instrument). The convergence order is estimated per multipole band (l = 2..100,
  100..350, 350..700) from the successive differences, as frozen in the predecessor section 6.
- Every setting uses the same k range and physics; only the named quantity moves. Both footings
  run and must be bit-identical (stated identity, never pooled).

## 4. This lane's own instruments (frozen before the runs)

- **T1 (the switch instrument; the lane's headline).** At the frozen `k_f = 0.05 /Mpc` (the
  production grid column nearest 0.05: `k = 0.04929378755478858`), for `tau_tc` in {2, 4, 6} and
  the reference `tau_tc = 10` (all at `dt = 0.05`, single-k runs, `l_max = 900`):

      E_tc(tau_tc) = max over l in [560, 820] with |Delta_l^(10)| >= 0.10 * max_{band}|Delta_l^(10)|
                     of | Delta_l^(tau_tc) / Delta_l^(10) - 1 |

  with the raw all-l maximum printed beside it. The `>= 10 % of band maximum` filter is frozen
  because `l = 560..820` spans the zero crossings and the exponential tail of `Delta_l` at this k
  (`k eta_0 = 697`; CAMB's own transfer at the same k is 0 above l ~ 700), where a ratio of two
  near-zero numbers is not a measurement — the same defect the predecessor recorded for its
  l = 2..20 band (D11 iv). **Line: E_tc(2) <= 0.05 and E_tc(6) <= 0.05.** The 5 % line is
  pre-declared as *the level at which the switch stops being the dominant term* (a 5 % transfer
  error at l ~ 600 is ~1.2 cosmic-variance units in D_l, so it cannot by itself deliver C1 <= 0.1);
  C1 keeps its own 0.1 line and is graded separately. Nothing here replaces a frozen threshold.
- **T2 (the switch at fixed N_k, as a C1-type statistic).** The frozen C1 statistic between the
  production settings and the same settings with only `tau_tc_line` raised to 6.0 (N_k = 120,
  `l_max = 500`, `dtmax = 0.2`). **Line 0.1**, the C1 line, because it is the C1 metric.
- **T3 (superhorizon evolution).** For k = 1e-3, 3e-3, 1e-2 /Mpc (this code's own solutions,
  `L = 50`, `Lnu = 10`, production physics): `(Theta_0+Psi)/zeta` at `k eta = 0.3, 0.6, 1.0` and at
  `eta_rec`, the frozen L1(c) ratio, and the drift across `k eta = 0.3 -> 1.0`. **Reported beside
  it: the analytic tight-coupling superhorizon expectation**, `(Theta_0+Psi) ~ C_0 exp(-(k eta)^2
  c_s^2 ... )` evaluated in the same window, because `(Theta_0+Psi)` is *not* exactly conserved at
  `k eta ~ 1`: from `(Theta_0+Psi)' = -k Theta_1` with `Theta_1' = k(Theta_0+Psi)` it decays as
  `exp(-(k eta)^2/2)` in the `R -> 0` limit. The frozen L1(c) 2 % line is applied to the frozen
  ratio only; the analytic comparison is the physical reading and is reported, not graded.
- **T4 (the low-l excess).** The mean `D_l(2..10)` ratio to CAMB (the K-ISW instrument's mean
  ratio) and the same ratio at l = 2 and 10, reported for every scheme variant, to state whether
  the predecessor's 2.0-2.3x low-l excess is physical or numerical.

## 5. Words (frozen)

- **FLOOR DELIVERED** iff R1, R2, R3, R4, L1(a,b,c), L2, L3, L4, C0, C1, K-REC all pass at the
  frozen thresholds, M1 and M3 fail as predicted, K1 passes, **T1 passes**, and every twin of
  section 6 fails on content and every control passes.
- **PARTIAL (exact pass/fail table)** otherwise: the failing check is named first with its measured
  value and its threshold printed separately; the table is complete.
- **OPEN (exact residual)** if the scheme cannot be run stably at the frozen settings (divergence,
  non-finite C_l), with the residual (settings, measured blow-up, step count) printed.
- A twin that passes means the criteria were wrong: say so in DEPARTURES.md and grade the row it
  guards NO VERDICT. A control that fails blocks the row it guards.
- Numbers are never adjusted to meet a line; a threshold is never moved after a run. Any correction
  of a criterion that was wrong as written is a DEPARTURES entry recorded before the graded number
  it affects.

## 6. Twins and controls (frozen predictions, written before the runs)

**Twins (each must FAIL on content: max_l |C_l^X - C_l^prod|/(C_l^prod cv) > 0.1, TT, at the
production settings unless stated).**

- **X1 (the switch is required).** The tight-coupling phase is disabled (`eta_tc = 0`: the full
  hierarchy from `eta_start`, adaptive dt, same physics). Predicted: a different C_l (and, if the
  stiffness guard is removed, divergence); the measured shift must exceed 0.1 cv.
- **X2 (the slip sign is required).** The sign of `S` in the first-order system is flipped
  (`S -> -S` everywhere, including the switch seeding). Predicted: the acoustic amplitude and
  phase move; shift > 0.1 cv.
- **X3 (the momentum-conserving drag is required).** The legacy photon drag sign
  (`+Gamma(Theta_1 - v_b)`, the reference implementation) is restored with the first-order slip
  otherwise unchanged. Predicted: shift > 0.1 cv, and the superhorizon drift (T3) is worse.
- **X4 (the first order is required).** The **zeroth-order** tight-coupling phase (`Theta_l = 0`,
  no slip) at `tau_tc = 2.0`, everything else improved. Predicted: **T1 fails** (the predecessor's
  366 % class) — the direct test that the first-order terms are load-bearing.

**Controls (each must pass).**

- **C-A (the harness is faithful).** The **unmodified reference engine**
  (`qw5_boltz2_solve.Solver` as committed, driven by this lane's harness) reproduces the committed
  `QW5_BOLTZ2/qw5_boltz2_prod.json` TT to <= 1e-12 relative at the production settings.
- **C-B (K1 no-op)** on the improved scheme: the same settings twice, TT relative difference
  <= 1e-10.
- **C-C (K2)** the improved RHS against a 4th-order difference of its own trajectory, <= 1e-8.
- **C-D (L4)** the Lean DRV1 reductions at 1e-12, the record MUTATE failing as predicted.

## 7. Deliverables

`FROZEN_CRITERIA.md` (this file, alone first); `REPORT.md`; `DEPARTURES.md`; `SOURCES.md`;
`qw5_tc_recomb.py`, `qw5_tc_rhs.py`, `qw5_tc_solve.py` (the engine, self-contained, with the
scheme of section 3); `qw5_tc_conv.py` -> `conv.out`, `conv.json` (section 3e sweeps and T1);
`qw5_tc_checks.py` -> `checks.out`, `QW5_TC_SWITCH_results.json` (the full inherited battery plus
T1-T4); `qw5_tc_sw_cons.py` -> `sw_cons.out`; `qw5_tc_cambref.py` -> `camb_ref.out` (the CAMB 1.6.6
reference at the record's parameters); twins under `twins/` and controls under `twins/controls/`,
each with its own `.out` capture. Scratch stays in `_scratch/` and is NOT committed. Every file ends
with the termination line. No absolute paths in committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
