# QW6_BOLTZ3_RECONCILE FROZEN CRITERIA — the record-level factor-3 repair, the k-quadrature upgrade, and the re-measured C_l lines

Committed ALONE, before any script, number or output exists in this folder
(`git log --oneline -1 -- qwen_4_push/AGENTS_2026_12_12/QW6_BOLTZ3_RECONCILE/FROZEN_CRITERIA.md`).
TEST lane, quarantined. Adopts nothing, relabels nothing, changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled. **No a0 enters this lane**
(the Boltzmann step is GR plus the record's own B2 fit): both footings give bit-identical C_l, a
stated identity by construction, never a pooled average. No network. No fabricated numbers. An
honest FAIL is a deliverable.

This lane is the successor of `QW5_TC_SWITCH` (wave 2026-12-12, **PARTIAL**) and executes its
REPORT section 9 items 1-3: the record-level l = 0 / l = 1 equation reconciliation (its D2/R9
finding), the k-quadrature upgrade, and the re-measurement of the frozen C_l lines. The record's
published equations are **NOT** edited: the repair lives in this lane's own correction module
(`qw6_b3_correction.py`), loaded over a verbatim copy of the predecessor engine.

## 1. The frozen question

Does the record-level factor-3 reconciliation of the two phases' l = 0 / l = 1 equations — both
phases written in one normalisation, the exact Legendre moments — deliver the four frozen lines
**C1 < 0.1, L3 corr > 0.98, K3 < 1e-3, K-ISW corr > 0.95** against CAMB 1.6.6, once the
k-quadrature is carried beyond first order? A line that fails is named first with its measured
value and its threshold printed separately.

## 2. The frozen diagnosis — the one-line equation diff (measured, not asserted)

As measured by `QW5_TC_SWITCH` section 4 (reproduced by this lane's P1 instrument before the
repair, and required to reproduce it):

```
tight coupling :  dTheta_0 = -theta/3 + Phi'        theta' = k^2 Theta_0             + k^2 Psi
full hierarchy :  dTheta_0 = -theta   - Psi'        theta' = k^2(Theta_0 - 2Theta_2)/3 + k^2 Psi
```

with `theta = k Theta_1` in both, as the engine stores it. Measured `dTheta_0(full)/dTheta_0(tc)`
on the same state at the switch epoch: **3.1766 at tau_tc = 2, 3.7951 at tau_tc = 6** (the parent
measured 3.18 and 3.80); `dTheta_1(full)/dTheta_1(tc)`: **+0.4060 at 2, -0.1201 at 6**. These
ratios grow with the line, so they are not a truncation error (`O(k/Gamma)` must shrink).

**Provenance of the factor 3 (frozen here, printed in every run log).** The Legendre expansion

```
Theta(k, mu) = sum_l (-i)^l (2l+1) Theta_l P_l(mu)
```

relates the dipole coefficient to the fluid velocity by `v_gamma = 3 Theta_1`, i.e.
`theta_gamma = grad.v = 3 k Theta_1`: the `(2l+1)` normalisation puts a 3 in the l = 1 moment
(`int mu P_1 dmu/2 = 1/3`, so `int mu Theta dmu/2 = -i Theta_1` while the momentum flux
`T^0_i = (4/3) rho v_i` fixes `v = 3 Theta_1`). The tight-coupling pair above is the **fluid
conservation system** — continuity `delta_gamma' = -(4/3)theta + 4Phi'`, Euler
`theta' = k^2 delta_gamma/4 + k^2 Psi` — written for the *physical* velocity, but the engine stores
it in the slot that the full hierarchy reads as the *Legendre coefficient* `Theta_1`. One slot,
two variables, ratio exactly 3. Hence every velocity-carrying term is off by 3 when the phases
are juxtaposed: `-theta/3` vs `-theta` in l = 0, and `k^2 Theta_0` vs `k^2 Theta_0/3` in l = 1.
The two 3's cancel in the oscillator frequency (`c_s^2 = 1/3` is right in both phases) but not in
the phase relation between `Theta_0` and `Theta_1` — which is why the acoustic amplitude, the
Doppler source and the switch are all wrong while `l_A` still passes.

## 3. The frozen repair — exactly which equations change

Both phases are written in **one normalisation: the exact Legendre moments of the Boltzmann
equation**, i.e. exactly the normalisation the published full hierarchy already uses for its
`k(Theta_0 - 2Theta_2)/3` coupling, with `theta_gamma = 3 k Theta_1`.

**R1 — the temperature sector, both phases (the factor-3 repair itself).**

| equation | published | repaired |
|---|---|---|
| full l=0 | `Theta_0' = -k Theta_1 - Psi'` | `Theta_0' = -k Theta_1 + Phi'` |
| full l=1 | `Theta_1' = k(Theta_0-2Theta_2)/3 + k Psi - Gamma(Theta_1 - v_b)` | `Theta_1' = k(Theta_0-2Theta_2)/3 + k Psi/3 - Gamma(Theta_1 - v_b/3)` |
| full baryon | `theta_b' = ... + (Gamma/R)(k Theta_1 - theta_b)` | `theta_b' = ... + (Gamma/R)(3 k Theta_1 - theta_b)` |
| tc l=0 | `Theta_0' = -k Theta_1/3 + Phi'` | `Theta_0' = -k Theta_1 + Phi'` |
| tc l=1 | `Theta_1' = (k^2 Theta_0 + k^2 Psi)/k` | `Theta_1' = (A - Gamma S)/(3k)`, `A = k^2(Theta_0-2Theta_2) + k^2 Psi` |
| tc slip | `S = (R/(1+R))[k^2((Theta_0-2Theta_2)/3 - c_b^2 delta_b) + H theta_b]/Gamma` | `S = (R/(1+R))(A - B)/Gamma`, `B = -H theta_b + c_b^2 k^2 delta_b + k^2 Psi` |
| tc baryon | `v_b` slaved, `Gamma S` exchange | `theta_b' = B + (Gamma/R) S` (so `theta_b' = theta_gamma'` identically at tight coupling) |

The repaired pair is the exact-fluid limit of the same hierarchy: `Theta_0'' = -(k^2/3)(Theta_0 -
2Theta_2) - (k^2/3)Psi`, i.e. `c_s^2 = 1/3` with the standard driving `-(k^2/3)Psi` — the published
tc pair has the same frequency but the driving written for a velocity three times the coefficient
and the dipole three times the density coupling. The E sector is **left exactly as published**
(it does not feed the temperature sector); this is a scope choice, declared in DEPARTURES.

**R2 — the collisionless neutrino l = 0 / l = 1 (a stated completion, not the factor 3).** The
published engine carries **no** metric coupling in the neutrino hierarchy (`dNu = _streaming` and
nothing else): `N_0' = -k N_1`, `N_1' = k(N_0-2N_2)/3`. The repaired engine gives the same
l = 0 / l = 1 couplings as the photon sector minus the collisions:
`N_0' = -k N_1 + Phi'`, `N_1' = k(N_0-2N_2)/3 + k Psi/3`. Without it the potentials are sourced by
three different normalisations at once. Its measured effect is a twin (T2), not an assertion.
`repair="photon"` = R1 only; `repair="all"` = R1 + R2; the graded runs use `repair="all"`.

**No other equation changes**: the quadrupole/streaming recursions, the truncation, the
recombination, the background, the potential algebra (`Psi = Phi - slip`,
`Phi' = -(1/2)H dsum - k^2 Phi/(3H) - H Psi`, the slip `-3H^2 q/k^2`), the line-of-sight sources
and the visibility function are the predecessor's, unchanged. `theta = 3k Theta_1` enters the
(0-0) algebra only through the `wtheta` term of the K3 instrument and the phase-2 algebraic Phi.

## 4. The frozen k-quadrature — beyond first order, with the scheme stated

The predecessor's projection carries three defects, each measured in development before this file
was committed (DEPARTURES D2, D3; the numbers below are the measurements that motivate the scheme,
not graded results):

- **(b1) the Miller rescaling saturates.** `_bessel_core` clips the accumulated log-scale at +5
  (`np.clip(..., -700.0, 5.0)`), so every `j_l` whose scale exceeds `e^5` saturates. Against
  `scipy.special.spherical_jn`: relative error **1.8e-3 at l = 2, 3.4e-2 at l = 10, 5.5e-1 at
  l = 100, 4.8e-1 at l = 500, 1.9e+28 at l = 700**.
- **(b2) Lmax is not in the minimal-solution regime.** `Lmax = max(lmax+200, ceil(max(x))+20)` does
  not exceed `max(x)` by the buffer Miller's algorithm needs.
- **(b3) the k-quadrature is first order.** The convergence order measured by the predecessor is
  0.62-1.74 per multipole band, and successive `N_k` levels differ by 63.8-166.9 cv; the k-grid's
  `dln k = 0.0755` undersamples the Bessel phase `d(k chi) = 2 pi` at `chi = 14 Gpc`, and
  `np.gradient` gives the two end cells full weight instead of half.

**The frozen scheme (Q-k), stated before the runs.**

1. **The Bessel evaluator**: the same Miller downward recurrence, with the clip bounded at +300
   (unreachable: the true `j_l <= 1`) and `Lmax = max(lmax, ceil(x_max)) + 60`; validated against
   `scipy.special.spherical_jn` by instrument B1 (max relative error <= 1e-8 over l = 2..2100,
   `x` in the projection's own range).
2. **The k-quadrature**: the four line-of-sight sources `(S0,S1,S2,SE)` are interpolated in
   `ln k` with a cubic spline onto a grid refined by `n_ref = 16` relative to the solve grid, and
   the k integral `4 pi int dln k Delta_zeta^2 |Delta_l|^2` uses the exact trapezoid weights with
   the two end cells at half weight. The refinement is a genuine quadrature upgrade because the
   fine grid resolves the Bessel phase while the interpolated source carries the coarse grid's
   information: the error is then set by the source interpolation (measured by Q1), not by
   aliasing.
3. **The projection is exact — no Limber branch.** `eta0 = bg.eta0` (the engine's own conformal
   time today; the predecessor's projection call in the twin harness passed a hard-coded value and
   is corrected here, DEPARTURES D4). The full LOS `eta` grid is used (no thinning) in every
   graded run.
4. **Instruments, frozen**: **Q1** the same sources projected at `n_ref = 16` and `n_ref = 32`:
   per-l max relative difference over l = 2..l_max **<= 2e-3**. **Q2** `eta_thin = 1` vs `2`:
   <= 2e-3. A failing Q1/Q2 means the quadrature is not converged and the C1/K-ISW rows it
   carries are graded NO VERDICT.

## 5. The frozen grading lines

**The four lines of this lane (the floor).**

- **C1** `max_l |C_l^B - C_l^A|/(C_l^A cv)`, `cv = sqrt(2/(2l+1))`, TT, production vs high-accuracy
  settings (section 6), **< 0.1**.
- **L3** `ln D_l = c - (l/l_D)^2` fitted over l = 800..2000 on a dedicated `l_max = 2100` run:
  **correlation >= 0.98**, with the inherited `l_D > 400` and `|l_D,fit/l_D,analytic - 1| <= 0.30`
  (`k_D^-2 = (16/15) int_0^{eta_rec} d eta / tau'`).
- **K3** the (0-0) Poisson residual on the subhorizon columns (k = 0.05, 0.1 /Mpc):
  **<= 1e-3**.
- **K-ISW** D_l over l = 2..15 against CAMB: **correlation >= 0.95** and mean ratio in [0.8, 1.2].

**The inherited battery, verbatim (not re-opened, not moved).** From
`QW5_TC_SWITCH/FROZEN_CRITERIA.md` (commit `ed0969c132`) and `QW5_BOLTZ2/FROZEN_CRITERIA.md`
(commit `0296028457`): R1 `|z_rec/1090.0334067-1| <= 0.02`; R2 `|r_s/144.20504364-1| <= 0.05`;
R3 helium Saha windows; R4 `tau(1100)` in [0.5, 2.0]; K-REC every ratio in [0.90, 1.10];
L1(a) flatness <= 1.30; L1(b) level within 25 % of `A_s T_0^2` and the CAMB-own-ratio line printed
beside it; L1(c) `|ratio-1| <= 0.02`; L2 `l_A` within 15 % of 301.866, `l_peak` in [200, 260],
`l_peak/l_A` in [0.68, 0.78]; L4 the Lean DRV1 reductions at 1e-12 with L4e failing as predicted;
C0 the record's frozen CAMB check each against 0.1; K1 the same settings twice <= 1e-10; K2 the
RHS against a 4th-order difference of its own trajectory <= 1e-8; K-E the TE correlation >= 0.9;
M1/M3 fail as predicted; T4 the low-l ratios reported. Every one of these is **reported** and
graded on its own inherited line; only the four lines above decide this lane's word.

## 6. Settings (frozen)

- **Production (C1-A):** N_k = 120 log-spaced k in [3e-5, 0.22] /Mpc, `l_max = 500`,
  `tau_tc_line = 2.0`, `dtmax = 0.2`, `cfl = 0.25`, repair `all`, projection `n_ref = 16`.
- **High accuracy (C1-B):** N_k = 240, `l_max = 700`, `tau_tc_line = 6.0`, `dtmax = 0.1`,
  `cfl = 0.25`, same repair and projection.
- **L3 dedicated:** N_k = 120, `l_max = 2100`, `tau_tc = 2.0`, `dtmax = 0.2`.
- **Twins and controls:** N_k = 60, `l_max = 350`, `tau_tc = 2.0`, `dtmax = 0.2` (the
  predecessor's twin cost line, DEPARTURES D7), unless a twin's own line needs the production
  settings; each twin's shift is reported as the frozen C1-type statistic against the repaired
  production spectrum.
- Every setting uses the same k range and physics; only the named quantity moves. Both footings
  run and must be bit-identical (stated identity, never pooled).

## 7. Words (frozen)

- **PASS** iff all four lines (C1, L3, K3, K-ISW) pass at the frozen thresholds, every twin of
  section 8 fails on content, and every control passes.
- **PARTIAL (exact table)** otherwise: the failing line named first with its measured value and
  threshold printed separately, and the table complete — including which of the four lines moved
  against the predecessor's recorded values (C1 666.5, L3 corr 0.775, K3 3.812e-3, K-ISW corr
  0.717).
- **FAIL (residual diagnosis)** if no line moves and the residual is located, with the candidate
  mechanism named and measured.
- A twin that passes means the criteria were wrong: say so in DEPARTURES.md and grade the row it
  guards NO VERDICT. A control that fails blocks the row it guards.
- Numbers are never adjusted to meet a line; a threshold is never moved after a run.

## 8. Twins and controls (frozen predictions, written before the runs)

**Twins (each must FAIL on content: the frozen C1-type shift against the repaired production
spectrum > 0.1, TT).**

- **T1 — the factor 3 restored in l = 0 only.** The published tight-coupling monopole
  (`Theta_0' = -theta/3 + Phi'`) with the repaired dipole and drag: the phase instrument must
  return to 3.18-3.80 and the spectrum must shift > 0.1 cv.
- **T2 — R2 dropped.** `repair="photon"`: the neutrino l = 0 / l = 1 left as published
  (no metric coupling). Predicted shift > 0.1 cv (measured in development: 0.24-0.42 at
  l = 2..30).
- **T3 — the published full-hierarchy potential terms restored** (`-Psi'` in l = 0, `+k Psi` in
  l = 1): the driving term is 3x the fluid value; predicted shift > 0.1 cv, K-ISW and L3 worse.
- **T4 — the quadrature upgrade dropped** (`n_ref = 1`, the predecessor's `np.gradient` weights,
  the legacy Bessel clip): the projection aliases; predicted C1-type shift > 0.1 cv between the
  prod and high spectra (the predecessor's 666.5 class) — **and** L3's correlation below 0.98.
- **T5 — the factor 3 restored in l = 1 only** (the published `k^2 Theta_0 + k^2 Psi` dipole in
  the tc phase, everything else repaired): the switch discontinuity returns in the dipole;
  predicted shift > 0.1 cv.
- **M1** (the driving-term sign flipped) and **M3** (QW4's legacy recombination) inherited: M1 must
  break L1/L2's rows as before, M3 must break R1 and L2 as predicted.

**Controls (each must pass; "compile" = runs and returns its frozen verdict).**

- **C-A (the predecessor's spectrum, bit-identical).** The **unmodified** predecessor engine
  (`qw5_boltz2_solve.Solver` for `QW5_BOLTZ2`, and `qw5_tc_scheme` + `qw5_tc_solve_core` for
  `QW5_TC_SWITCH`, both read-only) driven by this lane's harness reproduces the committed
  `QW5_BOLTZ2/qw5_boltz2_prod.json` TT **bit-identically** (max relative difference 0.0).
- **C-B (the repair is off, the engine is faithful).** This lane's engine with `repair="none"` and
  the legacy projection reproduces the committed `QW5_TC_SWITCH/qw5_tc_prod.json` TT
  bit-identically. This is the "predecessor spectrum reproduced before the repair" control; it
  must pass before any repaired number is read.
- **C-C (K1 no-op)** on the repaired scheme at the production settings: <= 1e-10.
- **C-D (K2)** the repaired RHS against a 4th-order difference of its own trajectory: <= 1e-8.
- **C-E (L4)** the Lean DRV1 reductions at 1e-12, the record MUTATE failing as predicted.
- **C-F (B1)** the repaired Bessel evaluator against `scipy.special.spherical_jn` <= 1e-8.
- **C-G (Q1/Q2)** the quadrature convergence instruments <= 2e-3.

## 9. Deliverables

`FROZEN_CRITERIA.md` (this file, alone first); `REPORT.md`; `DEPARTURES.md`; `SOURCES.md`;
the engine as five modules — `qw6_b3_recomb.py`, `qw6_b3_rhs_core.py`, `qw6_b3_solve_core.py`,
`qw6_b3_scheme.py` (verbatim copies of the predecessor, so the lane is self-contained and the
controls rerunnable) and `qw6_b3_correction.py` (the repair), `qw6_b3_proj.py` (the projection),
`qw6_b3_engine.py` (the solver); `qw6_b3_phase.py` -> `phase.out`, `phase.json` (the equation
diff, the provenance, the P1 instrument); `qw6_b3_conv.py` -> `conv.out`, `conv.json` (Q1/Q2, the
settings sweep); `qw6_b3_checks.py` -> `checks.out`, `QW6_BOLTZ3_RECONCILE_results.json` (the four
lines plus the inherited battery); `qw6_b3_cambref.py` -> `camb_ref.out`; the run captures
`qw6_b3_{prod,high,K1_repeat,L3_dedicated,M1_sign,M3_legacy}.json`; twins under `twins/` and
controls under `twins/controls/`, each with its own `.out` capture. Scratch stays in `_scratch/`
and is NOT committed. Every file ends with the termination line. No absolute paths in committed
outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
