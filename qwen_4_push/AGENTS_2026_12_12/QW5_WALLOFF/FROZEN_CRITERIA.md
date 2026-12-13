# QW5_WALLOFF FROZEN CRITERIA — what the action supplies at the wall U(y) -> a0 (2026-12-12)

Committed ALONE first, before any script, run or number of this lane exists. Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* are FITTED. Two
footings, never pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`.

## 0. The frozen question

The wall-off arms (`MS` exact rank charge, `MSC` CIC, QW5_G0B_POST D7) terminate at
`log M_b = 9` with `r_min < 1e-3 kpc` at `t = 0.6938 / 0.6939` TU, before the record's
`R_3` exists. Their open step is named there as *"a regularization of `U(y) -> a0` that
the action supplies (not a device)"*. This lane answers, in three parts:

1. **Where exactly** does the wall truncate the dynamics: which term of the reduced
   force, which limit of it, on which shell, and what the device's own arithmetic
   (`np.clip`, the reflection) does at that point. Measured, not asserted.
2. **What the action itself supplies there.** Three candidates are frozen in section 2:
   the exact W-law continuation, the multiplier/clock slot, the pressure channel. Each is
   decided by exact algebra or by a stored number; exactly one mechanism is derived into
   a closed form with its properties stated.
3. **Whether the derived object cures the termination** in the frozen device at
   `log M_b = 9`, and what `D_3` does when the 9.0 cell exists (the benchmark at
   `log M_b = 10.75` is formable only with all three cells).

The three frozen outcomes, exactly: **REGULARIZATION DERIVED + TERMINATION CURED
(numbers)** / **NO-GO (the action cannot supply one — proof)** / **OPEN (exact step)**.
The decision rule is mechanical and is stated in section 6 before any number exists.

## 1. The wall, as the record writes it (read-only, quoted)

- Device `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5`:
  - line 43: `U = lambda y: a0 * y / (a0 - np.abs(y))`;
  - line 80: `y = np.clip(L.G * mp / r ** 2, -0.999999 * a0, 0.999999 * a0)`;
  - line 81: `g = g + U(y)`;
  - lines 84-88: the reflection radius `rw = max(sqrt(G m/a0) * FW, RS)`, `FW = 1.2`,
    `RS = 0.3` kpc, `m = max(MX - (4 pi/3) nbar(t) r^3, 0)`;
  - lines 103-115: `hit = rn < rw`; `rn[hit] = 2 rw[hit] - rn[hit]`,
    `vh[hit] = np.abs(vh[hit])`; A1's energy correction `ECORR` re-sets the outgoing
    speed from the step's work.
  - Equation (FLD1 FROZEN_CRITERIA section 1):
    `r'' = -G M_b s(t) r/(r^2+eps^2)^{3/2} - G M_X/r^2 - (4 pi/3) G rho_b(t) r
    + Omega_L H0^2 r + U(G [M_X - (4 pi/3) nbar(t) r^3]/r^2)`.
- The record's own law sector, `fable52_push/COL1_clock_collapse/col1_lib.py` at
  `899241a0f8`: `J(s) = (a0^2/K)[s/a0 - ln(1 + s/a0)]`, `Jp(s) = (a0/K) s/(a0+|s|)`, and
  the docstring's statement `J(s)` is *the Legendre maximum of P.A - W(K|P|)*, with the
  `flip` arm's `W = (a0^2/K)(-K p/a0 - log1p(-K p/a0))`. COL1's frozen criteria line 24:
  *flux cap `|K P| < a0`*; line 102: `omega^2 = -d/dr[-g_b - y + U(y)]`, `X14's
  2 a0 x^2/[r (1-x)^2]`.
- The wall-off arms: QW5_G0B_POST `FROZEN_CRITERIA.md` section 1, S1 (position-only
  `Q_tot(r)`), S2 (reflection off, `rn < 0` mirrored), S3 (pressure, separate). The
  termination is that lane's D7: `MS` 468 / 471 steps, `MSC` 464 / 467, both footings,
  `stop = NONFINITE_OR_RMIN`, `t = 0.6938 / 0.6939` TU, `r_min = 9.87e-4 / 9.84e-4` kpc.
- The same device at the fold surface: QW5_G0B_SURFACE (commit `7c7dc42cc4`), whose named
  open step is *"wall-off regularization"*. The pressure channel's stored verdict is
  QW5_G0B_POST's: `P` and `P10` complete and **do not remove the device's fold**.

## 2. The three candidate sources, and how each is decided

**C1 — the exact W-law continuation beyond the wall.** Is the pole at `|y| = a0` an
artifact of the parametrization? The record's `W` is `W(u) = u - ln(1+u)` with
`u = -K|P|/a0` (equivalently `(a0^2/K)(-Kp/a0 - ln(1-Kp/a0))`), whose real domain is
`u > -1`. Frozen tests (all literal, sympy):
  - (a1) `K|P| = a0 s/(a0 + s)` for every finite `s >= 0`, hence `K|P| < a0` strictly;
  - (a2) the inverse of (a1) is `s = a0 y/(a0 - |y|) = U(y)` on `|y| < a0`;
  - (a3) `K W'(K p) = a0 |y|/(a0 - |y|) = U(y)`, i.e. the force law IS the Legendre
    derivative of the record's own `W`;
  - (a4) the analytic structure of `W(u) = u - ln(1+u)`: `W = -ln eps + O(eps)` and
    `W' = 1/eps - 1 + O(eps)` as `u = -1 + eps -> -1^+`, so `u = -1` is a logarithmic
    branch point; no real-analytic continuation exists across it.
  - Decided word: **C1 REFUTED** (the pole is intrinsic to `W`, not a parametrization
    artifact) iff (a1)-(a4) all hold literally; **C1 DERIVED** iff a real continuation
    crosses `u = -1` with finite `W`, `W'`.

**C2 — the multiplier/clock slot.** `h` is the Lagrange multiplier of the record's
reduced action (`L = mu^2 h^2/(2K) + J(|grad h|) - |grad Phi|^2/(2K) - rho_b Phi`), and
the Gauss relation `div P = mu^2 h/K - source` carries the bound `|K P| <= a0`. Frozen
statements to decide:
  - (b1) the flux map `s -> K P` is a strictly increasing bijection
    `(-inf, inf) -> (-a0, a0)` (literal: (a1) for one sign, its odd extension for the
    other);
  - (b2) at `|K P| = a0` the field `h` is not `C^1` (`|grad h| -> inf`), so the saturation
    set is a free boundary and the action's extremum lies in the closure `|K P| <= a0`;
  - (b3) on the saturated set the shell force is the constraint's multiplier, not a
    value of `U(y)`.
  - Decided word: **C2 = the action's supplied slot** iff (b1)-(b3) hold; the exact
    force it supplies is the object derived in section 3, or the statement that none
    exists.
  - The clock slot's own exact object: for a shell of instantaneous enclosed charge
    `m`, `y = G m/r^2`, `r_Q = sqrt(G|m|/a0)`. The law sector's self-force is
    `-y + U(y)`; the frozen derivation target (section 3) is its exact potential.

**C3 — the pressure channel.** The action's own fluid slot supports a pressure with the
critical value `c_s^2 = 6.494e-7 / 6.043e-7` (local units; 131 / 133 m/s; QW5_FORMATION_CONT
T2(ii)). It is already measured in the device: `P` and `P10` complete all six cells and
**do not remove the fold** (QW5_G0B_POST section 3). Frozen: C3 is **NOT the wall's cure**;
no new pressure run is made in this lane, and the stored `P`/`P10` numbers are quoted with
their lane's commit. It is a channel with a measured negative answer, not an unexplored
candidate.

## 3. The frozen derivation target: the exact barrier (EB)

Every statement below is either a literal sympy identity or an exactly stated analytic
fact; there are no fitted constants and nothing is tuned. `m` is the device's own
instantaneous enclosed charge, `m = Q_tot(r) - (4 pi/3) nbar(t) r^3`; `y(r) = G m/r^2`.

- **D1 (potential).** The law sector's self-force `F(r) = -y(r) + U(y(r))` is exactly
  `-d/dr V_eff(r)` on the admissible branch:
  - `m > 0`, `r > r_Q = sqrt(G m/a0)`:
    `V_eff(r) = -G m/r + (G m/r_Q) artanh(r_Q/r)`
    (the real branch; `artanh(r/r_Q)` is complex for `r > r_Q` and is NOT used);
  - `m < 0`, `mu = |m|`, `r_Q = sqrt(G mu/a0)`:
    `V_eff(r) = +G mu/r - (G mu/r_Q) artanh(r_Q/r)` for `r > r_Q`, and
    `V_eff(r) = +G mu/r - (G mu/r_Q) artanh(r/r_Q)` for `0 < r < r_Q`
    (the two branches of the same antiderivative; each side is checked literally,
    with the branch point at `r = r_Q`).
  Frozen check: `simplify(diff(V_eff,r) + F) == 0` on each branch.
- **D2 (positivity / barrier).** `m > 0`: `V_eff` is `C^inf` on `(r_Q, inf)`, strictly
  decreasing (`V_eff' = -F < 0`), `V_eff -> +inf` as `r -> r_Q^+`, `V_eff -> 0^+` as
  `r -> inf`, and `V_eff(r) > 0` on the whole branch (positivity; there is NO zero
  `r_0`): the barrier's height is infinite at its foot and positive everywhere outside
  it, so every trajectory on the branch has `E > 0`. `m < 0`:
  `V_eff -> +inf` as `r -> 0^+`, `V_eff -> -inf` as `r -> r_Q` from either side,
  `V_eff -> 0^-` as `r -> inf`: no turning point exists, the cap is a **sink**.
  Frozen check: the four limits and the sign of `V_eff'` on each branch (sympy), and
  `V_eff > 0` on `(r_Q, 2 r_Q)` and `(r_Q, 1e3 r_Q)` numerically to `1e-12`.
- **D3 (conservation).** For fixed `m > 0` the exact first integral
  `E = v^2/2 + V_eff(r)` is constant along every trajectory with `r > r_Q`; the turning
  point `r_t(m, E)` is the unique root of `V_eff(.) = E` on `(r_Q, inf)`, strictly
  decreasing in `E`, with `r_t -> r_Q^+` as `E -> +inf` and `r_t -> inf` as `E -> 0^+`.
  An exact reflection is `v -> -v` at `r = r_t` with `E` unchanged (elastic:
  `|v_out| = |v_in|`, no energy inserted). No `ECORR`-type correction is needed.
  Frozen check: the root is unique and monotone (sympy derivative), and a 1-D numerical
  integration (control C3) conserves `E` to `<= 1e-10` relative over `1e4` steps.
- **D4 (continuity / no penetration).** `r_t(m,E) > r_Q` for every finite `E`, so no
  real trajectory reaches `r <= r_Q`: the `artanh` branch is complex there and the
  reduced reduction has no real solution. The action supplies an **exclusion radius**,
  not a force continuation. The limit `E -> inf` gives the hard-wall limit `r_t -> r_Q`;
  a finite-energy trajectory turns strictly outside it.
- **D5 (the saturated-flux statement, exactly stated).** At `|K P| = a0` the action's
  h-functional is stationary only in the closure `|K P| <= a0`; the saturation set is a
  free boundary on which `|grad h| = inf`, so the force on a shell there is the
  constraint's Lagrange multiplier (the normal stress), not `U(y)`. This lane states
  D5 exactly and does not build the free-boundary solver; if a graded number needs it,
  the word is OPEN with that step named.
- **D6 (what the frozen device's wall is, measured).** The device's reflection at
  `rw = FW sqrt(G m/a0)` (FW = 1.2) sits at `y = a0/FW^2 = 0.694 a0`, i.e. *inside* the
  admissible branch, not at the barrier: it reflects before the action demands it. The
  frozen measurement: at each reflection of the null arm, the energy jump of the exact
  first integral `|E(after) - E(before)| / |E(before)|` (with `E` from D3, `m` = the
  shell's own label charge) — a number, reported, not a threshold on the device.

## 4. The frozen implementation: the arms

All arms are the frozen device (`fld1_shells.py` at `0d9227c7d5`) driven by this lane's
own copy of QW5_G0B_POST's insertion engine (`qw5_post_engine.py` at its content commit),
with S1 (`Q_tot`), S2 (wall off, `rn < 0` mirrored) unchanged. Only the reflection hook
is replaced. The substitutions below are fixed now, before any run.

- **`B` (control)** — the frozen null arm, unchanged: isolates that this lane's engine is
  the device. Compared bit-for-bit with the stored QW5_G0B_POST `_scratch/run_B_*_M9.json`
  (read-only).
- **`MSD` (diagnostic)** — the `MS` arm plus a per-step trace of the innermost shells:
  `r_min`, its shell's `y`, `U(y)`, `-y`, `-G Q/r^2`, the background terms, `m` for that
  shell, the two clip flags `|y| >= 0.999999 a0`, `dt`, `r_Q` of that shell, and the
  count of `r < r_Q` events. Writes the last 200 steps and the event record. Its only
  grading is the mechanism table of section 5; it produces no physics word by itself.
- **`EB` (primary, derived)** — `MSD`'s dynamics with the barrier reflection of D3
  implemented exactly: at every step, for every shell with `m_i > 0`, compute
  `E_i = v_i^2/2 + V_eff(r_i; m_i)` and `r_t,i` = the unique root of `V_eff(.;m_i) = E_i`
  (vectorised Newton/bisection on `u = r/r_Q > 1`, frozen: 60 bisection halvings or
  Newton to `1e-12` relative); if the position update gives `r_new < r_t,i`, set
  `r_new = r_t,i`, `v_new = 0` and count a turn. Shells with `m_i <= 0` are NOT
  reflected (D2: no turning point exists) and are mirrored at `rn < 0` as in `MS`.
  No `ECORR`, no `np.clip` in the force's `y` (the barrier replaces both).
- **`EBQ` (bracket)** — the same with the hard exclusion at `r_Q` instead of `r_t`
  (the `E -> inf` limit of D4): `r_new < r_Q` -> `r_new = 2 r_Q - r_new`, `v -> -v`.
  Reported beside `EB`, never grade-setting.
- **`EBK` (bracket)** — `EB` with the turning point multiplied by `kappa_r = 1.01`
  (a 1 % buffer, the sensitivity of the cure to the root tolerance). Reported only.
- **`EBF` (twin T4's arm)** — `MS` with the frozen device's wall restored exactly
  (`rw = max(1.2 sqrt(G m/a0), 0.3)`, `ECORR` on). Its claim is *"the device's 1.2 r_Q
  wall is the action's turning point"*; it must fail D6's identity.
- **`EBC` (twin T3's arm)** — `MS` with the `np.clip` removed and no reflection. Its
  claim is *"removing the clip alone cures the termination"*; it must fail by producing
  a non-finite state or by stopping at or before `MS`'s stop time.

Mass cells: `log M_b = 9` (the D7 cell) for every arm and both footings; `10.45` and
`11.5` for `EB` only (six graded cells). `t_on` (pressure) is not used by any arm here.

## 5. The mechanism table (diagnostic, frozen columns)

At `MSD`'s stop, printed per footing: the stopping shell's `r`, `y/a0`, `U/a0`,
`(-y+U)/a0`, `-G Q/r^2/a0` and `-G M_bar/r^2/a0`, `m/M_sun`, `sign(m)`, whether
`|y| >= 0.999999 a0` (clip active), whether `r < r_Q`, whether the stop is a centre
passage (`rn < 0` mirrored) or a genuine plunge, `dt`, and the same quantities one
output frame earlier. The mechanism is classified mechanically into exactly one of:

  - **M1** the positive-charge cap: `m > 0`, `r -> r_Q^+`, `U -> +inf` (the barrier);
  - **M2** the negative-charge cap: `m < 0`, `r -> r_Q^+`, `U -> -inf` (the sink);
  - **M3** the clip: `|y| >= 0.999999 a0` at the stop, so the device's `np.clip` — not
    the equation — sets the force;
  - **M4** a centre passage with `r_Q` small (`|m|` small): the stop is kinematic.

The classification is by the printed numbers alone, with the rule: M3 if the clip flag
is set at the last finite step; else M1 if `m > 0` and `r <= 1.5 r_Q`; else M2 if
`m < 0` and `r <= 1.5 r_Q`; else M4.

## 6. The decision rule (fixed now)

Let **P1** = D1-D4 all PASS and D5 exactly stated; **P2** = `EB` completes every graded
cell (`stop` not `NONFINITE_OR_RMIN`, `r_min > 0`, `t` reaches `t_end`); **P3** =
conservation closes (`EB`'s barrier energy book: every reflection has
`|dE| <= 1e-10 |E|`; label charge exact by construction; the count ledger residual
`<= 1e-12` over the graded cells); **P4** = the mechanism table (section 5) is one of
M1-M4 with its numbers printed.

- **REGULARIZATION DERIVED + TERMINATION CURED (numbers)** iff P1 and P2 and P3 and
  P4 with the measured mechanism M3 (the device's clip) or M1 (the barrier), and the
  barrier is the decided cure. The word is scoped: *the reduced law sector of action
  (A), the FLD1/CSD1 device, the wall-off S1 arms, per footing*, and it claims nothing
  about the record's gate words.
- **NO-GO (the action cannot supply one — proof)** iff P1 holds and either (i) the
  measured mechanism is M2 (the negative-charge cap: `V_eff` has no turning point,
  D2's sink is the exact statement) and `EB` therefore cannot complete, or (ii) the
  derivation itself shows `V_eff` has no real branch at the termination. The proof is
  D2/D4 plus the mechanism table; no cure is claimed.
- **OPEN (exact step)** otherwise — in particular if M4 (a kinematic passage that the
  action's barrier does not govern), or if D5's free boundary is load-bearing, or if
  the cure completes only with a bracket (`EBQ`/`EBK`) and not with the exact `EB`.
  The named step is then the exact object that is missing.

`D_3` is reported, not gated: at the record's own `R_3(t)` surface, QW4's bilinear
benchmark in `(log M_b, z)` over the 9 / 10.45 / 11.5 cells at `log M_b = 10.75`,
`z = 0.3`, both footings, against the frozen `0.08570` canonical / `0.07770` alt. The
frozen MOVED band is QW5_G0B_POST's 5 %; the target 1 is FAIL unless `D_3 >= 1`. A
`D_3` movement does not change the section's word.

## 7. Twins and controls

Each twin must FAIL on content; each control must COMPILE (`python3 -m py_compile`) and
PASS. A twin that passes means these criteria were wrong and is declared in
DEPARTURES.md.

| id | script | claim it defends | must fail by |
|---|---|---|---|
| T1 | `twins/T1_param_artifact.py` | "the pole is a parametrization artifact: `a0 y/(a0 - y)` without `|y|` continues the force smoothly past `y = -a0`" | the literal difference `a0y/(a0-y) - a0y/(a0-|y|) = 2 a0 y^2/(a0^2-y^2)` is nonzero for `y != 0`, and the no-`|y|` map sends `|grad h| -> -a0`, not `-inf`, as `y -> -inf` |
| T2 | `twins/T2_sign_flip.py` | "the cap's self-force is attractive: `-y - U(y)`" | the energy test: `E` grows without bound along the 1-D integration (`|dE|/|E| > 1e-3`), and D2's sign is violated |
| T3 | `twins/T3_clip_only.py` | "removing `np.clip` alone (no reflection) cures the termination" | `EBC`'s run is non-finite or stops at `t <= MS`'s stop time; `r_min` not cured |
| T4 | `twins/T4_device_wall_exact.py` | "the device's `1.2 r_Q` wall IS the action's turning point" | D6's measured energy jump at the device wall is `> 1e-6` relative, while `EB`'s is `<= 1e-10` |
| C1 | `twins/controls/C1_null_repro.py` | the engine is the device | bit-identical reproduction of the stored `B` run, `9.0`, both footings (max rel dev `<= 1e-6`; expected `0.0`) |
| C2 | `twins/controls/C2_algebra.py` | D1-D5's literal identities | all sympy residuals exactly `0`; exit 0 |
| C3 | `twins/controls/C3_energy.py` | D3's exact first integral | `|dE|/|E| <= 1e-10` over `1e4` RK4 steps in the exact barrier |
| C4 | `twins/controls/C4_force_identity.py` | `EB`'s force array equals `MS`'s at the initial data | bit-identical (`0.0`), the only change is the reflection hook |
| C5 | `twins/controls/C5_hardwall_limit.py` | `EBQ` is the `E -> inf` limit of D4 | the energy error of a `kappa r_Q` reflection scales to `0` as `kappa -> 1` (measured `1.2, 1.1, 1.01, 1.001`; monotone, `<= 1e-3` at `1.001`) |

## 8. What is not claimed

Nothing here is evidence about 5.41, about L*, about kappa, or about any observed
object. No record file, gate word, label or scorecard entry is touched. The pressure
channel is quoted from its stored run, not re-run. The free-boundary (saturated-flux)
solver of D5 is not built; if the graded path needs it the word is OPEN. The `D_3`
numbers are the record's own surface and QW4's own benchmark, re-measured; they are not
a new statistic. The scope of any PROVED/ DERIVED word is only what D1-D5 establish:
the law sector of the reduced static action (A) as the record writes it, radial, thin
shells, one independent ODE per shell, the FLD1/CSD1 device's own integration and
background.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
