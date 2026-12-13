# QW5_WALLOFF — the record's wall-off "termination" is its own `r_min` guard; the wall is the device's clip, and the action's exact barrier cures the D7 cell

**Word: OPEN (exact step) lane-wide under the frozen six-cell rule; REGULARIZATION DERIVED
+ TERMINATION CURED (numbers) at the D7 cell `log M_b = 9`, both footings.** The frozen
question had three parts.

1. **Where does `U(y) -> a0` truncate the dynamics?** Measured: in the frozen wall-off arm
   it never does. The `MSD` stop at `log M_b = 9` is the inherited `r_min = 1e-3 kpc`
   guard, at `r/r_Q = 1.75 / 1.90` and `|y|/a0 = 0.327 / 0.277` — far from the pole, clip
   inactive. The *wall* event is the device's `np.clip` at `|y| >= 0.999999 a0`, reached
   only with the guard removed (`MSD` rerun at `WA_RMIN = 1e-9`: `r/r_Q = 0.989 / 0.987`,
   `|y|/a0 = 1.022 / 1.026`, `U(y)` has no real branch, `np.clip` sets the force).
2. **What does the action supply there?** Not a continuation past the pole: the record's
   `W(u) = u - ln(1+u)` has a logarithmic branch point at `u = -1`, so **C1 is REFUTED**;
   the pole is intrinsic. The action supplies the exact first integral of the admissible
   branch, `V_eff = -Gm/r + (Gm/r_Q) artanh(r_Q/r)`, with its unique turning point
   `r_t(m,E) > r_Q`, positivity, conservation and exclusion (D1-D4; control C2 passes
   23/23 exact identities). It supplies an **exclusion radius**, not a force beyond `a0`;
   the multiplier's free-boundary stress is stated exactly (D5) but not built. The
   pressure channel is quoted from its stored negative (C3), not re-run.
3. **Does it cure the termination?** At the D7 cell, **yes, with numbers**: `EB`
   completes both footings to `t_end` (z = 0) with `stop = None`, `r_min = 1.30e-2 /
   9.42e-3 kpc`, 108,583 / 87,875 exact barrier reflections, per-reflection energy jump
   `<= 3.8e-14`, exact count-ledger residual `2.6e-15 / 6.5e-15`, and label charge exact
   to `4.4e-16`. The six-cell frozen rule is not met: the `10.45` and `11.5` cells cannot
   complete because the law-sector turning point is not the **full-force** turn there —
   the softened baryon's gravity at kpc radii overwhelms `U`, and the frozen reflection
   pins 2-132 shells per step (measured: 13.7M reflections at 10.45 canonical, 99M at
   11.5 canonical; captured in `qw5_wa_heavy.out`). The exact step is named in section 7.
   The frozen `D_3` bench at `10.75` is therefore **not formable**; the D7-cell `D_3` is
   reported beside it.

The lane changes no gate word, adopts nothing, and pools no footings. `kappa = 1/2`,
`5.41` and `L*` are FITTED. Every number below is produced by `qw5_wa_engine.py`,
`qw5_wa_analyze.py`, the twins/controls, or read from a committed file named in
`SOURCES.md`. Frozen criteria committed alone first at `4cbb32c802`; the result commit is
the one carrying this file.

## 1. The frozen question and what was run

The wall-off arms (`MS` exact rank charge, `MSC` CIC; QW5_G0B_POST D7) stop at
`log M_b = 9` with `r_min < 1e-3 kpc` at `t = 0.6938 / 0.6939 TU`, before the record's
`R_3` exists. The record named the open step *"a regularization of `U(y) -> a0` that the
action supplies (not a device)"*. This lane:

- reads the device (`fld1_shells.py` at `0d9227c7d5`) and the law sector
  (`col1_lib.py` at `899241a0f8`), and re-derives the reduced self-force algebra in
  `twins/controls/C2_algebra.py` (exact sympy residuals);
- measures the D7 stop and the wall event (`MSD`, and `MSD` rerun with the guard removed
  as a diagnostic);
- derives the exact barrier `V_eff` and its turning point (D1-D5), and implements it as
  a reflection hook in the same 2400-shell device, with S1 (`Q_tot` rank charge) and
  S2 (wall off) unchanged;
- reruns `B`, `MS`, `MSD`, `EB`, `EBF`, `EBC` at `log M_b = 9` (both footings) and
  attempts `EB` at `10.45` and `11.5` (the two brackets `EBQ`/`EBK` were not run to
  completion; the exact `EB` is the grade-setting arm and it completes at M9);
- reports `D_3` at the record's own `R_3(t)` surface, conservation and the exact count
  ledger.

## 2. Where the wall truncates (measured)

**The frozen stop is the guard, not the wall (M4).** At `MSD`'s last finite step the
stopping shell (shell 3 canonical / shell 5 alt) has

| quantity | canonical | alt |
|---|---|---|
| `t` (TU) | 0.694862 | 0.694884 |
| `dt` (TU) | 3.27e-6 | 3.15e-6 |
| `r` (kpc) | 9.8669e-4 | 9.8372e-4 |
| `m` (`M_sun`) | +213.948 | +217.299 |
| `r/r_Q` | 1.7481 | 1.9011 |
| `y/a0` | 0.3272 | 0.2767 |
| `U/a0` | 0.4864 | 0.3825 |
| `(-y+U)/a0` | 0.1592 | 0.1058 |
| `-GQ/r^2/a0` | 0.3272 | 0.2767 |
| `-G M_bar/r^2/a0` | 0.0002 | 0.0001 |
| clip active | no | no |
| centre passage | no | no |
| frozen classifier | **M4** | **M4** |

`r_Q = 5.644e-4 / 5.174e-4 kpc`. The action's turning point of that shell is
`r_t = 9.82e-4 / 9.81e-4 kpc` (`r_t/r_Q = 1.74 / 1.90`) — just *below* the guard. The
D7 stop is therefore a numerical guard firing 0.5 % before the barrier would turn the
shell; the clip is five orders away (`max |y|/a0 = 0.979 / 0.972` over the retained
window, clip counter 0).

**The wall is the clip (M3).** `MSD` rerun with `WA_RMIN = 1e-9` continues past the stop.
In its retained trace window the min-r shell reaches `|y| >= 0.999999 a0`:

| quantity | canonical | alt |
|---|---|---|
| `t` (TU) | 0.900065 | 0.887965 |
| shell / `m` (`M_sun`) | 634 / 2.884e4 | 619 / 2.567e4 |
| `r` (kpc) | 6.482e-3 | 5.553e-3 |
| `r/r_Q` | 0.9892 | 0.9874 |
| `|y|/a0` | 1.0220 | 1.0256 |
| `U` | undefined (`|y| > a0`) | undefined |

There the equation has no real branch; the device's `np.clip` — not `U(y)` — sets the
force. That is the **M3** wall. The action's barrier turns the same shell (shell 0,
`m = 2.7e4 Msun`) at `r_t = 6.408e-3 kpc = 1.011 r_Q` (canonical; 5.851e-3 = 1.014 r_Q
alt), *outside* the clip, so the barrier never enters the `|y| >= a0` region. (The trace
keeps 400 steps; the quoted clip event is the one retained, not necessarily the first of
the run; it identifies the mechanism.)

So the answer to "where exactly": **at `|y| = a0` (the clip), not at the D7 stop; the D7
stop is the `r_min` guard, which preempts the wall.** The wall-off arm never reaches the
pole.

## 3. What the action supplies (C1/C2/C3 and D1-D5)

**C1 — REFUTED.** `W(u) = u - ln(1+u)` has `W = -ln eps - 1 + O(eps)`,
`W' = 1/eps - 1 + O(eps)` at `u = -1 + eps`, and `ln(1+u)` is complex for `u < -1`
(`|Im| = pi`): `u = -1` is a logarithmic branch point, not a parametrization artifact.
The literal identities (a1)-(a4) hold: `K|P| = a0 s/(a0+s) < a0`, its inverse is
`U(y) = a0 y/(a0-|y|)`, and `K W'(Kp) = U(y)`. There is no real continuation across the
pole. `twins/T1_param_artifact.py` fails on content with the literal difference
`2 a0 y^2/(a0^2-y^2)` and the bounded `s -> -a0` limit.

**C2 — the action's slot.** The flux map is a strictly increasing bijection
`(-inf,inf) -> (-a0,a0)`; at `|KP| = a0` the `h`-functional is stationary only in the
closure, `|grad h| -> inf`, and the saturation set is a free boundary whose force is the
constraint's multiplier. This is D5, stated exactly, not built. In the admissible branch
the exact object is `V_eff` (D1-D4).

**C3 — the pressure channel is not the cure.** Quoted from QW5_G0B_POST (`P`, `P10`
complete all six cells and do not remove the fold); no new pressure run was made.

**D1-D4, the exact barrier.** For `m > 0`:
`V_eff(r) = -Gm/r + (Gm/r_Q) artanh(r_Q/r)`, `r > r_Q = sqrt(Gm/a0)`, and
`F(r) = -y + U(y) = y^2/(a0-y) = -dV_eff/dr` exactly. `V_eff` is `C^inf` on
`(r_Q, inf)`, strictly decreasing, `V_eff -> +inf` as `r -> r_Q^+`, `-> 0^+` as
`r -> inf`, and `V_eff > 0` on the whole branch (no zero). `E = v^2/2 + V_eff` is the
exact first integral; the turning point `r_t(m,E)` is the unique root of
`V_eff = E`, strictly decreasing in `E`, with `r_t -> r_Q^+` as `E -> inf` and
`r_t -> inf` as `E -> 0^+`. For every finite `E`, `r_t > r_Q`: no real trajectory reaches
`r <= r_Q` (D4), and the `E -> inf` limit is the hard wall `r_t -> r_Q`. For `m < 0`,
`V_eff = +G mu/r - (G mu/r_Q) artanh(r_Q/r)` (`r > r_Q`) and
`+G mu/r - (G mu/r_Q) artanh(r/r_Q)` (`r < r_Q`): `+inf` at `0^+`, `-inf` at `r_Q` from
either side, `0^-` at `inf` — no turning point; the cap is a sink. Control C2 passes
23/23; C3 conserves `E` to `1.1e-13` over `1e4` RK4 steps through a turn.

**D6, the device wall is not the action's turn.** At every reflection of the device-wall
arm the exact first integral jumps: `B` canonical `n = 248948`, median
`|dE|/|E| = 3.19e-3`, max `2.98e-2`; alt `n = 248964`, median `3.17e-3`, max `2.98e-2`.
`EBF` (S1 + device wall) gives the same max. `EB`'s barrier reflections: `n = 108583`,
median `0`, max `3.78e-14` (canonical; alt `n = 87875`, max `6.26e-15`). The device's
`1.2 r_Q` wall is five to nine orders away from an elastic reflection at the action's
turn. Twin T4 fails on content with these numbers.

## 4. The implementation in the frozen device

`EB` = the `MSD` dynamics with, at every step, for every shell with `m_i > 0` in the
selected set (`r_new < 3 r_Q`), the exact first integral
`E_i = v_i^2/2 + V_eff(r_i;m_i)` and the unique root `r_t,i`; if `r_new < r_t,i` the
shell is placed at `r_te = max(r_t, 1.001 r_Q)` with the outgoing speed
`v_te = sqrt(2 (E_i - V_eff(r_te;m_i)))` (zero when the turning point is above the
floor). No `ECORR`, no `np.clip` in the force. Shells with `m_i <= 0` are not reflected
and are mirrored at `r_new < 0` as in `MS`. `EBQ` mirrors at `r_Q` (the hard-wall limit),
`EBK` multiplies `r_t` by `1.01`; both are brackets, never grade-setting. `EBF` is `MS`
with the device's wall and `ECORR` restored; `EBC` is `MS` with the clip removed and no
reflection.

The full gate is the device's own 2400-shell S-cos run: `A = 11.3`, `z_i = 10`,
`N = 2400`, scaled grid, law on, background and ramped point baryon unchanged, S1
(`Q_tot` exact rank sum) and S2 (wall off) unchanged. Two declared brackets are used:
`WA_RMIN = 1e-9 kpc` for the barrier arms (the inherited `1e-3` guard is inside the
action's turning point at `log M_b = 9`) and resource caps `WA_WALLCAP = 7200 s`,
`WA_STEPCAP = 1.2e7` (the exact barrier's `dt ~ 1e-6 TU`; the device's own `dt` rules are
unchanged). Both are in `DEPARTURES.md` (D2, D3); the reflection's numerical form is
`DEPARTURES.md` D4, and the rescued engine's two semantic corrections (missing centre
mirror for the barrier arms; `E > V_te` hit-test skip) are D8.

## 5. Results

### 5.1 The D7 cell `log M_b = 9` — `EB` completes both footings

| footing | steps | wall (s) | stop | `t_first` (TU) | `r_min` (kpc) | reflections | `D_ext`(end) |
|---|---|---|---|---|---|---|---|
| canonical | 9,280,084 | 3627 | **None** | 0.693777 | 1.296e-2 | 108,583 | 0.02542 |
| alt | 9,720,489 | 3662 | **None** | 0.693872 | 9.421e-3 | 87,875 | 0.01846 |

`z_end = 0.000` on both; the run reaches `t_end` with `r_min > 0` and no guard stop. The
`MS`/`MSD` arms stop at 468 / 471 steps (`t = 0.693776 / 0.693872`, `r_min =
9.867e-4 / 9.837e-4`), and `EBC` is bit-identical to `MS` (the clip never fires before
the guard): removing the clip alone does not cure (twin T3 fails on content).

### 5.2 P2, P3 and the ledger

**P2** is PASS for the two M9 cells and FAIL for the six-cell set (10.45 / 11.5 missing;
section 5.4). **P3** PASS, per footing:

| quantity | canonical | alt |
|---|---|---|
| label charge `q_tot/(3375 M_b) - 1` | 4.4e-16 | 2.2e-16 |
| barrier energy book, max `|dE|/|E|` | 3.78e-14 | 6.26e-15 |
| count ledger: `Q` at surface start | 6.2659e5 | 6.1940e5 |
| `Q(end)` | 4.9704e8 | 3.9761e8 |
| crossings out / in | 2.547e9 / 3.044e9 | 2.637e9 / 3.034e9 |
| `Delta Q` | 4.9641e8 | 3.9699e8 |
| ledger residual | **2.64e-15** | **6.46e-15** |

The exact count ledger is `Delta Q = q_in - q_out` measured from the first output at
which the record's `R_3 > 0` (the initial enclosed charge cancels identically). The label
charge is the grid total `15^3 M_b` by construction; the residual is its distance from
that exact value.

### 5.3 `D_3` at the record's `R_3(t)` surface (reported, not gated)

The frozen QW4 bilinear benchmark at `log M_b = 10.75`, `z = 0.3` requires the three
cells `9 / 10.45 / 11.5`; the last two do not complete, so **the bench is not formable**
and no `10.75` `D_3` is claimed. The D7 cell's own numbers (the record's surface, the
barrier flow) are

| footing | `z ~ 0` `D_ext` (`C/M_b`) | `z ~ 0.3` `D_ext` (`C/M_b`) | `z ~ 2.2` `D_ext` (`C/M_b`) |
|---|---|---|---|
| canonical | 0.02542 (19.5531) | 0.02541 (15.7398) | 0.02295 (5.1483) |
| alt | 0.01846 (21.5392) | 0.02377 (17.3448) | 0.02106 (5.6978) |

against the frozen `B` D7 cell `D_3(end) = 0.04434 / 0.04025` (QW5_G0B_POST, read-only).
The barrier flow delivers 0.57 / 0.46 of the frozen M9 delivery at the record's final
surface — a movement of the M9 cell, not the frozen `10.75` benchmark. The frozen target
`D_3 >= 1` is not met anywhere in this lane, as in every prior lane; no target claim is
made.

### 5.4 The heavy cells and the brackets

`EB` at `10.45` and `11.5` does not complete. The law-sector first integral `E` is not
conserved under the softened point baryon (nor the background), so for large-`m` shells
the law-sector `r_t` is not a turning point of the full force: the shell falls back and is
reflected again every step. Measured (`qw5_wa_heavy.out`):

| footing | `log M_b` | steps | `t` (TU) | reflections | hits/step |
|---|---|---|---|---|---|
| canonical | 10.45 | 1.90e6 | 2.387 | 1.368e7 | 7.20 |
| alt | 10.45 | 2.05e6 | 2.367 | 4.202e6 | 2.05 |
| canonical | 11.5 | 7.50e5 | 1.266 | 9.914e7 | 132.19 |
| alt | 11.5 | 8.50e5 | 1.271 | 8.460e7 | 99.53 |

At `r = 1 kpc` the softened baryon term is `~1.5e3 / 4.3e4 / 4.8e5 (km/s)^2/kpc` for
`log M_b = 9 / 10.45 / 11.5` against `U <= a0 = 2888`; the M9 stopping shell sits at
`r = 1e-3 kpc`, where the baryon term is `~0.0002 a0`, so the D7 cell is law-dominated
(0.017 reflections/step) and the higher cells are not. The runs were stopped at 14:21
for memory/time protection (the uncapped reflection log reached 1.5 GB at 11.5); at the
observed `t/step` they would exceed the 7200 s wall cap before `t_end`. They are not
counted as complete and no word is claimed from them. `EBQ`/`EBK` were not run to
completion (the exact `EB` is the grade-setting arm and it completes at M9).

## 6. Twins and controls

| id | result | catching numbers |
|---|---|---|
| T1 | **fails as required** | difference `2 a0 y^2/(a0^2-y^2)`; `s -> -a0` as `y -> -inf`; no real continuation past `u = -1` |
| T2 | **fails as required** | sign-flipped force: `max |dE|/|E| = 0.639 > 1e-3`; `V_eff > 0` and `F > 0` hold for the true sign |
| T3 | **fails as required** | `EBC` is bit-identical to `MS` (468 / 471 steps, same stop); the clip never fires before the guard |
| T4 | **fails as required** | device wall max jump `2.98e-2 > 1e-6`; `EB` max `3.8e-14 / 6.3e-15 <= 1e-10` |
| C1 | pass | null arm reproduces the stored QW5_G0B_POST `B` runs: 667 rows x 90 columns, max rel deviation `0.000e+00`, NaN positions identical |
| C2 | pass | 23/23 sympy residuals exactly 0 |
| C3 | pass | `max |dE|/|E| = 1.1e-13` over `1e4` RK4 steps, one turn |
| C4 | pass | `MS`/`EB` initial force arrays bit-identical (`0.0`); compiled texts identical, runtime `ARM` 1 vs 5 |
| C5 | pass | `eps(kappa) = 0.1667, 0.0909, 0.0099, 0.000999` for `1.2, 1.1, 1.01, 1.001`, monotone, `<= 1e-3` |

All controls compile (`python3 -m py_compile`); all twins exit 1 with their numbers.

## 7. What is not claimed, and the open steps

- No claim about `5.41`, `L*`, `kappa`, or any observed object. No gate word, label,
  scorecard or record file is touched.
- The derivation is the reduced law sector of action (A) as the record writes it, radial,
  thin shells, one ODE per shell, the FLD1/CSD1 device's own integration and background.
  The barrier is **not** a continuation of `W` beyond `u = -1` (C1 refuted); it is the
  admissible branch's exact first integral and an exclusion radius.
- The lane-wide frozen word is **OPEN** because the frozen six-cell P2 fails on `10.45`
  and `11.5`. The named exact step is a **full-force turning point**: the barrier must use
  the first integral of the *total* radial force — the position-dependent enclosed charge
  `Q_tot(r)`, the softened baryon `-G M_b r/(r^2+eps^2)^{3/2}` and the background
  `(-(4 pi/3) G rho_b + Omega_L H0^2) r` — not the law-sector `V_eff` alone; the
  law-sector form cures the law-dominated D7 cell but pins shells where gravity
  dominates at kpc radii. A restriction of the barrier arm to the law-dominated region
  is the alternative named step.
- D5's free-boundary (saturated-flux) solver is not built; it is not load-bearing for the
  M9 cure (the barrier turns the shell at `y/a0 <= 0.49`, far below saturation), but it
  would be needed for any claim that the saturated set itself supplies the force.
- The `D_3` benchmark at `10.75` is not formable without the `10.45` and `11.5` cells; the
  M9 `D_3` numbers above are the D7 cell's own surface, not a substitute.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
