# QW5_WALLOFF2 FROZEN CRITERIA — the full-force turning-point barrier for the heavy cells (2026-12-12)

Committed ALONE first, before any script, run or number of this lane exists. Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* are FITTED. Two
footings, never pooled: canonical `a0 = 9.3603e-11 m s^-2`, alt `a0 = 1.1312e-10 m s^-2`.

## 0. The frozen question

QW5_WALLOFF (`f9c1d57d69` + `3a6609d64e` + `b7c2bba081`, read-only) cured the wall-off
termination at the D7 cell `log M_b = 9` with the *law-sector* barrier
`V_eff = -Gm/r + (Gm/r_Q) artanh(r_Q/r)` and named its own exact step: at
`log M_b = 10.45` and `11.5` **the law-sector turning point is not the full-force turn**
— the softened baryon's gravity at kpc radii exceeds `U(y)` at the law-sector `r_t`, so
the reflected shell falls back and is reflected again every step (measured 1.37e7
reflections at 10.45 canonical, 9.91e7 at 11.5 canonical). This lane builds that named
step and answers, in four parts:

1. **The exact full-force turning condition**: the turning radius `r_t` of a shell under
   the *total* reduced radial force (softened baryon gravity + the Lagrangian dust term +
   the background + the law-sector self-force of the action's admissible branch), solved
   exactly, printed per shell.
2. **The reruns**: `log M_b = 10.45` and `11.5`, both footings, with the full-force
   barrier and the inherited device elsewhere. Reported: termination (`stop`),
   reflections, conservation (barrier energy book, count ledger, label charge), and `D_3`
   at the record's own `R_3(t)` surface per footing.
3. **Whether the `10.75` bench becomes formable** (it needs the `9` / `10.45` / `11.5`
   cells) and **whether the wall-off termination is cured** at the heavy cells.
4. Twins fail on content (device wall restored, sign flip, drop the softening); controls
   compile and pass.

The three frozen outcomes, exactly: **TERMINATION CURED + D_3 REMEASURED (numbers)** /
**OPEN (exact step)** / **NO-GO (named family)**. The decision rule is section 5, frozen
before any number exists.

## 1. The read-only inputs

- The device `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5`; its reduced
  radial force (S1 on, law on), quoted verbatim from the source:

      r'' = -G M_b s(t) r/(r^2+eps^2)^{3/2} - G Q_tot(r)/r^2 - (4 pi/3) G rho_b(t) r
            + Omega_L H0^2 r + [ -y + U(y) ],        y = G m(r)/r^2,
      m(r) = Q_tot(r) - (4 pi/3) nbar(t) r^3,        U(y) = a0 y/(a0 - |y|),

  with `eps = 1.0` kpc (Plummer softening), `M_b s(t)` the ramped point baryon
  (`s = smoothstep((t - t_i)/(1 Gyr/TU))`), `Q_tot(r)` the S1 position-only rank charge,
  `nbar(t) = nb0 a(t)^-3`, `rho_b(t) = rhob0 a(t)^-3`, and the background coefficient
  written below as `k_bg(t)`.
- The law sector `fable52_push/COL1_clock_collapse/col1_lib.py` at `899241a0f8`:
  `J(s)`, `Jp(s) = (a0/K) s/(a0+|s|)`, `law_g(gN,a0) = (gN + sqrt(gN^2+4 gN a0))/2`, and
  the documented identities `|K P| = a0 s/(a0+s) < a0`, `U(y) = a0 y/(a0-|y|)`.
- QW5_WALLOFF's own frozen derivation `V_eff = -Gm/r + (Gm/r_Q) artanh(r_Q/r)`, `r > r_Q`,
  `r_Q = sqrt(Gm/a0)`, `F = -y + U(y) = -dV_eff/dr` (its D1-D4, both branches, 23/23 exact
  sympy residuals in its C2). Its REFUTED C1 (the `W` log branch point at `u = -1`) is not
  reopened: this lane supplies an **exclusion radius**, never a continuation of `W`.
- QW5_WALLOFF's measured block: `EB` at M9 completes both footings
  (9,280,084 steps / 3627 s canonical, 9,720,489 / 3662 s alt, `stop = None`,
  `r_min = 1.30e-2 / 9.42e-3` kpc, 108,583 / 87,875 reflections, barrier energy book
  `<= 3.8e-14 / 6.3e-15`, count-ledger residual `2.6e-15 / 6.5e-15`, label charge
  `4.4e-16 / 2.2e-16`); and the heavy-cell failure (`qw5_wa_heavy.out`, D9).
- The record surface: QW5_G0B_POST's own `R_3(t)` series per footing/mass (the stored
  `_scratch` dumps, read-only), used unchanged through the `Rext` hook.

## 2. The full-force turn, stated exactly (F1)

Everything below is literal algebra on the record's own force; nothing is fitted and
nothing is tuned. All quantities in the device's units (kpc, km/s, Msun; `G = 4.30091e-6`
kpc (km/s)^2/Msun, `a0 = 2888.307771` canonical / `3490.543840` alt (km/s)^2/kpc).

**F1a — the full force.** For a shell at radius `x` at time `t`, with the mean field
frozen at that instant,

    F_full(x) = -G M(t) x/(x^2+eps^2)^{3/2} - G Q_c/x^2 + k_bg(t) x
                + [ -y(x) + U(y(x)) ],
    y(x) = G m_c/x^2,   m_c = Q_c - (4 pi/3) nbar(t) x_c^3,

where `Q_c = Q_tot(x_c)`, `x_c` the shell's own radius at which the coefficients are
frozen, and the four terms are the device's own: softened point baryon, Lagrangian dust,
background, law sector. `k_bg(t) = -(4 pi/3) G rhob0 a(t)^-3 + Omega_L H0^2`.

**F1b — the exact antiderivative (the frozen-coefficient potential).**

    Phi(x) = -G M(t)/sqrt(x^2+eps^2) - G Q_c/x + (1/2) k_bg(t) x^2 + V_law(x; m_c),

    V_law(x;m) = -G m/x + (G m/r_Q) artanh(r_Q/x),    r_Q = sqrt(G m/a0),  x > r_Q,

and `-dPhi/dx = F_full` **literally** at every `x > r_Q` with the coefficients held fixed
(the exact check is control C2, sympy residual exactly 0). The four literal pieces:

    d/dx[-G M/sqrt(x^2+eps^2)]            = +G M x/(x^2+eps^2)^{3/2}
    d/dx[-G Q_c/x]                        = +G Q_c/x^2
    d/dx[(1/2) k_bg x^2]                  = k_bg x
    d/dx V_law(x;m)                       = +G m/x^2 - G m/(x^2-r_Q^2)
    -d/dx V_law                           = -G m/x^2 + G m/(x^2-r_Q^2) = -y + U(y)

(the last identity uses `a0 r_Q^2 = G m`, `U(y) = a0 y/(a0-y) = a0 r_Q^2/(x^2-r_Q^2)`).

**F1c — what is *not* a first integral, stated honestly.** The live ODE's force carries
the position dependence of `Q_tot(x)` and of `m(x)`; those enter through
`G Q_tot'(x)/x` and the `d/dx` of `m` and `r_Q`, which no single-shell potential can
represent (in the S1 device `Q_tot` is a rank step function, so `Q_tot'` is a sum of
delta functions at the shells). `Phi` is therefore the exact antiderivative of the
*frozen-coefficient* full force — the instantaneous (adiabatic) first integral — and the
lane reports, per reflection, both the construction residual (zero by construction, up to
the root tolerance) and the **field-drift** residual obtained by re-evaluating `Phi` with
the post-step coefficients at the same radius. The latter is a measured number, not a
threshold on the physics.

**F1d — the turning radius (the exact turning condition).** With
`E = (1/2) v_c^2 + Phi(x_c)` the shell's frozen-coefficient energy,

    r_t = the largest root of Phi(x) = E on (r_Q, x_c],   for m_c > 0,

i.e. the outermost radius below the shell at which its kinetic energy is exhausted. This
is the radius the shell would turn at if the field did not change during the approach.

  - **Existence.** `V_law -> +inf` as `x -> r_Q^+`, so `Phi(x) -> +inf` there while
    `Phi(x_c) = E`; by continuity a root exists in `(r_Q, x_c]` for every finite `E`.
  - **Uniqueness is NOT claimed.** `Phi` is the sum of a strictly decreasing `V_law`
    (`dV_law/dx = -G m r_Q^2/(x^2 (x^2-r_Q^2)) < 0` for `x > r_Q`) and strictly
    increasing baryon/dust/background pieces, so it can have a minimum; the lane takes
    the **outermost** root and reports, at every reflection, the root count on a 32-point
    check grid on `[r_t, x_c]` (a count `> 1` is printed, not hidden).
  - **Monotonicity in `E`.** `r_t` is non-increasing in `E` (larger energy penetrates
    deeper); checked numerically per reflection by the bracketing of the root.
  - **No penetration for `m_c > 0`.** `r_t > r_Q` for every finite `E`, exactly as
    QW5_WALLOFF's D4: the action supplies an exclusion radius, not a force continuation.
  - **`m_c <= 0`.** No turning point exists (QW5_WALLOFF D2's sink). Such shells are NOT
    reflected; they are mirrored at `rn < 0` exactly as in the inherited `MS` arm.

**F1e — the reflection.** If the attempted position `rn` satisfies `rn < r_t` (tested as
`E - Phi(rn) < 0` with the same frozen coefficients), the shell is placed at
`r_te = max(r_t, 1.001 r_Q)` with `v_te = sqrt(max(2 (E - Phi(r_te)), 0))`. This is the
elastic mirror of `F1d` on the frozen-coefficient potential: no energy is inserted, no
`ECORR`, no `np.clip`. The `1.001 r_Q` floor is the same declared numerical floor
QW5_WALLOFF used (D4); reflections that land on it are counted separately and reported.

## 3. The arms and the implementation

All arms are the frozen device driven by this lane's own insertion engine
(`qw5_wa2_engine.py`), with S1 (`Q_tot`, position-only rank charge) and S2 (wall off,
`rn < 0` mirrored) unchanged. Only the reflection hook differs.

- **`B` (control)** — the frozen null arm, unchanged (device wall `max(1.2 sqrt(Gm/a0),
  0.3)` + `ECORR`). It must reproduce the stored QW5_G0B_POST `B` run at M9 bit-for-bit.
- **`MS` (control)** — the inherited wall-off arm, unchanged (stops at the `r_min` guard).
- **`FB` (primary)** — the full-force barrier of section 2, `log M_b = 9, 10.45, 11.5`,
  both footings.
- **`FD` (diagnostic)** — the same force with **no reflection** (clip off, wall off). Its
  job is to show what the unguarded full force does (non-finite / `r <= 0` / `r_min`
  pass); it produces no word.
- **`FBK` (bracket)** — `FB` with the turning point multiplied by `1.01` before the floor
  (a 1 % sensitivity bracket). Reported only, never grade-setting.
- **`FBX` (twin T1's arm)** — `FB` with the device's `1.2 r_Q` wall restored instead of
  the full-force turn. Its claim is *"the device's `1.2 r_Q` wall is the full-force
  turning point"*; it must fail F1d's identity.

Resource brackets (declared now, not physics): `WA_WALLCAP = 7200 s`,
`WA_STEPCAP = 2.0e7` read from the environment; the device's own adaptive `dt` rules are
unchanged. The inherited `r_min = 1e-3 kpc` guard is relaxed to `1e-9 kpc` for `FB`,
`FD` and `FBK` (QW5_WALLOFF D2's bracket, same reason: the barrier's turn at the D7 cell
is inside `1e-3`); `B`, `MS`, `FBX` keep `1e-3` exactly.

## 4. The gates (frozen now)

- **F1 (derivation)** — C2's exact sympy residuals all `0` (F1a-F1b on both footings'
  `a0`, both signs of the dust term, the `m<0` branch identity as a check only), and the
  four literal limit statements of F1d (`Phi -> +inf` at `r_Q^+`, the outermost-root
  rule, `r_t > r_Q`, monotone in `E`).
- **F2 (completion)** — `FB` completes **every** graded cell: `stop` is not
  `NONFINITE_OR_RMIN`/`WALLCAP`/`STEPCAP`, `r_min > 0`, and `z_end <= 0.05`. Graded cells:
  `(canonical, 9.0)`, `(alt, 9.0)`, `(canonical, 10.45)`, `(alt, 10.45)`,
  `(canonical, 11.5)`, `(alt, 11.5)` — six, matching QW5_WALLOFF's own six-cell rule.
- **F3 (conservation)** — per graded cell: label charge
  `|q_tot/(3375 M_b) - 1| <= 1e-12`; barrier energy book construction residual
  `max |dE|/|E| <= 1e-10` per reflection; count-ledger residual
  `|Delta Q - (q_in - q_out)| / |q_in - q_out| <= 1e-12` on the record's `R_3(t)` surface.
  The field-drift residual is reported (median and max), not gated.
- **F4 (no pinning)** — per graded cell, `reflections / steps < 1.0` and the
  consecutive-step re-hit fraction (reflections of a shell at the step immediately after
  a reflection of the same shell, over all reflections) `< 0.05`. Both printed.
- **F5 (turning radii printed per shell)** — for every graded cell, a per-shell table of
  `m_c`, `r_Q`, `r_t`, `r_t/r_Q`, `E`, the floor flag, and the count of reflections; plus
  a snapshot table at the first reflection set and at the last, printed in
  `qw5_wa2_turns.out`.

## 5. The decision rule (fixed now)

- **TERMINATION CURED + D_3 REMEASURED (numbers)** iff F1 and F2 and F3 and F4 and F5
  all hold, and the D7 cell `log M_b = 9` reproduces completion (F2).
- **NO-GO (named family)** iff F1 holds and **all four** heavy cells fail F2 with a
  mechanism that names a family: either (i) the `1.001 r_Q` floor class (shells whose
  `E >= Phi(1.001 r_Q)`, so no root above the floor exists), or (ii) the `m_c <= 0` sink
  class, or (iii) a measured `reflections/steps >= 1.0` with the root stack printed. The
  proof is F1d plus the mechanism table; no cure is claimed.
- **OPEN (exact step)** otherwise — in particular if some cells complete and others do
  not, or if the cure needs `FBK`, or if F3/F4 fail while F2 holds. The named step is the
  exact object that is missing.

`D_3` is **reported, not gated**: at the record's own `R_3(t)` surface, QW4's bilinear
benchmark in `(log M_b, z)` over the `9 / 10.45 / 11.5` cells at `log M_b = 10.75`,
`z = 0.3`, both footings, against the frozen `0.08570` canonical / `0.07770` alt (the
QW5_G0B_POST / QW5_WALLOFF basis). Construction frozen: per cell, the `Dext` and
`Cext/M_b` values at `z = 0` and `z = 2.2` (nearest frames), linear in `log M_b` to
`10.75`, then linear in `z` to `0.3`; the frozen MOVED band is 5 %; the target
`D_3 >= 1` is FAIL unless met. A `D_3` movement does not change section 5's word.

## 6. Twins and controls

Each twin must FAIL on content; each control must COMPILE (`python3 -m py_compile`) and
PASS. A twin that passes means these criteria were wrong and is declared in
`DEPARTURES.md`.

| id | script | claim it defends | must fail by |
|---|---|---|---|
| T1 | `twins/T1_device_wall.py` | "the device's `1.2 r_Q` wall IS the full-force turning point" | at each device-wall reflection the frozen-coefficient full first integral jumps: measured `max |dE|/|E| > 1e-6`, while `FB`'s book is `<= 1e-10`; and the wall sits at `y = a0/FW^2 = 0.694 a0` where the full force is still inward by a measured factor |
| T2 | `twins/T2_sign_flip.py` | "the full-force barrier's self-force is attractive: `-y - U(y)`" | the energy test: `E = v^2/2 + Phi` grows without bound along the 1-D integration (`|dE|/|E| > 1e-3`), and `Phi`'s derivative identity fails with residual `!= 0` |
| T3 | `twins/T3_no_softening.py` | "the softening can be dropped: `eps = 0` in the full-force turn" | the turning radii and the reflection set change: the `eps = 0` barrier turns shells at `r_t` with `|Delta r_t|/r_t > 1e-3` for the graded cells' shells and the run does not complete (or differs from `FB` by more than the frozen tolerance) |
| C1 | `twins/controls/C1_null_repro.py` | the engine is the device | bit-identical reproduction of the stored `B` run, `log M_b = 9`, both footings (max rel dev `<= 1e-6`; expected `0.0`) |
| C2 | `twins/controls/C2_algebra.py` | F1a-F1d's literal identities | all sympy residuals exactly `0`; exit 0 |
| C3 | `twins/controls/C3_energy.py` | F1d's exact first integral | `|dE|/|E| <= 1e-10` over `1e4` RK4 steps through a full-force turn |
| C4 | `twins/controls/C4_force_identity.py` | `FB`'s force array equals `MS`'s at the initial data | bit-identical (`0.0`), the only change is the reflection hook |
| C5 | `twins/controls/C5_root_bracket.py` | the outermost-root rule and the floor | independent Brent/bisection agreement to `<= 1e-12` relative on a frozen shell set; `r_t > r_Q`; the root count on the check grid is printed |

## 7. What is not claimed

Nothing here is evidence about `5.41`, `L*`, `kappa`, or any observed object. No record
file, gate word, label or scorecard entry is touched. The pressure channel and the
free-boundary (saturated-flux) statement `D5` are not re-run or built. The `D_3` numbers
are the record's own surface and QW4's own benchmark, re-measured; they are not a new
statistic. The scope of any word is only: the reduced static action (A) as the record
writes it, radial, thin shells, one ODE per shell, the FLD1/CSD1 device's own integration,
background and S1 charge, the frozen-coefficient turning point of section 2.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
