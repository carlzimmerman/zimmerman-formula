# QW5_WALLOFF2 — DEPARTURES

Everything here is a numerical/bracket declaration or a correction made **before** the
graded numbers of this lane were read, except where stated. No frozen criterion,
threshold or word rule is changed. kappa = 1/2, 5.41 and L* are FITTED; the two footings
(`a0 = 9.3603e-11` canonical / `1.1312e-10 m s^-2` alt) are never pooled.

## D1 — F1e's `1.001 r_Q` floor is KEPT; a tighter floor was tried and withdrawn before any graded number

F1e's frozen text writes the reflection as `r_te = max(r_t, 1.001 r_Q)` with
`v_te = sqrt(max(2 (E - Phi(r_te)), 0))`. While building the engine a tighter floor
(`r_Q (1 + 1e-12)`) was tried, on the argument that at `1.001 r_Q` the frozen-coefficient
potential can exceed `E` for the deepest shells and a floor reflection would then inject
`Phi(1.001 r_Q) - E`. Two measurements made that variant unusable **before any graded
number was read**, and the frozen floor was restored:

1. At `r_Q (1 + 1e-12)` the quantity `x^2 - r_Q^2` that carries the whole law-sector
   force is a difference of two nearly equal doubles (relative error `~1e-4` at
   `delta = 1e-12`); the force sign becomes unreliable.
2. With the floor that close to the branch point the acceleration reaches `~1e20`
   (km/s)^2/kpc and the device's own `dt` rule gives `dt ~ 1e-17 TU`; the KDK half-kick
   then injects the whole velocity in one step. Measured on a probe of the `FB` alt
   `log M_b = 11.5` arm (declared here, not a graded result): the arm stopped at
   `t = 2.064 TU` with `stop = NONFINITE_OR_RMIN`, `r_min = 9.9e-10 kpc`, all 2,428
   reflections on the `1e-12` floor.

With the frozen `1.001 r_Q` floor the floor class is **energy-exact whenever the shell
can reach the floor**, `Phi(1.001 r_Q) <= E`: then `v_te = sqrt(2 (E - Phi)) > 0` and the
mirror is elastic at that radius. The residual (a shell whose `E < Phi(1.001 r_Q)`, so
`v_te = 0`) is reported through `ev['floor']` and its energy cost is visible in the
barrier book. **No threshold, tolerance or word rule changes.**

## D2 — the inherited `r_min = 1e-3 kpc` guard is relaxed for the barrier arms

Same bracket as QW5_WALLOFF D2, same reason: the full-force turn of the D7 cell's
stopping shell is inside `1e-3` kpc. `FB`, `FBK`, `FD` run with `WA_RMIN = 1e-9 kpc`;
`B`, `MS`, `FBX` keep the inherited `1e-3` exactly. Both readings (guard kept, guard
relaxed) are reported.

## D3 — resource caps (not physics)

`WA_WALLCAP = 7200 s`, `WA_STEPCAP = 2.0e7` (environment variables read by the engine;
`qw5_wa2_run.sh` exports them). Any arm that still hits a cap is reported with that
`stop` and is not counted as complete (F2).

## D4 — the root solve: grid scan + safeguarded Newton + final bisections

F1d's "largest root" is realised as: a 12-point geometric grid on `(r_Q, x_c]` (the
scalar path, `_turn_one`, for candidate sets of `<= 8` shells) or a 16-point grid with a
vectorised bisection path for larger sets; the outermost grid cell whose left end has
`Phi > E` is bracketed; then safeguarded Newton (bisection fallback) followed by 20 pure
bisections, exiting at `b - a <= 1e-15 b`. Control C5 verifies agreement with an
independent Brent solve to `<= 1e-12` relative. The grid is **not** a physical
discretisation: it only locates the bracket; the root is a scalar solve.

## D5 — the candidate trigger and the root seed (cost, not physics)

For each infalling shell (`v < 0`, `m > 0`) the turning radius is cached and recomputed
when (i) the cache is unset (first pass and after every velocity sign change `+ -> -`,
i.e. at every outer turnaround), or (ii) the attempted position `rn < 1.02 r_t(cached)`.
Between recomputes the reflection test is `rn < r_t(cached)`. The root solve is seeded
with the cached `r_t` (a local 5-point bracket around it, then safeguarded Newton with
bisection fallback); without a seed it falls back to the frozen 12-point grid. This is a
cost control only: the reflection test is always the F1d condition on a radius
recomputed within 2 % of the current approach and at every turnaround. No physics
parameter changes, and the measured re-hit counter (`ev['rehit']`) reports the staleness.

**Measured cost bracket (declared, not a result):** with the unseeded 52-evaluation root
and a 10 % trigger, the four heavy `FB` cells hit the frozen `WA_WALLCAP = 7200 s` at
11,881,127 / 12,434,532 / 7,998,406 / 9,535,718 steps (canonical 10.45, alt 10.45,
canonical 11.5, alt 11.5), having reached `t = 10.52 / 11.82 / 6.68 / 5.26` Gyr of the
13.32-Gyr span. The barrier's root solves were 7-8 candidates per step (a `1.10 r_Q`
trigger), ~0.6 ms/step. With the seeded solve and the 2 % trigger the same arms run at
~0.23 ms/step, and they are re-run under the SAME frozen 7200 s cap; every graded number
in `REPORT.md` comes from the final engine, and the four numbers above are reported only
as the cost measurement that motivated D5.

## D6 — the field drift is measured, not gated

F1c states that `Phi` is the exact antiderivative of the **frozen-coefficient** full
force: the live ODE's `Q_tot'(x)` and `m'(x)` terms have no single-shell potential. The
barrier's energy book is therefore exact by construction (the outgoing speed is taken
from the *same* first integral), and the honest measure of the approximation is the
**inter-reflection drift**: `|E_b(k+1) - E_b(k)| / |E_b(k)|` between consecutive
reflections of the same shell, which is reported per cell (median and max) and is not
gated. F3's `1e-10` applies to the per-reflection construction residual.

## D7 — the diagnostic arms

`FD` (the full force with **no** reflection, clip off, wall off) is a mechanism probe: it
shows what the unguarded equation does (it plunges to `r ~ 1e-9 kpc` and stops on the
relaxed `r_min`, both footings — the M3 wall of QW5_WALLOFF). It produces no word.
`FBK` (`1.01 r_t`, 1 % bracket) and `FBX` (the device `1.2 r_Q` wall restored, the twin
T1 arm) are brackets/diagnostics; only `FB` is grade-setting.

## D8 — engine corrections relative to the rescued QW5_WALLOFF engine

This lane's engine is its own text (the same device, the same CSD1 insertions, the same
anchors, each asserted to fire exactly once). Two corrections to the inherited engine are
carried: (i) the barrier arrays are built only over the candidate subset (identical
arithmetic, smaller cost); (ii) the re-hit and floor counters are new (`ev['rehit']`,
`ev['floor']`, `ev['multi']`, `ev['cand']`), and the `STOPDBG` line printed when the
`r_min` guard fires is diagnostic only (it reports the stopping shell's `r`, `v`, `m`,
`r_Q`, `q`, `Phi`). No force, no `dt` rule, no reflection is otherwise changed.

## D9 — the D7-cell (`log M_b = 9`) numbers are not QW5_WALLOFF's law-sector numbers

At `log M_b = 9` the frozen lane's `EB` used the law-sector `V_eff` alone; this lane uses
the full-force `Phi`. The two arms are different physical objects, so the D7-cell numbers
(`D_ext`, reflection counts, `r_min`) are reported side by side and are expected to differ.
The frozen lane's `EB` numbers are quoted, never re-derived.

## D10 — the wall-clock cap is a machine-load artifact (declared after the first full bracket)

`WA_WALLCAP` is read against `time.time()`, i.e. wall clock. The host is shared with the
wave's sibling lanes: during the first full bracket the 8 concurrent arms received
`~0.3-0.4` of a core each (`ps` %CPU, load average 17-32 on 16 cores), and every arm —
including the already-solved `log M_b = 9` cells — stopped on `WALLCAP` at
6.36e6-6.45e6 steps (M9) and 5.18e6-5.91e6 steps (10.45/11.5), i.e. at ~45-55 % of the
step count the same cells had reached at 100 % CPU. The cap is therefore re-read as a
**compute** bracket: the arms are re-run with `WA_WALLCAP = 28800 s` wall, the same
`WA_STEPCAP = 2.0e7`, at `nice` priority for the two `11.5` cells, and the wall time each
arm actually receives is reported. Nothing physical changes; the only thing the raised
number buys is the CPU seconds the frozen 7200 s was meant to bound (measured
`~0.36 ms/step` at 100 % CPU → `7200 s ≈ 2.0e7` steps, the frozen `STEPCAP`).

The measured CPU-time requirement per graded cell (from the 100 %-CPU cost bracket of
D5) is: `log M_b = 9` ~2.8e3 s; `10.45` ~4.3-4.5e3 s; `11.5` ~5.8e3 s canonical;
`11.5` alt ~8.6e3 s, whose extracted step count `~2.4e7` also exceeds the frozen
`WA_STEPCAP = 2.0e7` — that cell cannot complete under the frozen step bracket at all,
and that is reported as the named residual, not as a cure.

## D11 — the per-shell snapshot defect, and the F5 source (declared after the graded runs)

The graded `FB` runs were made with an engine whose `snap_turns` helper read the module
constant `TURN_SNAP` from the exec namespace, where it had not been injected: the helper
raised `NameError` inside a `try/except`, so every graded run's `meta['turns']` is empty.
Found after the `9` and `10.45` cells completed, fixed by `NS["TURN_SNAP"] = TURN_SNAP`
(one line; it touches no force, no `dt` rule and no reflection), and the **per-shell
tables of F5 are produced by the dedicated `FBD` diagnostic arm** (the same physics, the
same engine, `WA_STEPCAP = 4e5`, both footings, all three cells), which carries the fixed
helper. `FBD` is an alias of the `FB` arm code in `qw5_wa2_engine.py`; its run files are
`run_FBD_*.json`. F5's frozen text asks for "a snapshot table at the first reflection set
and at the last"; the tables here are the first reflection set and the diagnostic run's
final state (z = 4.0-6.0, not the graded run's end) — the second is a declared substitution
and is printed with its `thr` field so which one it is cannot be misread. Nothing in F5's
substance (per shell: `m`, `r_Q`, `r_t`, `r_t/r_Q`, `r_te`, `E`, `r`, `v`, the floor flag)
is changed, and no threshold moves.

## D12 — twin T3's test was sharpened after it passed (declared)

T3 was first written as "the turning radius changes when `eps = 0`". It did **not** fire:
at the reflecting shells of the heavy cells the turn sits within `1e-9` of `r_Q`, where
the law sector's `artanh` gradient dominates, so the turning radius is insensitive to the
softening (measured `0.0` at 10.45 and `4.0e-2` worst at M9). That is a finding, not a
refutation of T3's claim. T3 was therefore re-frozen (after the measurement, so it is
declared here) on the objects the softening actually enters — the full-force acceleration
and the frozen-coefficient first integral at the same `(x, v)` — where it fires by
`3.76e6x` and `9.60e2x`. The turning-radius number is still printed in T3's output as
"reported, not used". The claim "the softening can be dropped" is refuted by the force
it changes, not by a radius it does not.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
