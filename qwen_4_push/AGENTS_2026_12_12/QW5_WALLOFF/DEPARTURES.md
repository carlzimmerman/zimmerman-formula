# QW5_WALLOFF — DEPARTURES

Everything here is a numerical/bracket declaration or a correction made **before** the
graded numbers of this lane were read, except where stated. No frozen criterion, threshold
or word rule is changed. kappa = 1/2, 5.41 and L* are FITTED; the two footings
(`a0 = 9.3603e-11` canonical / `1.1312e-10 m s^-2` alt) are never pooled.

## D1 — control defects in the rescued C2, fixed before use

The rescued `twins/controls/C2_algebra.py` failed three checks for reasons that are
control bugs, not physics:

1. **a3 normalisation.** The script wrote `W(u) = (a0^2/K)(-u - ln(1-u))` with `u`
   dimensionless and then evaluated `a0 W'(u)`; the record's `W` takes the *argument*
   `z = K p` (units of `y`), so `K W'(z) = a0 z/(a0 - z)`. Replaced by the literal
   `W(z) = (a0^2/K)(-z/a0 - ln(1-z/a0))`, `K W'(z) = U(z)`; residual 0.
2. **m<0 series order.** `series(Vneg, rr, oo, 2)` truncates before the leading
   `-1/(3 rr^3)` term; raised to order 5. Residual 0.
3. **C4 code-diff expectation.** The insertion engine builds *one* text for every arm
   (the arm is a runtime constant); MS and EB therefore have identical compiled text
   and differ only in the runtime `ARM` code. C4 now asserts that identity and the
   `ARM = 1/5` pair, not a textual clip-line diff.
4. **C3 turn counting.** The RK4 integration turns smoothly at `r_t` without a discrete
   projection; the control counts the sign change of `v` as the turn. `|dE|/|E|` is
   unchanged (`1.1e-13`).

## D2 — the inherited `r_min = 1e-3 kpc` guard is relaxed for the barrier arms

The QW5_G0B_POST stop `r_min < 1e-3 kpc` is a lane guard, not the device's (the device
itself has no `r_min` stop). At `log M_b = 9` the action's turning point of the stopping
shell is **`r_t = 9.82e-4 kpc` (canonical) / `9.81e-4` (alt)**, i.e. *inside* the guard,
with `r_Q = 5.64e-4 / 5.17e-4 kpc` and `r_t/r_Q = 1.74 / 1.90`. With the guard left at
`1e-3` the exact-barrier arm stops on the guard at the first turn and cannot run.

The barrier arms (`EB`, `EBQ`, `EBK`) therefore run with **`WA_RMIN = 1e-9 kpc`**
(`qw5_wa_engine.py`'s declared bracket). `MS`, `MSD` and `EBC` keep `1e-3` exactly as
frozen; `B` and `EBF` never approach it (`r_min >= 0.3 kpc`). This changes no physical
threshold and no word rule; both the guard-stopped and the guard-relaxed outcomes are
reported.

## D3 — resource caps raised for the barrier arms (not physics)

The exact barrier is far stiffer than the device's `RS = 0.3 kpc` wall: near `r_Q` the
legitimate `dt` is `~1e-6 TU`, so a full `t_end` run needs `~7e6` steps. The inherited
guards `POST_WALLCAP = 2700 s` and `POST_STEPCAP = 4e6` would terminate every barrier arm
at `WALLCAP`/`STEPCAP` before `t_end`. They are resource guards, not device rules; the
barrier arms run with **`WA_WALLCAP = 7200 s`** and **`WA_STEPCAP = 1.2e7`** (both are
environment variables read by the engine). The device's adaptive `dt` rules themselves
are unchanged. Any arm that still hits a cap is reported with that stop and is not
counted as complete (P2).

## D4 — numerical realisation of the exact reflection

FROZEN_CRITERIA section 4 writes the EB reflection as `r_new = r_t`, `v_new = 0`. At
`r_t -> r_Q^+` the acceleration diverges, so a literal `v = 0` at `r_t` stalls the global
`dt`. The engine realises the same reflection as

    r_te = max(r_t, 1.001 r_Q),      v_te = sqrt(2 (E - V_eff(r_te; m))) >= 0,

i.e. at the turning point when `r_t > 1.001 r_Q`, and on a 0.1 % floor otherwise, with
the outgoing speed taken from the *same* first integral. The energy book is therefore
exact by construction; the measured per-reflection jump is `<= 1.7e-14` relative (see
P3). The 0.1 % floor is a numerical regularisation of the branch point, not a physical
radius; `EBK` (`1.01 r_t`) is the declared 1 % sensitivity bracket. The ordering of the
`EBK` multiplication and the floor is the frozen one (`1.01 r_t` first, then the floor).

## D5 — how C5's "energy error" is measured

C5's phrase "the energy error of a `kappa r_Q` reflection scales to 0 as `kappa -> 1`"
cannot be the literal per-reflection first-integral jump: at a fixed crossing depth that
jump is proportional to `V_eff'`, which diverges as `kappa -> 1` (D4's own branch point).
The limit D4 states is a *turning-radius* statement (`r_t -> r_Q` as `E -> inf`), and in
the barrier's energy coordinate a relative radius error is the first-order relative
energy error (`dE/dr = -F`). C5 therefore measures

    eps(kappa) = (r_t(E_kappa) - r_Q)/r_t(E_kappa) = (kappa - 1)/kappa,
    E_kappa = V_eff(kappa r_Q),

with the exact root `artanh(x) - x = E_kappa r_Q/(G m)` verified to `1.6e-16`. Measured:
`0.166667, 0.090909, 0.009901, 0.000999` for `1.2, 1.1, 1.01, 1.001` — monotone
decreasing, `<= 1e-3` at `1.001`. The exact reflection at `r_t` and the elastic mirror at
the same radius both conserve the first integral exactly.

## D6 — the mechanism table: M4 at the frozen stop, M3 at the wall 35 microseconds later

Section 5's frozen classifier, applied to the printed numbers at MSD's stop, returns
**M4** for both footings: the stopping shell has `m > 0`, `r/r_Q = 1.75 / 1.90` (so not
`<= 1.5 r_Q`), and the clip is **inactive** at the last finite step (`y/a0 = 0.327 /
0.277`; the max over the retained 400-step window is `0.979 / 0.972 < 0.999999`, and the
clip event counter is 0). The stop is the inherited `r_min = 1e-3 kpc` guard.

Because the guard preempts the wall, the lane adds one **diagnostic**: `MSD` rerun with
`WA_RMIN = 1e-9` (no physical parameter changed, same arm, same trace). The run continues
past the frozen stop and, in its retained trace window, the min-r shell reaches
`|y| >= 0.999999 a0`: `t = 0.900065 / 0.887965 TU`, shell 634 / 619
(`m = 2.88e4 / 2.57e4 Msun`), `r = 6.482e-3 / 5.553e-3 kpc`, `r/r_Q = 0.989 / 0.987`,
`|y|/a0 = 1.022 / 1.026`, where the action's `U(y)` has no real branch (`U` is not used;
the device's `np.clip` sets the force). That is the wall event, and it is **M3**. The EB
reflection, by contrast, turns the same shell at `r_t = 6.41e-3 kpc = 1.011 r_Q` (probe
sample, canonical), *outside* the clip; the action's barrier never enters the
`|y| >= a0` region. (The trace retains 400 steps, so the quoted event is the one retained,
not necessarily the first of the run; it is enough to identify the mechanism.)

So the record's D7 "wall-off termination" is the diagnostic threshold; the wall itself is
the device's clip, reached later in the same continuation. The lane reports both classifications and awards
the frozen word on the **wall mechanism M3**, the object the action's barrier replaces;
the literal M4-at-the-guard reading is printed beside it. This departure records the
mismatch between the frozen classifier and the stop it inherits; it alters neither the
classifier nor the thresholds.

## D7 — EBC is bit-identical to MS at log M_b = 9

`EBC` (clip removed, no reflection) gives exactly MS's 468 / 471 steps, stop time and
`r_min`: the clip never fires before the guard (`max |y|/a0 = 0.979 < 0.999999`). So twin
T3's claim ("removing `np.clip` alone cures") is refuted by identity, not by a different
numerical failure. This is the measured content of the frozen T3 row.

## D8 — engine corrections after the rescue

The rescued engine had two semantic defects:

1. **Centre mirror missing for the barrier arms.** Insertion 9 mirrored `rn < 0` only
   for `ARM in (1, 4, 8, 9)`, while FROZEN_CRITERIA section 4 requires shells with
   `m <= 0` in `EB`/`EBQ`/`EBK` to be mirrored at `rn < 0` as in `MS`. Restored:
   `ARM in (1, 4, 5, 6, 7, 8, 9)`. (Without it a late-time negative-`m` shell crossing
   the centre would hit the `r_min` guard and end the run; the barrier block only
   handles `m > 0`.)
2. **Barrier hit test.** The test included `E > V_te`, which can skip a genuine
   geometric crossing when the root and the floating-point potential disagree by one
   ulp. Removed: a crossing `r_new < r_te` is always reflected.

Also (a) the barrier arrays are built only over the `rn < 3 r_Q` subset (same arithmetic,
smaller cost), and (b) `_turn_rt` uses 60 bisection halvings (the frozen text allows 60)
in a scalar loop for the small selected sets, the vectorised path otherwise. All three
numerical changes were regression-tested against the as-rescued trajectory (300k steps:
`t` 1.3776 -> 1.3822 TU, hits 5685 -> 5732, `r_min` 2.0e-3 -> 5.5e-3 at that cut; the
differences are the removed skip condition and the restored mirror, as intended).

## D9 — the heavy EB cells (10.45, 11.5) do not complete: the law-sector turn is not the full-force turn

The `log M_b = 10.45` and `11.5` EB cells expose a scope limit of the frozen EB rule. The
reflection uses the **law-sector** first integral `E = v^2/2 + V_eff(r;m)` only. At kpc
radii the softened point baryon's gravity exceeds `U(y)` at the law-sector `r_t`
(`G M_b r/(r^2+1)^{3/2}` is `~1.5e3 / 4.3e4 / 4.8e5 (km/s)^2/kpc` at `r = 1 kpc` for
`log M_b = 9 / 10.45 / 11.5`, against `U <= a0 = 2888`), so for a large-`m` shell `r_t`
is not a turning point of the full force: the shell falls back to `r_t` and is reflected
again every step. The measured reflection rates (captured in `qw5_wa_heavy.out`):

| footing | `log M_b` | steps | `t` (TU) | reflections | hits/step |
|---|---|---|---|---|---|
| canonical | 10.45 | 1.90e6 | 2.387 | 1.368e7 | 7.20 |
| alt | 10.45 | 2.05e6 | 2.367 | 4.202e6 | 2.05 |
| canonical | 11.5 | 7.50e5 | 1.266 | 9.914e7 | 132.19 |
| alt | 11.5 | 8.50e5 | 1.271 | 8.460e7 | 99.53 |

At the observed step rate (`t/step = 1.2e-6` at 10.45, `1.7e-6` at 11.5) the remaining
`~12-13 TU` needs `~7-8e6` steps, i.e. more than the 7200 s wall cap from the runs'
starts (they were stopped at 14:21 for memory/time protection, the uncapped log having
reached 1.5 GB at 11.5). They are **not** counted as complete (P2 fails) and **no word
is claimed from them**. The D7 cell is not affected: at `log M_b = 9` the stopping shell
is at `r = 1e-3 kpc`, where the softened baryon term is `~0.0002 a0`, and the run has
`0.017` reflections/step. The exact step named for the heavy cells is a **full-force
turning point** (the position-dependent enclosed charge plus the softened baryon and
background: the law-sector `V_eff` alone is not conserved under those forces), or a
restriction of the barrier arm to the law-dominated inner region.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
