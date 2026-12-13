# QW5_WALLOFF2 — the full-force turning-point barrier: the pinning is cured, M9 and 10.45 complete on both footings, the 11.5 cells stop on the frozen step bracket

**Word: OPEN (exact step) lane-wide under the frozen six-cell P2 — with the substantive
answer printed beside it.** The full-force barrier of FROZEN_CRITERIA F1a-F1e is built,
tested and run. It **cures the wall-off pinning at every cell it runs**: the
consecutive-step re-hit fraction is **0** everywhere (QW5_WALLOFF's law-sector barrier
measured 2-132 hits per step), reflections per step are `0.010-0.051`, the barrier energy
book is `<= 2.8e-13` per reflection, and the exact count ledger closes to `<= 6.6e-15`.
`FB` **completes `log M_b = 9` and `10.45` on both footings** (`stop = None`, `z = 0`).
The two `11.5` cells are **not** pinned either — they run to `z = 0.122 / 0.211` with
1.0M / 0.94M reflections at `0.051 / 0.047` per step — but they need more than the
frozen `WA_STEPCAP = 2.0e7` steps to reach today, and stop there. **F2 therefore fails
(4/6); the word is OPEN, and the named exact step is the `11.5` cells' step bracket.**
The frozen `D_3` bench at `log M_b = 10.75` is **not formable** (it needs a `z = 0`
surface in all three cells); `D_3` at the record's own `R_3(t)` surface is reported per
cell and per footing.

What the turn actually is, printed per shell (F5): at the heavy cells **every reflecting
shell's full-force turning radius sits at `r_t/r_Q = 1.000000`** — within `1e-9` of the
exclusion radius `r_Q = sqrt(Gm/a0)`, where the law sector's `artanh` branch point is.
The reflection is therefore applied at the declared floor `1.001 r_Q` with the speed the
frozen potential gives there. At `log M_b = 9` the set is mixed: 279-314 of 400 listed
shells sit on the floor and the rest have representable roots up to `1.058 r_Q`. **This is
the answer to QW5_WALLOFF's named step**: at kpc radii the softened baryon does not move
the turn *radius* (the law barrier's exponential wall dominates the gradient), it moves
the turn *existence* — the law-sector `r_t` is not a turning point of the full force, and
the full-force turn is the exclusion radius itself.

The lane changes no gate word, adopts nothing, and pools no footings. `kappa = 1/2`,
`5.41` and `L*` are FITTED. Every number below comes from `qw5_wa2_engine.py`,
`qw5_wa2_analyze.py`, the twins/controls, or a committed file named in `SOURCES.md`.
Frozen criteria committed alone first at `16f794348a`; the code-as-built commit is
`444ad285c7`; the result commit carries this file.

## 1. The frozen question and what was run

QW5_WALLOFF (`f9c1d57d69` + `3a6609d64e` + `b7c2bba081`, read-only) cured the wall-off
termination at the D7 cell `log M_b = 9` with the law-sector barrier
`V_eff = -Gm/r + (Gm/r_Q) artanh(r_Q/r)` and named its own exact step: *at `10.45` and
`11.5` the law-sector turning point is not the full-force turn* — the softened baryon's
gravity at kpc radii exceeds `U(y)` at the law-sector `r_t`, so the reflected shell falls
back and is reflected again every step (measured 1.37e7 reflections at 10.45 canonical,
9.91e7 at 11.5 canonical). This lane builds that step.

- **`FB`** (primary) — the full-force barrier of section 2, `log M_b = 9, 10.45, 11.5`,
  both footings: the total radial force's exact frozen-coefficient first integral and its
  outermost turning radius, replacing the `1.2 r_Q` device wall and the `np.clip`.
- **`FBD`** (diagnostic, same physics, `WA_STEPCAP = 4e5`) — the per-shell turning-radius
  tables (F5) at the first reflection set and at a later state.
- **`B`, `MS`, `FD`, `FBK`, `FBX`** — the frozen null arm, the inherited wall-off arm, the
  unguarded full force (no reflection), the `1.01 r_t` bracket, and the device wall
  restored (twin T1's arm).
- Resource brackets (declared, not physics): `WA_WALLCAP`, `WA_STEPCAP`, `WA_RMIN`;
  see `DEPARTURES.md` D1-D10. The device's own force, `dt` rules, `U(y)`, S1 charge and
  background are unchanged; the only replaced object is the reflection hook.

## 2. The exact full-force turn (F1a-F1e), and what is not exact (F1c)

For a shell at radius `x` with the mean field frozen at the instant,

    F_full(x) = -G M(t) x/(x^2+eps^2)^{3/2} - G Q_c/x^2 + k_bg(t) x + [ -y(x) + U(y(x)) ],

    y(x) = G m_c/x^2,   r_Q = sqrt(G m_c/a0),   k_bg = -(4 pi/3) G rho_b0 a(t)^-3 + Omega_L H0^2,

and its exact antiderivative on `x > r_Q` is

    Phi(x) = -G M(t)/sqrt(x^2+eps^2) - G Q_c/x - (1/2) k_bg(t) x^2
             - G m_c/x + (G m_c/r_Q) artanh(r_Q/x),

with `-dPhi/dx = F_full` **literally** (control C2: every sympy residual exactly 0, on
both footings' `a0`). The turning radius is the **outermost root** of `Phi = E` on
`(r_Q, x_c]`, `E = v^2/2 + Phi(x_c)`; `V_law -> +inf` at `r_Q^+` guarantees a root, and
`r_t > r_Q` for every finite `E` (F1d). The reflection is the elastic mirror of that
first integral.

**What is not exact, stated plainly (F1c).** The live ODE carries `Q_tot'(x)` and `m'(x)`
(and, in the S1 device, `Q_tot` is a rank step function, so `Q_tot'` is a sum of delta
functions at the shells). No single-shell potential can represent those terms. `Phi` is
the exact first integral of the *frozen-coefficient* full force — the instantaneous
(adiabatic) turn — and the honest measure of that approximation is the **inter-reflection
drift**, `|E_b(k+1) - E_b(k)|/|E_b(k)|` between consecutive reflections of the same shell,
reported per cell below (median `2.3e-3 .. 2.1e-2`) and **not gated**. The per-reflection
construction residual is exact (`<= 2.8e-13`) because the outgoing speed is taken from the
same first integral.

## 3. The turning radii, printed per shell (F5)

`qw5_wa2_turns.out` carries every listed shell. The two frozen snapshots per cell, both
footings, 400 innermost shells each:

| cell | snapshot | `r_t/r_Q` min / median / max | floor shells |
|---|---|---|---|
| canonical 9 | z = 7.521 | 1.000000 / 1.000287 / 1.041893 | 314 / 400 |
| canonical 9 | z = 4.026 | 1.000000 / 1.000064 / 1.058424 | 279 / 400 |
| canonical 10.45 | z = 8.457 | 1.000000 / 1.000000 / 1.000000 | 400 / 400 |
| canonical 10.45 | z = 5.228 | 1.000000 / 1.000000 / 1.000819 | 400 / 400 |
| canonical 11.5 | z = 8.676 | 1.000000 / 1.000000 / 1.000000 | 400 / 400 |
| canonical 11.5 | z = 5.803 | 1.000000 / 1.000000 / 1.000000 | 400 / 400 |
| alt 9 | z = 7.521 | 1.000000 / 1.000447 / 1.038536 | 307 / 400 |
| alt 9 | z = 4.192 | (same file, `qw5_wa2_turns.out`) | — |
| alt 10.45 | z = 8.457 | 1.000000 / 1.000000 / 1.000000 | 400 / 400 |
| alt 10.45 | z = 5.361 | 1.000000 / 1.000000 / 1.000000 | 400 / 400 |
| alt 11.5 | z = 8.676 | 1.000000 / 1.000000 / 1.000000 | 400 / 400 |
| alt 11.5 | z = 5.985 | 1.000000 / 1.000000 / 1.000000 | 400 / 400 |

`r_t/r_Q = 1.000000` means the F1d root sits within `1e-9` of the branch point (no
representable root above it): the full-force turn *is* the exclusion radius, and the
reflection is applied at `r_te = 1.001 r_Q` with `v_te = sqrt(2 (E - Phi(1.001 r_Q))) >= 0`.
Example rows (canonical 10.45, z = 8.457): shell 26, `m = 7.21e3 Msun`,
`r_Q = 3.27662e-3 kpc`, `r_t = 3.27662e-3 kpc`, `r_te = 3.27989e-3 kpc`,
`E = -3.23138e3 (km/s)^2`, `r = 5.41000e-3 kpc`, `v = -56.4 km/s`, floor 1.

The reflection census confirms the same statement quantitatively: `FB`'s floor fraction is
`90,428/90,498 = 99.92 %` at canonical 9, `391,636/391,641 = 99.999 %` at canonical 10.45,
`1,015,926/1,015,929 = 99.9997 %` at canonical 11.5. The few non-floor reflections are the
M9 shells whose law-dominated turn is a genuine root (`1.0000-1.058 r_Q`).

## 4. Results: termination (F2), conservation (F3), no pinning (F4)

`FB`, six graded cells, both footings:

| footing | `log M_b` | steps | wall (s) | `stop` | `z_end` | `r_min` (kpc) | reflections | floor | re-hit | refl/step | `|dE|/|E|` max | drift median | ledger residual |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical | 9 | 7,787,353 | 2567 | **None** | -0.000 | 1.358e-2 | 90,498 | 90,428 | 0 | 0.0116 | 1.66e-14 | 2.07e-2 | 6.60e-15 |
| alt | 9 | 8,685,465 | 2750 | **None** | 0.000 | 4.843e-3 | 89,531 | 89,492 | 0 | 0.0103 | 1.19e-14 | 1.99e-2 | 3.54e-15 |
| canonical | 10.45 | 15,660,124 | 4788 | **None** | -0.000 | 1.832e-2 | 391,641 | 391,636 | 0 | 0.0250 | 3.34e-14 | 8.62e-3 | 4.78e-15 |
| alt | 10.45 | 16,852,425 | 5009 | **None** | 0.000 | 9.345e-3 | 400,253 | 400,248 | 0 | 0.0238 | 2.36e-13 | 8.25e-3 | 0.00e+00 |
| canonical | 11.5 | 20,000,000 | 6513 | STEPCAP | 0.122 | 2.637e-2 | 1,015,929 | 1,015,926 | 0 | 0.0508 | 2.76e-13 | 2.32e-3 | 2.13e-15 |
| alt | 11.5 | 20,000,000 | 6369 | STEPCAP | 0.211 | 2.618e-2 | 937,450 | 937,436 | 0 | 0.0469 | 7.37e-14 | 2.56e-3 | 9.69e-16 |

- **F2 (completion) — FAIL, 4/6.** `9` and `10.45` complete on both footings with
  `stop = None`, `r_min > 0` and `z_end <= 0.05`. The two `11.5` cells stop on the frozen
  `WA_STEPCAP = 2.0e7` after reaching `z = 0.122 / 0.211` of the 13.32-Gyr span
  (`t = 11.70 / 10.68` Gyr). The step bracket, not the force, is what stops them: they
  need `~2.3e7 / 2.6e7` steps at the measured `~0.32 ms/step` (D10).
- **F3 (conservation) — PASS on all six.** label charge
  `|q_tot/(3375 M_b) - 1| <= 1.78e-15`; barrier energy book `<= 2.8e-13` per reflection
  (threshold `1e-10`); exact count ledger
  `|Delta Q - (q_in - q_out)| / |q_in - q_out| <= 6.6e-15` (threshold `1e-12`) on the
  record's `R_3(t)` surface. The inter-reflection drift is the reported F1c number.
- **F4 (no pinning) — PASS.** `reflections/step = 0.010-0.051` (threshold `< 1.0`); the
  consecutive-step re-hit count is **exactly 0** in all six cells (threshold fraction
  `< 0.05`). QW5_WALLOFF's law-sector barrier measured 2.05-132 hits/step on the same
  device; the full-force turn removes the re-hit entirely.
- **`FD`** (no reflection, clip off, wall off) plunges to `r = 9.82e-10 / 9.85e-10 kpc` and
  stops on the relaxed guard in 1152 / 1171 steps — QW5_WALLOFF's M3 wall, reproduced. The
  barrier is what prevents it.
- **`B`/`MS`** reproduce the frozen device: `B` 149,001 / 150,088 steps, `D_ext(end) =
  0.04434 / 0.04025` (the stored QW5_G0B_POST values), `MS` stops at
  `r_min = 9.867e-4 / 9.837e-4` kpc (the frozen M4 numbers) after 468 / 471 steps.

## 5. `D_3` at the record's own `R_3(t)` surface (reported, not gated)

`D_ext` = `C_law(R_3)/M_b` at the record surface, per cell:

| footing | cell | `z ~ 0` | `z ~ 0.3` | `z ~ 2.2` |
|---|---|---|---|---|
| canonical | 9 | 0.03328 (19.5531) | 0.03880 (15.7398) | 0.02766 (5.1483) |
| canonical | 10.45 | 0.04354 (11.0639) | 0.06473 (8.8867) | 0.05545 (2.8813) |
| canonical | 11.5 | 0.08902 (6.6187) at `z = 0.122`, NOT at `z = 0` | 0.09394 (5.8104) | 0.09639 (1.8135) |
| alt | 9 | 0.02969 (21.5392) | 0.03529 (17.3448) | 0.02732 (5.6978) |
| alt | 10.45 | 0.04689 (12.2045) | 0.05668 (9.8104) | 0.05242 (3.2056) |
| alt | 11.5 | 0.08724 (6.8491) at `z = 0.211`, NOT at `z = 0` | 0.08013 (6.4254) | 0.08356 (2.0278) |

Against the frozen lane's own numbers: the D7 cell (`log M_b = 9`) moves from QW5_WALLOFF's
law-sector `EB` `0.02542 / 0.01846` to `0.03328 / 0.02969` (the full-force flow delivers
`1.31x / 1.61x` more at the record's final surface), and from the frozen `B` arm's
`0.04434 / 0.04025` to `0.75x / 0.74x` of it. The `C_law/M_b` column reproduces the
frozen lane's `19.5531 / 21.5392` exactly (it is a function of `R_3` and `M_b` only).

**The `10.75` bench is not formable.** QW4's bilinear construction needs a `z = 0` surface
and a `z = 2.2` surface in all three cells `9 / 10.45 / 11.5`; the `11.5` cells have no
`z = 0` surface (they stop at `z = 0.122 / 0.211`). No `D_3(10.75)` number is claimed.
`D_3` at the record surface rises with mass in the two cells that do complete
(`0.0333 -> 0.0435` canonical, `0.0297 -> 0.0469` alt at `z = 0`) and the incomplete `11.5`
reading at its stop surface is `0.0890 / 0.0872`; the frozen target `D_3 >= 1` is not met
anywhere, as in every prior lane. The frozen `0.08570 / 0.07770` are NOT reproduced — no
movement claim against them is made, only the cell values above.

## 6. Twins and controls

| id | result | catching numbers |
|---|---|---|
| T1 | **fails as required** | with the device's `1.2 r_Q` wall restored (`FBX`, 685,112 steps), the full-force first integral jumps `median 7.2e-8, max 2.27e-4` per wall reflection (`> 1e-6`), and the full force at the wall is still **inward** by up to `13.64 a0`; the wall is not the full-force turn |
| T2 | **fails as required** | with `F = -y - U(y)` the sympy derivative identity leaves `2 G m/(r_Q^2 - x^2)`, and the 1-D integration's `|dE|/|E|` reaches `3.20e-1` over 3060 RK4 steps |
| T3 | **fails as required** | `eps = 0` changes the full-force acceleration by up to `3.76e6x` and the first integral by `9.60e2x` at the reflecting shells (1200 shells, three cells); the turning *radius* changes by up to `4.0e-2` — the softening is load-bearing in the force even where it barely moves the radius |
| C1 | pass | the engine reproduces the stored frozen null arm `B` bit-for-bit: 667 rows x 90 columns, max relative deviation `0.000e+00`, NaN positions identical, both footings |
| C2 | pass | 10/10 sympy residuals exactly `0`; both footings' `a0` reproduced (`2888.307771 / 3490.543840`) |
| C3 | pass | `|dE|/|E| <= 2.2e-12` over 15k-35k RK4 steps through a full-force turn, six cases (three cells x two footings) |
| C4 | pass | `FB` and `MS` share the 2400-shell initial force array bit-for-bit (`max |dA| = 0.0`), both footings |
| C5 | pass | `turn_full` vs an independent Brent solve: worst `9.8e-15` relative over 40 shells x 2 footings; `r_t > r_Q` everywhere; 52 floor shells declared |

All controls compile (`python3 -m py_compile`); all twins exit 1 with their numbers
captured in `twins/*.out`.

## 7. What is not claimed, and the open steps

- No claim about `5.41`, `L*`, `kappa`, or any observed object. No gate word, label,
  scorecard or record file is touched. The pressure channel and D5's free-boundary
  (saturated-flux) solver are neither re-run nor built.
- The derivation is the reduced law sector of action (A) as the record writes it, radial,
  thin shells, one ODE per shell, the FLD1/CSD1 device's own integration, background and
  S1 charge. The barrier is **not** a continuation of `W` beyond `u = -1` (QW5_WALLOFF's C1
  stays REFUTED); it is the admissible branch's exact first integral and an exclusion
  radius.
- The lane-wide frozen word is **OPEN** because the six-cell P2 fails on the two `11.5`
  cells. The named exact step is their **step bracket**: at the measured `~0.32 ms/step`
  they need `~2.3e7 / 2.6e7` steps, above the frozen `2.0e7`. The physics of the cure is
  measured on them up to the stop (no pinning, exact book, ledger closed) and completed on
  `9` and `10.45`.
- `D_3` at `log M_b = 10.75` stays not formable; a `z = 0` `11.5` surface is the missing
  object. `D_3 >= 1` is not met anywhere.
- The floor class (`r_t` within `1e-9` of `r_Q`, reflection applied at `1.001 r_Q`) is the
  numerical realisation of F1e; its energy cost is bounded by `Phi(1.001 r_Q) - E` and is
  visible in the barrier book (`<= 2.8e-13` measured). A hard-wall boundary-layer
  integrator that resolves `r_Q(1 + exp(-O(10^3)))` is not built, and is the natural next
  instrument if the `1.001` floor is ever thought to matter.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
