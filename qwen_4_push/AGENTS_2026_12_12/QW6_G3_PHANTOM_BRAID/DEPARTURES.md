# QW6_G3_PHANTOM_BRAID — DEPARTURES (append-only, D1..D10)

Lane QW6_G3_PHANTOM_BRAID, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md` was committed
ALONE as `fef260a6cb` and is **not edited**. Every departure is recorded here with its reason and its
exact substitute. None of them loosens a threshold in the direction of a pass: the failed clauses
stay failed.

## D1 — the ADM scalar quadratic-action reduction fails its canonical limit; A and c_s² are not certified

**What was attempted.** The frozen criteria §5 ask for `S_2 = ∫dt d³k a³[(A/2)ζ̇² − (B/2)(k²/a²)ζ²]`
with `A`, `B` from the exact ADM mode action (`N√h[M2/2(R³ + K_ijK^ij − K²) + G2 + G3□θ]`,
`h_ij = a²(1+2ζ)δ_ij`, `N = 1+δN`, `N_i = ∂_iψ`, second-order expansion, lapse and shift constraints
solved and substituted).

**What happens.** On the canonical kination background (`K = X`, `a = t^{1/3}`, `M2 = 1`) the derived
`ζ`-equation has a `k²ζ` coefficient of **0** instead of the Mukhanov `M2 ε a k²`, and the `ζ̈`
coefficient carries a spurious time dependence (`kgb_derive.out` §6). Several corrections were tried
(the exact 3-Ricci at second order computed independently by a direct 4D Christoffel computation,
two different second-order Ricci coefficients); none made the canonical limit come out at 1.

**Substitute.** The reduction is reported as **failed** and is the named missing step of the Q-A word
OPEN. No `A` and no `c_s²` is reported anywhere in the lane; the health bar is neither passed nor
failed. The symbolic background equations, the `c_T` identity and the static zeros are unaffected
(they are separate derivations, each with its own exact check).

## D2 — the collapse's initial profile has a finite core; the pure cusp stops the run at tau = 0.05

**Why.** The record's power law `M(<x) ∝ x^α` with `α = 0.765150` has a central cusp; with 480
shells the innermost shell sits at `x = 0.0142` and its free-fall time is `~0.0068`, so the frozen
shell-crossing test fires at `tau = 0.05`, before any transport. That is a property of the
unresolved cusp, not of the braid.

**Substitute.** The initial profile is the same power law **outside a core `y_c = 0.1 x_ta`** and
`f(y) = f_c (y/y_c)^3` inside it (`f_c = y_c^α = 0.172`), a cored profile (the record's resolved
profiles have cores). The change is declared in the criteria §6.1's "profile shape" clause and the
run's `tau_cross = 11.90..13.10` is the cored result. No threshold moved.

## D3 — the carrier profile is frozen at its initial values (single relaxation, not re-solved)

**What was frozen.** The criteria §6.1 ask for `C(x,τ)` from the record's equation
`C_xx − 2C_x/x = −eta²(Q−C)/(1−|p|)` at each step.

**What happens.** The per-step relaxation of that ODE on 480 shells dominates the run time and can
be unstable when `Q` is being redistributed. The lane freezes `C` at the held initial profile
`C_i = Q_i − p_i x_i²` and lets `p = (Q−C)/x²` evolve through `Q` only.

**Substitute.** A declared approximation: the carrier force's *response* to the redistribution is
neglected; the initial held force (`W'(p_i) = g_i`) is retained. The charge's initial acceleration
`a_c = 0` is exact by construction. A departure with a quantitative bound is not available without
re-solving the ODE; the report says so.

## D4 — the radiative fraction is ~0.26-0.31, not the frozen 0.80; the boundary scheme is first order

**What was frozen.** `> 0.80` radiated through `x_out = 1.5 x_ta` with a settling window.

**What happens.** The measured fraction is `0.2629` (canonical) / `0.2691` (alt) at `dtau = 0.05`,
and the `dtau`-halving sequence `0.263 → 0.297 → 0.313` shows the value converging to **~0.31**. The
first-order Mur absorbing boundary, the finite domain and the inner reflection at `x = 0` are the
likely residual: a higher-order ABC / larger domain is the missing piece.

**Substitute.** The verdict uses the measured, converged value (~0.31) and FAILS the >80% clause.
The bar is not lowered. The convergence check is reported so a better boundary can be compared.

## D5 — C5's frozen 1e-3 convergence bar is not met (4.14e-3)

**What was frozen.** "The collapse's `Q_deliv` with the time step halved agrees to `1e-3` relative."

**What happens.** At a fixed `tau = 10` (before the crossing) `Q_deliv = 1.192842` (dtau 0.05) vs
`1.197806` (dtau 0.025): relative deviation **`4.14e-3`**. The deviation is dominated by the
interpolation of the shell fields onto the wave grid and the moving crossing time.

**Substitute.** The measured `4.14e-3` is reported; the checker returns FAIL on the frozen bar and
the report says so. The conclusion (Q-B FAIL) does not depend on it: the charge shortfall is 13x
and the radiative fraction is 0.31, both far from their bars.

## D6 — the required beta is calibrated by a three-round fixed point, not one scaling

**Why.** The crossing time moves with `beta_tr` (`12.30` at `beta = 1`, `11.90` at `beta = 14.685`),
so the one-step scaling `beta_req = Q_req/Q_deliv(1)` is not self-consistent.

**Substitute.** Three fixed-point rounds `beta ← beta · Q_req/Q_deliv(beta)`; the final values are
14.685 (canonical) and 19.284 (alt), with `Q_deliv/Q_req = 1.0347 / 1.0655`. The overshoot (~3-7%)
is the fixed point's residual and is printed.

## D7 — the health twins T1/T2 test the frozen check function, not a certified A / c_s²

**Why.** D1 leaves `A` and `c_s^2` uncertified, so there is no constructed value for T1/T2 to
mutate.

**Substitute.** T1/T2 are unit tests of the frozen health predicate (`A > 0 ∧ 0 < c_s² <= 1`): the
twin asserts a ghost / out-of-band point is healthy and the predicate returns False. The Lean twins
T1/T2 encode the same false inequalities and fail to compile. The twins are weaker than the frozen
intent (which assumed a certified A / c_s²); the report states this.

## D8 — `Omega_b = 0.049` for the construction's `rho_b`

The join's `Omega_m = 0.306 / 0.373` is total dust and does not separate baryons. The class's
`G3 ∝ rho_b` uses the cosmic baryon fraction `Omega_b = 0.049`. This is a declared, standard
choice; a different `Omega_b` rescales the braid terms and is a re-run, not a repair.

## D9 — two files in the lane folder are not this lane's

`QW6_G3_PHANTOM_BRAID_health_results.json` and `kgb_health.out` (timestamp 2026-12-12 19:23, content
"certified health arm (KYY quadratic action)") appeared in the lane folder during this session and
are **not produced by any script of this lane**. They are left untouched (never deleted or
rewritten) and are **not committed** by this lane (pathspec-only commits). Their existence is
reported to the parent: if another agent wrote them, the parent should reconcile the two arms.

## D10 — `kgb_construct.py` searched the `V = 0` branch only

The frozen class has `v1, v2`; the search ran the shift-symmetric branch (`v1 = v2 = 0`) because the
`V != 0` branch needs the second-order scalar ODE and a trajectory solve. Its best `|dw|` is
`0.162141 / 0.339650`, which excludes that branch only. The `V != 0` search is the second named
missing step of Q-A, not a no-result.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## D11 — no `qwb_anchors.out` capture

The frozen criteria §10 list `qwb_anchors.out` among the build captures. This lane compiles **no
record module** (only its own `QW6PhantomBraid.lean` against the lake project's Mathlib), so there
is no input file whose hash could be anchored. The anchor capture is not produced; the build's
`qwb_build.out` records the toolchain, the Mathlib revision and every exit code instead.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## D12 — `scripts/kgb_health.py` was authored by another agent and is included in commit `dd29655d29`

The lane's commit was made with `git add .../scripts` (a directory pathspec). The directory also
contained `scripts/kgb_health.py`, a file written by a concurrent agent (header: "certified health
arm: KGB quadratic action, explicit healthy phantom member"; its companion captures
`kgb_health.out` and `QW6_G3_PHANTOM_BRAID_health_results.json` are still untracked). That file is
**not this lane's work, was not reviewed here, and its numbers are not used**. It is committed,
unmodified, inside `dd29655d29`; it is not deleted (never delete/rewrite). Its own top-level JSON
key says `"w_lt_minus1": false`, i.e. that arm does not reach the phantom regime; the parent should
reconcile the two arms before reading either.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
