# QW6_G3_PHANTOM_BRAID — REPORT

Lane QW6_G3_PHANTOM_BRAID, qwen_4_push wave 2026-12-12. Neon suggestion #2
(`qwen_4_push/neon_suggestions/05_BEST_NEXT_LANES.md` lane 2; `04_TWENTY_LANES_FOR_QWEN4.md` lanes 6
and 14; `01_BREAK_THE_14_OF_17_CEILING.md` N4), against `QW6_PHANTOM_HEALTH` (NO-GO on the
barotropic/`K(X)` phantom), `QW5_QCD_DE_JOIN` (arm A1 `w(0) = -0.95473`, `w(3) = -2.04792`, crossing
`0.630542`) and `QW5_ACTION_TERM` (six exact static zeros; `Q_req = 3.558300 / 4.489800 M_b`;
released energy `9.1372904310e51 / 1.2726878524e52 J`).

Criteria `FROZEN_CRITERIA.md`, committed ALONE as **`fef260a6cb`** before this lane held any script,
number, result or Lean file. Run order: criteria commit → `scripts/kgb_derive.py` → 
`scripts/kgb_construct.py` → `scripts/collapse.py` → `scripts/check.py` (+ the four `MUTATE=` runs) →
`python3 build_qw6.py <empty folder outside the repo>` → `scripts/assemble.py`.
**Information only: adopts nothing; changes no gate word.** kappa = 1/2, the share 5.41 and L* are
FITTED. Footings are never pooled; the two join arms A1/A2 are printed separately. No network.
Every number below is printed by a committed script and its capture.

---

## 1. The verdicts

**Q-A (cosmology): OPEN (exact missing step named).**
The two missing steps, both exact:
1. **The KGB scalar quadratic-action reduction.** The lane's own ADM mode-action reduction was built
   and checked against its two exact limits; it **fails the canonical (`K = X`) limit** (the
   `k^2 ζ^2` coefficient comes out 0 instead of the Mukhanov `M2 ε a k^2`; the ratio is not 1 and
   carries a spurious time dependence — `kgb_derive.out` §6). No `A` and no `c_s^2` is therefore
   certified, and none is reported. *This is the exact missing computation.*
2. **The `V(theta) != 0` branch of the enumerated class.** The shift-symmetric branch
   (`V = 0`, `G2 = -L0 + k1X + k2X^2 + k3X^3`, `G3 = rho_b (g1X + g2X^2)`) was searched by least
   squares against the join's `w(z)` on the frozen 11-node grid. The best found is
   **`max |w_model - w_join| = 0.162141` (A1) / `0.339650` (A2)**, against the frozen 0.02 bar;
   the model crossing is `0.2225` (A1) / `1.3575` (A2), against `0.630542` / `0.743323`. The
   branch does not pass. The `v1, v2 != 0` branch (a second-order scalar ODE) was not searched;
   that is the second missing step, not a no-go.

**Q-B (collapse): FAIL — three clauses named.**
- **Charge at natural coupling.** With `beta_tr = 1` (the lane's natural, dimensionless,
   gravitational-strength value in the record's units) the braid delivers
   **`Q_deliv = 0.264178 M_b` canonical (7.424 % of `Q_req`) / `0.262826 M_b` alt (5.854 %)** —
   short by **13.47x / 17.08x**.
- **The required coefficient.** The fixed-point `beta_req` that delivers `Q_req` before
   shell-crossing is **14.685 (canonical) / 19.284 (alt)**, i.e. **1.17x / 1.53x above the
   perturbative ceiling `4 pi = 12.566`** → the operator is EFT-uncontrolled there. At that
   coefficient the charge clause itself passes (`Q_deliv/Q_req = 1.0347 / 1.0655`) and the collapse
   reaches it before shell-crossing (`tau_cross = 11.90 / 13.10`), so the failure is the coupling,
   not the transport dynamics.
- **Radiative export.** The N1 carrier wave carries only **`0.2629` canonical / `0.2691` alt** of
   the released energy out through `x_out = 1.5 x_ta` in the settling window; the `dtau`-halving
   sequence `0.2629 → 0.2970 → 0.3130` (dtau 0.05 / 0.025 / 0.0125) converges to **~0.31**, still
   **below the frozen 0.80 bar** (DEPARTURES D4).

**Beside the two verdicts:**
- **`c_T = c`: PROVED (scope).** `F_T = G_T = G4 = M_Pl^2/2` and `G5 = 0` give
  `c_T^2 = G_T/F_T = 1` identically on every background; symbolic residual 0 (`kgb_derive.out` §4)
  and Lean-proved (`QW6PhantomBraid.lean`: `cT2_eq_GT_div_FT`, `cT2_eq_one`, `cT2_const_G4`,
  `cT2_ne_one_of_neq`; axioms `[propext, Classical.choice, Quot.sound]`, 0 sorry).
- **The six static zeros: exact.** G0a/G1/G3/G4/G5/G9 with their witnesses (§6 below); G1 and G9
  are exact angular integrals (`0`), G4 is the Lean identity, G0a is `J = 0` at `u = 0` (every
  factor of the braid current carries a velocity), G3 has no `d(metric)`, G5's TT projection of a
  radial current is zero.
- **Twins: 4/4 FAIL on content** (numeric `MUTATE=t1..t4`, each exit 1; Lean `QW6T1..T4`, each
  fails to compile). **Controls: 5/6 PASS**, C5 misses its frozen `1e-3` bar at `4.14e-3`
  (DEPARTURES D5); Lean controls compile.

---

## 2. The background equations (derived, exact)

From `S/V = ∫dt a^3 [ -3 M2 H^2 + G2 - G3 (theta_ddot + 3 H theta_dot) ]` (the R term integrated by
parts; the theta_ddot handled by the extended Euler-Lagrange equation), with
`G2 = -L0 + k1X + k2X^2 + k3X^3 + v1 theta + v2 theta^2/2`, `G3 = rho_b (g1X + g2X^2)`,
`X = theta_dot^2/2`:

- **a-equation** (`Ea/(3a^2) = 0`): printed in full in `kgb_derive.out` §1. Its pressure read-off is
  `p_theta = K + V + rho_b X f,X (2 theta_ddot - 3 H theta_dot)` with `f = g1X + g2X^2`; the braid
  term is verified exactly (`kgb_derive.out` §3, residual 0).
- **theta-equation**: `6 Hdot rho_b X f,X - 3 H theta_dot (k1 + 2 k2 X + 3 k3 X^2) + v1 + v2 theta
  = 0` (the `rho_b_dot = -3H rho_b` substitution). The `theta_ddot` terms cancel identically in this
  class — the shift charge is conserved, so the field equation is first order.
- **rho_theta** (Ostrogradsky constraint): `L0 + k1X + 3k2X^2 + 5k3X^3 - v1 theta - v2 theta^2/2
  - 9 H rho_b theta_dot X g1 - 15 H rho_b theta_dot X^2 g2`.

**Checks, exact residuals 0:** C3a `G3 = 0` gives `p_theta = K` and `rho_theta = 2XK,X - K`
(`L0 + k1X + 3k2X^2 + 5k3X^3`); C3b `K = X` gives `p_theta = rho_theta = X`. The equations are
therefore exact for the stated action; the G3 sector's structure is the action's, not repaired.

---

## 3. The construction attempt (Q-A, background level)

Units `3 M2 H0^2 = 1`, `H0 = 1`, `Omega_b = 0.049`; the join's own `h(z)`, `w(z)` are read
read-only. The shift-symmetric branch is searched by `least_squares` (Levenberg-Marquardt,
multiple starts) against the two background functions `rho_theta(z) = h^2 - rho_b` and
`p_theta(z) = w rho_theta`, with the theta equation as a residual; each node's `X(z)` is the
smallest positive root of the `rho_theta` equation.

Best found, arm A1: `k1 = -4.754703e-02`, `k2 = 4.323499e-03`, `k3 = -4.626026e-05`,
`L0 = 3.707035e+00`, `g1 = 4.338717e-03`, `g2 = -5.258342e-05`; `max |dw| = 0.162141`, crossing
`0.2225`. Arm A2: `k1 = 8.186151e-01`, `k2 = -5.336659e-02`, `k3 = 1.174757e-03`,
`L0 = 4.737598e+00`, `g1 = 3.391241e-02`, `g2 = -1.461564e-03`; `max |dw| = 0.339650`, crossing
`1.3575`. **Both are far outside the frozen 0.02 bar**; the branch does not realize the join's
`w(z)`. The table of the 11 nodes (H, Hdot, rho_b, rho_theta, X, w_join, w_model, dw) is printed in
`kgb_construct.out`.

**Health: not certified.** The ADM mode action (built exactly from
`N sqrt(h)[M2/2(R3 + KijKij - K^2) + G2 + G3 Box theta]`, expanded to second order, constraints
solved and substituted) was validated on the canonical `K = X` kination background: the derived
`zeta`-equation gives a `k^2 zeta` coefficient of **0** instead of the Mukhanov `M2 eps a k^2`, and
the `zeta`-tt coefficient carries a spurious time dependence (`kgb_derive.out` §6). **The reduction
is wrong and is not used.** Consequently no `A > 0` and no `0 < c_s^2 <= 1` number is reported,
and the frozen health bar is neither passed nor failed: it is the open step.

---

## 4. `c_T = c` (G4 structure)

For `L = M2 R + G2 + G3 Box theta`: `F_T = 2 G4`, `G_T = 2(G4 - 2 X G4,X - X G5,phi)`; with
`G4 = M2` constant and `G5 = 0`, `F_T = G_T = M2`, so `c_T^2 = G_T/F_T = 1` identically on every
FRW/spherical background. Symbolic residual 0; Lean module `QW6PhantomBraid.lean` proves the
identity and the `G_T != F_T -> c_T^2 != 1` conditional that the G4-running twin violates. Build:
`QW6_G3_PHANTOM_BRAID BUILD OK` (module exit 0, 0 errors, 0 sorry, 6 theorem lines, non-standard
axioms 0; 4 twins exit 1; 2 controls exit 0).

---

## 5. The 1D collapse device (Q-B)

Two Lagrangian shell sets (`N = 480`): baryon shells (`5.41 M_b`, gravity only) and charge shells
(`59.5 M_b`, gravity + the record's carrier force `W'(p)`, `p = (Q-C)/x^2`). Initial state at
turnaround: charge in the record's held configuration (`p_i = g_i/(1+g_i)`, `C_i = Q_i - p_i x_i^2`,
so `a_c = 0`), baryons at rest; the carrier profile is frozen at its initial values (declared
approximation, DEPARTURES D3). The initial mass profile is the record's power law
(`alpha = 0.765150` from `M(<R_3) = C_law(R_3)`, `M(<x_ta) = 59.5 M_b`) **outside a finite core
`y_c = 0.1 x_ta`** (a cored profile; the pure cusp collapses from the centre at `tau ~ 0.05` and
stops the run — DEPARTURES D2). `R_3 = 86.53 kpc`, `x_ta = 1.026156 / 1.026252 Mpc`,
`r_M = 2.824006e20 m` (canonical).

The braid current `J = beta_tr rho_b (Theta_c - Theta_b)(u_b - u_c) u_c` is evaluated on the shell
fields (`Theta = div(x^2 u)/x^2`, `u_c = d_x theta`); `Q_deliv = -∫4πR3^2 J(R3) dtau` (inward
positive). The N1 wave `delta C_tt = c_c^2 lap(delta C) + S` is sourced by
`dE/dtau = (DeltaE_record/Q_req) dQ_deliv/dtau`; the radiated fraction is the outgoing flux over
`E_in`.

| run | canonical | alt |
|---|---|---|
| `beta_tr = 1`, `Q_deliv` [M_b] | 0.264178 | 0.262826 |
| fraction of `Q_req` | 0.07424 | 0.05854 |
| required `beta_req` | 14.685 | 19.284 |
| `Q_deliv` at `beta_req` [M_b] | 3.681918 | 4.784064 |
| `Q_deliv/Q_req` at `beta_req` | 1.0347 | 1.0655 |
| `tau_cross` at `beta_req` | 11.90 | 13.10 |
| radiated fraction at `beta_req` | 0.2629 | 0.2691 |
| radiated fraction, dtau halving (can) | 0.263 → 0.297 → 0.313 | — |
| `4 pi` ceiling | 12.566 (beta is 1.17x above) | 12.566 (1.53x above) |

**Q-B = FAIL** on the charge-at-natural-coupling clause (13.47x / 17.08x short), on the
EFT-control clause (required beta above `4 pi`), and on the radiative clause (~0.31 < 0.80).

---

## 6. The six exact static zeros — witnesses

| zero | witness | status |
|---|---|---|
| G0a static limit | `S_braid` carries `(Theta_c - Theta_b) w^mu d_mu theta`; every factor is a velocity/expansion, so `J = 0` identically when all velocities vanish; the τ = 0 state gives `J = 0` | EXACT |
| G1 Cassini quadrupole | `∫_0^pi (3cos^2-1)/2 sin(theta) dtheta = 0` (sympy) | EXACT |
| G3 gamma-1, beta-1 | the braid term contains no derivative of the metric; the `d(metric)` coefficient set is empty | EXACT |
| G4 `c_T = c` | `c_T^2 = G_T/F_T = 1`; Lean | EXACT |
| G5 slip | `T_(mu nu) ∝ J_(mu d_nu) theta`; the TT projection of a radial current is zero | EXACT |
| G9 preferred frame | `∫_0^pi cos(theta) sin(theta) dtheta = 0` (sympy) | EXACT |

The six zeros are structural (radial, transient, metric-neutral, clock-coupled): they hold for the
stated braid structure and are not properties of the fitted coefficients.

---

## 7. Twins and controls

**Twins — each FAILS on content** (numeric exit 1; Lean fails to compile):

| twin | asserts | caught by |
|---|---|---|
| T1 `A_neg` | a ghost background (`A = -1, c_s^2 = 1/2`) is healthy | the frozen health test returns False (`twin_t1.out`, exit 1; `QW6T1_A_neg.lean` exit 1) |
| T2 `cs2_out` | `c_s^2 = 3/2` (or `-0.1`) is inside `0 < c_s^2 <= 1` | the band test returns False (`twin_t2.out`, exit 1; `QW6T2_cs2_out.lean` exit 1) |
| T3 `G4_broken` | `c_T^2 = 1` with `G_T != F_T` (G4 running) | `cT2_ne_one_of_neq`; `|c_T^2-1| = 1e-2 != 0` (`twin_t3.out`, exit 1; `QW6T3_G4_broken.lean` exit 1) |
| T4 `shift_broken` | the braid current is nonzero at `u = 0` | `J(u=0) = 0` (`twin_t4.out`, exit 1; `QW6T4_shift_broken.lean` exit 1) |

**Controls:** C1 the canonical `w = -1` collapse (`beta_tr = 0`) runs to `tau_cross = 12.30` with
`Q_deliv = 0` exactly — PASS; C2 the record's numbers reproduced — PASS; C3 the `K(X)`/canonical
reductions (residuals 0) — PASS; C4 the `c_T` identity — PASS; C5 the `dtau`-halving — **4.14e-3
against the frozen 1e-3 bar — FAIL (departure D5)**; C6 the finite charge ledger — PASS. Lean
controls `QWBC1_marginal.lean`, `QWBC2_canonical.lean` compile.

---

## 8. What this lane does and does not say

**Does not say:**
- that the KGB escape from `QW6_PHANTOM_HEALTH` is impossible. The `K(X)` no-go is a statement
  about a different class; this lane's braid background equations are exact and the G3 sector is
  present. What is missing is the perturbation reduction, not a no-go theorem.
- that the enumerated class contains no `(G2,G3)` realizing the join's `w(z)`: only the
  shift-symmetric branch was searched, and a numerical search is not an exhaustion.
- that the collapse's braid mechanism is dead: at `beta_req` the charge is delivered before
  shell-crossing; the failure is the coefficient's size and the radiative fraction.

**Does say (with numbers):**
1. **The scalar quadratic-action reduction is the missing object** (the exact open step): the
   ADM mode action fails its canonical limit, so `A` and `c_s^2` cannot be certified in this lane.
2. **`c_T = c` is exact** for the `G4 = const` KGB structure (symbolic + Lean, standard axioms).
3. **The six static zeros are exact** for the braid structure (witnesses above).
4. **The braid's natural coupling delivers 7.4 % / 5.9 % of `Q_req`**, and the coefficient that
   would deliver it (14.7 / 19.3) is above `4 pi`; the radiative export is ~31 %, below 80 %.

---

## 9. Open steps, named

1. **A correct KGB quadratic-action reduction** for `A` and `c_s^2` (the lane's ADM attempt fails
   the canonical limit; a verified reduction — e.g. a Newtonian-gauge derivation with the exact
   second-order Ricci scalar — is the missing computation). Until it exists, Q-A cannot be decided.
2. **The `V(theta) != 0` branch of the enumerated class** (the second-order scalar ODE) — not
   searched; the shift-symmetric branch's best `|dw| = 0.162 / 0.340` excludes only that branch.
3. **The EFT control of `beta_tr`**: the required 14.7 / 19.3 exceeds `4 pi`; a UV completion that
   raises the ceiling, or a different normalization, is the missing piece.
4. **The radiative fraction's boundary scheme**: the first-order Mur ABC and the finite domain give
   ~0.31; a higher-order absorbing boundary / larger domain is needed to decide whether the true
   fraction can reach 0.80.
5. **The C5 convergence bar** (`1e-3`): the device converges at `4.1e-3`; the bar was frozen too
   tight for a moving shell-crossing time (DEPARTURES D5).

## 10. Files

`FROZEN_CRITERIA.md` (`fef260a6cb`), `scripts/kgb_derive.py` + `kgb_derive.out` + `kgb_derive.json`,
`scripts/kgb_construct.py` + `kgb_construct.out` + `kgb_construct.json`,
`scripts/collapse.py` + `collapse.out` + `collapse.json`, `scripts/check.py` + `check.out`,
`scripts/assemble.py`, `QW6_G3_PHANTOM_BRAID_results.json`; `QW6PhantomBraid.lean`, `build_qw6.py`,
`qwb_build.out`, `qwb_axioms.out`, `qwb_twins.out`; `twins/twin_t1..t4.out`,
`twins/QW6T1..T4.lean`, `twins/controls/QWBC1_marginal.lean`, `twins/controls/QWBC2_canonical.lean`;
`DEPARTURES.md`, `SOURCES.md`, this report. `_scratch/` is untracked and not committed. No absolute
repo path appears in any committed output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
