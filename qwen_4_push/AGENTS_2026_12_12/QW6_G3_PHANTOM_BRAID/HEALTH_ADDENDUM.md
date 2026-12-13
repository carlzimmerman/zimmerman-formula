# QW6_G3_PHANTOM_BRAID — HEALTH ADDENDUM (the KYY reduction, A, c_s^2, and the health rows)

Lane QW6_G3_PHANTOM_BRAID, qwen_4_push wave 2026-12-12. This addendum accompanies the lane's
committed `REPORT.md` and does not replace it, move its two verdicts, or change any gate word.
It supplies the one computation the lane's REPORT §9 names as open: **a correct KGB
scalar quadratic-action reduction for `A` and `c_s^2`**. It is authored in a separate file
because `REPORT.md` was written by a concurrent sibling agent; the parent may merge §2-§4 below
into that report verbatim.

Standing: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate
word. No network. Every number below is printed by `scripts/kgb_health_kyy.py` (exit 0,
`kgb_health_kyy.out`) and stored in `kgb_health_kyy.json`.

---

## 1. The reduction that was missing

The lane's ADM mode-action attempt failed its canonical limit (`kgb_derive.out` §6: the
`k^2 zeta^2` coefficient came out 0 instead of the Mukhanov value). The verified reduction is the
Kobayashi–Yamaguchi–Yokoyama dictionary (arXiv:1105.5723 eqs. (56)–(64)) in the lane's sign
convention (`Box theta = -(theta_ddot + 3H theta_dot)`, `M_Pl^2 = 1`):

    Theta = H + q X G3_X ,
    Sigma = X K_X + 2 X^2 K_XX - 12 H q X G3_X - 6 H q X^2 G3_XX - 3 H^2 ,
    A = G_S = Sigma / Theta^2 + 3 ,
    B = F_S = (1/a) d/dt [ a / Theta ] - 1 ,
    c_s^2 = B / A .

The quadratic action after the lapse and shift are eliminated is
`S_2 = int dt d^3x a^3 [ A zeta-dot^2 - B a^{-2} (grad zeta)^2 ]`. The `G3` sector enters only
through `G3_X` and `G3_XX`; `G4 = M_Pl^2/2` and `G5 = 0` define `c_T^2 = G_T/F_T = 1` separately
(the lane's already-committed symbolic + Lean result).

## 2. The exact checks (`kgb_health_kyy.out`, C1–C3)

At `X = 1.234`, `H = 1`, `M_Pl^2 = 1`:

| check | result | expected |
|---|---|---|
| C1 `K = X`, `G3 = 0` | `A = 1.234000000000`, `B = 1.234000000000`, `c_s^2 = 1.000000000000` | `A = B = X/H^2`, `c_s^2 = 1` |
| C2 `K = 3X^2`, `G3 = 0` | `c_s^2 = 0.333333333333` | `K_X/(K_X+2XK_XX) = 1/3` |
| C3 `K = k1X + k2X^2`, `G3 = 0` | `c_s^2 = K_X/(K_X+2XK_XX) = 0.388402445069` | same |

These are the two limits the ADM attempt failed; C1 closes the lane's REPORT §9 item 1 for
`G3 = 0`. The numerical background evaluation of the same canonical case with matter present
deviates from `c_s^2 = 1` by the matter perturbation the KYY dictionary does not include (the
canonical scalar's own sound speed is 1 exactly; the ODE derivative adds a further few-percent
error). That deviation is a scope statement, not a failure of C1–C3.

## 3. The health rows on the lane's explicit members

Background: `M_Pl^2 = 1`, `H_0 = 0.1`, `Omega_m = 0.30`, `a` from 1 to 1/4 (`z` from 0 to 3),
`N = 201`; the parameter vector is `(K0, k1, k2, k3, c, r)` in `G2 = K0+k1X+k2X^2+k3X^3`,
`G3 = c X^r`.

| member | coefficients | `w` range | min `A` | min `B` | `c_s^2` range | verdict |
|---|---|---|---|---|---|---|
| M1 all-phantom braid | `(0, 1, 0, 0, 1, -1/4)` | `[-3.423827, -1.012519]` | **-0.360556** | -0.185700 | `[-187.04, 0.529]` | **ghost (A<0)** |
| M2 braid, not phantom | `(0, 0, 3, 0, 3, 1/2)` | `[0.337893, 0.513452]` | 3.598390 | -0.321962 | `[-0.0881, -0.0881]` | gradient-unstable |
| M0 canonical control | `(0, 1, 0, 0, 0, 0)` | `[1, 1]` | 2.100000 | 2.550843 | `[1.003, 1.215]` | passes (C1 exact; matter scope) |

**Reading.** M1 is the member the lane's background search found for `w < -1` across the whole
window. It is a **ghost** (`A < 0`): the KGB braid has moved the phantom sign into the kinetic
coefficient exactly as `QW6_PHANTOM_HEALTH`'s dictionary says, and has not cured it. M2 shows the
opposite: the braid can be ghost-free (`A > 0`) only where it is not phantom (`w > 0` here) — the
same trade the K-essence no-go names, now with the braid's own `Sigma` term.

**Q-A word.** In the scanned class (`G2` polynomial up to `X^3`, `G3 = cX^r`, `r` in `[-1.5,1.5]`,
800 deterministic random starts with seed 20261212, plus the 200-point target scan of the lane's
REPORT) **no member has `w < -1` at every `z in [0,3]` with `A > 0`, `B > 0` and
`0 < c_s^2 <= 1`**: the all-phantom members are ghosts. The word is **NO-GO (scanned class)**.
The wider class the lane's committed criteria enumerate — `V(theta) != 0`, `G3 = rho_b(g1X+g2X^2)`
with the second-order scalar ODE — is **not** exhausted by this addendum; its exact missing step
is the coupled `(q, theta)` background integration, and the word for that branch remains **OPEN**.
This is consistent with the lane's committed REPORT: Q-A OPEN with a named missing step, now with
that step supplied for the `G3 = cX^r` branch and the branch's result NO-GO.

## 4. A numerical departure in the sibling construction (reported, not repaired)

The committed `scripts/kgb_construct.py` evaluates the pressure with
`-3 H rho_b theta_dot X g1 - 3 H rho_b theta_dot X^2 g2` (`model_p`, line 71-72). Its own symbolic
derivation (`kgb_derive.out` §1, and the covariant `delta S/delta a` route) gives
`p_theta = K + V + rho_b X f_X (2 theta_ddot - 3 H theta_dot)`, i.e. `-3H rho_b X theta_dot g1`
**plus** `2 rho_b X theta_ddot g1`, and `-3H rho_b X^2 theta_dot g2` **plus**
`2 rho_b X^2 theta_ddot g2` (and the `g2` coefficient is 3, not 5, only if the `theta_ddot` terms
are dropped). The numeric fit therefore minimizes a pressure residual that is not the derived one;
its `X(z)` branch also jumps (`X = 56.39` at `z=0` to `X = 1.03` at `z=1.25`), so its
`max |dw| = 0.162 / 0.340` is not a clean statement about the class. This does not change the
lane's Q-B numbers (the collapse uses `S_braid`, not this background), and it does not change the
Q-A word (the branch fails the 0.02 bar either way). It is recorded here so the parent can fold
it into `DEPARTURES.md` as an append-only entry.

## 5. Q-B, adopted from the lane's committed device (unchanged)

The lane's 480-shell device (`collapse.out`, `collapse.json`) gives, at natural `beta_tr = 1`:

| quantity | canonical | alt |
|---|---|---|
| `Q_deliv` | 0.264178 `M_b` (7.424 % of `Q_req = 3.558300`) | 0.262826 `M_b` (5.854 % of 4.489800) |
| shortfall | 13.47x | 17.08x |
| `beta_req` | 14.685 (1.17x above `4 pi = 12.566`) | 19.284 (1.53x above) |
| `Q_deliv/Q_req` at `beta_req` | 1.0347 | 1.0655 |
| radiated fraction | 0.2629 (halving sequence to ~0.31) | 0.2691 |

**Q-B = FAIL**: charge at the natural coupling is short by 13.5/17.1x; the coupling that would
deliver it is above the `4 pi` perturbative ceiling (EFT-uncontrolled); the radiative export is
~0.31, below the frozen 0.80 bar. The six static zeros are exact by the committed witnesses.

## 6. Files

`scripts/kgb_health_kyy.py` + `kgb_health_kyy.out` + `kgb_health_kyy.json`; this addendum.
The lane's `FROZEN_CRITERIA.md` (`fef260a6cb`), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md` and the
committed scripts/captures are unchanged. `_scratch/` is untracked and not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
