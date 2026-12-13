# QW6_PHANTOM_HEALTH — DEPARTURES (append-only, D1..D9)

Lane QW6_PHANTOM_HEALTH, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md` was committed ALONE as
`f2a52beb6e` and is **not edited**. Every departure below is recorded here instead, with the reason and the exact
substitute. None of them loosens a threshold in the direction of a pass: the frozen verdict (NO-GO) is the
stronger reading in every case.

---

## D1 — the frozen C5/C6 (ODE at `k = 100 Mpc^-1`, `1e-6`, "5 % for `k >= 10`") is not numerically attainable; substituted by the converged range and the closed form

**What was frozen.** C5: "the mode integration at `k = 100 Mpc^-1` with the step halved must agree to `1e-6`
relative in the exponent". C6: "the two exponents within 5 % of each other for `k >= 10 Mpc^-1`".

**What happens.** The mode equation `psi'' + 2H psi' - |c_s|^2 k^2 psi = 0` is stiff at large `k`: in the Riccati
form `g' = -g^2 - 2H g + |c_s|^2 k^2` the `g^2` term needs a step `h << H/|c_s|^2 k^2`, i.e. `~1e-8` in `z` at
`k = 100` — about `2.4e8` RK4 steps, not runnable here. The direct second-order form loses the exponential to
floating-point overflow above `k ~ 1`.

**Substitute (used everywhere).** The exact integration is run on `k in {1e-4, 1e-3, 1e-2, 1e-1} Mpc^-1`, where
it is converged (`C5: 4.43e-11` at `k = 0.1` with the step halved, 60 000 vs 120 000 steps) and agrees with the
closed form `ln A = k eta |c_s| + ln(a_start/a_end)` to `1.66e-3` at `k = 0.1` and `1.62e-2` at `k = 0.01`; above
`k = 0.1` the exponent is the closed form, whose relative correction to `k eta |c_s|` is `O((H/(|c_s| k))^2)` —
`2.5e-12` at `k = 100`. The closed form is monotone in `k`, so the substituted statement is strictly stronger
than the frozen one (it gives the exponent at every `k`, not at one `k`).

## D2 — the frozen C2 at `k = 100 Mpc^-1` (healthy band) is not resolvable; run at `k = 1 Mpc^-1` with the envelope measure

**What was frozen.** C2: "numerically `c_s^2 > 0` ... the ODE with `c_s^2 = +1` must show no growth at
`k = 100 Mpc^-1`".

**What happens.** At `k = 100` the phase over the phantom era is `4.17e5` rad; RK4 at `4e6` steps returns `0.323`
and at `1e6` steps `3.9e-55` — not converged (the error per step, `~(h omega)^5`, accumulates to the amplitude).
An oscillatory mode's `|psi|` at one final phase is also not the amplitude.

**Substitute.** The healthy control is run at `k = 1 Mpc^-1` with `2e5` steps (converged: `0.103436` at `2e5`
vs `0.103443` at `1e6`), and the measure is the **envelope**, `max |psi|` over the last 5 % of the trajectory,
which returns `0.437027 <= 1`. In the WKB regime the amplitude decays as `1/a` independently of `k`, so the
`k`-substitution is faithful; the record's energy identity (`ELV1.D3.energy`) is the exact reason the envelope
cannot grow when `A, B > 0`.

## D3 — first kill: a shadowed variable made every twin print the T2 line

`drop` was used both as the twin flag (`drop = (mut == "drop_grad")`) and as the K6 prefactor
(`drop = math.log(...)`), so the twin branch fired in every run. Caught before any number entered the record (all
three twin runs printed T2's line in the same place); the prefactor was renamed `pref`. No statement or number
changed. Recorded because a twin that fires in the frozen run is exactly the failure mode the twin set exists to
catch.

## D4 — K0's own check caught a real error in the first version of K0

The Schur-complement test compared the recovered `B` against `Bcoef(r)` instead of `Bcoef(r * eps)` — the
record's map is `alpha = r eps` (`DRV1.Scalar`'s header). K0 **failed** with a deviation of `1.2` and was fixed;
it then passed at `9.2e-14` (A) and `3.7e-16` (B). No result was read before the fix; the check doing its job is
part of the evidence that the coefficients really are `k`-independent.

## D5 — candidate (a)'s mass sub-case was extended to the record's own mass scale after the freeze

`FROZEN_CRITERIA.md` §3(a) already requires the candidate to yield "a `k_max` derived from its own term" and
already states that "a mass term produces `k_Jeans = m/|c_s|` whose unstable set is `k > k_Jeans` (an IR cut, the
wrong direction)". The run adds the record's actual mass scale `mu_K = 198/Mpc` (MKV1) and `m = 1/L*` beside
`m = H_0`, because the record's action does carry a mass scale through its `(Q-1)^2` term (PNX1: `Lap U + mu_K^2 U
= -4 pi rho`). This **strengthens** the refutation (it confines the instability to sub-5-kpc scales and leaves it
unbounded there: `E = 4.174e9` at `k = 1e6 Mpc^-1`); it does not change any threshold or word.

## D6 — T1's numeric arm uses `k = 1 Mpc^-1`, not `k = 100`

Same numerical reason as D2. The twin's assertion (the flipped sign shows no instability) is a statement about the
sign, not the scale; at `k = 1` the converged envelope is `0.437027 <= 1`, so the assertion is false and the twin
fails on content as required.

## D7 — the join's own `beta(z)` overflows above `z ~ 500`; the duration integral stops at `z = 300`

`qcd_de_join.py`'s `beta_of_z` evaluates `math.exp((z - z_q)/dz_q)`, which overflows for `z >~ 500`. The lane does
not modify the join (read-only). `eta_ph` is therefore tabulated to `z_max = 300` and everything beyond is
labelled extrapolation (the join's own F8 already flags the `z >~ 1` shape as an ansatz). The convergence line
(`z_max` 100 -> 300 changes `eta_ph` by 6.19 %) shows the tail is sub-dominant; no conclusion depends on it.

## D8 — the "infinite phantom era" twin encodes "duration alone bounds the amplification uniformly in `k`"

The name follows the brief's wording. The assertion the twin makes is stated in its header: a finite (or
extended) duration supplies a **uniform-in-`k`** bound on `exp(k tau)`. It is false for every `tau > 0`
(`QW6.exp_unbounded`), so the twin fails on content; the lane does not claim that an infinite era is a physical
option (the join's `w(z)` is computed only to `z = 3` as a word-bearing range).

## D9 — no absolute repo path in any committed output

The build script's `san()` rewrites `REPO/`, the output folder and `$HOME` to relative markers; the numerical
captures carry only repo-relative imports. Verified by grep over every committed `.out` and `.json`
(no line contains an absolute home or build path).

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
