# QW5_INNER_MATCH · DEPARTURES

Every departure from the frozen text (`FROZEN_CRITERIA.md`, commit `4ddab68c5b`), with the reason and the
measured consequence. **No frozen threshold and no frozen failure rule was weakened or changed. No twin
passed.** The frozen order (two-radius test FIRST) was kept: C4 is computed and printed before C5-C10.

## D1 · The construction is carrier-first; the central charge profile is derived, not supplied

THEORY.md's "do not fit a second radial profile for the carrier" belongs to the annulus problem, where the
record's fitted charge `Q` is fixed and `C` is solved. Below `0.12 x_ta` the record supplies NO charge data
(the projection folds everything below the first edge into shell 1) and its own `Mph` cusp (`q2 = 1`) has no
regular carrier. The lane therefore uses the record's OWN carrier-first convention, frozen in
QW4_CARRIER_BUILD `FROZEN_CRITERIA.md` (`fc09dd2e05`, §"Frozen definitions"): "build ONE enclosed-carrier
profile chosen carrier-first (zero central mass, nonnegative density, nondecreasing enclosed mass on the
entire radial grid), invert the split to the apparent profile". Here the carrier `C_in` is the minimal-degree
(degree-7) polynomial on `[0, u_m]` fixed by the eight frozen conditions, and the central charge profile is
the carrier-first inverse `Q = C + u^2 B/(u^2+|B|)`, `B = (2C'/u - C'')/eta^2` (a literal identity, C0/D3).
No parameter is fitted: `u_m` is a record shell edge, the polynomial degree is minimal, and the one scalar
root (`a_7`) is fixed by the frozen `Q(0.12 x_ta)` condition. The central charge profile is a DATA INPUT the
record does not supply; this is stated in every verdict sentence.

## D2 · The matching radius is frozen at u_m = 0.20 x_ta, a record shell edge

`0.20 x_ta` is `compensated.json` `shell_edges[1]`, the outer edge of the record's first lensing shell. Two
reasons: (i) choosing a record edge makes the unavoidable jump in `Q'` coincide with a place where the
record's own charge already has a density jump, so the member introduces no new kind of feature; (ii) it is
the smallest record edge at which the frozen construction is admissible with the shell totals preserved
(the T2 twin shows the `0.12 x_ta` join is impossible with `rho >= 0`: the annulus extension is negative
below the face, hits `|p| = 1` at `0.1085 x_ta`, and a regular carrier with `C(0)=0`, `rho>=0` has
`C(u1)=0 => C'(u1)=0`, contradicting the annulus slope `27.520213`). No continuous tuning of `u_m` was done.

## D3 · The C2 thresholds are applied target-relatively on the q2 scan

The frozen C2 text writes the canonical member's identities (`|q2| <= 1e-6`, `|p(0+)| <= 1e-9`). On the
`q2 <= 0` scan grid the same identities are applied to the target: `|q2_fit - q2_target| <= 1e-6`,
`|c2| <= 1e-9`, `|c4 - c4_target| <= 1e-9 max(1,|c4_target|)`, `rho(0+) >= 0`. This is a wording
clarification, not a threshold change; for the canonical member (`q2_target = 0`) it reduces to the frozen
literal form.

## D4 · C3's charge-density-sign clause is a gate and it is the sole exclusion of the q2 = -1e-3 target

C3 freezes `Q_u >= -1e-12` ("nonnegative charge density"). That clause is STRICTER than the physics requires:
the record's own charge has a negative-density debit region outside turnaround, and QW5_CARRIER_NONHELD D11
names "a hole or a negative central charge density" as part of the allowed `q2 <= 0` class. Measured
consequence on the scan (all six cells identical in pattern): the target `q2 = -1e-3` has
`c3 = +0.0104 .. +0.0147`, `rho(0+) = +2.48e-3 .. +3.51e-3`, `C_u_min = +3.1e-14 .. +4.4e-14` (carrier positivity
PASSES) and fails ONLY the `Q_u >= 0` clause, with `Q` dipping by `-6.2e-7 .. -1.2e-6` (absolute; `Q ~ 35`). The
targets `q2 <= -5e-3` fail carrier positivity genuinely at the origin (`c3 < 0`, `rho(0+) < 0`,
`C_u_min < 0`; at `q2 = -0.5`, `c3 = -3.58 .. -3.94`, `C_u_min = -47.3 .. -52.2`). The lane therefore reports a NO-GO **scoped
to the frozen degree-7 family** and does NOT claim a no-go for all `q2 < 0` central profiles.

## D5 · The six W1 CENTRAL rows are controls; their PASS is structural, and the member's own increments are verified

Because C3 preserves `Q` at `0.12 x_ta`, `0.20 x_ta` and above (`Q = Q_rec` on `[u_m, 3.5 x_ta]`), the FULL
member's `delta Q` by mass row IS the record's compensated table: the member's `dQ/X` increments at the
record's 12 edges equal the record's to `max |dev| = 8.4e-15 .. 2.1e-14` (C8b2). The six rows reproduce
ONE_SHOT.md exactly (`70.5911 / 68.4094 / 72.3518 / 71.8533 / 72.9159 / 68.4512`, all `MATCH` and PASS,
C8b/C8c). They are controls on the record's input, not evidence for the derived carrier, exactly as
QW5_CARRIER_NONHELD D3. The uniform-projection diagnostic (one mass row applied to every body) FAILS
(`chi2 162.31-170.41`, `max|z| 6.11-6.89`), reproducing the previous lane's D4 numbers; reported, NOT gated.

## D6 · The join carries a charge-density jump (Q' discontinuous, C'' continuous)

`Q'_in(u_m) = 2.19 .. 2.44` vs `Q'_rec(u_m) = 1.98 .. 2.20` (a `10.7-11.1%` jump). `Q`, `C`, `C'` and `C''`
are continuous at `u_m` (`C''` from both sides: `-1.139063061` vs `-1.139063061` canonical c; the analytic
and finite-difference values differ by `1.1e-3` because of the `h = 1e-3` difference stencil). A jump in
`Q'` is a jump in the charge density at a record shell edge, the record's own convention (its added shells
have density jumps at `0.12, 0.20, ...`). No delta-function charge is introduced.

## D7 · THEORY.md's z'(0) premise is NOT met; the immediate branch applies

At the outer node `z(0) = q - C(x_ta) = -0.944477 .. -0.922670` (negative), `z'(0) = +8.7e-4 .. +9.9e-4`, so
`z'(0) >= z(0) > 0` is NOT satisfied. But `C(x_ta) >= q = Q(0.96 x_ta)` in every cell, so THEORY.md's
"if `C(R) >= q` this is immediate" branch is the one taken and the retention bound is trivial. The
certificate's algebra gives `f = 0.999388 .. 0.999405`, equal to the measured `f(x_ta) = 0.999388 ..
0.999406` to `<= 3.1e-7`. Every numeric premise holds (`q <= 120`, `T >= 119`, `T-1-q <= 1.04`, `x >= 112`,
`b >= 200`, `|p| < 1`, `rho >= 0` on the final 4%, `C >= 0`). Reported as diagnostics, not gates (the same
reading as QW5_CARRIER_NONHELD A7(iii)).

## D8 · The origin divergence of a_c/a0 is reported, not gated

`a_c/a0 = p/(1-|p|) - T/u^2` diverges as `-1/u^2` at `u -> 0` (`T(0) = 1`), so a max over `(0, x_ta]` is
meaningless. C9 reports the fraction of nodes with `|a_c|/a0 > 1e-6` (1.0000 on all six cells), and the
median/max over `[0.12 x_ta, x_ta]` to avoid quoting the singularity. The member is non-held everywhere
(median `4.48e-2 .. 5.42e-2`, max `7.18e-2 .. 8.70e-2`).

## D9 · Naming and the central charge profile's series

The "central charge profile" is `Q_in` on `[0, 0.20 x_ta]`. Measured series: `q2 = -5.0e-7 .. -6.1e-7`
(fit; the exact construction gives `q2 = 0` because `c2 = c4 = 0`), `c3 = +0.0140 .. +0.0187`, `q3 = c3 -
10 c5/eta^2` (`c5 = -1.7e-4 .. -2.8e-4`), and `Q` is monotone increasing (`Q_min >= 0` at the origin). `q2 =
0` is the boundary of the requested `q2 <= 0` class; the central charge density `Q_u/(4 pi u^2)` rises from
0 at the centre (a "hole": zero central charge density) while the carrier density is finite and positive
(`rho(0+) = 3 c3/(4 pi) = 3.34e-3 .. 4.45e-3`). This is not the record's `Mph` cusp (`q2 = 1`); it is the
data input the record does not supply.

## D10 · Compute, memory, reproducibility

`scripts/qw5im_solve.py`: 75.6 s wall, peak RSS **597.3 MB** (six cells x the annulus BVP + the eight-target
scan + the robustness runs); `scripts/qw5im_score.py`: 39.2 s (including the fresh `population.py` +
`response.py` rebuild); `scripts/qw5im_twins.py`: 12.1 s; `scripts/qw5im_derive.py`: 1.1 s (sympy 1.13.1).
Python 3.13.9, numpy 1.26.4, scipy 1.14.1. No network. `_scratch/` is untracked and not committed. The
annulus solve is mesh/initial-guess independent (C(0.8x) and C(x) spread `0.0e+00` over four runs); the root
scan is deterministic; the rebuilt score machinery reproduces `variants.json` to relative `<= 5.5e-15`.

## D11 · Full-support positivity is read with the record's matched debit outside turnaround

The task asks for positivity "on the full support". The record's own matched-donor convention places a
negative-density debit on `(1.0 x_ta, 3.5 x_ta]` (its annulus member has `rho_min_field = -5.603e-5`); a
literal `rho >= 0` on `[0, 3.5 x_ta]` would reject the record's own member and the matched-donor condition
C7. This lane therefore reads "full support" as `rho >= 0` on `(0, x_ta]` (C5, PASS: worst `+4.419e-07`)
with the debit confined to `(x_z, 3.5 x_ta]`, `x_z >= x_ta` (C7). The field minimum is `-5.602515e-05`
canonical / `-4.217348e-05` alt, all outside turnaround; no other negative-density region exists. This is
the same reading as QW5_CARRIER_NONHELD A3/A5 and is stated so it cannot be mistaken for a full-support
`rho >= 0` claim.

## D12 · A cosmetic interpolation difference in the C4 print

C1 evaluates the annulus spline exactly at `0.8 x_ta` (`C = 113.069458747`); C4/C5 use the composite
20 001 + 40 001-node evaluation grid and linear interpolation (`C(0.8 x_ta) = 113.069448305`, a `9.2e-9`
difference). No threshold is affected (the ratio moves in the 8th decimal: `0.950966989` vs `0.950967074`).
The exact value is the one quoted in the REPORT's annulus-control line.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
