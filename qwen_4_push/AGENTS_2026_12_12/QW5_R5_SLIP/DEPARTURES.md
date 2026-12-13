# QW5_R5_SLIP · DEPARTURES

Lane QW5_R5_SLIP, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. `FROZEN_CRITERIA.md` (commit `dad5e1ecf4`) is not
edited; every departure from it is listed here.

## D1 — the frozen magnitude criterion (b2) does not hold as written; the verdict rests on (b1) and (b3)

FROZEN_CRITERIA §3 (b2) asked for `ratio <= 1e-3` at all three anchors on both footings. Measured:
`ratio_total` reaches `1.911e-01` (G13a OUT-M3, canonical) and `3.636e-01` (alt). **(b2) is FALSE and is
reported as FALSE in REPORT.md §7**; the threshold is not moved. The frozen rule required "at least one of
(b1), (b2), (b3)", and two of them hold: (b1) the structural no-constant result (REPORT §4, Lean T7-T10) and
(b3) the sign bound (REPORT §3, Lean T6). The number that (b2) was written to catch is carried by the *non-Lambda*
column, which is `|ratio| <= 2.2e-1` and negative everywhere — reported as its own row, not folded into (b2).

Why the total ratio is not near zero at two anchors: the Lambda part of the slip is `Lambda r/2`, which at
2 Mpc is `3.4e-30 /m` and at R500 `2.1e-30 /m`, while the required slip is `1.8e-29` and `1.1e-28`. The Lambda
column is therefore 19-36 % of the required slip at the cluster-sized anchors. It is not a mass: it is exactly
the de Sitter background slip (`Phi_bg = -Lambda r^2/6`, `Psi_bg = +Lambda r^2/12`, hence `Psi_bg' - Phi_bg' =
Lambda r/2`), which QW4_LENSING_HALF proves cancels identically in `DeltaSigma` under the same-Lambda background
subtraction (`CANCELLATION PROVED`, its equations (4)-(7); `Sigma_uniform = 0.6140056 kg/m^2` and yet
`DeltaSigma = 0`). The report states both readings so a parent who refuses the cancellation still sees that the
total never reaches 1.

## D2 — the named modulo `closed_form_link`

The closed forms `E2cf`, the N-slot constant-mode coefficient `2 mu^2 r^2 K`, and the sigma-branch N-slot form
are IDENTIFIED with the eps^2 / eps^1 coefficients of `SLP1.Erad` / `SLP1.Dbulk` by exact computer algebra
(`qw5_slip_derive.py` K4-K7, K11: sympy on the record's own expressions, literal zeros and exact rational
coefficients), NOT in Lean. The Lean theorems T7-T12 prove the algebraic structure of those closed forms. This
is the same pattern as QW4_SYMCRIT_P's `density_link` and QW4_SLIP_LIFT's D1-D2, and it is named as an open step
(REPORT §11 item 1). The exact identity of §3 (K1, Lean T1) is NOT affected: it is literal-zero in sympy and
proved in Lean directly on `SLP1.Erad`.

## D3 — the constant-sigma parametrisation is inconsistent; the lane uses the equivalent derivative family

The frozen criteria allowed "Psi = sigma Phi or equivalent parametrisation". With constant sigma the
first-order system has no solution for `Lambda != 0` (K11, Lean T12: the N slot forces `Phi1` constant and E1
then reads `-Lambda r^2 = 0`). The lane therefore uses TPS1's derivative family `S1' = Lambda r/2 + c/r^2`, which
is the record's own slip family, and reports the constant-sigma inconsistency as a finding. No coefficient is
fitted either way: `c = 0` is forced (K6, Lean T11).

## D4 — the absolute-value branch

All expansions are on `n1 < 0` (`|n1| = -n1`, `u = -n1/(a0 n a) > 0`), the branch of attractive gravity. The K1
identity is checked on BOTH branches (sympy residual 0 with `a0 -> -a0`, which flips the sign convention of
`u`); `rho` depends on `u >= 0` only. The `n1 = 0` surface is a measure-zero set on which the density is
continuous (the record's `W'(0) = 0`), not a separate branch.

## D5 — Lambda is derived per footing, and no footing number is used in the Lean or in the identities

`Lambda` is not a free input: the record fixes `a0 = kappa c sqrt(G rho_Lambda)` with `kappa = 1/2` and
`Lambda = 8 pi G rho_Lambda/c^2`, giving `Lambda_can = 1.090427e-52 /m^2` and `Lambda_alt = 1.592560e-52 /m^2`.
The two are different numbers and never enter one row. This is a *derivation from the record's own relation*,
not a fit; if the parent prefers to treat `Lambda` as an independent constant, the Lambda-column numbers scale
linearly with it and no conclusion changes (the column is bounded by 0.364 at its largest and is the cancelled
background; the non-Lambda column does not involve Lambda at all except through the small `-Lambda^2 r^4/4` term
in `S2_pert`).

## D6 — the gamma sector is dropped by P14, not tested

`gam = 0` is the record's static-sector postulate (P14). CHART_DENSITY's `gamma_src` shows that a nonzero
`gam F'(0)` adds a first-order source `-2 r^2 gam F'(0)(Phi'' + 2 Phi'/r)` and shifts the Legendre point by
`O(gam)`. Testing `gam != 0` would be a departure (it restores a coefficient the record sets to zero), so it is
not tested here; the coefficient is printed in `qw5_slip_derive.out` (K9) for a future lane.

## D7 — `Q = 1` in the numbers

The exact slip law carries `1/(r(1+Q))`. The numbers set `Q = 1` and `R = r`, i.e. drop terms of relative order
`Phi <= 5.4e-6`. This is a stated approximation in the *number* route, disclosed with its size; it cannot change
a sign and cannot move a ratio of order 1e-6 to order 1.

## D8 — the eps-expansion is formal; the numbers are exact

At the anchors `u = g/a0` runs from `1.8e-2` (G13a M3, alt) to `41` (SLACS, canonical), so `u` is not small and
the small-`u` expansion under `rho` is NOT uniform there (H8). The eps^2 coefficients of §4 are therefore
formal-series statements (fixed potentials, fixed a0) and are used only for the STRUCTURE (the coefficient 2r of
`S2'`, the constant mode, the a0 sector's cubic zero). Every number in §6 comes from the exact closed form of
§3, with the exact `rho(u)` evaluated at each anchor's own `u`. This is exactly what the frozen criteria H8
required.

## D9 — anchor construction

The anchor rows are the medians of the per-point quantities (as A1 does), not the quantity evaluated at the
median radius; the two differ (e.g. SLACS `rho_bar` 5.62e-20 at the median radius vs 6.256e-20 as the median).
`r` for the G13a OUT stacks is 2.0 Mpc (A1's choice; `r_kpc` is `None` in the points file). `M_req` is
`(R-1) Mb` per point and then median-ed; the result reproduces A1's frozen lines to 4-5 digits
(1.8798e11 / 5.0699e13 / 2.2702e13 canonical; 1.7298e11 / 4.0072e13 / 1.7424e13 alt — the alt numbers are A1's
alt-footing rows, not a pool).

## D10 — the Lean build: development iteration vs run of record

The record's prebuilt `.lake` closure was used ONLY for fast iteration while the lane's Lean file was being
written (it contains no `SLP1_Defs`, so in fact the lane's first iteration already went through a from-source
compilation of the 68-module closure). The RUN OF RECORD is `build_qw5r5.py` into an empty folder outside the
repository with the record's lake build folder OFF `LEAN_PATH`, one Lean process at a time; its log is
`qw5r5_build.out` and the peak resident memory is in `qw5r5_run.out`. No record file, lakefile, `astra_63_push`
file or other lane folder was edited (SHA-256 anchors in `qw5r5_anchors.out`).

## D11 — the pressure bound uses K = 4 pi G/c^2

The fluid channel's required tension is quoted as `p_b/rho_b`. That ratio depends on the record's coupling
normalisation through `K`, which the record's own Newtonian limit fixes to `K = 4 pi G/c^2` (the coefficient of
`r^2 rho_b` in `d/dr[r^2 mu(g/a0) g] + mu^2 r^2 Phi = K r^2 rho_b - Lambda r^2`). With `K = 8 pi G/c^2` the ratio
would halve; the numbers quoted are `-0.23 .. -0.58` and remain of order one either way. The conclusion does not
depend on the factor: the record's baryons are dust, `p_b = 0` identically at every order (CHART_DENSITY
`dust_src`, `dust_pressure`, re-derived here as K8a).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
