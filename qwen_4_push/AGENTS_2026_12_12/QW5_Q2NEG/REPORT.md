# QW5_Q2NEG · REPORT

Lane QW5_Q2NEG, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit
`80f3c76946` (committed alone, before any script, number or result JSON existed in this folder).
Branch main; pathspec commits only; footings never pooled: canonical `a0 = 9.3603e-11 m/s^2`,
alt `a0 = 1.1312e-10 m/s^2`.

**Question (WAVE5_STATUS.md open item; QW5_INNER_MATCH REPORT §10.1 / DEPARTURES D4).**
QW5_INNER_MATCH established a FULL member `0 -> 3.5 x_ta` whose central charge/carrier pair sits on
the boundary of the `q2 <= 0` class (`q2 = 0` exactly). Its own frozen scan found that at
`u_m = 0.20 x_ta` in its degree-7 family the only admissible target is `q2 = 0`: `q2 = -1e-3` fails
only the frozen charge-density-sign clause, `q2 <= -5e-3` fail carrier positivity at the origin.
Does a `q2 < 0` inner charge/carrier pair exist BEYOND the degree-7 family — joined to the record's
annulus member at `u_m = 0.20 x_ta` with `C`, `C'`, `C''` continuous, reproducing the record's shell
charges — that passes the frozen battery on BOTH footings? Or is a scoped no-go provable for a named
family?

## 1 · Verdict

**Q2<0 MEMBER (scope).** A witness exists and passes every clause of the frozen battery as written,
on all six cells:

- **family** F2K34 — the carrier `C_in` on `[0, u_m]` in the span of the quintic B-splines (28 frozen
  interior knots, 34 basis functions, clamped ends), the unique minimiser of
  `E[C] = int_0^{u_m} (C_uu)^2 du` subject to (K1)-(K5);
- **target** `q2 = -2.000e-02` (strictly negative, `|q2| >= 1e-3`), i.e. the core's charge density is
  NEGATIVE at the origin: `Q_u(0+) = 2 q2 = -4.000e-02`;
- **join** `u_m = 0.20 x_ta`, the record's first shell outer edge, with `C`, `C'`, `C''` continuous
  (`dC = 0`, `dCp <= 3.3e-14`, `dCpp <= 1.0e-13`);
- **record's charge preserved** at `0.12 x_ta` and `0.20 x_ta` (`dQ <= 8e-16`), and unchanged above
  `0.20 x_ta` because the outer piece IS the record's annulus member;
- **MKV1 stiffness** `mu = 198/Mpc` (`eta = 1.812092044` canonical, `1.648372800` alt), no fitted
  parameter of the construction;
- **battery** Z1a, Z3, Z2, Z4, Z5, Z6, Z8, Z7 all PASS on `c|canonical`, `m|canonical`,
  `p|canonical`, `c|alt`, `m|alt`, `p|alt`; Z0 PASS 6/6; Z9 twins 5/5 FAILED AS REQUIRED, controls
  5/5 PASS; Z10 met.

Co-witnesses at the same deepest target: F2K16, F2K22, F2K28 (identical pass rows, robustness table
§6). The finest knot set is named as the primary witness; the frozen text is silent on ties
(DEPARTURES D8).

**Scope statement (exactly as frozen).** One member per cell; the record's own annulus member on
`[0.20 x_ta, 3.5 x_ta]`; a carrier-first central pair on `[0, 0.20 x_ta]` in the F2K34 span; the
target `q2 = -0.02`; the record's fitted charge preserved at `0.12` and `0.20 x_ta`; MKV1 stiffness;
both footings separate. **The central charge profile is a DATA INPUT the record does not supply**, and
the inner carrier is chosen carrier-first (the record's own CLOSURE/QW4 convention), not fitted to
data. Not claimed: any formation history, any time evolution, any global minimisation of `F[C,Q]` on
`[0, 3.5 x_ta]`, any gate word, any `q2 < 0` family outside the named §3 families, any statement at
a stiffness below the benchmark. The six W1 rows are CONTROLS only. **Z1b is NOT satisfied** (with
N1 quoted below). Nothing here is adopted.

## 2 · C0 · the derivation (sympy literal zeros; `QW5Q2_DERIVE.out`)

From THEORY.md's three local equations and `C_r = 4 pi r^2 rho/M`, every line below is a literal
sympy zero (`scripts/qw5q2_derive.py`, sympy 1.13.1):

    (N1) p = (Q-C)/u^2, |p| < 1
    (N2) a_c/a0 = p/(1-|p|) - T/u^2
    (N3) rho = C_u/(4 pi u^2)
    (N4) C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|) = -eta^2 u^2 p/(1-|p|)
    (N5) (C_u/(eta^2 u^2))_u = -p/(1-|p|)
    (N6) psi_u = -eta^2 p/(1-|p|),  psi = C_u/u^2

**Carrier-first inversion.** With `B = (2 C_u/u - C_uu)/eta^2`, (N4) reads `B = u^2 p/(1-|p|)`, so
`p = B/(u^2+|B|)` and `Q = C + u^2 p`; `|p| < 1` for every finite `B`. Substituting back makes (N4) an
identity: the split is inverted, not fitted.

**Origin class.** `C = c2u^2+c3u^3+c4u^4+...`, `Q = q2u^2+...`; order `u^0` gives `c2 = 0`, order
`u^2` gives `c4 = -eta^2 q2/(4(1-|q2|))`, and `q2 = beta/(1+|beta|)` with `beta = -4c4/eta^2` exactly.
`q2 < 0 <=> c4 > 0`: the core's CHARGE density is negative at the origin (`Q_u(0+) = 2 q2 < 0`) while
the core's CARRIER density is positive (`rho(0+) = 3c3/(4 pi)`).

**The three exact results reported whatever the verdict** (each independently checkable):

- **(E1)** `3 c3 = psi(join) + eta^2 int_0^{join} p/(1-|p|) du`, a literal sympy zero (C0.4) and, on
  every constructed member, numerically `<= 1.4e-14` relative (witness `6.6e-16 .. 7.5e-15`);
  the integral is evaluated without truncation (DEPARTURES D3).
- **(N1) PROVED** `{q2 < 0} INTERSECT {Q_u >= 0 on [0, join]}` is EMPTY, by `Q_u(0+) = 2 q2 < 0` for
  every `C^1` charge profile with a `q2 u^2` leading term. Scoped no-go for that named intersection;
  it is the honest resolution of QW5_INNER_MATCH's `q2 = -1e-3` sign-clause finding. Measured
  `min Q_u` on the witness: `-2.03e-3 .. -2.71e-3` (Z1b audit, NOT gated).
- **(N2) PROVED** the join-at-`0.12 x_ta` family with `C`, `C'`, `C''` continuous and `C_u >= 0` on
  `[0, u1]` is EMPTY: `C(0) = 0`, `C_u >= 0` gives `C <= 0`, `C(u1) = 0` then forces `C == 0`,
  contradicting `(C_ann)_u(u1) = 27.52021312 != 0`. Every F3 member carries `rho < 0` in its core;
  measured `rho(0+) = -0.200 .. -0.298`, Z2 rejects all nine targets on all six cells.

## 3 · The named families and their member rules

All families are carrier-first; each has exactly one member per target `q2`. The eight conditions
(`s = u/u_m`): `C(0)=C_u(0)=C_uu(0)=0`; `C_uuuu(0) = 24 c4(q2)`; `C(u_m)=C_m`, `C_u(u_m)=C'_m`;
`Q(u_m)=Q_m`; `Q(0.12 x_ta)=Q_rec(0.12 x_ta)`.

| family | space | free coefficients | member rule |
|---|---|---|---|
| F0 | degree-7 polynomial | 1 (`a_7`) | frozen root rule on `Q(0.12 x_ta)` (QW5_INNER_MATCH verbatim; control and scan) |
| F1 (N = 8..12) | degree-N polynomial | N-7 | minimum `E[C]`, (K5) by the frozen Newton correction |
| F2 (K14..K34) | quintic B-splines, 14..34 functions | n-8 | minimum `E[C]`, (K5) by the frozen Newton correction |
| F3 | degree-6 polynomial on `[0, u1]` | 0 | matches the annulus's OWN inner face at `0.12 x_ta` |

`E[C]` is a pure smoothness functional, blind to every test in §5. The F2K34 member is the primary
family; F0 is the prior lane's construction reproduced as a control.

## 4 · Z0 · the annulus control (machinery)

The annulus member re-solved in this lane reproduces the stored QW5_CARRIER_NONHELD numbers exactly:

| cell | `C(0.8 x_ta)` (rel) | `C(x_ta)` (rel) | `C(3.5 x_ta)` | `C_m` | `C'_m` | `C''_m` | `Q_m` | `Q(0.12 x_ta)` |
|---|---|---|---|---|---|---|---|---|
| c\|canonical | 113.069458747 (0.0) | 118.899446481 (0.0) | -3.9e-18 | 34.699573721 | 2.181306887 | -1.139063061 | 35.105377802 | 14.380139900 |
| m\|canonical | 113.123929534 (0.0) | 118.900061051 (0.0) | -6.7e-18 | 35.057671432 | 2.172944499 | -1.138807561 | 35.463171068 | 14.824999880 |
| p\|canonical | 113.012086435 (0.0) | 118.898799174 (0.0) | -6.7e-18 | 34.322401033 | 2.190114719 | -1.139332170 | 34.728525773 | 13.911583330 |
| c\|alt | 113.189555288 (0.0) | 118.933881755 (0.0) | +2.4e-18 | 35.289698462 | 1.972273254 | -0.942279364 | 35.695102588 | 15.105181821 |
| m\|alt | 113.228984688 (0.0) | 118.934326578 (0.0) | +2.4e-18 | 35.548911802 | 1.966767470 | -0.942126435 | 35.954095561 | 15.427198788 |
| p\|alt | 113.150813533 (0.0) | 118.933444690 (0.0) | +2.4e-18 | 35.035005784 | 1.977683017 | -0.942429626 | 35.440626432 | 14.788780805 |

Z0 PASS 6/6. `eta = 1.812092044` canonical / `1.648372800` alt; `x_ta = 112.124742` /
`123.272717`; `b = eta x_ta = 203.180352` / `203.199394`.

## 5 · The witness's frozen battery (six cells, footings separate)

`F2K34`, `q2 = -2.000e-02`. Columns in the frozen order.

| cell | Z1a Z3 Z2 Z4 Z5 Z6 Z8 Z7 | `rho0` | `rho_min` | `|p|max` | `Qmin` | `u_z` | `fit` | `exact` | `ratio` |
|---|---|---|---|---|---|---|---|---|---|
| c\|canonical | P P P P P P P P | +8.104e-03 | +6.038e-07 | 1.997e-02 | -3.039e-04 | 0.313 | 2.3e-10 | 0 | 0.950967 |
| m\|canonical | P P P P P P P P | +8.898e-03 | +5.967e-07 | 1.997e-02 | -2.684e-04 | 0.295 | 1.8e-10 | 0 | 0.951420 |
| p\|canonical | P P P P P P P P | +7.267e-03 | +6.113e-07 | 1.997e-02 | -3.492e-04 | 0.335 | 1.2e-10 | 0 | 0.950490 |
| c\|alt | P P P P P P P P | +6.428e-03 | +4.458e-07 | 1.998e-02 | -4.348e-04 | 0.374 | 2.2e-10 | 0 | 0.951701 |
| m\|alt | P P P P P P P P | +6.861e-03 | +4.419e-07 | 1.997e-02 | -4.009e-04 | 0.359 | 1.2e-10 | 0 | 0.952029 |
| p\|alt | P P P P P P P P | +6.003e-03 | +4.496e-07 | 1.997e-02 | -4.723e-04 | 0.388 | 1.7e-10 | 0 | 0.951379 |

Thresholds (measured value and frozen threshold printed separately):
`|q2_fit - q2_target| = 1.2e-10 .. 2.3e-10` vs `1e-9` (Z1a clause i, PASS);
`|Q(0+)| <= 5.3e-17` vs `1e-15` (PASS); `2 q2 = -4.000e-02 < 0` (PASS); `rho >= -1e-15 max|rho|` with
worst `+4.419e-07` (Z2 PASS); `C(x_ta) >= C(0.8 x_ta)` with ratio `0.950490 .. 0.952029` (Z3 PASS);
`C(0) = 0`, `C(3.5 x_ta) = -3.9e-18 .. +2.4e-18`, `|p|max < 1` (Z4 PASS); `x_z = 1.006025 ..
1.006190 x_ta >= x_ta` (Z5 PASS); `frac_nonheld = 1.0000`, `ac_max = 7.19e-2 .. 8.71e-2 > 1e-6 a0`
(Z6 PASS); `dQ(0.12) <= 6.2e-16`, `dQ(0.20) <= 8.0e-16` vs `1e-9`, increments vs the record's table
`1.4e-14 .. 3.2e-14` vs `1e-12`, donor `0.0` vs `1e-9` (Z7 PASS); `dC = 0`, `dCp <= 3.3e-14`,
`dCpp <= 1.0e-13` (Z8 PASS). Identity (I1): `6.6e-16 .. 7.5e-15` vs `1e-13`; local (N6)
`7e-18 .. 1e-17`.

Diagnostics beside the battery: `psi(0) = 3 c3 = 7.54e-2 .. 1.12e-1`, `c3 = 0.0251 .. 0.0372`;
`q3_fit = 0.0467 .. 0.0633`, `q4_fit = 1.43e-2 .. 1.75e-2`, the fit residual `1.6e-13 .. 3.5e-12`;
`max|a_k| = 34.3 .. 35.5`; `E[C] = 0.357 .. 0.474`; `f(0.8 x_ta) = 0.99667`, `f(x_ta) = 0.99939`;
certificate premises
`q = Q(0.96 x_ta) = 117.945 .. 118.012`, `T(x_ta) = 119.972 .. 120.006`, `T-1-q = +0.994 .. +1.028`,
`b = 203.18`, `|p(x_ta)| = 4.7e-6 .. 5.8e-6`, `rho` on `[0.96 x_ta, x_ta] = -5.603e-5 canonical /
-4.217e-5 alt` (the record's matched debit outside turnaround). `C(x_ta) >= q` is TRUE in every cell,
so THEORY.md's "immediate" branch of the `z'(0)` premise applies; the literal premise
`z'(0) >= z(0) > 0` is NOT met (same reading as QW5_CARRIER_NONHELD A7(iii)).
**Z1b** (audit, not gated): `min Q_u = -2.03e-3 .. -2.71e-3` -> FAIL by (N1), as it must be.

## 6 · Thresholds and the admissible sets

`q2*_Z2` = the monotone positivity boundary (Z2-Z8 with the exact (O2) identity, bisected to `2e-6`).
The literal frozen battery's admissible grid set (Z1a including the four-term fit) is printed beside
it; the fit clause is an estimator with a non-monotone O(u^4) bias (DEPARTURES D2), so no monotone
bisection of the literal predicate is defined.

| family | c\|can | m\|can | p\|can | c\|alt | m\|alt | p\|alt |
|---|---|---|---|---|---|---|
| F2K14 | -1.052e-02 | -1.111e-02 | -9.891e-03 | -9.511e-03 | -9.867e-03 | -9.162e-03 |
| F2K16 | -2.951e-02 | -3.131e-02 | -2.761e-02 | -2.697e-02 | -2.806e-02 | -2.591e-02 |
| F2K18 | -1.935e-02 | -2.052e-02 | -1.811e-02 | -1.764e-02 | -1.835e-02 | -1.695e-02 |
| F2K22 | -4.138e-02 | -4.392e-02 | -3.869e-02 | -3.793e-02 | -3.947e-02 | -3.642e-02 |
| F2K28 | -5.038e-02 | -5.347e-02 | -4.710e-02 | -4.626e-02 | -4.813e-02 | -4.441e-02 |
| F2K34 | -5.743e-02 | -6.094e-02 | -5.369e-02 | -5.279e-02 | -5.492e-02 | -5.069e-02 |
| F1N8 | -2.783e-03 | -3.048e-03 | -2.504e-03 | -2.659e-03 | -2.819e-03 | -2.504e-03 |
| F0 | -4.248e-03 | -4.446e-03 | -4.373e-03 | -2.795e-03 | -3.786e-03 | -3.870e-03 |

F1N9..F1N12 admit no target at all on most cells (the monomial basis is ill-conditioned; the frozen
cap `N <= 12` is respected). F3 admits none anywhere (N2). Literal admissible sets at the deepest
target (representative cells): c|canonical F2K34 `{-5e-3, -1e-2, -2e-2}`; c|alt F2K34
`{-1e-4, -1e-3, -5e-3, -1e-2, -2e-2}`; all six cells intersect at `q2 = -2e-2` for F2K16/K22/K28/K34.

## 7 · Robustness of the witness target `q2 = -0.02`

Same target, same construction rule, only the basis changed. At `q2 = -0.02`:

| family | literal PASS cells | exact-class PASS cells | verdict on this target |
|---|---|---|---|
| F1N8..F1N12 | 0/6 | 0/6 | positivity fails (polynomial bases) |
| F2K14 | 0/6 | 0/6 | positivity fails |
| F2K16 | 6/6 | 6/6 | co-witness |
| F2K18 | 1/6 | 1/6 | positivity fails in 5 cells |
| F2K22 | 6/6 | 6/6 | co-witness |
| F2K28 | 6/6 | 6/6 | co-witness |
| F2K34 | 6/6 | 6/6 | WITNESS |

The target is therefore not a knife-edge artefact of one knot set: four knot sets admit it on all six
cells. The F1 failure is the monomial basis's own conditioning/positivity limit, not a statement about
the target.

## 8 · Beside the word: the deeper exact-class member (diagnostic only)

The same family F2K34 at `q2 = -5.000e-02` passes Z3, Z2, Z4, Z5, Z6, Z8, Z7 on all six cells
(`rho0 = +1.4e-4 .. +2.45e-3`, `rho_min = +4.42e-7 .. +6.11e-7`, `|p| = 0.0500`,
`Qmin = -3.6e-3 .. -5.9e-3`), and the exact (O2) identity to `1e-17`. It fails ONLY the frozen Z1a
four-term fit clause: `|q2_fit - q2_target| = 1.26e-9 .. 1.68e-9` against `1e-9`. That is the
estimator's truncation bias (DEPARTURES D2), not a physical failure: the exact `u^2` coefficient is
`-0.05` to machine precision. The lane does NOT claim this member: the word is issued on the literal
battery, whose witness is at `q2 = -0.02`. The pair of rows is reported so the exact-class depth of
the family (`q2*_Z2 ~ -5.7e-2 canonical / -6.1e-2 canonical-m`) is visible beside the frozen depth.

## 9 · Z7 · shell totals and the six W1 CENTRAL controls (both footings separate)

- (a) machinery: the UNCHANGED `astra_63_push/population.py` + `response.py` rebuilt into a scratch
  directory outside the repository reproduce `variants.json` base chi2 to relative `<= 5.5e-15` and
  the `shells.json` table to `<= 2.2e-15` on all six cells; `Z7a PASS`.
- (b) record control: the record's own compensated table reproduces the six ONE_SHOT.md scores
  exactly — 70.5911 / 68.4094 / 72.3518 / 71.8533 / 72.9159 / 68.4512 (all MATCH and PASS, max|z|
  `0.593 .. 1.878`); `Z7b PASS 6/6`.
- (b2) the witness's own charge at the record shell edges equals the record's fitted charge:
  `max |dQ/X - record| = 2.2e-16 .. 5.6e-16`; `PASS`.
- (c) member gate: the witness's per-body `delta T = delta Q` rows reproduce ONE_SHOT.md and PASS
  6/6 (same six chi2); `PASS`.
- (d) diagnostic, NOT the prediction: one mass row applied to every body gives 69.85 / 67.67 / 71.60 /
  71.11 / 72.19 / 67.73, all PASS; reported, not gated.

These six rows are CONTROLS on the record's input; the non-held forward law `T = 1 + Q` makes the
apparent mass the input charge. They are not evidence for the derived carrier.

## 10 · Z9 twins and controls, Z10 hygiene

`QW5Q2_TWINS.out` (5 twins, 5 controls): **twins 5/5 FAILED AS REQUIRED; controls 5/5 PASS.**

| item | mutation / procedure | firing gate | measured (threshold) |
|---|---|---|---|
| T1 | (K2) sign flipped: `q2 = +0.02` while the target is `-0.02` | Z1a sign | `2 q2 = +4.000e-02 > 0` |
| T2 | (K5) dropped — no record charge at `0.12 x_ta` | Z7 | `|Q(0.12x)-Q_rec| = 6.394e-01` (1e-9) |
| T3 | join datum `C''_m` multiplied by `1+1e-2` | Z8 | `dCpp = 1.139e-02` (2.139e-06) |
| T4 | target pushed to `q2 = -0.10`, past the positivity threshold | Z2 | `rho(0+) = -1.004e-02 < 0` |
| T5 | central mass `C(0) = 1e-3` instead of 0 | Z4 | `|C(0)| = 1.0e-03` (1e-12) |
| C1 | the witness itself | — | all eight PASS; `fit 2.3e-10`, `ident 7.3e-15` |
| C2 | the annulus re-solved vs stored | — | rel `0.0e+00`, `0.0e+00`; `C(3.5x) = -3.9e-18` |
| C3 | the inversion identity (sympy, both branches) | — | literal zeros |
| C4 | F0 at `q2 = 0` vs QW5_INNER_MATCH | — | `rho0 +4.304e-3` (prior 4.30e-3), `c3 +0.01803` (prior 0.018) |
| C5 | F3's `Q(0.12 x_ta)` vs the record | — | `3.3e-14` (1e-9); Z8 `4.5e-13` |

Z10: no absolute repo paths in any committed file; every `.md`/`.out`/`.py` deliverable ends with the
wave termination line; `_scratch/` is untracked and not committed; the rescued `.bak` is left in place
and not staged; pathspec commits only.

## 11 · What this lane does NOT claim, and the open steps

- **Not a no-go for `q2 < 0`.** The lane delivers a member; the F3 family alone is excluded (N2), and
  the intersection with `Q_u >= 0` is excluded (N1). Families outside §3 are untouched.
- **The central charge profile is a data input.** The record does not supply `Q` below `0.12 x_ta`;
  the lane's `Q_in` is the carrier-first inverse of a chosen carrier. No data comparison below
  `0.12 x_ta` is possible, and none is claimed.
- **The frozen Z1a fit clause is an estimator** (D2): its 1e-9 tolerance sits at the truncation bias of
  a four-term fit over `u <= 1e-2 u_m`, and it rejects some members (including the `q2 = 0` F0
  control) for that reason. The word uses it as frozen; the exact class identity is printed beside it.
- **Open exact steps**: (i) a record-supplied central charge profile (then `Q_in` is data, not a data
  input); (ii) the `mu` ladder below MKV1 (this lane is at `mu = 198/Mpc` only); (iii) global
  stationarity of `F[C,Q]` on `[0, 3.5 x_ta]` (only the inner minimum-bending rule is used); (iv) the
  `z'(0) >= z(0) > 0` certificate premise (not met; the immediate branch applies); (v) the moving
  solution and any formation history (out of scope); (vi) `q2 < 0` families outside the named §3
  bases (e.g. splines of other degree, non-clamped ends).

## 12 · Files

`FROZEN_CRITERIA.md` (frozen, untouched), `SOURCES.md`, `DEPARTURES.md`, this `REPORT.md`;
captures `QW5Q2_DERIVE.out`, `QW5Q2_SOLVE.out`, `QW5Q2_SCORE.out`, `QW5Q2_TWINS.out`; results
`QW5_Q2NEG_results.json`, `QW5_Q2NEG_score.json`, `twins/twins.json`; scripts
`scripts/qw5q2_{derive,solve,score,twins}.py` and `scripts/qw5q2_common.py`; twins
`twins/T1_q2_positive.py`, `twins/T2_no_K5.py`, `twins/T3_join_Cpp.py`, `twins/T4_deep_target.py`,
`twins/T5_central_mass.py` and `twins/controls/C1..C5`. Every number above is from a rerunnable
script in this folder.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
