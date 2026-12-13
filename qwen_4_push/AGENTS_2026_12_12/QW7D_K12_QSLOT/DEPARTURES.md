# QW7D_K12_QSLOT · DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT`, qwen_4_push wave 2026-12-12.
Information only: this lane adopts nothing and changes no gate word. kappa = 1/2, the share 5.41 and
L* are FITTED; footings are never pooled.

Every departure from the frozen text (`FROZEN_CRITERIA.md`, committed alone first, `94b4657039`) is
listed here. **No threshold was moved after the freeze.** Where a frozen line was missed, the miss is
reported with its cause and no conclusion rests on it.

## D1 — Which state is "the record member's own" (an interpretive choice, frozen before the numbers)

`FROZEN_CRITERIA.md` Part A names the constants `a, e, eta, H_l, Q0, sigma_E, K` and their sources
but, at freeze time, did not pin one single state: the record prints `k1`/`k2` at TWO states (S\* and
the A4 corner) and only at `e = 0`. Resolution actually taken, and printed in `qw7d_k12.out` §A1:

- the **committed witnesses** are the record's own printed ones — S\* `(a, H_l, Q0) = (1/2, 2, 4/5)`,
  `e = 0`, `eta = 10`, giving `k1 = 1`, `k2 = 1/8` (so `H_red = diag(1, 8) != I`), and the A4 corner
  `(2, 1/2, 5/4)`, `e = 0`, giving `k1 = 4`, `k2 = 1/8`;
- the **whole frozen class** (64 corners x 4 eta rungs x `e in {0, 1/20, 1/5}` = 768 states) is
  computed exactly and gated by the kill condition;
- the **graded repair** `e = 1/5` at S\* is a third Lean witness (`k1 = 133/8`);
- the **member's own eta** (1.812092044242 canonical / 1.648372800 alt, six cells, footings SEPARATE)
  is reported as a supplementary line; at `e = 0` it cannot change `k1 = 2a` exactly, and at
  `e = 1/5` it gives `k1 = 1.513074621375853` (canonical) / `1.424552013654915` (alt) at S\*.
  Those two are floats (eta is read from the record's JSON as a float), and are labelled so.

No other reading of "the record member" is excluded by this: the kill condition is answered
ANALYTICALLY for every admissible state (`QW7D.k1_class_pos`, `QW7D.k2_class_pos`), so no choice among
the record's states can flip the D1 word.

## D2 — `e = 1.96e-8` is reported, not gated (an addition, not a moved threshold)

`FROZEN_CRITERIA.md` froze the gated repair set as `{0, 1/20, 1/5}` (768 states). The record's own
frozen grid (`QW5_J_DERIVE/FROZEN_CRITERIA.md` L171) has four values, the fourth being the Row-S
admissible `e = 1.96e-8 = 49/2500000000`. It is computed exactly and printed as a REPORTED line
(`min k1 = 78125049/78125000`, `max = 10.125`) but it is not part of the gated 768. Adding a reported
value cannot loosen a gate; the gated numbers are exactly those frozen.

## D3 — the B1 gate on S7 is missed on 2 of 6 cells at the 7th digit (a FINDING about the record)

Frozen line: reproduce the record's printed `max|W'(p)|` to relative `<= 1e-06`. Result
(`qw7d_qslot.out` §B1):

| cell | lane (refined max) | record print | rel dev vs print | record JSON | rel dev vs JSON |
|---|---|---|---|---|---|
| c\|canonical | 1.489777861e-03 | 1.489777e-03 | 5.78e-07 | 1.489776699e-03 | 7.80e-07 |
| m\|canonical | 1.542354906e-03 | 1.542352e-03 | **1.88e-06** | 1.542351770e-03 | **2.03e-06** |
| p\|canonical | 1.434443304e-03 | 1.434443e-03 | 2.12e-07 | 1.434443271e-03 | 2.28e-08 |
| c\|alt | 1.303125416e-03 | 1.303125e-03 | 3.19e-07 | 1.303124834e-03 | 4.47e-07 |
| m\|alt | 1.334637629e-03 | 1.334638e-03 | 2.78e-07 | 1.334637614e-03 | 1.12e-08 |
| p\|alt | 1.272177386e-03 | 1.272176e-03 | **1.09e-06** | 1.272175608e-03 | **1.40e-06** |

Cause, demonstrated, not asserted: `max|W'(p)| = max|p|/(1-max|p|)` EXACTLY (`W'` is strictly
increasing in `|p|`). Evaluating that identity at the record's OWN `S6.p_absmax` reproduces the lane's
numbers to `<= 9.57e-08` on all six cells — i.e. the lane computes the exact maximum, and the record's
printed `S7` sits `5.8e-07 .. 2.0e-06` BELOW the maximum implied by its own `S6` because S7 was
sampled at the member's node set while S6 reports a maximum. **The record's S6 and S7 disagree with
each other at the 6th-7th digit.** The printed S7 numbers are quoted at 6 decimal places, which alone
contributes up to `5e-07`.

Consequence for the words: the S7 FACT — `max|dF/dQ| = 1.27e-3 .. 1.54e-3`, six orders above the
`1e-9` gate — is reproduced on 6/6 cells, and the D2 word below rests on B3/B4, which are EXACT and
use no digit of B1. If a reader holds the frozen B1 sub-gate as strictly binding, the honest reading
is: "B1 = 4/6 at `<= 1e-6`, 2/6 at `<= 2.03e-6`, cause = the record's own S6/S7 inconsistency" — the
lane does not hide it and does not move the line.

## D4 — the S2 grid was the frozen one, after a first attempt used a different one

The first run of `qw7d_qslot.py` evaluated the inner residual on `[1e-6, u_m]` (2001 nodes) and
reproduced the record's `max|R4|` only to `1.9e-2` (m|canonical 1.176836e-14 vs 1.154632e-14), because
the maximum of a near-zero quantity is attained at a different node. The frozen text
(`QW5_CARRIER_STATIONARY/FROZEN_CRITERIA.md` S2) says `[1e-6 u_m, u_m]`; the script now uses exactly
that grid and reproduces all six to relative `0.00e+00`. This was a lane-internal bug fixed BEFORE
the run of record; the committed `.out` is from the corrected run; no threshold changed.

## D5 — the route-2 shooting was reformulated in `tau = ln u` after a failed first attempt

The first attempt integrated the balance-enforced system in `u` from `U` inwards with `solve_ivp` and
did not terminate (the `2/u` term plus the geometric range). The committed run integrates in
`tau = ln u` (where the equation is `D_tautau - 3 D_tau = -eta^2 u^2 D/p`) with a terminal event at
`D = 1 + C = 0`. No number from the failed attempt enters any output; the failure is reported here for
honesty.

## D6 — S7's maximum uses a golden-section refinement around the grid argmax

`max|W'(p)|` is a supremum over `u`; sampling alone undershoots it by `~3e-09` relative. The script
locates the grid argmax and refines it by golden section (300 iterations, i.e. ~1e-60 in the bracket,
stopped at machine precision). This is a maximisation, not a threshold change; the un-refined grid
value is also printed in the same table (`qw7d_qslot.out` §B1 shows both the grid and the refined
numbers implicitly through the deviations).

## D7 — the Lean closure is 1 record module, not the cert's 151

This lane proves the K12 and QSLOT statements; it does not rebuild the 151-module Cert V2 closure. The
import closure of the two lane modules is `QW5_J_Form` (compiled FROM SOURCE, 26.2 s, exit 0, 0
errors, 0 sorry, 0 warnings) plus Mathlib (precompiled, on `LEAN_PATH` from the record's own manifest,
revision `85e3a25e006c`). The record's `.lake/build` folder is OFF the path (`qw7d_build.out` L5).
Consequence: this lane can say "`SymmetriserExists` is a theorem at the record's numbers" but it does
NOT re-certify `certifiedV2`; the premise arithmetic in the REPORT is bookkeeping, not a new cert.

## D8 — the four restated definitions are textual copies, checked by diff

`SymmetriserExists`, `StationaryMember` (from `QW6_MASTER_CERT/MasterGravityCert.lean`) and `Bsym`,
`MemberBalance` (from the V2 draft `MasterGravityCertV2_at2324.lean`) are restated in this lane's Lean
files so that no other lane's module has to be imported. `build_qw7d.py` extracts each definition from
the record, normalises whitespace and compares: all four are IDENTICAL (`qw7d_anchors.out` L17-L20).
A restatement that drifted would have failed the build.

## D9 — no twin passed, no control failed

5/5 Lean twins rejected with the error inside the twin file; 3/3 Lean controls compile; the two numeric
twins fire (`qw7d_k12.out`: NT1 `k1 = -117/8` at S\*, `e = 1/5`, `eta = 10` -> the kill fires; NT2
`k2 = 8 != 1/8`); the numeric controls reproduce (`NC1` the record's `S3` strings, deviation 0; `NC2`
`Fraction` vs `sympy.Rational` over the whole 768-state table, residual 0). Nothing here contradicts the
frozen criteria.

## D10 — nothing adopted, no gate word changed

This lane writes only in its own folder; no record file, no sibling lane, no lakefile, no root Lean
file is touched. It states no gate word and changes none. kappa = 1/2, the share 5.41 and L* stay
FITTED. Footings stay separate: canonical `a0 = 9.3603e-11` and alt `a0 = 1.1312e-10` appear only in
the per-cell lines and are never pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
